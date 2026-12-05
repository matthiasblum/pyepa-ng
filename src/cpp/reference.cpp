// in-memory driver around EPA-ng's placement pipeline.
#include "epang.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <unordered_set>

#ifdef __OMP
#include <omp.h>
#endif

#include "core/pll/pll_util.hpp"
#include "core/pll/rtree_mapper.hpp"
#include "io/file_io.hpp"
#include "tree/Tree_Numbers.hpp"
#include "util/maps.hpp"

#include "genesis/sequence/functions/functions.hpp"
#include "genesis/sequence/sequence.hpp"
#include "genesis/utils/core/logging.hpp"

namespace pyepang {

namespace {

// libpll's newick parsers (bison/flex) keep global state and are not reentrant.
std::mutex& parser_mutex() {
  static std::mutex m;
  return m;
}

std::string to_upper(const std::string& s) {
  std::string out(s);
  for (auto& c : out) {
    c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  }
  return out;
}

std::string printable(unsigned char c) {
  if (std::isprint(c)) {
    return std::string("'") + static_cast<char>(c) + "'";
  }
  return "byte " + std::to_string(static_cast<unsigned int>(c));
}

/// AND of the per-sequence gap masks, exactly like MSA_Info's file constructor.
MSA_Info::mask_type shared_gap_mask(const SeqList& seqs, const std::size_t width) {
  MSA_Info::mask_type mask(width, true);
  for (const auto& entry : seqs) {
    genesis::sequence::Sequence seq(entry.first, to_upper(entry.second));
    mask &= genesis::sequence::gap_sites(seq);
  }
  return mask;
}

/// Characters accepted by EPA-ng's pre-placement lookup tables (see core/Lookup_Store.hpp).
/// Anything else makes Lookup_Store::char_position throw inside an OpenMP region, which would
/// terminate the process, so queries are checked against this table up front.
std::array<bool, 256> lookup_alphabet(const unsigned int states) {
  std::array<bool, 256> ok{};
  const bool dna = (states == 4);
  const auto* map = dna ? NT_MAP : AA_MAP;
  const auto size = dna ? NT_MAP_SIZE : AA_MAP_SIZE;
  for (std::size_t i = 0; i < size; ++i) {
    ok[map[i]] = true;
  }
  if (dna) {
    for (unsigned char c : {'U', 'X', 'O', '.'}) {
      ok[c] = true;
    }
  }
  ok['?'] = true;
  return ok;
}

}  // namespace

void set_verbose(const bool verbose) {
  using genesis::utils::Logging;
  Logging::clear();
  if (verbose) {
    Logging::log_to_stream(std::cerr);
    Logging::max_level(Logging::kInfo);
  } else {
    Logging::max_level(Logging::kWarning);
  }
}

Reference::Reference(const std::string& tree_path, const SeqList& alignment,
                     const std::string& model, const SeqList& mask_with,
                     const ReferenceSettings& settings)
    : settings_(settings) {
  // ---- model ------------------------------------------------------------------------------
  try {
    model_ = raxml::Model(model);
  } catch (const std::exception& e) {
    throw std::invalid_argument{"Invalid model '" + model + "': " + e.what()};
  }

  // ---- alignment --------------------------------------------------------------------------
  if (alignment.empty()) {
    throw std::invalid_argument{"The reference alignment is empty."};
  }
  const std::size_t width = alignment.front().second.size();
  if (width == 0) {
    throw std::invalid_argument{"The reference alignment has zero columns."};
  }
  std::unordered_set<std::string> names;
  const auto* charmap = model_.charmap();
  for (const auto& entry : alignment) {
    if (entry.second.size() != width) {
      throw std::invalid_argument{"Reference sequence '" + entry.first + "' has length " +
                                  std::to_string(entry.second.size()) +
                                  " but the first sequence has length " + std::to_string(width) +
                                  " (the reference must be aligned)."};
    }
    if (not names.insert(entry.first).second) {
      throw std::invalid_argument{"Duplicate reference sequence name: '" + entry.first + "'"};
    }
    for (std::size_t i = 0; i < width; ++i) {
      const auto c =
          static_cast<unsigned char>(std::toupper(static_cast<unsigned char>(entry.second[i])));
      if (charmap[c] == 0) {
        throw std::invalid_argument{"Reference sequence '" + entry.first +
                                    "' contains the invalid character " + printable(c) +
                                    " at column " + std::to_string(i + 1) + " for a " +
                                    std::to_string(model_.num_states()) + "-state model."};
      }
    }
  }
  for (const auto& entry : mask_with) {
    if (entry.second.size() != width) {
      throw std::invalid_argument{"Sequence '" + entry.first + "' has length " +
                                  std::to_string(entry.second.size()) +
                                  " but the reference alignment has " + std::to_string(width) +
                                  " columns."};
    }
  }

  // ---- tree: parse once up front to give clear errors ------------------------------------------
  {
    std::lock_guard<std::mutex> lock(parser_mutex());
    Tree_Numbers nums;
    rtree_mapper mapper;
    pll_utree_t* parsed = nullptr;
    try {
      parsed = build_tree_from_file(tree_path, nums, mapper, settings_.preserve_rooting);
    } catch (const std::invalid_argument& e) {
      throw std::invalid_argument{std::string(e.what()) +
                                  " EPA-ng requires a fully resolved (bifurcating) tree."};
    } catch (const std::exception& e) {
      throw std::invalid_argument{"Could not read the reference tree: " + std::string(e.what())};
    }
    std::vector<std::string> missing;
    for (unsigned int i = 0; i < parsed->tip_count; ++i) {
      const char* label = parsed->nodes[i]->label;
      if (label == nullptr or names.count(label) == 0) {
        missing.emplace_back(label ? label : "<unlabelled tip>");
      }
    }
    utree_destroy(parsed);
    if (not missing.empty()) {
      std::string msg = std::to_string(missing.size()) +
                        " tree tip(s) are missing from the reference alignment: ";
      for (std::size_t i = 0; i < missing.size() and i < 5; ++i) {
        msg += (i ? ", '" : "'") + missing[i] + "'";
      }
      if (missing.size() > 5) {
        msg += ", ...";
      }
      throw std::invalid_argument{msg};
    }
  }

  // ---- masking (MSA_Info + or_mask, as in EPA-ng's main) -------------------------------------
  auto mask = shared_gap_mask(alignment, width);
  if (not mask_with.empty()) {
    mask |= shared_gap_mask(mask_with, width);
  }
  info_ = MSA_Info("<memory>", alignment.size(), mask, width);

  MSA msa;
  for (const auto& entry : alignment) {
    const auto seq = to_upper(entry.second);
    msa.append(entry.first, settings_.premasking ? subset_sequence(seq, info_.gap_mask()) : seq);
  }
  if (msa.num_sites() == 0) {
    throw std::invalid_argument{"All alignment columns are masked (every column is a gap)."};
  }

  // ---- options that shape the partition ------------------------------------------------------
  base_options_.premasking = settings_.premasking;
  base_options_.repeats = not settings_.premasking;  // the CLI couples --no-pre-mask and repeats
  switch (settings_.rate_scalers) {
    case Scaling::kOn:
      base_options_.scaling = Options::NumericalScaling::kOn;
      break;
    case Scaling::kOff:
      base_options_.scaling = Options::NumericalScaling::kOff;
      break;
    default:
      base_options_.scaling = Options::NumericalScaling::kAuto;
  }
  base_options_.preserve_rooting = settings_.preserve_rooting;

  // ---- build the reference (CLV pre-computation) --------------------------------------------
  std::lock_guard<std::mutex> lock(parser_mutex());
  tree_ = Tree(tree_path, msa, model_, base_options_);
}

std::size_t Reference::masked_width() const {
  return settings_.premasking ? info_.sites() - info_.gap_count() : info_.sites();
}

std::string Reference::model_description() const {
  return model_.name() + model_.to_string(true);
}

double Reference::log_likelihood() {
  std::lock_guard<std::mutex> lock(mutex_);
  return tree_.ref_tree_logl();
}

std::string Reference::numbered_newick(const unsigned int precision) {
  std::lock_guard<std::mutex> lock(mutex_);
  return get_numbered_newick_string(tree_.tree(), tree_.mapper(), precision);
}

MSA Reference::prepare_queries_(const SeqList& queries) const {
  const auto width = info_.sites();
  const auto lookup_ok = lookup_alphabet(model_.num_states());
  const auto* charmap = model_.charmap();

  MSA msa(masked_width());
  for (const auto& entry : queries) {
    if (entry.second.size() != width) {
      throw std::invalid_argument{"Query '" + entry.first + "' has length " +
                                  std::to_string(entry.second.size()) +
                                  " but the reference alignment has " + std::to_string(width) +
                                  " columns (queries must be aligned to the reference)."};
    }
    const auto seq = to_upper(entry.second);
    for (std::size_t i = 0; i < width; ++i) {
      const auto c = static_cast<unsigned char>(seq[i]);
      if (not lookup_ok[c] or charmap[c] == 0) {
        throw std::invalid_argument{"Query '" + entry.first + "' contains the invalid character " +
                                    printable(c) + " at column " + std::to_string(i + 1) +
                                    " for a " + std::to_string(model_.num_states()) +
                                    "-state model."};
      }
    }
    auto masked = settings_.premasking ? subset_sequence(seq, info_.gap_mask()) : seq;
    if (settings_.premasking and masked.find_first_not_of('-') == std::string::npos) {
      throw std::invalid_argument{"Query '" + entry.first +
                                  "' has no non-gap sites in the unmasked reference columns."};
    }
    msa.append(entry.first, masked);
  }
  return msa;
}

PlacementResult Reference::place(const SeqList& queries, const PlaceSettings& s) {
  Options options = base_options_;

  // ---- heuristic (-g / -G / --baseball-heur / --no-heur) ----------------------------------------
  switch (s.heuristic) {
    case Heuristic::kDynamic:
    case Heuristic::kFixed:
      if (not(s.heuristic_threshold >= 0.0 and s.heuristic_threshold <= 1.0)) {
        throw std::invalid_argument{"heuristic_threshold must be within [0, 1]"};
      }
      options.prescoring = true;
      options.prescoring_by_percentage = (s.heuristic == Heuristic::kFixed);
      options.prescoring_threshold = s.heuristic_threshold;
      break;
    case Heuristic::kBaseball:
      options.prescoring = true;
      options.baseball = true;
      break;
    case Heuristic::kNone:
      options.prescoring = false;
      break;
  }

  // ---- output filters ------------------------------------------------------------------------
  if (s.filter_acc_lwr >= 0.0) {
    if (s.filter_acc_lwr > 1.0) {
      throw std::invalid_argument{"filter_acc_lwr must be within [0, 1]"};
    }
    options.acc_threshold = true;
    options.support_threshold = s.filter_acc_lwr;
  } else {
    if (not(s.filter_min_lwr >= 0.0 and s.filter_min_lwr <= 1.0)) {
      throw std::invalid_argument{"filter_min_lwr must be within [0, 1]"};
    }
    options.acc_threshold = false;
    options.support_threshold = s.filter_min_lwr;
  }
  if (s.filter_min == 0 or s.filter_max == 0 or s.filter_min > s.filter_max) {
    throw std::invalid_argument{"filter_min and filter_max must satisfy 1 <= min <= max"};
  }
  options.filter_min = s.filter_min;
  options.filter_max = s.filter_max;

  // ---- compute -----------------------------------------------------------------------------
  if (s.chunk_size == 0) {
    throw std::invalid_argument{"chunk_size must be positive"};
  }
  options.chunk_size = s.chunk_size;
  options.num_threads = s.threads;
  options.sliding_blo = s.sliding_blo;
  options.precision = s.precision;

  // Validate everything before entering EPA-ng's OpenMP regions.
  auto msa = prepare_queries_(queries);

  PlacementResult result;
  std::lock_guard<std::mutex> lock(mutex_);

#ifdef __OMP
  const int previous_threads = omp_get_max_threads();
#endif
  Sample<Placement> sample;
  try {
    sample = place_msa(tree_, msa, options);
  } catch (...) {
#ifdef __OMP
    omp_set_num_threads(previous_threads);
#endif
    throw;
  }
#ifdef __OMP
  omp_set_num_threads(previous_threads);
#endif

  const auto& mapper = tree_.mapper();
  result.tree = get_numbered_newick_string(tree_.tree(), mapper, options.precision);
  result.pqueries.reserve(sample.size());
  for (const auto& pq : sample) {
    PQueryRecord record;
    record.name = pq.header();
    record.placements.reserve(pq.size());
    for (const auto& p : pq) {
      std::size_t edge = p.branch_id();
      double distal = p.distal_length();
      if (mapper) {
        std::tie(edge, distal) = mapper.in_rtree(p.branch_id(), p.distal_length());
      }
      record.placements.push_back(
          PlacementRecord{edge, p.likelihood(), p.lwr(), distal, p.pendant_length()});
    }
    result.pqueries.push_back(std::move(record));
  }
  return result;
}

}  // namespace pyepang
