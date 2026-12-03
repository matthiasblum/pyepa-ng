// In-memory driver around EPA-ng's placement pipeline.
//
// EPA-ng only exposes a file-based CLI. This header declares a small library layer 
// that reuses EPA-ng's internals (Tree, raxml::Model, MSA_Info, Tiny_Tree, 
// heuristics, filters, jplace serialisation) while keeping all inputs and outputs in
// memory, so that a reference can be loaded once and used to place many query batches.
#pragma once

#include <cstddef>
#include <memory>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

#include "core/raxml/Model.hpp"
#include "sample/Sample.hpp"
#include "seq/MSA.hpp"
#include "seq/MSA_Info.hpp"
#include "tree/Tree.hpp"
#include "util/Options.hpp"

namespace pyepang {

/// (name, sequence) pairs, in input order.
using SeqList = std::vector<std::pair<std::string, std::string>>;

enum class Heuristic { kDynamic, kFixed, kBaseball, kNone };

enum class Scaling { kAuto, kOn, kOff };

/// Options that are fixed when the reference is built (they shape the pll partition).
struct ReferenceSettings {
  bool premasking = true;        // --no-pre-mask => false (and enables site repeats, like the CLI)
  Scaling rate_scalers = Scaling::kAuto;  // --rate-scalers
  bool preserve_rooting = true;  // --preserve-rooting
};

/// Options that may change from one placement call to the next.
struct PlaceSettings {
  Heuristic heuristic = Heuristic::kDynamic;
  double heuristic_threshold = 0.99999;  // -g default; -G requires an explicit value
  double filter_min_lwr = 0.01;          // --filter-min-lwr (ignored if filter_acc_lwr >= 0)
  double filter_acc_lwr = -1.0;          // --filter-acc-lwr (< 0: disabled)
  unsigned int filter_min = 1;           // --filter-min
  unsigned int filter_max = 7;           // --filter-max
  unsigned int threads = 0;              // -T (0: OpenMP default)
  unsigned int chunk_size = 5000;        // --chunk-size
  bool sliding_blo = true;               // --raxml-blo => false
  unsigned int precision = 10;           // --precision (numbered newick only)
};

/// One placement of one query, with the edge number already translated to the jplace tree.
struct PlacementRecord {
  std::size_t edge_num;
  double likelihood;
  double like_weight_ratio;
  double distal_length;
  double pendant_length;
};

struct PQueryRecord {
  std::string name;
  std::vector<PlacementRecord> placements;
};

struct PlacementResult {
  std::string tree;  // edge-numbered newick, as written to the jplace "tree" field
  std::vector<PQueryRecord> pqueries;  // in query input order
};

/// A reference tree + alignment + model, ready for placement.
///
/// Construction parses the tree, links the alignment and pre-computes all CLVs; it is the
/// expensive part and is done once. `place` can then be called any number of times. Calls on the
/// same Reference are serialised internally (EPA-ng's Tiny_Tree shares state with the Tree).
class Reference {
public:
  /// @param tree_path    newick file of the (fully bifurcating) reference tree
  /// @param alignment    aligned reference sequences (may contain extra, non-tree sequences)
  /// @param model        model string, e.g. "WAG", "GTR+G", "LG+G4+F"
  /// @param mask_with    extra aligned sequences whose shared all-gap columns are also masked
  ///                     (reproduces the EPA-ng CLI, which masks with reference OR query set)
  Reference(const std::string& tree_path, const SeqList& alignment, const std::string& model,
            const SeqList& mask_with, const ReferenceSettings& settings);

  Reference(const Reference&) = delete;
  Reference& operator=(const Reference&) = delete;

  PlacementResult place(const SeqList& queries, const PlaceSettings& settings);

  std::size_t width() const { return info_.sites(); }
  std::size_t masked_width() const;
  std::size_t num_sequences() const { return info_.sequences(); }
  std::size_t num_tips() { return tree_.nums().tip_nodes; }
  std::size_t num_branches() { return tree_.nums().branches; }
  unsigned int num_states() const { return model_.num_states(); }
  std::string model_description() const;
  double log_likelihood();
  std::string numbered_newick(unsigned int precision = 10);
  const ReferenceSettings& settings() const { return settings_; }

private:
  /// Uppercases, validates the alphabet / width and applies the reference mask.
  MSA prepare_queries_(const SeqList& queries) const;

  ReferenceSettings settings_;
  raxml::Model model_;
  MSA_Info info_;
  Options base_options_;
  Tree tree_;
  std::mutex mutex_;
};

/// Low-level helper used by Reference::place: EPA-ng's chunked placement loop
/// (pre-placement -> candidate selection -> thorough placement -> LWR -> filter), in memory.
/// Defined in overrides/place.cpp, the only translation unit that includes core/heuristics.hpp.
Sample<Placement> place_msa(Tree& tree, MSA& queries, const Options& options);

/// Silence (false) or enable (true) EPA-ng's log output on stderr.
void set_verbose(bool verbose);

}  // namespace pyepang
