// In-memory replacement for EPA-ng's src/core/place.cpp.
//
// The upstream file couples the placement loop to file input (make_msa_reader) and file output
// (jplace_writer -> "epa_result.jplace"), and keeps the per-chunk workers `static`. This file is
// compiled *instead of* the upstream one: the two worker templates (`place`, `place_thorough`) are
// copied verbatim from EPA-ng v0.3.9-pre, and `simple_mpi` is replaced by `pyepang::place_msa`,
// which runs the same chunk loop over an in-memory MSA and returns the resulting Sample.
//
// It is also the only translation unit including core/heuristics.hpp, which defines non-inline
// functions in a header.

#include "epang.hpp"

#include <algorithm>
#include <functional>
#include <limits>
#include <memory>
#include <string>

#ifdef __OMP
#include <omp.h>
#endif

#include "core/Lookup_Store.hpp"
#include "core/Work.hpp"
#include "core/heuristics.hpp"
#include "core/pll/epa_pll_util.hpp"
#include "core/pll/pll_util.hpp"
#include "sample/Sample.hpp"
#include "seq/MSA.hpp"
#include "set_manipulators.hpp"
#include "tree/Tiny_Tree.hpp"
#include "util/Timer.hpp"
#include "util/logging.hpp"

using mytimer = Timer<std::chrono::milliseconds>;

// ------------------------------------------------------------------------------------------------
//  Verbatim from EPA-ng src/core/place.cpp
// ------------------------------------------------------------------------------------------------

template <class T>
static void place(MSA& msa, Tree& reference_tree, const std::vector<pll_unode_t*>& branches,
                  Sample<T>& sample, const Options& options,
                  std::shared_ptr<Lookup_Store>& lookup_store, mytimer* time = nullptr) {
#ifdef __OMP
  const unsigned int num_threads =
      options.num_threads ? options.num_threads : omp_get_max_threads();
  omp_set_num_threads(num_threads);
  LOG_DBG << "Using threads: " << num_threads;
  LOG_DBG << "Max threads: " << omp_get_max_threads();
#else
  const unsigned int num_threads = 1;
#endif

  const size_t num_sequences = msa.size();
  const size_t num_branches = branches.size();

  std::vector<std::unique_ptr<Tiny_Tree>> branch_ptrs(num_threads);
  auto prev_branch_id = std::numeric_limits<size_t>::max();

  if (time) {
    time->start();
  }
#ifdef __OMP
#pragma omp parallel for schedule(guided, 10000), firstprivate(prev_branch_id)
#endif
  for (size_t i = 0; i < num_sequences * num_branches; ++i) {
#ifdef __OMP
    const auto tid = omp_get_thread_num();
#else
    const auto tid = 0;
#endif
    // reference to the threadlocal branch
    auto& branch = branch_ptrs[tid];

    const auto branch_id = static_cast<size_t>(i) / num_sequences;
    const auto seq_id = i % num_sequences;

    // get a tiny tree representing the current branch,
    // IF the branch has changed. Overwriting the old variable ensures
    // the now unused previous tiny tree is deallocated
    if ((branch_id != prev_branch_id) or not branch) {
      // as make_unique produces an rvalue, this is a move assignment and thus legal
      branch = std::make_unique<Tiny_Tree>(branches[branch_id], branch_id, reference_tree, false,
                                           options, lookup_store);
    }

    sample[seq_id][branch_id] = branch->place(msa[seq_id]);

    prev_branch_id = branch_id;
  }
  if (time) {
    time->stop();
  }
}

template <class T>
static void place_thorough(const Work& to_place, MSA& msa, Tree& reference_tree,
                           const std::vector<pll_unode_t*>& branches, Sample<T>& sample,
                           const Options& options, std::shared_ptr<Lookup_Store>& lookup_store,
                           const size_t seq_id_offset = 0, mytimer* time = nullptr) {
#ifdef __OMP
  const unsigned int num_threads =
      options.num_threads ? options.num_threads : omp_get_max_threads();
  omp_set_num_threads(num_threads);
  LOG_DBG << "Using threads: " << num_threads;
  LOG_DBG << "Max threads: " << omp_get_max_threads();
#else
  const unsigned int num_threads = 1;
#endif

  // split the sample structure such that the parts are thread-local
  std::vector<Sample<T>> sample_parts(num_threads);

  // build vector of elements
  std::vector<Work::Work_Pair> id;
  for (auto it = to_place.begin(); it != to_place.end(); ++it) {
    id.push_back(*it);
  }

  // Map from sequence indices to indices in the pquery vector.
  auto seq_lookup_vec = std::vector<std::unordered_map<size_t, size_t>>(num_threads);

  std::vector<std::unique_ptr<Tiny_Tree>> branch_ptrs(num_threads);
  auto prev_branch_id = std::numeric_limits<size_t>::max();

  // work seperately
  if (time) {
    time->start();
  }
#ifdef __OMP
#pragma omp parallel for schedule(dynamic), firstprivate(prev_branch_id)
#endif
  for (size_t i = 0; i < id.size(); ++i) {
#ifdef __OMP
    const auto tid = omp_get_thread_num();
#else
    const auto tid = 0;
#endif
    auto& local_sample = sample_parts[tid];
    auto& seq_lookup = seq_lookup_vec[tid];

    const auto branch_id = id[i].branch_id;
    const auto seq_id = id[i].sequence_id;
    const auto& seq = msa[seq_id];

    // get a tiny tree representing the current branch,
    // IF the branch has changed. Overwriting the old variable ensures
    // the now unused previous tiny tree is deallocated
    if ((branch_id != prev_branch_id) or not branch_ptrs[tid]) {
      // as make_unique produces an rvalue, this is a move assignment and thus legal
      branch_ptrs[tid] = std::make_unique<Tiny_Tree>(branches[branch_id], branch_id, reference_tree,
                                                     true, options, lookup_store);
    }

    if (seq_lookup.count(seq_id) == 0) {
      auto const new_idx = local_sample.add_pquery(seq_id_offset + seq_id, seq.header());
      seq_lookup[seq_id] = new_idx;
    }
    assert(seq_lookup.count(seq_id) > 0);
    local_sample[seq_lookup[seq_id]].emplace_back(branch_ptrs[tid]->place(seq));

    prev_branch_id = branch_id;
  }
  if (time) {
    time->stop();
  }
  // merge samples back
  merge(sample, std::move(sample_parts));
  collapse(sample);
}

// ------------------------------------------------------------------------------------------------
//  In-memory version of simple_mpi()
// ------------------------------------------------------------------------------------------------

Sample<Placement> pyepang::place_msa(Tree& reference_tree, MSA& queries, const Options& options) {
  Sample<Placement> result;
  const size_t total = queries.size();
  if (total == 0) {
    return result;
  }

  const auto num_branches = reference_tree.nums().branches;

  // get all edges
  std::vector<pll_unode_t*> branches(num_branches);
  auto num_traversed_branches = utree_query_branches(reference_tree.tree(), &branches[0]);
  if (num_traversed_branches != num_branches) {
    throw std::runtime_error{"Traversing the utree went wrong during pipeline startup!"};
  }

  auto lookups = std::make_shared<Lookup_Store>(num_branches, reference_tree.partition()->states);

  const size_t chunk_size = options.chunk_size;
  auto next = queries.begin();

  for (size_t sequences_done = 0; sequences_done < total;) {
    const size_t num_sequences = std::min(chunk_size, total - sequences_done);

    MSA chunk(queries.num_sites());
    chunk.move_sequences(next, next + num_sequences);
    next += num_sequences;

    Work blo_work;
    if (options.prescoring) {
      Sample<Placement> preplace(num_sequences, num_branches);
      place(chunk, reference_tree, branches, preplace, options, lookups);
      blo_work = apply_heuristic(preplace, options);
    } else {
      blo_work = Work(std::make_pair(0, num_branches), std::make_pair(0, num_sequences));
    }

    Sample<Placement> blo_sample;
    place_thorough(blo_work, chunk, reference_tree, branches, blo_sample, options, lookups,
                   sequences_done);

    compute_and_set_lwr(blo_sample);
    filter(blo_sample, options);

    result.insert(std::make_move_iterator(blo_sample.begin()),
                  std::make_move_iterator(blo_sample.end()));

    sequences_done += num_sequences;
  }

  // The thread-local merge in place_thorough() makes the pquery order depend on scheduling;
  // restore input order (sequence ids are global input indices).
  std::stable_sort(result.begin(), result.end(), [](const auto& a, const auto& b) {
    return a.sequence_id() < b.sequence_id();
  });

  return result;
}
