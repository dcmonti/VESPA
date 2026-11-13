#ifndef HAC_HPP
#define HAC_HPP

#include <cstddef>
#include <vector>

// Agglomerative clustering of the placed SFSs of one interval, each SFS given
// as the hull of its orig_intervals (reference coordinates before extension).
// - distance d(a, b) = 1 - overlap(a, b) / max(len_a, len_b);
// - greedy complete linkage: merge the closest active pair (ties: lowest u,
//   then lowest v; u keeps the cluster, members u's then v's), update with
//   max(d[u][k], d[v][k]), stop when the minimum exceeds 0.99 (no overlap left);
// - cut: among the states s with height > 0.4, take the largest jump
//   height[s] - height[s-1] (first on ties) and keep state s-1; with none, keep
//   the last state.
// hac_legacy() is the O(n^3) reference (--hac-check, test_hac); hac_fast()
// returns exactly the same clusters and member order, at a cost driven by the
// overlap structure. See hac.cpp for the argument.

// Hull of the orig_intervals of an SFS, half-open [s, e) as the distance uses
// it: overlap = max(0, min(e) - max(s)), length = e - s.
struct Hull {
  int s;
  int e;
};

struct HacOptions {
  bool components = true; // split the interval into overlap components
  bool collapse = true;   // one node per distinct hull
  bool nn_cache = true;   // per-row nearest neighbour instead of a full scan
};

struct HacStats {
  size_t n_components = 0; // components with at least one node
  size_t max_comp_n = 0;   // SFSs of the largest component (largest by m)
  size_t max_comp_m = 0;   // nodes (distinct hulls) of the largest component
  size_t n_merges = 0;     // merges performed, before the cut
};

// Both return the clusters of the chosen state as lists of indices into
// `hulls`: clusters ordered by their representative (smallest index), members
// in merge order.
std::vector<std::vector<int>> hac_legacy(const std::vector<Hull> &hulls);
std::vector<std::vector<int>> hac_fast(const std::vector<Hull> &hulls,
                                       const HacOptions &opt = HacOptions(),
                                       HacStats *stats = nullptr);

#endif
