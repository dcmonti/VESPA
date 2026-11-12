#ifndef HAC_HPP
#define HAC_HPP

#include <cstddef>
#include <vector>

// Agglomerative clustering of the placed SFSs of one interval of
// Clusterer::cluster_by_proximity. Each SFS enters as the hull of its
// orig_intervals (reference coordinates before the flank extension).
//
// The rule, as it has been since commit 4ff40be:
// - distance d(a, b) = 1 - overlap(a, b) / max(len_a, len_b), on the hulls;
// - greedy complete linkage: at each step the active pair at minimum distance
//   is merged, the first one in index order on ties (lowest u, then lowest v);
//   the merged cluster keeps index u, its members are u's then v's; distances
//   are updated with max(d[u][k], d[v][k]). It stops when the minimum exceeds
//   0.99, i.e. when no pair of clusters overlaps any more;
// - cut: state 0 is all singletons at height 0, state k the clustering after k
//   merges. Among the states s with height > 0.4, take the one with the largest
//   jump height[s] - height[s-1] (the first on ties) and keep state s-1. With no
//   such state, keep the last one.
//
// hac_legacy() is that algorithm as written in cluster_by_proximity until
// v1.0.1: O(n^2) memory for the matrix, O(n^2) for a copy of the clustering
// after every merge, O(n^3) time. It is kept as the reference for --hac-check
// and for test_hac.
//
// hac_fast() returns exactly the same clusters, in the same order and with the
// members of each cluster in the same order, at a cost that depends on the
// overlap structure instead of the interval size. See hac.cpp for the argument.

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
