#include "hac.hpp"

#include <algorithm>
#include <cassert>
#include <numeric>

using namespace std;

namespace {

// The distance of the original code, with the same float expression in the
// same order: the comparisons against 0.99f and 0.4f must not flip.
inline float hull_dist(const Hull &a, const Hull &b) {
  int overlap = max(0, min(a.e, b.e) - max(a.s, b.s));
  float len_a = (float)(a.e - a.s);
  float len_b = (float)(b.e - b.s);
  float max_len = max(len_a, len_b);
  float ro = (max_len > 0) ? ((float)overlap / max_len) : 0.0f;
  return 1.0f - ro;
}

// Upper triangle of a symmetric m x m matrix, row-major, diagonal excluded.
// Only d(i, j) with i < j is ever read, so half the memory of a full matrix.
class UpperTriangle {
public:
  explicit UpperTriangle(size_t m) : m_(m), d_(m < 2 ? 0 : m * (m - 1) / 2) {}
  float &at(size_t i, size_t j) { // requires i < j
    return d_[i * (2 * m_ - i - 1) / 2 + (j - i - 1)];
  }
  float &sym(size_t i, size_t j) { return i < j ? at(i, j) : at(j, i); }

private:
  size_t m_;
  vector<float> d_;
};

struct Merge {
  int u; // kept (smaller representative)
  int v; // absorbed
  float h;
};

// Greedy complete linkage on m nodes whose order is the order of their
// representatives. Appends the merges, in the order they happen, to `out`.
//
// nn_cache = false: the scan of the original code, O(m^2) per merge.
// nn_cache = true: for each active row u, nn[u] is the first v > u at minimum
// d(u, v); a step takes the first u at minimum nnd[u]. That is the pair the
// full scan finds (lowest distance, then lowest u, then lowest v), so the
// merges and their order are the same. After merging u and v:
// - row u is recomputed (all its entries changed);
// - rows that pointed to u or v are recomputed;
// - any other row k keeps a valid cache: d(k, u) can only grow under the max
//   update, and if it was already tied with nnd[k], then nn[k] < u (nn[k] is
//   the first minimum) and still wins. Its entry for v no longer matters.
// O(m^2) typical, O(m^3) worst case (Muellner 2011, "generic" algorithm).
void greedy_complete_linkage(const vector<Hull> &nh, bool nn_cache,
                             vector<Merge> &out) {
  const int m = nh.size();
  if (m < 2)
    return;
  UpperTriangle D(m);
  for (int u = 0; u < m; ++u)
    for (int v = u + 1; v < m; ++v)
      D.at(u, v) = hull_dist(nh[u], nh[v]);
  vector<char> active(m, 1);

  auto merge = [&](int bu, int bv, float h) {
    active[bv] = 0;
    for (int k = 0; k < m; ++k) {
      if (k != bu && active[k]) {
        float nd = max(D.sym(bu, k), D.sym(bv, k));
        D.sym(bu, k) = nd;
      }
    }
    out.push_back({bu, bv, h});
  };

  if (!nn_cache) {
    while (true) {
      float min_d = 2.0f;
      int bu = -1, bv = -1;
      for (int u = 0; u < m; ++u) {
        if (!active[u])
          continue;
        for (int v = u + 1; v < m; ++v) {
          if (!active[v])
            continue;
          if (D.at(u, v) < min_d) {
            min_d = D.at(u, v);
            bu = u;
            bv = v;
          }
        }
      }
      if (bu == -1 || min_d > 0.99f)
        break;
      merge(bu, bv, min_d);
    }
    return;
  }

  vector<float> nnd(m, 2.0f);
  vector<int> nn(m, -1);
  auto recompute = [&](int i) {
    float b = 2.0f;
    int jb = -1;
    for (int j = i + 1; j < m; ++j) {
      if (active[j] && D.at(i, j) < b) {
        b = D.at(i, j);
        jb = j;
      }
    }
    nnd[i] = b;
    nn[i] = jb;
  };
  for (int i = 0; i < m; ++i)
    recompute(i);
  while (true) {
    float min_d = 2.0f;
    int bu = -1;
    for (int u = 0; u < m; ++u) {
      if (active[u] && nnd[u] < min_d) {
        min_d = nnd[u];
        bu = u;
      }
    }
    if (bu == -1 || min_d > 0.99f)
      break;
    const int bv = nn[bu];
    merge(bu, bv, min_d);
    recompute(bu);
    for (int k = 0; k < bv; ++k)
      if (k != bu && active[k] && (nn[k] == bu || nn[k] == bv))
        recompute(k);
  }
}

// The cut on a non-decreasing sequence of merge heights. State 0 (all
// singletons) has height 0, state k is the clustering after k merges. Returns
// the index of the chosen state; h.size() is the last state.
size_t choose_state(const vector<float> &h) {
  size_t best = h.size();
  float max_jump = -1.0f;
  for (size_t s = 1; s <= h.size(); ++s) {
    const float cur = h[s - 1];
    const float prev = s >= 2 ? h[s - 2] : 0.0f;
    const float jump = cur - prev;
    if (jump > max_jump && cur > 0.4f) {
      max_jump = jump;
      best = s - 1;
    }
  }
  return best;
}

} // namespace

vector<vector<int>> hac_legacy(const vector<Hull> &hulls) {
  // The per-interval clustering of Clusterer::cluster_by_proximity as of
  // v1.0.1, unchanged except that the hulls are given instead of being
  // recomputed for every pair.
  const int n_sfs = hulls.size();
  if (n_sfs == 0)
    return {};

  struct LocalCluster {
    vector<int> sfs_indices;
    bool active = true;
  };
  vector<LocalCluster> local_clusters(n_sfs);
  for (int k = 0; k < n_sfs; ++k)
    local_clusters[k].sfs_indices.push_back(k);

  vector<vector<float>> dist(n_sfs, vector<float>(n_sfs, 0.0f));
  for (int u = 0; u < n_sfs; ++u)
    for (int v = u + 1; v < n_sfs; ++v)
      dist[u][v] = dist[v][u] = hull_dist(hulls[u], hulls[v]);

  struct MergeState {
    float merge_distance;
    vector<vector<int>> clusters;
  };
  vector<MergeState> states;
  vector<vector<int>> initial_state;
  for (int k = 0; k < n_sfs; ++k)
    initial_state.push_back({k});
  states.push_back({0.0f, initial_state});

  int active_count = n_sfs;
  while (active_count > 1) {
    float min_d = 2.0f;
    int best_u = -1, best_v = -1;
    for (int u = 0; u < n_sfs; ++u) {
      if (!local_clusters[u].active)
        continue;
      for (int v = u + 1; v < n_sfs; ++v) {
        if (!local_clusters[v].active)
          continue;
        if (dist[u][v] < min_d) {
          min_d = dist[u][v];
          best_u = u;
          best_v = v;
        }
      }
    }
    if (best_u == -1 || min_d > 0.99f)
      break;

    local_clusters[best_u].sfs_indices.insert(
        local_clusters[best_u].sfs_indices.end(),
        local_clusters[best_v].sfs_indices.begin(),
        local_clusters[best_v].sfs_indices.end());
    local_clusters[best_v].active = false;
    for (int k = 0; k < n_sfs; ++k) {
      if (k != best_u && local_clusters[k].active) {
        float new_dist = max(dist[best_u][k], dist[best_v][k]);
        dist[best_u][k] = dist[k][best_u] = new_dist;
      }
    }
    active_count--;

    vector<vector<int>> current_clusters;
    for (int k = 0; k < n_sfs; ++k)
      if (local_clusters[k].active)
        current_clusters.push_back(local_clusters[k].sfs_indices);
    states.push_back({min_d, current_clusters});
  }

  int best_state_idx = states.size() - 1;
  float max_jump = -1.0f;
  for (size_t s = 1; s < states.size(); ++s) {
    float jump = states[s].merge_distance - states[s - 1].merge_distance;
    if (jump > max_jump && states[s].merge_distance > 0.4f) {
      max_jump = jump;
      best_state_idx = s - 1;
    }
  }
  return states[best_state_idx].clusters;
}

// Why hac_fast() gives the output of hac_legacy(), item by item.
//
// Merge history (replaces the copy of the clustering after every merge). The
// cut needs only the heights; the clusters of the chosen state are rebuilt by
// replaying its merges on linked lists, which reproduces the member order
// (u's members, then v's).
//
// Overlap components. Two SFSs whose hulls do not overlap have d = 1.0f, and
// the max update keeps it at 1.0f, above the 0.99 stop: no cluster ever spans
// two components. Merges in one component do not touch the distances of
// another, and the first-in-index-order tie-break restricted to a component is
// the same as the global one, so each component, run alone, makes the same
// merges in the same order as in the whole interval. Complete linkage is
// monotone (a merge at height h leaves no distance below h), so the global
// sequence of heights is the sorted union of the per-component ones, and the
// cut is applied to that pooled sequence. It selects state s* = s - 1 where
// height[s] > height[s-1] strictly: the first state above 0.4 has a predecessor
// at or below 0.4 (state 0 is at 0), so the largest qualifying jump is
// positive. State s* is then exactly "all merges of height <= h*", h* =
// height[s*], in every component; ties at h* are all in. With no state above
// 0.4 every merge is kept. If s* = 0, h* = 0 and no merge is at 0 (the first
// one is above 0.4), so all singletons, as in the original.
//
// Collapse of identical hulls. d = 0 iff the hulls are equal: a placed SFS
// spans from the last placed base before it to the first placed base after it
// (Clusterer::extend_alignment), so hulls are never empty. Equal hulls merge
// first, at height 0 (0 is the global minimum while such a pair exists), the
// lowest index absorbing the others in increasing order; after that the
// classes behave as single nodes at the same distances. Dropping these height-0
// merges from the sequence does not move the cut: they are never above 0.4,
// and the first merge above 0.4 still measures its jump from a height of 0. An
// empty hull would have d = 1 to its copies, so it is never collapsed.
//
// Nearest-neighbour cache: see greedy_complete_linkage().
vector<vector<int>> hac_fast(const vector<Hull> &hulls, const HacOptions &opt,
                             HacStats *stats) {
  const int n = hulls.size();
  vector<vector<int>> result;
  if (n == 0)
    return result;

  // Nodes: one per distinct hull (or per SFS), members in increasing order,
  // nodes ordered by their representative (smallest member).
  vector<vector<int>> members;
  vector<Hull> nhull;
  if (opt.collapse) {
    vector<int> ord(n);
    iota(ord.begin(), ord.end(), 0);
    sort(ord.begin(), ord.end(), [&](int a, int b) {
      if (hulls[a].s != hulls[b].s)
        return hulls[a].s < hulls[b].s;
      if (hulls[a].e != hulls[b].e)
        return hulls[a].e < hulls[b].e;
      return a < b;
    });
    vector<vector<int>> m0;
    vector<Hull> h0;
    for (int i = 0; i < n;) {
      const Hull &h = hulls[ord[i]];
      assert(h.e > h.s);
      int j = i + 1;
      if (h.e > h.s)
        while (j < n && hulls[ord[j]].s == h.s && hulls[ord[j]].e == h.e)
          ++j;
      m0.emplace_back(ord.begin() + i, ord.begin() + j);
      h0.push_back(h);
      i = j;
    }
    vector<int> by_rep(m0.size());
    iota(by_rep.begin(), by_rep.end(), 0);
    sort(by_rep.begin(), by_rep.end(),
         [&](int a, int b) { return m0[a][0] < m0[b][0]; });
    members.reserve(m0.size());
    nhull.reserve(m0.size());
    for (int x : by_rep) {
      members.push_back(move(m0[x]));
      nhull.push_back(h0[x]);
    }
  } else {
    members.resize(n);
    for (int i = 0; i < n; ++i)
      members[i] = {i};
    nhull = hulls;
  }
  const int M = members.size();

  // Components of the overlap graph of the nodes, by a sweep on hull start.
  vector<vector<int>> comps;
  if (opt.components) {
    vector<int> by_start(M);
    iota(by_start.begin(), by_start.end(), 0);
    sort(by_start.begin(), by_start.end(), [&](int a, int b) {
      if (nhull[a].s != nhull[b].s)
        return nhull[a].s < nhull[b].s;
      if (nhull[a].e != nhull[b].e)
        return nhull[a].e < nhull[b].e;
      return a < b;
    });
    vector<int> cur;
    int cur_e = 0;
    for (int x : by_start) {
      if (cur.empty() || nhull[x].s >= cur_e) {
        if (!cur.empty())
          comps.push_back(move(cur));
        cur = {x};
        cur_e = nhull[x].e;
      } else {
        cur.push_back(x);
        cur_e = max(cur_e, nhull[x].e);
      }
    }
    comps.push_back(move(cur));
    for (auto &c : comps)
      sort(c.begin(), c.end()); // representative order
  } else {
    comps.emplace_back(M);
    iota(comps[0].begin(), comps[0].end(), 0);
  }

  // HAC per component, merges in node ids.
  vector<Merge> merges;
  vector<float> heights;
  vector<Hull> ch;
  vector<Merge> lm;
  for (const auto &c : comps) {
    if (stats) {
      ++stats->n_components;
      if (c.size() > stats->max_comp_m) {
        stats->max_comp_m = c.size();
        size_t cn = 0;
        for (int x : c)
          cn += members[x].size();
        stats->max_comp_n = cn;
      }
    }
    if (c.size() < 2)
      continue;
    ch.clear();
    for (int x : c)
      ch.push_back(nhull[x]);
    lm.clear();
    greedy_complete_linkage(ch, opt.nn_cache, lm);
    for (const Merge &mg : lm) {
      merges.push_back({c[mg.u], c[mg.v], mg.h});
      heights.push_back(mg.h);
    }
  }
  if (stats)
    stats->n_merges += merges.size();

  // Cut on the pooled heights.
  sort(heights.begin(), heights.end());
  const size_t best = choose_state(heights);
  const bool keep_all = best == heights.size();
  const float cut = (keep_all || best == 0) ? 0.0f : heights[best - 1];

  // Replay the merges up to the cut on linked lists of SFS indices.
  vector<int> next(n, -1), head(M), tail(M);
  vector<char> alive(M, 1);
  for (int x = 0; x < M; ++x) {
    head[x] = members[x].front();
    tail[x] = members[x].back();
    for (size_t i = 0; i + 1 < members[x].size(); ++i)
      next[members[x][i]] = members[x][i + 1];
  }
  for (const Merge &mg : merges) {
    if (!keep_all && mg.h > cut)
      continue;
    next[tail[mg.u]] = head[mg.v];
    tail[mg.u] = tail[mg.v];
    alive[mg.v] = 0;
  }
  for (int x = 0; x < M; ++x) {
    if (!alive[x])
      continue;
    result.emplace_back();
    for (int i = head[x]; i != -1; i = next[i])
      result.back().push_back(i);
  }
  return result;
}
