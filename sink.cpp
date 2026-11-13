#include "sink.hpp"
#include "io_check.hpp"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <map>
#include <omp.h>

#include <htslib/hts.h>
#include <htslib/sam.h>
#include <spdlog/spdlog.h>

#include "chromosomes.hpp"

namespace {

// chr1..chr22 or 1..22
bool is_autosome(const string &c) {
  string n = c.compare(0, 3, "chr") == 0 ? c.substr(3) : c;
  if (n.empty() || n.size() > 2 || !all_of(n.begin(), n.end(), ::isdigit))
    return false;
  int k = stoi(n);
  return k >= 1 && k <= 22;
}

// splitmix64: a fixed, portable sequence. The <random> distributions are
// implementation-defined, so their output could change with the compiler.
struct SplitMix64 {
  uint64_t state;
  explicit SplitMix64(uint64_t seed) : state(seed) {}
  uint64_t next() {
    uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }
};

} // namespace

vector<int> SinkMask::depth_at(const string &bam, int threads, int min_mapq,
                               const vector<pair<string, int>> &points) {
  vector<int> depth(points.size(), -1);
  const int T = max(1, threads);
  vector<samFile *> f(T, nullptr);
  vector<hts_idx_t *> idx(T, nullptr);
  vector<bam_hdr_t *> hdr(T, nullptr);
  vector<bam1_t *> aln(T, nullptr);
  for (int t = 0; t < T; ++t) {
    f[t] = hts_open(bam.c_str(), "r");
    if (f[t]) {
      idx[t] = sam_index_load(f[t], bam.c_str());
      hdr[t] = sam_hdr_read(f[t]);
    }
    if (!f[t] || !idx[t] || !hdr[t]) {
      spdlog::error("[SINK] cannot open {} with its index", bam);
      for (int u = 0; u <= t; ++u) {
        if (idx[u])
          hts_idx_destroy(idx[u]);
        if (hdr[u])
          bam_hdr_destroy(hdr[u]);
        if (f[u])
          sam_close(f[u]);
        if (aln[u])
          bam_destroy1(aln[u]);
      }
      return depth;
    }
    aln[t] = bam_init1();
  }

#pragma omp parallel for num_threads(T) schedule(dynamic, 16)
  for (size_t i = 0; i < points.size(); ++i) {
    const int t = omp_get_thread_num();
    const int tid = sam_hdr_name2tid(hdr[t], points[i].first.c_str());
    if (tid < 0)
      continue;
    const int p = points[i].second;
    hts_itr_t *it = sam_itr_queryi(idx[t], tid, p, p + 1);
    if (!it)
      continue;
    int n = 0;
    int read_rc = 0;
    while ((read_rc = sam_itr_next(f[t], it, aln[t])) > 0) {
      const bam1_t *a = aln[t];
      // the reads of n_exam in Caller::collect_call_stats
      if (a->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FUNMAP))
        continue;
      if ((int)a->core.qual < min_mapq)
        continue;
      if (a->core.pos > p || (int)(bam_endpos(a) - 1) < p)
        continue;
      ++n;
    }
    check_sam_read(read_rc, f[t]);
    hts_itr_destroy(it);
    depth[i] = n;
  }

  for (int t = 0; t < T; ++t) {
    bam_destroy1(aln[t]);
    hts_idx_destroy(idx[t]);
    bam_hdr_destroy(hdr[t]);
    sam_close(f[t]);
  }
  return depth;
}

int SinkMask::reference_depth(const string &bam, int threads, int min_mapq,
                              const BedFilter &exclude) {
  // Autosomes in reference order, with their lengths.
  vector<string> names;
  vector<uint64_t> cum; // cumulative lengths
  uint64_t total = 0;
  for (const string &c : chromosomes) {
    if (!is_autosome(c) || chromosome_seqs.find(c) == chromosome_seqs.end())
      continue;
    total += strlen(chromosome_seqs[c]);
    names.push_back(c);
    cum.push_back(total);
  }
  if (total == 0) {
    spdlog::warn("[SINK] no autosome in the reference: no reference depth");
    return 0;
  }

  SplitMix64 rng(SINK_SEED);
  vector<pair<string, int>> points;
  const size_t max_draws = 100 * (size_t)SINK_POSITIONS;
  for (size_t d = 0; d < max_draws && points.size() < (size_t)SINK_POSITIONS;
       ++d) {
    const uint64_t g = rng.next() % total;
    const size_t k = upper_bound(cum.begin(), cum.end(), g) - cum.begin();
    const int p = (int)(g - (k == 0 ? 0 : cum[k - 1]));
    const char b = chromosome_seqs[names[k]][p];
    if (b == 'N' || b == 'n')
      continue;
    if (exclude.overlaps(names[k], p, p))
      continue;
    points.emplace_back(names[k], p);
  }
  // Genome order, for the locality of the BAM queries (the median does not
  // depend on it).
  map<string, size_t> rank;
  for (size_t i = 0; i < names.size(); ++i)
    rank[names[i]] = i;
  sort(points.begin(), points.end(), [&](const pair<string, int> &a,
                                         const pair<string, int> &b) {
    return make_pair(rank[a.first], a.second) <
           make_pair(rank[b.first], b.second);
  });

  const vector<int> depth = depth_at(bam, threads, min_mapq, points);
  vector<int> v;
  for (int x : depth)
    if (x >= 0)
      v.push_back(x);
  if (v.empty()) {
    spdlog::warn("[SINK] no depth measured on {}: no reference depth", bam);
    return 0;
  }
  sort(v.begin(), v.end());
  const int med = v[v.size() / 2];
  spdlog::info("[SINK] normal reference depth: median {}x over {} random "
               "autosomal positions (MAPQ >= {}, primary, spanning).",
               med, v.size(), min_mapq);
  return med;
}

size_t SinkMask::size() const {
  size_t n = 0;
  for (const auto &c : windows_)
    n += c.second.size();
  return n;
}

bool SinkMask::overlaps(const string &chrom, int s, int e) const {
  auto it = windows_.find(chrom);
  if (it == windows_.end() || e <= s)
    return false;
  for (int w = s / SINK_WIN; w <= (e - 1) / SINK_WIN; ++w)
    if (it->second.count(w))
      return true;
  return false;
}

vector<pair<string, pair<int, int>>> SinkMask::regions() const {
  vector<pair<string, pair<int, int>>> out;
  map<string, vector<int>> sorted;
  for (const auto &c : windows_) {
    vector<int> w(c.second.begin(), c.second.end());
    sort(w.begin(), w.end());
    sorted[c.first] = move(w);
  }
  for (const auto &c : sorted) {
    for (size_t i = 0; i < c.second.size();) {
      size_t j = i + 1;
      while (j < c.second.size() && c.second[j] == c.second[j - 1] + 1)
        ++j;
      out.push_back({c.first,
                     {c.second[i] * SINK_WIN, (c.second[j - 1] + 1) * SINK_WIN}});
      i = j;
    }
  }
  return out;
}
