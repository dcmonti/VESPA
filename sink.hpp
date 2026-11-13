#ifndef SINK_HPP
#define SINK_HPP

#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "bed_filter.hpp"

using namespace std;

// Mask of mismapping sinks: gate D (REPEATDEPTH, Caller::apply_gates) applied
// before the SFS clustering. Where the normal piles up many times its usual
// depth (e.g. a satellite collapsed in the reference) no call is trustworthy,
// and the HAC cost there explodes. Gate D itself stays in place.
// - Reference depth: median normal depth at SINK_POSITIONS random autosomal
//   positions (fixed seed), outside N bases and --bed-exclusion regions.
// - Sinks: intervals with >= SINK_MIN_SFS SFSs (bounds the cost, not a filter)
//   are cut in genome-aligned SINK_WIN-bp windows; a window is a sink if the
//   normal depth at its centre exceeds gate_depth_factor x the reference depth.
// - Depth counts the reads of n_exam: primary, MAPQ >= --min-mapq, spanning.
static const int SINK_WIN = 1000;
// Each position is a random BAM access; the median of ~2,000 depths is within
// ~10 reads of the threshold at factor 10, against sinks hundreds deep.
static const int SINK_POSITIONS = 2000;
static const size_t SINK_MIN_SFS = 1000;
static const unsigned long long SINK_SEED = 20261112ULL;

class SinkMask {
public:
  // Normal depth at each (chrom, 0-based position), -1 where the chromosome is
  // not in the BAM. Parallel over points, one BAM handle per thread; the result
  // does not depend on the number of threads.
  static vector<int> depth_at(const string &bam, int threads, int min_mapq,
                              const vector<pair<string, int>> &points);

  // Median normal depth at random autosomal positions (see above). 0 if no
  // position could be drawn.
  static int reference_depth(const string &bam, int threads, int min_mapq,
                             const BedFilter &exclude);

  void add_window(const string &chrom, int w) { windows_[chrom].insert(w); }
  bool empty() const { return windows_.empty(); }
  size_t size() const;
  // Does [s, e) touch a sink window?
  bool overlaps(const string &chrom, int s, int e) const;
  bool contains(const string &chrom, int p) const { return overlaps(chrom, p, p + 1); }
  // Sink windows merged into regions, in chromosome-name then position order.
  vector<pair<string, pair<int, int>>> regions() const;

private:
  unordered_map<string, unordered_set<int>> windows_; // window index = start / SINK_WIN
};

#endif
