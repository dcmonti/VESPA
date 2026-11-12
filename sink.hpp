#ifndef SINK_HPP
#define SINK_HPP

#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "bed_filter.hpp"

using namespace std;

// Mask of mismapping sinks: gate D (REPEATDEPTH, Caller::apply_gates) moved
// upstream of the SFS clustering.
//
// Where the NORMAL piles up many times its usual depth (a satellite collapsed
// in the reference) no call is trustworthy, and gate D already flags such calls
// as REPEATDEPTH -- but only after the clustering, whose cost there is out of
// all proportion: a single ~20 kb interval can hold hundreds of thousands of
// SFSs.
// The mask drops those SFSs before the HAC. Gate D stays where it is.
//
// - Reference depth: median normal depth at SINK_POSITIONS random autosomal
//   positions (fixed seed, so the same positions on every run), outside N bases
//   and the --bed-exclusion regions.
// - Sinks: only intervals with at least SINK_MIN_SFS SFSs are examined (a sink
//   is, by construction, where SFSs pile up; the threshold bounds the cost and
//   is not a filter). They are cut in SINK_WIN-bp windows aligned on the
//   genome; a window is a sink if the normal depth at its centre is above
//   gate_depth_factor x the reference depth, the test of gate D.
// - Depth everywhere counts the reads gate D counts in n_exam: primary
//   alignments (no secondary, supplementary, unmapped) with MAPQ >= --min-mapq
//   that span the position.
static const int SINK_WIN = 1000;
// 2,000 positions: each is a random read on the BAM, and 10,000 cost 130-160 s
// on a cold NFS cache. The median of ~2,000 depths is within about 1x of the
// genome-wide one, i.e. within ~10 reads of the sink threshold at factor 10,
// against sinks hundreds of reads deep.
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
