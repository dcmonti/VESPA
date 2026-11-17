#ifndef CLIPPER_HPP
#define CLIPPER_HPP

#include <algorithm>
#include <map>
#include <omp.h>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

#include "htslib/hts.h"
#include "htslib/sam.h"
#include "interval_tree.hpp"

#include "chromosomes.hpp"
#include "sv.hpp"

using namespace std;
using namespace lib_interval_tree;

// SA vote group: split reads of one breakend whose supplementary alignments
// point at the same partner junction.
struct SAGroup {
  string sa_chrom;
  uint sa_pos;
  uint sa_ref_len;
  uint sa_query_start;
  uint sa_query_len;
  bool primary_reverse;
  bool sa_reverse;
  uint count;
  uint junction; // SA coordinate adjacent to the clip junction (vote key)
  // Per-read dq of every voter; the group reports their median.
  vector<int> dqs;
  // Inserted sequences of voters with dq > 0; the one matching the median dq
  // is emitted, so SVINSSEQ and SVINSLEN come from the same read.
  vector<string> ins_seqs;
  // Clip position of every voter, once per SA read. The group's breakend is
  // their median, not the cluster key (the seed clip may have lost the vote).
  vector<int> ps;
  // SA-carrying voters, the read support if this group is emitted on its own.
  vector<string> names;
};

struct Clip {
  // Dropped by filter_tooclose_clips: may lend its reads to a pooling partner,
  // but never seeds a call.
  bool donor = false;
  string name;
  vector<string> names;
  vector<string> sa_names;
  string chrom;
  uint p;
  uint l;
  bool starting;
  uint w;
  // Supplementary alignment info
  bool sa_has_info;
  bool primary_reverse;
  bool sa_reverse;
  string sa_chrom;
  uint sa_pos;
  uint sa_ref_len;
  uint sa_query_start;
  uint sa_query_len;
  // Reads in the winning SA group (`w` is the whole primary cluster).
  uint sa_w = 0;
  // Winner plus every rival group with the same chromosome and strand pair
  // (same event, jittered junction). sa_w gives the geometry, sa_total the
  // evidence the weight gate compares against. sa_w <= sa_total <= w.
  uint sa_total = 0;
  // Reads clipped on this side within the cluster radius of this cluster,
  // whatever their partner: the local pile-up the cluster sits in (0 = w).
  uint pile_w = 0;
  // Per-read inner query bases at the junction: clip length minus the span of
  // this read's own SA (never mix with the cluster-level `l`). Signed: > 0 is
  // inserted sequence (SVINSLEN/SVINSSEQ), < 0 is microhomology (HOMLEN/HOMSEQ).
  int dq = 0;
  // Every merged read's dq, so a cluster can report the median.
  vector<int> dqs;
  // Novel junction bases, only when dq > 0; HOMSEQ is read off the reference.
  string ins_seq;
  // SA vote groups of the reads merged into this clip (combine): a later vote
  // over clips counts each read for its own partner, not for the winner.
  vector<SAGroup> sa_groups;

  Clip() { w = 0; sa_has_info = false;}

  Clip(string name_, string chrom_, const uint p_, uint l_, bool starting_,
       uint w_ = 0) {
    name = name_;
    if (!name_.empty())
      names.push_back(name_);
    chrom = chrom_;
    p = p_;
    l = l_;
    starting = starting_;
    w = w_;
    sa_has_info = false;
  }

  // Costruttore con Info SA
  Clip(string name_, string chrom_, const uint p_, uint l_, bool starting_,
       bool primary_reverse_, bool sa_reverse_, string sa_chrom_, uint sa_pos_,
       uint sa_ref_len_, uint sa_query_start_, uint sa_query_len_)
      : name(name_), chrom(chrom_), p(p_), l(l_), starting(starting_), w(1),
        sa_has_info(true), primary_reverse(primary_reverse_), sa_reverse(sa_reverse_),
        sa_chrom(sa_chrom_), sa_pos(sa_pos_), sa_ref_len(sa_ref_len_),
        sa_query_start(sa_query_start_), sa_query_len(sa_query_len_) {
    // Same-strand fallback only (SA offsets are in the SA's orientation);
    // Clusterer::extend_alignment recomputes dq in the primary's frame.
    dq = (int)l_ - (int)(sa_query_start_ + sa_query_len_);
    dqs.push_back(dq);
    if (!name_.empty()) {
      names.push_back(name_);
      sa_names.push_back(name_);
    }
  }

  bool operator<(const Clip &c) const { return p < c.p; }
};

// One read's junction between two CONSECUTIVE supplementary segments (neither
// the primary), kept only when an SFS of the read crosses the query boundary
// between them. Clips come from primaries only, so a junction between two
// short inserted fragments is otherwise never seen. The SFS is the somatic
// evidence; the SA chain only gives the geometry.
//
// Breakends are 1-based. `*_left` is true when the segment lies LEFT of the
// position (VCF "t[p[" / "t]p]" for that side). The pair is in canonical order
// (a <= b by chrom, pos) so both read directions aggregate together.
struct ChainJunction {
  string ca;
  uint pa;
  bool a_left;
  string cb;
  uint pb;
  bool b_left;
  string name;
};

// A long-range breakend whose clip evidence is below min_cluster_weight.
// Caller rescues it by counting tumour reads that cross the same junction as a
// hard-clipped supplementary here: those produce no Clip, so the clip weight
// undercounts the junction (typical of short inserted foreign fragments).
struct ClipBndCand {
  string chrom;
  uint p;              // 0-based clip coordinate, for the BAM lookup
  uint pos;            // 1-based VCF POS of the breakend (see bnd_pos)
  string alt;          // full breakend ALT, geometry already resolved here
  string refbase;
  string sa_chrom;     // partner locus, for the BAM lookup
  uint sa_pos;
  uint sa_ref_len;
  uint clip_w;         // pooled clip-side support (< min_cluster_weight)
  // Junction detail, so the rescued record is annotated like a direct one.
  int dq = 0;
  string ins_seq;
  vector<string> names;
  vector<string> sa_names; // already counted: excluded from the rescue tally
  string prov; // --call-provenance: the clip cluster
};

// A sub-threshold deletion short enough (< ~15 kbp) for the aligner to also
// represent it as a D op in through-reads; Caller adds those (Mode B).
struct ClipDelCand {
  string chrom;
  uint s;
  uint len;
  uint clip_w;          // pooled clip-side split-read support (< min_cluster_weight)
  vector<string> names; // clip read names, carried onto the emitted SV
  string prov;          // --call-provenance: the pooled clip clusters
};

// A sub-threshold clip record with the eff_w it was gated on. Caller adds the
// reads of chain junctions of the same event and promotes it if both sv.w and
// eff_w then clear the gate.
struct ClipSubCand {
  SV sv;
  uint eff_w;
};

class Clipper {

private:
  vector<Clip> clips;
  vector<Clip> remove_duplicates(const vector<Clip> &);
  vector<Clip> combine(const vector<Clip> &);
  vector<Clip> filter_lowcovered(const vector<Clip> &, const uint);
  // The third argument is only a label ("L"/"R") for the diagnostic vote dump.
  vector<Clip> cluster(const vector<Clip> &, uint, const char *side);
  // Removal uses vartrees (calls + germline regions). calltrees holds only the
  // POA calls, to tell a clip dropped next to a reported event (its reads
  // should support that call) from one dropped next to a germline region.
  vector<Clip> filter_tooclose_clips(
      const vector<Clip> &,
      std::unordered_map<std::string,
                         lib_interval_tree::interval_tree_t<int>> &,
      std::unordered_map<std::string,
                         lib_interval_tree::interval_tree_t<int>> &,
      vector<Clip> *dropped = nullptr); // Receives the dropped clips
  void store_clip_clusters(const vector<Clip> &lclips,
                           const vector<Clip> &rclips);
  // One line per SA vote group per clip cluster (--clip-clusters only). The
  // cluster TSV shows only the winner; the losing groups explain the geometry.
  vector<string> vote_dump;
  void store_vote_groups();

public:
  vector<vector<SV>> _p_svs;
  vector<vector<string>> _p_eval; // --call-provenance EVAL rows, per thread
  vector<ClipDelCand> prov_dels; // sub-threshold DELs for Mode B rescue
  vector<ClipBndCand> prov_bnds; // sub-threshold BNDs, rescued on the BAM
  vector<vector<ClipSubCand>> _p_sub; // Sub-threshold candidates, per thread
  // Donor-cluster records, per thread: never calls; Caller gives their reads
  // to the POA record of the same event.
  vector<vector<SV>> _p_donor;

  Clipper(const vector<Clip> &);
  void call(int threads,
            std::unordered_map<std::string,
                               lib_interval_tree::interval_tree_t<int>> &,
            std::unordered_map<std::string,
                               lib_interval_tree::interval_tree_t<int>> &);
};

#endif
