#ifndef SV_HPP
#define SV_HPP

#include <iostream>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;

// Per-record somatic-vs-germline evidence, emitted as INFO.
//   1. Does the normal carry the event? n_conc/n_lens (raw lengths, so the test
//      can be re-run against any length downstream).
//   2. Could we have seen it? A germline het sits on one haplotype, so the power
//      to exclude it is the normal depth on THAT haplotype (nhp_ev, placed by
//      phase set and HP of the supporting reads; nhp1/nhp2 vs hp1/hp2 when no
//      phase set places it), not the total.
// -1 means "not evaluated" (no normal BAM), not zero. n_lens/n_conc stay empty
// for BND/DUP/INV; the haplotype counts are filled for every type.
struct CallStats {
  // Tumour side: haplotypes of the supporting reads and the indel length they
  // carry (a wide alen_min-alen_max means the reads disagree on a length).
  // alen is measured like NLENS on the normal, so the two are comparable;
  // SVLEN comes from the consensus and can differ from every read.
  int hp1 = 0, hp2 = 0, hp0 = 0;
  int alen_med = 0, alen_min = 0, alen_max = 0;
  int n_sup = 0; // supporting reads actually found in the tumour BAM
  // Tumour reads spanning the breakpoint that do not support this record
  // (mean of the two breakpoints for DEL/DUP/INV), and the VAF from them:
  // n_sup/(n_sup+t_ref), with t_ref-n_sup in place of t_ref for DUP.
  // -1 when n_sup is 0: not measured, see collect_call_stats().
  int t_ref = -1;
  float vaf = -1;
  // Normal side, filled by Caller::collect_call_stats().
  int n_exam = -1;    // reads passing flag/MAPQ and spanning the breakpoint
  int n_lowq = -1;    // reads dropped for MAPQ alone (min_mapq is strict)
  int n_conc = -1;    // reads carrying a concordant indel (germline support)
  int nhp1 = -1, nhp2 = -1, nhp0 = -1; // spanning normal reads per haplotype
  // HP labels are only comparable inside one phase set (PS). ev_hp holds, for
  // each phase set of the supporting reads, the HP of the event's homologue
  // there; phase sets where the reads do not single one out are left out.
  // The normal reads spanning a breakpoint (either one of DEL/DUP/INV) are
  // then counted against it: on the event's homologue (nhp_ev), on the other
  // one (nhp_oth), or not placeable (nhp_unk: no HP, or a phase set absent
  // from ev_hp). -1 when ev_hp is empty: gate B then falls back to
  // nhp1/nhp2/nhp0.
  map<int, int> ev_hp;
  int nhp_ev = -1, nhp_oth = -1, nhp_unk = -1;
  vector<int> n_lens; // same-type indel lengths seen in the normal window
  // Spanning normal reads with a same-type indel >= min_sv_length anywhere in
  // the (wider) window, no length comparison. Gate C: "is this locus
  // length-polymorphic in the normal" (at a VNTR gate A sees nothing).
  int n_poly = -1;
  // Normal reads soft-clipped (>= min_sv_length) at the breakpoint that do NOT
  // span it: another allele of a polymorphic locus is often clipped rather than
  // aligned through. Gate C uses (n_poly + n_pclip) / (n_exam + n_pclip).
  int n_pclip = -1;
};

class SV {
public:
  string type;
  string chrom;
  string idx;
  int s;
  int e;
  string refall;
  string altall;
  uint w;
  int cov;
  int cov0;
  int cov1;
  int cov2;
  int l = 0;
  int ngaps;
  int score;
  string gt;
  // Only set_gt() (POA path) writes gtq; 0 for the clipped path, which computes
  // no genotype quality.
  int gtq = 0;
  bool imprecise;
  // Junction detail for split-read calls: novel bases between the segments
  // (SVINSLEN/SVINSSEQ) or microhomology (HOMLEN/HOMSEQ). Reported alongside
  // SVLEN/END, never netted out of them.
  int ins_len = 0;
  int hom_len = 0;
  // Reference bases replaced by a clipped INS (dQ query bases for dR reference
  // bases; SVLEN is dQ - dR). Needed to locate the partner breakpoint. 0 for a
  // pure insertion.
  int ref_gap = 0;
  // Deletions the consensus split into several D operations and the caller
  // rejoined: del_parts counts them (0 or 1 = untouched), del_kept is the
  // reference bases between them not deleted. SVLEN stays the full POS..END
  // span.
  int del_parts = 0;
  int del_kept = 0;
  string ins_seq;
  string hom_seq;
  string cigar;
  string reads;
  string sa_reads;
  string rvec;
  // ID of the record holding the other breakend (BND only), set by
  // Caller::pair_bnd_mates(). Empty only if the partner locus is not in the
  // reference.
  string mate_id;
  // --call-provenance: "origin|source|source...", set where the record is created.
  string prov;
  // This BND was not observed: pair_bnd_mates() built it as the other side of a
  // junction seen from one breakend only (INFO flag MATEINFERRED).
  bool mate_inferred = false;
  // Inverted junction of an INV record, as one breakend: POS (1-based) and BND
  // ALT, read off the clip cluster (side, strands, SA segment). The record
  // keeps type INV through every filter and gate; Caller::inv_to_bnd_pairs()
  // writes each junction as a BND mate pair. inv_pos2/inv_alt2 hold the
  // junction of the opposite orientation (the other side of a reciprocal
  // inversion) when a record carrying it was merged into this one. inv_group
  // names the reciprocal pooling group of the clip cluster: records of one
  // group describe one event.
  int inv_pos = 0;
  string inv_alt;
  int inv_pos2 = 0;
  string inv_alt2;
  string inv_group;
  // VCF 4.4 EVENT / EVENTTYPE: records describing one rearrangement share
  // EVENT. Empty: not written.
  string event;
  string event_type;
  // A tandem duplication found by the POA path as an insertion and written as
  // DUP (Caller::normalize_tandem_ins). Its evidence is the insertion it was
  // called as: collect_call_stats measures it as an INS of length l at s.
  bool measured_as_ins = false;
  CallStats stats;
  // VCF FILTER: "PASS" unless a post-call gate flagged it (flagged records are
  // still written).
  string filter = "PASS";

  SV();
  SV(const string type_, const string &chrom_, uint s_, const string &refall_,
     const string &altall_, const uint w_, const uint cov_, const int ngaps_,
     const int score_, bool imprecise_ = false, uint l_ = 0,
     string cigar_ = ".");
  void add_reads(const vector<string> &reads_);
    void add_sa_reads(const vector<string> &reads_);

  void set_cov(int, int, int, int);
  void set_rvec(const vector<tuple<int, int>> &);
  void set_gt(const string &, int);

  bool operator<(const SV &c) const {
    if (chrom < c.chrom) {
      return true;
    } else if (chrom > c.chrom) {
      return false;
    } else {
      return s < c.s;
    }
  }

  bool operator==(const SV &c) const {
    return chrom == c.chrom and s == c.s and e == c.e and type == c.type;
  }

  friend ostream &operator<<(ostream &os, const SV &sv);
};

#endif
