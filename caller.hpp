#ifndef CALLER_HPP
#define CALLER_HPP

#include <ctime>
#include <dirent.h>
#include <iostream>
#include <map>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

#include <abpoa.h>
#include <ksw2.h>
#include <rapidfuzz/fuzz.hpp>
#include <spdlog/spdlog.h>

#include "bam.hpp"
#include "chromosomes.hpp"
#include "clipper.hpp"
#include "clusterer.hpp"
#include "config.hpp"
#include "sfs.hpp"
#include "sv.hpp"

using namespace std;

// AaCcGgTtNn ==> 0,1,2,3,4
static unsigned char _char26_table[256] = {
    0, 1,         2, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4,         4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4 /*'-'*/, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 0,
    4, 1,         4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 3, 3, 4, 4,
    4, 4,         4, 4, 4, 4, 4, 4, 4, 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4,
    4, 4,         4, 4, 4, 4, 3, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4,         4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4,         4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4,         4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4,         4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4,         4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4,         4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4};

class Consensus {
public:
  string seq;
  string chrom;
  string cigar;
  int s;
  int e;

  Consensus(const string _seq, const string _cigar, const string _chrom, int _s,
            int _e) {
    seq = _seq;
    cigar = _cigar;
    chrom = _chrom;
    s = _s;
    e = _e;
  }

  friend ostream &operator<<(ostream &os, const Consensus &c) {
    os << c.chrom << ":" << c.s + 1 << "-" << c.e + 1 << "\t"
       << "0"
       << "\t" << c.chrom << "\t" << c.s + 1 << "\t"
       << "60"
       << "\t" << c.cigar << "\t"
       << "*"
       << "\t"
       << "0"
       << "\t"
       << "0"
       << "\t" << c.seq << "\t"
       << "*";
    return os;
  }
};

// One POA consensus plus the indices (into the input seqs vector) of the reads
// that abPOA grouped under it. With diploid_poa a heterozygous cluster yields
// two PoaCons (one per allele); otherwise a single one carrying all reads.
struct PoaCons {
  string seq;
  vector<int> read_ids;
};

class Caller {

public:
  void run();

private:
  Configuration *config;
  unordered_map<string, vector<SFS>> SFSs;

  vector<SV> svs;
  vector<Consensus> alignments;

  void pcall(const vector<Cluster> &);
  // Reference length of each chromosome, filled once after loading.
  unordered_map<string, long> chrom_len;
  void check_contigs(const string &path, const string &opt) const;
  void normalize_tandem_ins(SV &sv);
  // normalize_tandem_ins counters, summed under a critical section
  size_t n_tandem_dup = 0, n_tandem_ins = 0;
  vector<long> tandem_shifts;
  void clean_dups();
  void filter_sv_chains();
  void write_vcf();
  void write_sam();
  int count_overlapping_original_sfs(const Cluster &cluster,
                                     const Cluster &subcluster,
                                     const SV &sv) const;

  vector<Cluster> split_cluster_by_len(const Cluster &);
  vector<Cluster> split_cluster(const Cluster &);
  vector<Cluster> split_cluster_both_hp(const Cluster &, const Cluster &,
                                        const Cluster &, const Cluster &);
  vector<PoaCons> run_poa(const vector<string> &);
  // Align query to ref with the same ksw2 scoring/mode as the tumor consensus;
  // returns the CIGAR as (length, op) pairs (op: 0=M, 1=I, 2=D).
  vector<pair<int, int>> ksw_align(const string &ref, const string &query);
  // Re-align a normal read's window around sv with ksw_align and test for a
  // same-type indel of concordant size (fallback of the germline test).
  bool normal_read_concordant(bam1_t *aln, const string &chrom, const SV &sv,
                              int cl_s, int cl_e, int want, float min_ratio_len,
                              int diff_max, int diff_min_len);
  // Count primary tumour reads with a single CIGAR D op reciprocally
  // overlapping [s, s+len] (>= 0.5): the non-clipped reads of a deletion,
  // disjoint from the split reads (Mode B clip rescue).
  uint count_through_del_reads(samFile *bam, hts_idx_t *idx, bam_hdr_t *hdr,
                               const string &chrom, uint s, uint len);
  // A candidate templated fragment: a locus on another contig that reads at a
  // deletion's breakpoints reach through their SA tag. It occupies
  // [pos, pos+block), block being the reference span of the SA CIGAR.
  struct SAFragment {
    string chrom;
    uint pos;
    uint block;
    uint nreads;
    bool reverse; // inverted with respect to the host record
  };
  // Cross-contig SA groups near either breakpoint of deletion chrom:[s,e],
  // grouped by (contig, pos within tol, relative strand), counted by read name.
  vector<SAFragment> collect_sa_fragments(samFile *bam, hts_idx_t *idx,
                                          bam_hdr_t *hdr, const string &chrom,
                                          uint s, uint e);
  // Reads crossing the junction that reach chrom:p only as a hard-clipped
  // supplementary (so they produced no Clip), counted on the partner locus via
  // their SA tag. `exclude`: read names already in the cluster.
  uint count_partner_sa_reads(samFile *bam, hts_idx_t *idx, bam_hdr_t *hdr,
                              const string &sa_chrom, uint sa_pos,
                              uint sa_ref_len, const string &back_chrom,
                              uint back_pos,
                              const unordered_set<string> &exclude);

  // parallelize
  vector<vector<SV>> _p_svs;
  vector<vector<Consensus>> _p_alignments;
  // per-thread germline-filtered regions: {sv.chrom, sv.s, sv.s + abs(sv.l)}
  // populated in pcall(); merged into the per-chrom clip vartrees in run()
  vector<vector<std::tuple<std::string, int, int>>> _p_germline_regions;
  // --call-provenance: EVAL/DISCARD rows per thread, then serial, then CALL rows
  vector<vector<string>> _p_prov;
  vector<string> _prov;
  void prov_calls(const vector<SV> &recs);
  void write_provenance();

  // per-thread handles for normal contigs BAM (optional germline filter)
  samFile **_p_normal_bam = nullptr;
  hts_idx_t **_p_normal_idx = nullptr;
  bam_hdr_t **_p_normal_hdr = nullptr;

  bool is_germline(const SV &sv, const string &chrom, int cl_s, int cl_e,
                   int t);
  // Fill CallStats on records about to be written (both the POA and the clipped
  // path). Descriptive only; see the definition for why it is not folded into
  // is_germline().
  // Rejoins deletions that two DIFFERENT consensus alignments split apart,
  // keyed on the supporting reads being the same set. See caller.cpp.
  void merge_fragmented_dels(vector<SV> &recs);
  void merge_shared_read_calls(vector<SV> &recs);

  void collect_call_stats(vector<SV> &recs);
  // Post-call gates: drop germline (gate A), flag LOWPOWER (gate B). Separate
  // from collect_call_stats so that description and decision stay apart.
  void apply_gates(vector<SV> &recs);
  // --min-vaf: flag PASS records whose tumour VAF is below it as LOWVAF.
  void apply_min_vaf(vector<SV> &recs);
  // Typical depth of the tumour BAM (median over sampled windows), for the
  // depth cap of --min-vaf; computed once (-1: not yet; 0: not measurable, cap off).
  double tumour_depth();
  double t_depth = -1;
  // Germline check for breakend-like events (BND/INV) using the split (SA)
  // alignments of the normal contigs instead of CIGAR I/D ops.
  bool is_germline_breakend(const SV &sv, int t);

  // True if the reference carries an N within +-window bp of pos on chrom
  // (0-based access into chromosome_seqs; pos is the 1-based VCF position).
  bool ref_has_N_near(const string &chrom, long pos, int window) const;
  // Parse a BND ALT ("N]chr5:1234]") into mate chrom/pos. False if not a BND.
  bool bnd_mate(const SV &sv, string &mate_chrom, long &mate_pos) const;
  // Combined exclusion: bed overlap or N-proximity at the primary breakpoint
  // (and, for BND, at the mate breakpoint too).
  bool excluded_by_bed_or_N(const SV &sv) const;

  // Link, reconcile and complete the BND junction pairs of a final record list.
  void pair_bnd_mates(vector<SV> &records);
  // Write each INV record as BND mate pairs, one per inverted junction, with
  // EVENT/EVENTTYPE=INV; run on the final list, before pair_bnd_mates().
  void inv_to_bnd_pairs(vector<SV> &records);
  void print_vcf_header();
};

#endif
