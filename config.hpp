#ifndef CONFIG_HPP
#define CONFIG_HPP

#include <iostream>
#include <string>
#include <vector>

#include "cxxopts.hpp"
#include "bed_filter.hpp"

using namespace std;

// clang-format off

// printed by --version and written to the VCF header (##source)
static const char VESPA_VERSION[] = "v1.0.2 (based on SVDSS v2.1.0)";

static const char MAIN_USAGE_MESSAGE[] =
  "vespa [index|smooth|search|call] --help\n"
  "      --help                           print help message\n"
  "      --version                        print version\n";

static const char SMOOTH_USAGE_MESSAGE[] =
  "vespa smooth --reference <reference> --bam <bam>\n"
  "      --min-mapq <INT>                 minimum mapping quality (default: 20)\n"
  "      --min-indel-length <INT>         indels shorter than this are smoothed out (default: 20)\n"
  "      --accp <FLOAT>                   accuracy percentile for alignments filtering (default: 0.98)\n"
  "      --threads <INT>                  number of threads to use (default: 4)\n"
  "      --verbose                        print debug messages\n"
  "      --help                           print help message\n";

static const char SEARCH_USAGE_MESSAGE[] =
  "vespa search --index <index> [--bam <bam>|--fastx <fastx>]\n"
  "      --bsize <INT>                    batch size (default: 10000)\n"
  "      --noputative                     when input is smoothed bam, do not filter unsmoothed reads (default: putative)\n"
  "      --noassemble                     do not assemble specific strings overlapping on a read (default: assemble)\n"
  "      --no-hpc                         do not homopolymer-compress reads before search (default: compress); must match the index\n"
  "      --hpc-cap <INT>                  cap each homopolymer run at INT copies (default: 2; 1 = full collapse); must match the index\n"
  "      --max-length <INT>               drop specific strings longer than INT bp of the read (default: 500; 0: no cap)\n"
  "      --omax <INT>                     number of SFS buffered before they are written to the output (default: 100000)\n"
  "      --threads <INT>                  number of threads to use (default: 4)\n"
  "      --verbose                        print debug messages\n"
  "      --help                           print help message\n";

static const char CALL_USAGE_MESSAGE[] =
  "vespa call --reference <reference> --bam <bam> --sfs <sfs>\n"
  "      --poa <FILE>                     store POA in .sam format to this file (default: do not store)\n"
  "      --clusters <FILE>                store clusters to this file (default: do not store)\n"
  "      --clip-clusters <FILE>           store clipped-SFS clusters to this file (not with --no-clipped; default: do not store)\n"
  "      --call-provenance <FILE>         store, per object gated on weight and per written record, its provenance (TSV; default: do not store)\n"
  "      --min-cluster-weight <INT>       minimum number of supporting reads for a call to be reported (default: 3)\n"
  "      --min-sv-length <INT>            minimum length of reported SVs (default: 25)\n"
  "      --no-require-sfs-overlap         do not require at least two original SFS to overlap the SV interval\n"
  "      --noht                           do not use haplotagging information even if present\n"
  // "      --noref                          do not report 0/0 calls\n"
  "      --min-mapq <INT>                 minimum mapping quality (default: 60)\n"
  "  -l, --min-length-ratio <FLOAT>       minimum length ratio for two events to be considered the same allele (default: 0.97)\n"
  "      --max-cluster-dist <INT>         maximum distance for clustering SFSs (default: 0, auto-computed)\n"
  "      --hac-check                      also run the original O(n^3) clustering and report intervals that differ (debug, slow)\n"
  "      --no-clipped                     do not call SVs from clipped alignments (default: call them)\n"
  "      --clipped-fallback               also call SVs from paired clips without SA tag (deprecated; default: off)\n"
  "      --normal-contigs-bam <FILE>      BAM of normal-tissue contigs (or reads) aligned to reference for germline filtering\n"
  "      --bed-exclusion <FILE>           BED of regions to exclude: clusters and calls overlapping them are dropped (default: none)\n"
  "      --germline-min-reads <INT>       normal reads carrying the event needed to discard a call as germline (default: 1)\n"
  "      --germline-min-ro <FLOAT>        length-ratio to call an SV germline vs normal reads (default: 0.90)\n"
  "      --germline-diff-max <INT>        also call germline if |sv_len - normal_indel_len| < this (0=min_sv_length, default: 0)\n"
  "      --germline-diff-min-len <INT>    minimum normal-indel length for the difference-based germline test (default: 10)\n"
  "      --no-germline-diff               disable the difference-based germline test (ratio-only)\n"
  "      --no-diploid-poa                 emit a single POA consensus per cluster (default: up to two, one per allele)\n"
  "      --poa-min-freq <FLOAT>           min allele fraction to split a cluster into two consensuses (default: 0.20)\n"
  "      --no-gates                       disable the post-call gates (GERMLINE, POLYNORMAL, REPEATDEPTH, LOWPOWER)\n"
  "                                       and the mask of mismapping sinks before clustering\n"
  "      --gate-min-reads <INT>           normal reads carrying the call's allele length (ALEN) needed to flag it GERMLINE (default: 2)\n"
  "      --gate-tol-frac <FLOAT>          relative tolerance of the ALEN match (default: 0.25)\n"
  "      --gate-q <FLOAT>                 P(a normal read of the event's haplotype shows a het) (default: 0.85)\n"
  "      --gate-conf <FLOAT>              below this confidence a call is flagged LOWPOWER (default: 0.95)\n"
  "      --min-vaf <FLOAT>                flag PASS calls with tumour VAF below this as LOWVAF (default: 0.05;\n"
  "                                       0 if --min-cluster-weight is given without --min-vaf)\n"
  "      --germline-realign-max-len <INT> do not re-align normal reads for the germline test above this cluster length (default: 15000)\n"
  "      --no-merge-del                   do not merge D operations of the same alignment split by a short aligned stretch\n"
  "      --merge-del-gap <INT>            maximum gap between merged D operations, in bp (default: 100)\n"
  "      --merge-del-gap-frac <FLOAT>     maximum gap as a fraction of the deleted bases so far (default: 0.20)\n"
  "      --no-merge-del-xc                do not rejoin deletions split across consensus alignments\n"
  "      --merge-del-xc-gap <INT>         maximum gap for that rejoin, in bp (default: 5000)\n"
  "      --no-merge-shared-reads          do not merge records of one event written twice (same reads, same breakpoints)\n"
  "      --threads <INT>                  number of threads to use (default: 4)\n"
  "      --verbose                        print debug messages\n"
  "      --help                           print help message\n";

// clang-format on

class Configuration {

private:
  static Configuration *instance;

public:
  static Configuration *getInstance();

  void parse(int argc, char *argv[]);
  void print_help(const string &) const;
  // Log msg as an error, point to the help of the subcommand, exit(1).
  [[noreturn]] void fail(const string &msg) const;

  // subcommand of this run (argv[1]); empty when vespa is run without one
  string mode = "";

  // general
  int threads = 4;
  int batch_size = 10000;
  bool version = false;
  bool verbose = false;
  bool help = false;

  // smoother
  float accp = 0.98;

  // pingpong.search
  bool assemble = true;
  bool putative = true;
  bool hpc = true; // homopolymer-compressed search (requires HPC-built index)
  int hpc_cap = 2; // cap per homopolymer run (1 = full collapse); must match index
  // search: SFS longer than this (in bp of the original read, after assembly)
  // are not written; 0 disables the cap.
  int max_sfs_length = 500;
  int overlap = -1; // fixed: not settable from the command line
  int max_output = 100000;
  // call
  uint flank = 100;
  uint ksize = 7;
  uint min_sv_length = 25;
  uint min_mapq = 60; // default of call; smooth uses 20 (see config.cpp)
  int min_indel_length = 20;
  // Read floor of every call. With the default --min-vaf it is only the
  // absolute floor under the VAF threshold; used alone, it is the whole
  // tumour-side support threshold. See min_vaf.
  uint min_cluster_weight = 3;
  float min_length_ratio = 0.97; // -l, --min-length-ratio
  // Germline filter: an SV is germline if a normal read/contig carries a
  // matching event with length ratio >= this (lower = filter more VNTR jitter).
  float germline_min_ro = 0.90;
  // Germline filter on normal_contigs_bam (contigs or reads): min normal reads
  // carrying the event to discard a call (1: a somatic event has no normal
  // support, so one read contradicts it; raise it for a normal contaminated by
  // tumour cells). Used by the INS/DEL test and by the clipped-path vetoes.
  int germline_min_reads = 1;
  // Difference-based concordance, OR'd with the ratio test: a normal same-type
  // indel of length L_n >= germline_diff_min_len with |sv_len - L_n| <
  // germline_diff_max also counts. Catches repeat-unit length jitter.
  bool germline_diff = true;
  int germline_diff_max = 0; // 0 -> min_sv_length
  int germline_diff_min_len = 10;
  // Diploid POA: up to two consensuses (one per allele) per cluster, so het
  // VNTR loci are not averaged into a phantom-size consensus. poa_min_freq is
  // abPOA's min allele fraction to split.
  bool diploid_poa = true;
  float poa_min_freq = 0.20;
  // Post-call gates (Caller::apply_gates) on the records about to be written;
  // the in-call germline filter still runs. Records are flagged, not dropped:
  //   GERMLINE: >= gate_min_reads normal reads carry the same allele.
  //   LOWPOWER: too little normal depth on the event's haplotype for "absent
  //             from the normal" to mean anything.
  bool gates = true;
  int gate_min_reads = 2;
  float gate_tol_frac = 0.25;
  // gate_win: half-window (bp) where gate A looks for normal same-type indels
  //   of matching length (the normal reads of a germline allele can place its
  //   indel some hundred bp away from the tumour breakpoint, so the window is
  //   wider than the breakpoint tolerance). Separate from gate_poly_win; the
  //   fetch region uses the max of the two.
  int gate_win = 500;
  // ---- gate C: locus length-polymorphic in the normal ----------------------
  // Gate A compares lengths, so it cannot fire where the normal allele differs
  // in length by definition. Gate C asks instead what fraction of spanning
  // normal reads carries any same-type indel: is the locus polymorphic?
  // gate_poly_win: half-window (bp) centred on the breakpoint, not spanning the
  //   event, so a large deletion does not collect unrelated germline indels.
  // gate_poly_frac: polymorphic above this. Somatic changes of a germline
  //   polymorphic allele leave a minority of normal reads with an indel,
  //   artifacts at polymorphic loci a majority. Somatic insertions at loci
  //   where most normal reads carry one are lost.
  // gate_poly_min_reads: absolute floor (2/4 is easily reached by chance);
  //   above gate_min_reads because gate A's length match is more specific.
  int gate_poly_win = 500;
  float gate_poly_frac = 0.40;
  int gate_poly_min_reads = 3;
  // ---- gate D: mismapping sink --------------------------------------------
  // Gate C is diluted at satellite mismapping sinks (hundreds of carriers out
  // of tens of thousands of normal reads). Gate D flags loci whose normal depth
  // exceeds this factor times the run's median n_exam (self-normalising; sinks
  // exceed the median by orders of magnitude, so the factor is not critical).
  // Normal depth only, so tumour copy gain cannot trigger it.
  int gate_depth_factor = 10;
  float gate_q = 0.85;   // P(a normal read of the right haplotype shows a het)
  float gate_conf = 0.95;
  // --min-vaf: PASS records whose tumour VAF (NSUP/(NSUP+TDR)) is below it
  // become LOWVAF; 0 disables it. The default support rule is at least
  // min_cluster_weight (3) reads AND a VAF of at least 0.05, so that the
  // threshold follows the tumour depth instead of being a fixed read count.
  // An explicit --min-cluster-weight without --min-vaf selects the read-count
  // rule alone: min_vaf drops to 0 in parse(). Both given: both apply.
  float min_vaf = 0.05;
  // Depth cap of --min-vaf, fixed (not an option): in the VAF that --min-vaf
  // tests, the locus depth NSUP+TDR counts at most this many times the typical
  // tumour depth (median over sampled windows, Caller::tumour_depth). Above it the extra reads come from extra copies of the
  // locus, not from extra cells: an event carried by every cell but by few of
  // the copies of an amplified locus has a low read fraction, and the read
  // fraction stops measuring how many cells carry it. INFO/VAF stays the
  // uncapped NSUP/(NSUP+TDR).
  static constexpr float min_vaf_depth_cap = 3;
  // Germline re-alignment, always on: normal reads whose CIGAR does not carry
  // the event are re-aligned with the same ksw2 as the tumour consensus, so
  // both sides fragment repeat gaps identically; against the BAM's CIGARs a
  // tumour fragment would match none. Can only add concordant reads. Skipped
  // when the cluster is longer than this (0 never re-aligns).
  int germline_realign_max_len = 15000;
  bool useht = true;
  // bool noref = false;
  // Calls from clipped alignments (SA tags), on by default (--no-clipped).
  // clipped_fallback: also pair a left and a right clip without SA into a call;
  // deprecated, off by default (--clipped-fallback).
  bool clipped = true;
  bool clipped_fallback = false;
  // Require >= 2 original (pre-assembly) SFS to overlap the SV interval.
  // SFS/POA path only: clipped-path SVs carry no SFS.
  bool require_sfs_overlap = true;
  // Merge D operations of the same consensus alignment split by a short aligned
  // stretch (ksw2 fragments deletions). POA-path DELs only. Both gap caps must
  // hold; the relative one keeps small neighbours apart (2x60 bp at 100 bp:
  // 100 > 0.2 * 120).
  bool merge_del = true;
  int merge_del_max_gap = 100;
  float merge_del_max_gap_frac = 0.2;
  // Cross-consensus rejoin, keyed on the supporting reads being the SAME set.
  // Identical read sets do not separate two nearby events in cis: the pieces
  // are rejoined only while the bases the reads align between them do not
  // exceed the bases they delete (Caller::merge_fragmented_dels). The gap cap
  // is a backstop.
  bool merge_del_xc = true;
  int merge_del_xc_max_gap = 5000;
  // Merge POA records of ONE event written more than once: same type (or an
  // INS and a DUP measured as an INS), breakpoints within 200 bp, lengths
  // within min_length_ratio, at least half of the smaller read set shared.
  // Runs after the donor step. See Caller::merge_shared_read_calls.
  bool merge_shared_reads = true;
  int max_cluster_dist = 0; // 0 means auto-computed
  // --hac-check: run hac_legacy() next to hac_fast() on every interval and log
  // those where they differ. Verification only: costs the old clustering time.
  bool hac_check = false;

  string bam = "";
  string sfs = "";
  string index = "";
  string reference = "";
  string fastq = "";
  string poa = "";
  string clusters = "";
  string clip_clusters = "";
  // --call-provenance: diagnostic TSV of every object gated on
  // --min-cluster-weight (EVAL), germline discards (DISCARD) and each written
  // record's origin (CALL). Calls are unchanged.
  string call_provenance = "";
  string normal_contigs_bam = "";
  string bed_exclusion = "";
  
  BedFilter bed_filter;

private:
  Configuration();

  Configuration(Configuration const &) = delete;
  void operator=(Configuration const &) = delete;

  Configuration &operator[](string);
  void parse_options(int argc, char *argv[]);

  cxxopts::Options parser;
};

#endif
