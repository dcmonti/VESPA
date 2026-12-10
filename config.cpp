#include "config.hpp"

#include <climits>
#include <fstream>
#include <map>
#include <set>

#include <spdlog/spdlog.h>

Configuration *Configuration::instance = nullptr;

Configuration *Configuration::getInstance() {
  if (instance == nullptr) {
    instance = new Configuration();
  }
  return instance;
}

void Configuration::print_help(const string &mode) const {
  // index is never parsed here: main() hands it to ropebwt3 (see indexer.hpp).
  if (mode.compare("smooth") == 0) {
    cerr << SMOOTH_USAGE_MESSAGE << endl;
  } else if (mode.compare("search") == 0) {
    cerr << SEARCH_USAGE_MESSAGE << endl;
  } else if (mode.compare("call") == 0) {
    cerr << CALL_USAGE_MESSAGE << endl;
  } else {
    cerr << MAIN_USAGE_MESSAGE << endl;
  }
}

Configuration::Configuration()
    : parser(
          "VESPA, Variant Extraction from somatic-SPecific-strings and draft Assemblies") {
  // clang-format off
  parser.add_options()
    ("bam", "", cxxopts::value<std::string>())
    ("sfs", "", cxxopts::value<std::string>())
    ("poa", "", cxxopts::value<std::string>())
    ("clusters", "", cxxopts::value<std::string>())
    ("clip-clusters", "", cxxopts::value<std::string>())
    ("call-provenance", "", cxxopts::value<std::string>())
    ("normal-contigs-bam", "", cxxopts::value<std::string>())
    ("index", "", cxxopts::value<std::string>())
    ("fastx", "", cxxopts::value<std::string>())
    ("reference", "", cxxopts::value<std::string>())
    ("threads", "", cxxopts::value<int>())
    ("bsize", "", cxxopts::value<int>())
    ("omax", "", cxxopts::value<int>())
    ("min-sv-length", "", cxxopts::value<int>())
    ("min-indel-length", "", cxxopts::value<int>()) // threshold for smoothing minimum length
    ("min-mapq", "", cxxopts::value<int>())
    ("min-cluster-weight", "", cxxopts::value<int>())
    ("max-cluster-dist", "", cxxopts::value<int>())
    ("hac-check", "", cxxopts::value<bool>()->default_value("false"))
    ("accp", "", cxxopts::value<float>())
    ("germline-min-ro", "", cxxopts::value<float>())
    ("germline-min-reads", "", cxxopts::value<int>()) // germline filter: min normal reads carrying the event
    ("germline-diff-max", "", cxxopts::value<int>()) // difference-based germline: |sv_len-normal_len| < this (0=min_sv_length)
    ("germline-diff-min-len", "", cxxopts::value<int>()) // difference-based germline: min normal-indel length
    ("no-germline-diff", "", cxxopts::value<bool>()->default_value("false")) // disable difference-based germline test
    ("no-gates", "", cxxopts::value<bool>()->default_value("false"))     // disable the post-call GERMLINE/LOWPOWER gates
    ("gate-min-reads", "", cxxopts::value<int>())                        // normal reads matching ALEN to drop a call as germline
    ("min-vaf", "", cxxopts::value<float>())                             // flag PASS calls with tumour VAF below this as LOWVAF
    ("gate-tol-frac", "", cxxopts::value<float>())                       // relative tolerance of the ALEN match
    ("gate-q", "", cxxopts::value<float>())                              // P(a normal read of the right haplotype shows a het)
    ("gate-conf", "", cxxopts::value<float>())                           // below this confidence a call is flagged LOWPOWER
    ("no-diploid-poa", "", cxxopts::value<bool>()->default_value("false")) // single POA consensus per cluster
    ("poa-min-freq", "", cxxopts::value<float>()) // min allele fraction for the diploid POA split
    ("germline-realign-max-len", "", cxxopts::value<int>()) // skip the germline re-alignment for clusters longer than this (0 never re-aligns)
    ("no-merge-del", "", cxxopts::value<bool>()->default_value("false")) // keep every D op of an alignment as its own DEL record
    ("merge-del-gap", "", cxxopts::value<int>()) // max gap between D ops merged into one DEL, in bp
    ("merge-del-gap-frac", "", cxxopts::value<float>()) // max gap as a fraction of the deleted bases so far
    ("no-merge-del-xc", "", cxxopts::value<bool>()->default_value("false")) // keep deletions split across consensus alignments apart
    ("merge-del-xc-gap", "", cxxopts::value<int>()) // max gap for the cross-consensus rejoin, in bp
    ("no-merge-shared-reads", "", cxxopts::value<bool>()->default_value("false")) // keep records of one event written twice apart
    ("no-require-sfs-overlap", "", cxxopts::value<bool>()->default_value("false")) // do not require original SFS to overlap the SV interval
    ("bed-exclusion", "", cxxopts::value<std::string>()) // BED file of regions to exclude from analysis. Any SVs overlapping these regions will be filtered out.
    ("clipped", "", cxxopts::value<bool>()->default_value("false")) // now ON by default: kept as a no-op for backwards compatibility
    ("no-clipped", "", cxxopts::value<bool>()->default_value("false")) // do not call SVs from clipped alignments
    ("clipped-fallback", "", cxxopts::value<bool>()->default_value("false")) // paired-clip calls without SA (deprecated)
    ("no-clipped-fallback", "", cxxopts::value<bool>()->default_value("false")) // now the default: kept as a no-op for backwards compatibility
    // ("noref", "", cxxopts::value<bool>()->default_value("false"))
    ("noht", "", cxxopts::value<bool>()->default_value("false"))
    ("noassemble", "", cxxopts::value<bool>()->default_value("false"))
    ("noputative", "", cxxopts::value<bool>()->default_value("false"))
    ("hpc", "", cxxopts::value<bool>()->default_value("false"))
    ("no-hpc", "", cxxopts::value<bool>()->default_value("false"))
    ("max-length", "", cxxopts::value<int>())
    ("hpc-cap", "", cxxopts::value<int>())
    ("version", "Print version information.")
    ("h,help", "Print this help.")
    ("l,min-length-ratio", "", cxxopts::value<float>())
    ("verbose", "", cxxopts::value<bool>()->default_value("false"));
  // clang-format on
}

// Options each subcommand accepts besides help, version, verbose and threads.
// An option given to a subcommand that does not use it is an error, not a
// silent no-op. Every option of the parser must be in at least one list.
static const map<string, set<string>> SUBCOMMAND_OPTIONS = {
    {"smooth",
     {"reference", "bam", "min-mapq", "min-indel-length", "accp", "bsize"}},
    {"search",
     {"index", "bam", "fastx", "bsize", "omax", "noputative", "noassemble",
      "hpc", "no-hpc", "hpc-cap", "max-length"}},
    {"call",
     {"reference", "bam", "sfs", "poa", "clusters", "clip-clusters",
      "call-provenance", "normal-contigs-bam", "bed-exclusion", "bsize",
      "min-sv-length", "min-mapq", "min-cluster-weight", "max-cluster-dist",
      "hac-check", "min-length-ratio", "germline-min-ro",
      "germline-min-reads", "germline-diff-max", "germline-diff-min-len",
      "no-germline-diff", "no-gates", "gate-min-reads", "min-vaf",
      "gate-tol-frac", "gate-q", "gate-conf", "no-diploid-poa",
      "poa-min-freq", "germline-realign-max-len", "no-merge-del",
      "merge-del-gap", "merge-del-gap-frac", "no-merge-del-xc",
      "merge-del-xc-gap", "no-merge-shared-reads", "no-require-sfs-overlap",
      "clipped", "no-clipped",
      "clipped-fallback", "no-clipped-fallback", "noht"}},
};

void Configuration::fail(const string &msg) const {
  spdlog::critical("{}", msg);
  if (mode.empty())
    cerr << "Run 'vespa --help' for the subcommands." << endl;
  else
    cerr << "Run 'vespa " << mode << " --help' for its options." << endl;
  exit(EXIT_FAILURE);
}

void Configuration::parse(int argc, char **argv) {
  mode = (argc > 1 && argv[1][0] != '-') ? argv[1] : "";
  try {
    parse_options(argc, argv);
  } catch (const cxxopts::OptionException &e) {
    fail(e.what());
  }
}

void Configuration::parse_options(int argc, char **argv) {
  auto results = parser.parse(argc, argv);

  // parse() leaves the positional arguments in argv: only the subcommand.
  const int n_positional = mode.empty() ? 0 : 1;
  if (argc > 1 + n_positional)
    fail("unexpected argument '" + string(argv[1 + n_positional]) + "'");

  static const set<string> common = {"help", "version", "verbose", "threads"};
  auto allowed = SUBCOMMAND_OPTIONS.find(mode);
  for (const auto &kv : results.arguments()) {
    if (common.count(kv.key()) ||
        (allowed != SUBCOMMAND_OPTIONS.end() && allowed->second.count(kv.key())))
      continue;
    fail("option --" + kv.key() + " is not an option of " +
         (mode.empty() ? string("vespa without a subcommand")
                       : "vespa " + mode));
  }

  // Value of an option, failing when it is outside [lo, hi].
  auto int_opt = [&](const char *opt, int lo, int hi = INT_MAX) {
    const int v = results[opt].as<int>();
    if (v < lo || v > hi)
      fail("--" + string(opt) + " must be " +
           (hi == INT_MAX ? "at least " + to_string(lo)
                          : "between " + to_string(lo) + " and " + to_string(hi)) +
           " (got " + to_string(v) + ")");
    return v;
  };
  auto float_opt = [&](const char *opt, float lo, float hi) {
    const float v = results[opt].as<float>();
    if (!(v >= lo && v <= hi)) // also rejects NaN
      fail("--" + string(opt) + " must be between " + fmt::format("{}", lo) +
           " and " + fmt::format("{}", hi) + " (got " + fmt::format("{}", v) + ")");
    return v;
  };
  auto nonneg_float_opt = [&](const char *opt) {
    const float v = results[opt].as<float>();
    if (!(v >= 0))
      fail("--" + string(opt) + " must be at least 0 (got " +
           fmt::format("{}", v) + ")");
    return v;
  };

  if (results.count("bam"))
    bam = results["bam"].as<std::string>();
  if (results.count("sfs"))
    sfs = results["sfs"].as<std::string>();
  if (results.count("poa"))
    poa = results["poa"].as<std::string>();
  if (results.count("clusters"))
    clusters = results["clusters"].as<std::string>();
  if (results.count("clip-clusters"))
    clip_clusters = results["clip-clusters"].as<std::string>();
  if (results.count("call-provenance"))
    call_provenance = results["call-provenance"].as<std::string>();
  if (results.count("normal-contigs-bam"))
    normal_contigs_bam = results["normal-contigs-bam"].as<std::string>();
  if (results.count("index"))
    index = results["index"].as<std::string>();
  if (results.count("fastx"))
    fastq = results["fastx"]
                .as<std::string>(); // FIXME: use fastx here and in pingpong
  if (results.count("bsize"))
    batch_size = int_opt("bsize", 1);
  if (results.count("omax"))
    max_output = int_opt("omax", 1);
  if (results.count("threads"))
    threads = int_opt("threads", 1);
  if (results.count("reference"))
    reference = results["reference"].as<std::string>();
  if (results.count("min-sv-length"))
    min_sv_length = int_opt("min-sv-length", 1);
  if (results.count("min-indel-length"))
    min_indel_length = int_opt("min-indel-length", 0);
  if (results.count("min-cluster-weight"))
    min_cluster_weight = int_opt("min-cluster-weight", 1);
  if (results.count("max-cluster-dist"))
    max_cluster_dist = int_opt("max-cluster-dist", 0);
  if (results.count("min-mapq"))
    min_mapq = int_opt("min-mapq", 0, 255);
  else if (mode == "smooth")
    min_mapq = 20; // smooth keeps its original default
  if (results.count("accp"))
    accp = float_opt("accp", 0, 1);
  if (results.count("germline-min-ro"))
    germline_min_ro = float_opt("germline-min-ro", 0, 1);
  if (results.count("germline-min-reads"))
    germline_min_reads = int_opt("germline-min-reads", 1);
  if (results.count("germline-diff-max"))
    germline_diff_max = int_opt("germline-diff-max", 0);
  if (results.count("germline-diff-min-len"))
    germline_diff_min_len = int_opt("germline-diff-min-len", 0);
  if (results.count("no-gates") && results["no-gates"].as<bool>())
    gates = false;
  if (results.count("gate-min-reads"))
    gate_min_reads = int_opt("gate-min-reads", 1);
  if (results.count("gate-tol-frac"))
    gate_tol_frac = nonneg_float_opt("gate-tol-frac");
  if (results.count("gate-q"))
    gate_q = float_opt("gate-q", 0, 1);
  if (results.count("gate-conf"))
    gate_conf = float_opt("gate-conf", 0, 1);
  if (results.count("min-vaf"))
    min_vaf = float_opt("min-vaf", 0, 1);
  else if (results.count("min-cluster-weight"))
    min_vaf = 0; // read-count rule alone, see min_vaf in config.hpp
  if (results.count("no-germline-diff") && results["no-germline-diff"].as<bool>())
    germline_diff = false;
  // diploid_poa and require_sfs_overlap default to ON; the --no-* flags switch
  // them off.
  if (results.count("no-diploid-poa") && results["no-diploid-poa"].as<bool>())
    diploid_poa = false;
  if (results.count("poa-min-freq"))
    poa_min_freq = float_opt("poa-min-freq", 0, 1);
  if (results.count("germline-realign-max-len"))
    germline_realign_max_len = int_opt("germline-realign-max-len", 0);
  if (results.count("min-length-ratio"))
    min_length_ratio = float_opt("min-length-ratio", 0, 1);
  if (results.count("bed-exclusion")) {
    bed_exclusion = results["bed-exclusion"].as<std::string>();
    if (!ifstream(bed_exclusion).good())
      fail("cannot read " + bed_exclusion + " (--bed-exclusion)");
    bed_filter.load(bed_exclusion);
  }
  // clipped defaults to ON and clipped_fallback to OFF. --clipped and
  // --no-clipped-fallback, which selected that setting before, stay accepted
  // (no-ops) so existing command lines keep working.
  if (results["no-clipped"].as<bool>())
    clipped = false;
  hac_check = results["hac-check"].as<bool>();
  if (results["clipped-fallback"].as<bool>())
    clipped_fallback = true;
  if (results.count("no-require-sfs-overlap") &&
      results["no-require-sfs-overlap"].as<bool>())
    require_sfs_overlap = false;
  if (results.count("no-merge-del") && results["no-merge-del"].as<bool>())
    merge_del = false;
  if (results.count("merge-del-gap"))
    merge_del_max_gap = int_opt("merge-del-gap", 0);
  if (results.count("merge-del-gap-frac"))
    merge_del_max_gap_frac = nonneg_float_opt("merge-del-gap-frac");
  if (results.count("no-merge-del-xc") && results["no-merge-del-xc"].as<bool>())
    merge_del_xc = false;
  if (results.count("merge-del-xc-gap"))
    merge_del_xc_max_gap = int_opt("merge-del-xc-gap", 0);
  if (results.count("no-merge-shared-reads") &&
      results["no-merge-shared-reads"].as<bool>())
    merge_shared_reads = false;
  useht = !results["noht"].as<bool>();
  // noref = results["noref"].as<bool>();
  assemble = !(results["noassemble"].as<bool>());
  putative = !(results["noputative"].as<bool>());
  // HPC is on by default; --hpc is still accepted (no-op) for older scripts.
  if (results["no-hpc"].as<bool>()) {
    if (results["hpc"].as<bool>())
      fail("--hpc and --no-hpc are mutually exclusive");
    hpc = false;
  }
  if (results.count("max-length"))
    max_sfs_length = int_opt("max-length", 0);
  if (results.count("hpc-cap"))
    hpc_cap = int_opt("hpc-cap", 1);
  version = results["version"].as<bool>();
  verbose = results["verbose"].as<bool>();
  help = results["help"].as<bool>();

  // Batches are split evenly among the threads.
  if (batch_size < threads)
    fail("--bsize (" + to_string(batch_size) + ") must be at least --threads (" +
         to_string(threads) + ")");
  batch_size = (batch_size / threads) * threads;
}
