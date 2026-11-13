#include <ctime>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

#include <htslib/sam.h>

#include <spdlog/sinks/stdout_color_sinks.h>
#include <spdlog/spdlog.h>

#include "caller.hpp"
#include "config.hpp"
#include "indexer.hpp"
#include "io_check.hpp"
#include "ping_pong.hpp"
#include "smoother.hpp"

using namespace std;

// Input checks run before any work starts, so that a wrong path fails at once
// with a clear message instead of an empty output or a crash hours later.

// A readable file (not a directory). FIFOs and /dev/fd/* are accepted.
static void check_input(const string &path, const string &opt) {
  auto c = Configuration::getInstance();
  struct stat st;
  if (stat(path.c_str(), &st) != 0 || access(path.c_str(), R_OK) != 0)
    c->fail("cannot read " + path + " (--" + opt + ")");
  if (S_ISDIR(st.st_mode))
    c->fail(path + " is a directory (--" + opt + ")");
}

// A SAM/BAM/CRAM file with a header and, if need_index, an index.
static void check_bam(const string &path, const string &opt, bool need_index) {
  auto c = Configuration::getInstance();
  check_input(path, opt);
  samFile *f = hts_open(path.c_str(), "r");
  if (f == nullptr)
    c->fail("cannot open " + path + " as SAM/BAM/CRAM (--" + opt + ")");
  sam_hdr_t *h = sam_hdr_read(f);
  if (h == nullptr) {
    hts_close(f);
    c->fail("cannot read the header of " + path + " (--" + opt + ")");
  }
  if (need_index) {
    hts_idx_t *idx = sam_index_load(f, path.c_str());
    if (idx == nullptr) {
      sam_hdr_destroy(h);
      hts_close(f);
      c->fail(path + " has no index (--" + opt + "): run samtools index");
    }
    hts_idx_destroy(idx);
  }
  sam_hdr_destroy(h);
  hts_close(f);
}

// An output file whose directory exists and is writable.
static void check_output(const string &path, const string &opt) {
  if (path.empty())
    return;
  auto c = Configuration::getInstance();
  const size_t slash = path.find_last_of('/');
  const string dir = slash == string::npos ? "." : (slash == 0 ? "/" : path.substr(0, slash));
  struct stat st;
  if (stat(dir.c_str(), &st) != 0 || !S_ISDIR(st.st_mode))
    c->fail("directory " + dir + " does not exist (--" + opt + ")");
  if (access(dir.c_str(), W_OK) != 0)
    c->fail("cannot write to directory " + dir + " (--" + opt + ")");
}

// Fails naming the required options that were not given.
static void check_required(const vector<pair<string, string>> &opts) {
  string missing;
  for (const auto &o : opts)
    if (o.second.empty())
      missing += " --" + o.first;
  if (!missing.empty())
    Configuration::getInstance()->fail("missing required option(s):" + missing);
}

static int run(int argc, char **argv);

// Any C++ exception that reaches main (e.g. out of memory) ends the run with a
// message and exit status 1 instead of std::terminate and a core dump.
// Exceptions thrown inside OpenMP regions cannot reach this point.
int main(int argc, char **argv) {
  spdlog::set_default_logger(spdlog::stderr_color_st("stderr"));
  try {
    return run(argc, argv);
  } catch (const std::bad_alloc &) {
    spdlog::critical("out of memory");
  } catch (const std::exception &e) {
    spdlog::critical("unexpected error: {}", e.what());
  }
  return EXIT_FAILURE;
}

static int run(int argc, char **argv) {
  time_t t;
  time(&t);

  // Print help if no arguments
  if (argc == 1) {
    cerr << MAIN_USAGE_MESSAGE << endl;
    // c->print_help("");
    exit(EXIT_FAILURE);
  }

  const string sub = argv[1];
  if (sub[0] != '-' && sub != "index" && sub != "smooth" && sub != "search" &&
      sub != "call") {
    spdlog::critical("unknown subcommand '{}'", sub);
    cerr << MAIN_USAGE_MESSAGE << endl;
    exit(EXIT_FAILURE);
  }

  // Run ropebwt3 build if index mode (with optional --hpc preprocessing)
  if (strcmp(argv[1], "index") == 0) {
    int rc = run_index(argc - 1, argv + 1);
    if (rc != 0)
      exit(rc);
  } else {
    // Get configuration and run
    auto c = Configuration::getInstance();
    c->parse(argc, argv);
    if (c->verbose)
      spdlog::set_level(spdlog::level::debug);

    if (c->version) {
      cout << "VESPA " << VESPA_VERSION << endl;
      exit(EXIT_SUCCESS);
    }

    if (c->help) {
      c->print_help(argv[1]);
      exit(EXIT_SUCCESS);
    }

    if (strcmp(argv[1], "call") == 0) {
      check_required({{"reference", c->reference}, {"bam", c->bam}, {"sfs", c->sfs}});
      check_input(c->reference, "reference");
      check_bam(c->bam, "bam", true);
      check_input(c->sfs, "sfs");
      if (!c->normal_contigs_bam.empty())
        check_bam(c->normal_contigs_bam, "normal-contigs-bam", true);
      check_output(c->poa, "poa");
      check_output(c->clusters, "clusters");
      check_output(c->clip_clusters, "clip-clusters");
      check_output(c->call_provenance, "call-provenance");
      auto caller = new Caller();
      caller->run();
    } else if (strcmp(argv[1], "search") == 0) {
      check_required({{"index", c->index}});
      if (c->fastq.empty() == c->bam.empty())
        c->fail("give exactly one of --fastx and --bam");
      check_input(c->index, "index");
      if (!c->bam.empty())
        check_bam(c->bam, "bam", false);
      else
        check_input(c->fastq, "fastx");
      auto pingpong = new PingPong();
      pingpong->search();
      // } else if (strcmp(argv[1], "assemble") == 0) {
      //   auto assembler = new Assembler();
      //   assembler->run();
    } else if (strcmp(argv[1], "smooth") == 0) {
      check_required({{"reference", c->reference}, {"bam", c->bam}});
      check_input(c->reference, "reference");
      check_bam(c->bam, "bam", true);
      Smoother().run();
    } else {
      c->fail("missing subcommand");
    }
  }
  // VCF and SFS go to stdout: a failed write (e.g. full disk) must not end
  // with "All done!" and exit status 0.
  check_output_stream(cout, "the output to stdout");
  time_t s;
  time(&s);
  spdlog::info("All done! Runtime: {} seconds", s - t);

  return 0;
}
