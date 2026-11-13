#ifndef IO_CHECK_HPP
#define IO_CHECK_HPP

// Errors found while a run is under way, possibly in a worker thread: log the
// error and stop at once with exit status 1. _exit() does not run the static
// destructors that other threads may still be using; an output cut short by
// the error is invalid anyway.

#include <cstdio>
#include <cstdlib>
#include <string>
#include <unistd.h>

#include <htslib/sam.h>
#include <spdlog/spdlog.h>
#include <zlib.h>

// True when a read error was recorded on f's BGZF stream (in io_check.cpp:
// htslib/bgzf.h clashes with the kstring_t of kseq.h).
bool bgzf_failed(const samFile *f);

[[noreturn]] inline void fatal_error(const std::string &msg) {
  spdlog::critical("{}", msg);
  spdlog::default_logger()->flush();
  fflush(stderr);
  _exit(EXIT_FAILURE);
}

// sam_read1 / sam_itr_next: -1 is the end of the input, below -1 an error
// (truncated or corrupted file), which a `>= 0` loop would take for the end.
// With bgzf_mt() a read error is returned as -1 too: the BGZF errcode tells.
inline void check_sam_read(int rc, const samFile *f) {
  if (rc < -1 || (rc == -1 && bgzf_failed(f)))
    fatal_error(std::string("error reading ") +
                (f != nullptr && f->fn != nullptr ? f->fn : "a BAM file") +
                ": truncated or corrupted file?");
}

// kseq_read: -1 is the end of the input, -2 a truncated FASTQ record, -3 a
// read error of the stream. A gzip stream cut short reads as a clean end:
// gzerror() on fp tells.
inline void check_kseq_read(int rc, gzFile fp, const std::string &path) {
  if (rc == -2)
    fatal_error("error reading " + path +
                ": truncated record (quality shorter than sequence)");
  int err = Z_OK;
  if (fp != nullptr)
    gzerror(fp, &err);
  if (rc < -2 || (err != Z_OK && err != Z_STREAM_END))
    fatal_error("error reading " + path + ": truncated or corrupted file?");
}

// An output stream after its last write: fails if any write did not succeed
// (e.g. full disk).
template <typename Stream>
inline void check_output_stream(Stream &s, const std::string &what) {
  s.flush();
  if (!s)
    fatal_error("error writing " + what + " (disk full?)");
}

#endif
