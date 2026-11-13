#ifndef CHR_HPP
#define CHR_HPP

#include <cstdint>
#include <fstream>
#include <iomanip>
#include <string>
#include <unordered_map>
#include <vector>

#include <zlib.h>

#include <spdlog/spdlog.h>

#include "config.hpp"
#include "kseq.h"

using namespace std;

extern vector<string> chromosomes;
extern unordered_map<string, char *> chromosome_seqs;

void load_chromosomes(string path);
void destroy_chromosomes();

// Homopolymer-compress an nt6-encoded sequence (seq_nt6_table), capping each
// run of identical codes at `cap` copies (cap=1: full compression). Writes
// `dst` (capacity >= len) and `hpc_to_orig` (length >= len + 1, sentinel
// hpc_to_orig[hpc_len] = len): HPC interval [b, e] maps to original
// [hpc_to_orig[b], hpc_to_orig[e + 1] - 1]. Returns the compressed length.
//
// Example with cap=1 (codes shown as chars for clarity):
//   src         = AAAATTGCC      (len=9)
//   dst         = ATGC           (hpc_len=4)
//   hpc_to_orig = [0, 4, 6, 7, 9]
// Example with cap=2:
//   src         = AAAATTGCC      (len=9)
//   dst         = AATTGCC        (hpc_len=7)
//   hpc_to_orig = [0, 1, 4, 5, 6, 7, 8, 9]
int hpc_compress_nt6(const uint8_t *src, int len, uint8_t *dst,
                     int *hpc_to_orig, int cap = 1);

// Write the homopolymer-compressed (uppercased) FASTA `in_fa` to `out_fa`,
// for the index step. `cap` must match the one used on reads at search time.
// `append` appends instead of truncating, to concatenate several inputs.
void hpc_write_reference_fasta(const string &in_fa, const string &out_fa,
                               int cap = 1, bool append = false);

#endif
