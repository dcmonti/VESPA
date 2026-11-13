#include "caller.hpp"

#include <cctype>
#include <cstdlib>
#include <string>

// Defined with the BND pairing, below Caller::run().
static size_t drop_vetoed_mates(vector<SV> &records, const vector<SV> &vetoed);

// Count primary tumour reads that represent a deletion [s, s+len] as a single
// CIGAR D op reciprocally overlapping the interval by >= 0.5. These "through"
// reads are minimap2's non-clipped representation of a < ~15 kbp deletion and
// are disjoint from the split (clipped) reads of the same event (Mode B).
uint Caller::count_through_del_reads(samFile *bam, hts_idx_t *idx,
                                     bam_hdr_t *hdr, const string &chrom, uint s,
                                     uint len) {
  int tid = bam_name2id(hdr, chrom.c_str());
  if (tid < 0)
    return 0;
  const long ds_sv = (long)s, de_sv = (long)s + (long)len;
  hts_itr_t *it = sam_itr_queryi(idx, tid, (int)s, (int)(s + len));
  if (!it)
    return 0;
  bam1_t *aln = bam_init1();
  uint count = 0;
  while (sam_itr_next(bam, it, aln) >= 0) {
    if (aln->core.flag &
        (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP))
      continue;
    if (aln->core.qual < config->min_mapq)
      continue;
    const uint32_t *cig = bam_get_cigar(aln);
    long ref = aln->core.pos;
    bool hit = false;
    for (uint k = 0; k < aln->core.n_cigar && !hit; k++) {
      const int op = bam_cigar_op(cig[k]);
      const int ol = bam_cigar_oplen(cig[k]);
      if (op == BAM_CDEL) {
        const long ds = ref, de = ref + ol;
        const long ov = min(de_sv, de) - max(ds_sv, ds);
        const long un = max(de_sv, de) - min(ds_sv, ds);
        if (ov > 0 && un > 0 && (double)ov / (double)un >= 0.5)
          hit = true;
      }
      if (bam_cigar_type(op) & 2)
        ref += ol; // op consumes reference
    }
    if (hit)
      ++count;
  }
  bam_destroy1(aln);
  hts_itr_destroy(it);
  return count;
}

// Tolerance, in bp, when matching an SA entry back to the candidate breakend.
// The clip cluster key and an SA start differ by the usual aligner jitter plus
// whatever the cluster radius folded in; 500 is well inside the distance to any
// unrelated junction.
static const int PARTNER_SA_TOL = 500;
// Templated-insertion reclassification (see the block in Caller::run).
// MIN_DEL_LEN: below this a "deletion" is too short for the replaced-segment
//   reasoning to mean anything.
// MIN_READS: a true fragment can be carried by as few as 2 reads out of more
//   than a hundred, while deletions with any unexplained cross-contig group at
//   all are rare. 2 relies on that cleanliness and should be re-measured on
//   samples of a different kind.
// MAX_FRAG_RATIO: the fragment must be at least this many times shorter than
//   the deletion it sits in.
static const uint TEMPL_MIN_DEL_LEN = 200;
static const uint TEMPL_MIN_READS = 2;
static const uint TEMPL_MAX_FRAG_RATIO = 4;
// Padding around the partner segment when fetching reads: a supplementary that
// covers the fragment may start slightly before it.
static const int PARTNER_PAD = 300;

// Reference span an SA CIGAR matches: the fragment length. Only M/D/N consume
// reference; S/H/I do not.
static uint sa_cigar_ref_span(const char *cig, const char *end) {
  uint span = 0, num = 0;
  for (const char *q = cig; q < end && *q; ++q) {
    if (*q >= '0' && *q <= '9') {
      num = num * 10 + (uint)(*q - '0');
    } else {
      if (*q == 'M' || *q == 'D' || *q == 'N' || *q == '=' || *q == 'X')
        span += num;
      num = 0;
    }
  }
  return span;
}

// Cross-contig SA groups at a called deletion's breakpoints. Both breakpoints
// are scanned because the two ends of a templated fragment attach one to each,
// and a read crossing either junction reports the same SA segment.
//
// Tolerance is deliberately tight (PARTNER_SA_TOL/5): two DISTINCT templated
// insertions a few kb apart (5-30 kb) are a real configuration, and a long
// read crossing both reports both fragments. Grouping them together would merge two
// separate events.
vector<Caller::SAFragment>
Caller::collect_sa_fragments(samFile *bam, hts_idx_t *idx, bam_hdr_t *hdr,
                             const string &chrom, uint s, uint e) {
  vector<SAFragment> out;
  int tid = bam_name2id(hdr, chrom.c_str());
  if (tid < 0)
    return out;
  const int tol = PARTNER_SA_TOL / 5;
  // (contig, bucketed pos, strand relative to the record) -> distinct read
  // names, and the modal block key -> (distinct read names, (block length,
  // REAL position))
  map<tuple<string, uint, bool>, pair<set<string>, pair<uint, uint>>> groups;
  bam1_t *aln = bam_init1();
  const uint bp[2] = {s, e};
  for (int side = 0; side < 2; ++side) {
    const int beg = (int)bp[side] > PARTNER_PAD ? (int)bp[side] - PARTNER_PAD : 0;
    hts_itr_t *it =
        sam_itr_queryi(idx, tid, beg, (int)bp[side] + PARTNER_PAD);
    if (!it)
      continue;
    while (sam_itr_next(bam, it, aln) >= 0) {
      if (aln->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FDUP))
        continue;
      if (aln->core.qual < config->min_mapq)
        continue;
      uint8_t *sa = bam_aux_get(aln, "SA");
      if (!sa)
        continue;
      const char *sz = bam_aux2Z(sa);
      if (!sz)
        continue;
      const char *qname = bam_get_qname(aln);
      const char *q = sz;
      while (*q) {
        // rname,pos,strand,CIGAR,mapQ,NM;
        const char *c1 = strchr(q, ',');
        if (!c1)
          break;
        const string rname(q, c1 - q);
        const char *c2 = strchr(c1 + 1, ',');
        if (!c2)
          break;
        const long pos = atol(c1 + 1);
        const char *c3 = strchr(c2 + 1, ',');
        if (!c3)
          break;
        const bool rev = (*(c2 + 1) == '-');
        const char *c4 = strchr(c3 + 1, ',');
        const char *semi = strchr(c3 + 1, ';');
        if (!c4 || !semi)
          break;
        if (rname != chrom && pos > 0) {
          const uint span = sa_cigar_ref_span(c3 + 1, c4);
          // The bucket is ONLY for grouping: the reported position must be
          // the real one, otherwise the mate comes out shifted by half a
          // bucket and the emitted geometry is not the one in the reads.
          //
          // Strand RELATIVE to this record, not the SA's absolute one: the same
          // fragment carried by reads of both orientations reports opposite SA
          // strands, and keying on the absolute one split it into two groups
          // that tripped the abstention (e.g. 2+2 reads).
          // It is also what the consumer means: f.reverse = inverted with
          // respect to the host, same_strand = !f.reverse.
          const bool flip = rev != ((aln->core.flag & BAM_FREVERSE) != 0);
          auto key = make_tuple(rname, (uint)(pos / tol) * (uint)tol, flip);
          auto &g = groups[key];
          g.first.insert(qname);
          if (g.second.first == 0) {
            g.second.first = span;
            g.second.second = (uint)pos;
          }
        }
        q = semi + 1;
      }
    }
    hts_itr_destroy(it);
  }
  bam_destroy1(aln);
  for (const auto &kv : groups) {
    SAFragment f;
    f.chrom = get<0>(kv.first);
    f.reverse = get<2>(kv.first);
    f.block = kv.second.second.first;
    f.pos = kv.second.second.second;
    f.nreads = (uint)kv.second.first.size();
    out.push_back(f);
  }
  return out;
}

uint Caller::count_partner_sa_reads(samFile *bam, hts_idx_t *idx,
                                    bam_hdr_t *hdr, const string &sa_chrom,
                                    uint sa_pos, uint sa_ref_len,
                                    const string &back_chrom, uint back_pos,
                                    const unordered_set<string> &exclude) {
  int tid = bam_name2id(hdr, sa_chrom.c_str());
  if (tid < 0)
    return 0;
  const int beg = (int)sa_pos > PARTNER_PAD ? (int)sa_pos - PARTNER_PAD : 0;
  const int end = (int)sa_pos + (int)sa_ref_len + PARTNER_PAD;
  hts_itr_t *it = sam_itr_queryi(idx, tid, beg, end);
  if (!it)
    return 0;
  bam1_t *aln = bam_init1();
  // Dedup by name: one read can have several records over the partner segment
  // (primary plus supplementaries) and must count once.
  unordered_set<string> seen;
  while (sam_itr_next(bam, it, aln) >= 0) {
    if (aln->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FDUP))
      continue;
    // SUPPLEMENTARY is deliberately NOT skipped: those are exactly the records
    // this rescue exists to find.
    if (aln->core.qual < config->min_mapq)
      continue;
    const char *qname = bam_get_qname(aln);
    if (exclude.count(qname) || seen.count(qname))
      continue;
    uint8_t *sa = bam_aux_get(aln, "SA");
    if (!sa)
      continue;
    const char *sz = bam_aux2Z(sa);
    if (!sz)
      continue;
    // SA:Z: is rname,pos,strand,CIGAR,mapQ,NM; ... — only rname and pos matter.
    bool hit = false;
    const char *q = sz;
    while (*q && !hit) {
      const char *comma = strchr(q, ',');
      if (!comma)
        break;
      const string rname(q, comma - q);
      const long pos = atol(comma + 1);
      if (rname == back_chrom && labs(pos - (long)back_pos) <= PARTNER_SA_TOL)
        hit = true;
      const char *semi = strchr(comma, ';');
      if (!semi)
        break;
      q = semi + 1;
    }
    if (hit)
      seen.insert(qname);
  }
  uint count = (uint)seen.size();
  bam_destroy1(aln);
  hts_itr_destroy(it);
  return count;
}

// Comma-separated read names of `src` appended to `dst`, skipping the ones
// already there. dst keeps its order and src's new names follow in src's order,
// so the result is a function of the two inputs only.
static void union_names(string &dst, const string &src) {
  unordered_set<string> have;
  size_t b = 0;
  while (b < dst.size()) {
    size_t e = dst.find(',', b);
    if (e == string::npos)
      e = dst.size();
    if (e > b)
      have.insert(dst.substr(b, e - b));
    b = e + 1;
  }
  b = 0;
  while (b < src.size()) {
    size_t e = src.find(',', b);
    if (e == string::npos)
      e = src.size();
    if (e > b) {
      string n = src.substr(b, e - b);
      if (have.insert(n).second) {
        if (!dst.empty())
          dst += ",";
        dst += n;
      }
    }
    b = e + 1;
  }
}

static size_t count_names(const string &names);

// `names` (reads of a chain junction group) join sv's supporting
// reads (READS and SA_READS, as a chain BND lists them). WEIGHT grows by the
// number of those reads NOT already supporting sv, so a read is counted once.
// Returns that number.
static uint add_chain_support(SV &sv, const vector<string> &names) {
  string joined;
  for (const string &n : names)
    if (!n.empty())
      joined += (joined.empty() ? "" : ",") + n;
  string all = sv.reads;
  union_names(all, sv.sa_reads);
  const size_t before = count_names(all);
  union_names(all, joined);
  const uint n_new = (uint)(count_names(all) - before);
  union_names(sv.reads, joined);
  union_names(sv.sa_reads, joined);
  sv.w += n_new;
  return n_new;
}

// The reads of `d` (READS and SA_READS) join sv's, each list into its own.
// WEIGHT grows by the reads NOT already supporting sv, so a read is counted
// once. Returns that number.
static uint add_record_support(SV &sv, const SV &d) {
  string all = sv.reads;
  union_names(all, sv.sa_reads);
  const size_t before = count_names(all);
  union_names(all, d.reads);
  union_names(all, d.sa_reads);
  const uint n_new = (uint)(count_names(all) - before);
  union_names(sv.reads, d.reads);
  union_names(sv.sa_reads, d.sa_reads);
  sv.w += n_new;
  return n_new;
}

static size_t count_names(const string &names) {
  unordered_set<string> u;
  size_t b = 0;
  while (b < names.size()) {
    size_t e = names.find(',', b);
    if (e == string::npos)
      e = names.size();
    if (e > b)
      u.insert(names.substr(b, e - b));
    b = e + 1;
  }
  return u.size();
}

// TOTAL order on calls. SV::operator< compares (chrom, s) only, so every
// same-position call was a tie and std::sort arranged the ties according to the
// input permutation -- which is the per-thread concatenation below, i.e. a
// function of --threads. Two consumers read that arrangement: clean_dups(),
// which only ever compares a call with its IMMEDIATE predecessor, and
// filter_sv_chains(), which walks neighbours.
//
// Ordering on (refall, altall) before the rest is what clean_dups() needs: it
// matches on (chrom, s, refall, altall), so under this order true duplicates
// are adjacent BY CONSTRUCTION. Previously they were removed only when chance
// happened to place them next to each other, so clean_dups() was also missing
// duplicates, not just behaving non-reproducibly.
static bool sv_total_order(const SV &a, const SV &b) {
  if (a.chrom != b.chrom)
    return a.chrom < b.chrom;
  if (a.s != b.s)
    return a.s < b.s;
  if (a.refall != b.refall)
    return a.refall < b.refall;
  if (a.altall != b.altall)
    return a.altall < b.altall;
  if (a.type != b.type)
    return a.type < b.type;
  if (a.l != b.l)
    return a.l < b.l;
  if (a.e != b.e)
    return a.e < b.e;
  // Beyond this point the two records describe the SAME event, called from two
  // different haplotype subclusters of the same cluster: same geometry, same
  // alleles, different supporting reads. clean_dups() keeps whichever comes
  // first, so without a tie-break here the survivor was still chosen by the
  // arrangement of the input, and the kept record (e.g. WEIGHT=22 from H1 or
  // WEIGHT=7 from H2) changed with --threads.
  //
  // WEIGHT DESCENDING is therefore not just a tie-break, it is a choice: of two
  // records for one event, keep the better-supported one. `reads` (the list of
  // supporting read names) closes the order for good, since two genuinely
  // distinct subclusters cannot share it.
  //
  // The choice is not "keep one" in full: clean_dups() merges the duplicates
  // into the first record, whose reads become the union of theirs. The order
  // decides which record's other fields survive.
  if (a.w != b.w)
    return a.w > b.w;
  if (a.cov != b.cov)
    return a.cov > b.cov;
  if (a.cov1 != b.cov1)
    return a.cov1 > b.cov1;
  if (a.cov2 != b.cov2)
    return a.cov2 > b.cov2;
  if (a.gt != b.gt)
    return a.gt < b.gt;
  return a.reads < b.reads;
}

void Caller::run() {
  config = Configuration::getInstance();

  // load reference genome and SFS
  load_chromosomes(config->reference);
  for (const auto &c : chromosome_seqs)
    chrom_len[c.first] = c.second == nullptr ? 0 : (long)strlen(c.second);

  SFSData sfs_data = parse_sfsfile(config->sfs);
  SFSs = sfs_data.sfss;
  // SFS from FASTA have forward-strand coordinates that need inversion for
  // reverse reads. SFS from BAM are already in the right orientation.
  // UNKNOWN (legacy files without header) are treated as FASTA for backward
  // compatibility.
  bool sfs_from_fasta = (sfs_data.source != SFSSource::BAM);

  Clusterer C = Clusterer(&SFSs, sfs_from_fasta);
  C.run();

  spdlog::info("Calling SVs from {} clusters..", C.clusters.size());

  if (!config->normal_contigs_bam.empty()) {
    spdlog::info("Germline filter enabled: loading normal contigs from {}",
                 config->normal_contigs_bam);
    _p_normal_bam = new samFile *[config->threads];
    _p_normal_idx = new hts_idx_t *[config->threads];
    _p_normal_hdr = new bam_hdr_t *[config->threads];
    for (int i = 0; i < config->threads; i++) {
      _p_normal_bam[i] =
          hts_open(config->normal_contigs_bam.c_str(), "r");
      _p_normal_idx[i] = sam_index_load(_p_normal_bam[i],
                                         config->normal_contigs_bam.c_str());
      _p_normal_hdr[i] = sam_hdr_read(_p_normal_bam[i]);
    }
  } else {
    // Every germline knob (min-ro, min-reads, max-reads, diff, realign) reads
    // the normal BAM, so without --normal-contigs-bam the whole filter is a
    // no-op. Say so: passing the flags and silently not filtering is worse than
    // not passing them at all.
    spdlog::warn("No --normal-contigs-bam: the germline filter is DISABLED and "
                 "every --germline-* flag is ignored. All calls are reported as "
                 "somatic.");
  }

  _p_svs.resize(config->threads);
  _p_alignments.resize(config->threads);
  _p_germline_regions.resize(config->threads);
  _p_prov.assign(config->threads, {});
  pcall(C.clusters);

  // NOTE: the normal-contigs BAM is kept open here; it is also used by the
  // germline filter on the clipped-SFS calls below, and freed afterwards.
  for (int i = 0; i < config->threads; i++) {
    // Append, don't prepend: prepending reversed the thread order and shifted
    // the whole vector on every block.
    svs.insert(svs.end(), _p_svs[i].begin(), _p_svs[i].end());
    alignments.insert(alignments.end(), _p_alignments[i].begin(),
                      _p_alignments[i].end());
  }
  if (!tandem_shifts.empty()) {
    sort(tandem_shifts.begin(), tandem_shifts.end());
    spdlog::info("[TANDEM_INS] {} POA insertions were tandem copies: {} written "
                 "as DUP, {} as INS (repeat expansion); shift median {} bp, "
                 "max {} bp",
                 tandem_shifts.size(), n_tandem_dup, n_tandem_ins,
                 tandem_shifts[tandem_shifts.size() / 2], tandem_shifts.back());
  }
  sort(svs.begin(), svs.end(), sv_total_order);
  clean_dups();
  spdlog::info("{} SVs before chain filtering.", svs.size());
  // Secondary sort by |svlen|, so that same-position calls are adjacent by
  // length for the chain filter. Now expressed as a real strict weak ordering:
  // the previous comparator returned false whenever chrom or s differed, which
  // makes incomparability non-transitive (a<c can hold while a~b and b~c) and
  // is undefined behaviour for stable_sort. The vector is already in (chrom, s)
  // order here, so the outcome is the intended one either way -- but defined.
  stable_sort(svs.begin(), svs.end(), [](const SV &a, const SV &b) {
    if (a.chrom != b.chrom) return a.chrom < b.chrom;
    if (a.s != b.s) return a.s < b.s;
    return abs(a.l) < abs(b.l);
  });
  filter_sv_chains();
  sort(svs.begin(), svs.end(), sv_total_order);
  // Needs the sort (it walks neighbours) and must precede the stats, so that a
  // merged record is measured over its full span.
  merge_fragmented_dels(svs);
  // The POA output is DEFERRED to after the clipped section when --clipped is on.
  // Reason: the templated-insertion reclassification has to remove a POA
  // deletion from the output, and the guard that makes it safe needs the clipped
  // breakends (the fragment to ignore is the one already explained by one). The
  // two call sets are appended to stdout in two phases, so once write_vcf() has
  // run the deletion is out and cannot be recalled. Order of the output is
  // unchanged: POA records still precede the clipped ones.
  if (!config->clipped) {
    spdlog::info("Writing {} SVs.", svs.size());
    collect_call_stats(svs);
    apply_gates(svs);
    apply_min_vaf(svs);
    write_vcf();
  }

  if (config->poa.compare("") != 0) {
    spdlog::info("Writing POA alignments to {}..", config->poa);
    write_sam();
  }

  if (config->clipped) {
    spdlog::warn(
        "Calling imprecise SVs from clipped alignments is experimental");
    // Per-chromosome interval trees: ensures clips on chrom A cannot be
    // filtered/paired against SVs on chrom B that share a coordinate.
    unordered_map<string, interval_tree_t<int>> vartrees;
    // calltrees carries the POA calls alone. vartrees keeps holding both (the
    // exclusion is unchanged); the split exists so the filter can say whether a
    // dropped clip sat next to a CALL -- whose reads support an event we report
    // and are being discarded rather than pooled -- or next to a germline
    // region, where dropping is right. Merged in one tree the two are
    // indistinguishable, and germline regions outnumber calls ~15 to 1.
    unordered_map<string, interval_tree_t<int>> calltrees;
    for (const auto &sv : svs) {
      // An insertion consumes no reference, so sv.e == sv.s and the window is
      // only +-1000 around POS. The SAME event reported as a tandem duplication
      // puts its second breakpoint SVLEN away: above ~1 kb that falls outside,
      // the clip survives the exclusion, and the event is emitted twice. The two
      // records share NO supporting read, because the calling paths partition
      // them: a read either spans the insertion as a CIGAR I or is split at the
      // breakpoint, never both, so neither record looks anomalous on its own.
      // Padding by the insertion length covers the second breakpoint too.
      const int pad = (sv.type == "INS") ? abs(sv.l) : 0;
      vartrees[sv.chrom].insert({sv.s - 1000, sv.e + pad + 1000});
      calltrees[sv.chrom].insert({sv.s - 1000, sv.e + pad + 1000});
    }
    // Also exclude clips near germline-filtered events: these can produce
    // imprecise FP calls (e.g. reads soft-clipped at a germline insertion
    // boundary get paired as a spurious somatic INS or DEL).
    for (int i = 0; i < config->threads; i++)
      for (const auto &r : _p_germline_regions[i])
        vartrees[std::get<0>(r)].insert(
            {std::get<1>(r) - 1000, std::get<2>(r) + 1000});
    vector<SV> clipped_svs;
    Clipper clipper(C.clips);
    clipper.call(config->threads, vartrees, calltrees);
    for (const auto &rows : clipper._p_eval)
      _prov.insert(_prov.end(), rows.begin(), rows.end());
    // Clips dropped next to a POA call ("donors") are often the split reads of
    // that very event: a read either crosses a breakpoint in one alignment
    // (POA evidence) or is split there (clip evidence). A donor record of the
    // same type whose two ends match the call's two ends within DUP_TOL (and,
    // for an insertion, whose length matches within min_ratio) gives the call
    // its reads: union, WEIGHT grows by the reads not already supporting it.
    // Every matching donor contributes, so the result does not depend on the
    // order of either list.
    {
      const long DUP_TOL = 200; // as the chain-junction duplicate check
      vector<SV> donors;
      for (const auto &v : clipper._p_donor)
        donors.insert(donors.end(), v.begin(), v.end());
      sort(donors.begin(), donors.end(), sv_total_order);
      // donors by (chrom, s), for a window lookup per call
      vector<size_t> order(donors.size());
      for (size_t i = 0; i < order.size(); ++i)
        order[i] = i;
      sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        if (donors[a].chrom != donors[b].chrom)
          return donors[a].chrom < donors[b].chrom;
        if (donors[a].s != donors[b].s)
          return donors[a].s < donors[b].s;
        return a < b;
      });
      size_t n_calls = 0, n_reads = 0;
      for (SV &sv : svs) {
        auto lo = lower_bound(order.begin(), order.end(), sv,
                              [&](size_t i, const SV &k) {
                                const SV &d = donors[i];
                                return d.chrom != k.chrom
                                           ? d.chrom < k.chrom
                                           : (long)d.s < (long)k.s - DUP_TOL;
                              });
        uint added = 0;
        for (auto it = lo; it != order.end(); ++it) {
          const SV &d = donors[*it];
          if (d.chrom != sv.chrom || (long)d.s > (long)sv.s + DUP_TOL)
            break;
          if (d.type != sv.type || labs((long)d.e - (long)sv.e) > DUP_TOL)
            continue;
          if (sv.type == "INS") {
            const double a = abs(d.l), b = abs(sv.l);
            if (a <= 0 || b <= 0 || min(a, b) / max(a, b) < config->min_ratio)
              continue;
          }
          added += add_record_support(sv, d);
        }
        if (added > 0) {
          ++n_calls;
          n_reads += added;
          spdlog::debug("[CLIP_DONORS][POA] {} +{} reads -> w={}", sv.idx,
                        added, sv.w);
        }
      }
      spdlog::info("[CLIP_DONORS] {} donor records; {} POA calls took {} reads "
                   "from donors of the same event",
                   donors.size(), n_calls, n_reads);
    }
    int s = 0;
    for (int i = 0; i < config->threads; i++) {
      s += clipper._p_svs[i].size();
      clipped_svs.insert(clipped_svs.begin(), clipper._p_svs[i].begin(),
                         clipper._p_svs[i].end());
    }
    spdlog::info("Predicted {} SVs from clipped alignments", s);
    // Mode B: cross-path rescue. A deletion shorter than ~15 kbp is split by
    // minimap2 between clips (SA) and through-reads (a single D op); the clip
    // pooling sees only the clips. Add the read-disjoint through-reads counted
    // directly on the tumour BAM so a fragmented event can still clear the gate.
    if (!clipper.prov_dels.empty() && !config->bam.empty()) {
      samFile *bam = hts_open(config->bam.c_str(), "r");
      hts_idx_t *idx = bam ? sam_index_load(bam, config->bam.c_str()) : nullptr;
      bam_hdr_t *hdr = bam ? sam_hdr_read(bam) : nullptr;
      if (bam && idx && hdr) {
        uint rescued = 0, germline = 0;
        for (const ClipDelCand &pc : clipper.prov_dels) {
          uint n_through =
              count_through_del_reads(bam, idx, hdr, pc.chrom, pc.s, pc.len);
          if (!config->call_provenance.empty())
            _prov.push_back("EVAL\tdel_through\t" + pc.prov.substr(1) + "\t" +
                            to_string(pc.clip_w) + "\t" +
                            to_string(pc.clip_w + n_through) + "\t" +
                            (pc.clip_w + n_through >= config->min_cluster_weight ? "1" : "0"));
          if (pc.clip_w + n_through < config->min_cluster_weight)
            continue;
          // Germline veto. A deletion also spanned by through-reads in the
          // normal contigs is germline. The SA-based clipped germline filter
          // (is_germline_breakend) is blind to it — through-reads carry no
          // split — so check the normal's CIGAR D ops the same way we counted
          // the tumour's. Uses the already-open normal-contigs handles.
          if (_p_normal_bam &&
              count_through_del_reads(_p_normal_bam[0], _p_normal_idx[0],
                                      _p_normal_hdr[0], pc.chrom, pc.s,
                                      pc.len) >= (uint)config->germline_min_reads) {
            ++germline;
            spdlog::debug("[CLIP_MODEB][GERMLINE] {}:{} len={} skipped",
                          pc.chrom, pc.s, pc.len);
            continue;
          }
          string refbase(chromosome_seqs[pc.chrom] + pc.s, 1);
          SV sv("DEL", pc.chrom, pc.s, refbase, "<DEL>", pc.clip_w + n_through, 0,
                0, 0, true, pc.len);
          sv.add_reads(pc.names);
          sv.prov = "del_through" + pc.prov + "|w=" + to_string(pc.clip_w + n_through);
          clipped_svs.push_back(sv);
          ++rescued;
          spdlog::debug("[CLIP_MODEB] {}:{} len={} clip_w={} through={} -> w={}",
                        pc.chrom, pc.s, pc.len, pc.clip_w, n_through,
                        pc.clip_w + n_through);
        }
        spdlog::info("[CLIP_MODEB] {}/{} sub-threshold clipped DELs rescued "
                     "({} vetoed as germline)",
                     rescued, clipper.prov_dels.size(), germline);
      } else {
        spdlog::warn(
            "[CLIP_MODEB] could not open tumour BAM {}; skipping rescue",
            config->bam);
      }
      if (hdr) bam_hdr_destroy(hdr);
      if (idx) hts_idx_destroy(idx);
      if (bam) hts_close(bam);
    }

    // Sub-threshold BND rescue. A breakend whose clip weight misses the gate can
    // still be crossed by reads that reach the locus as a HARD-CLIPPED
    // SUPPLEMENTARY: those never become a Clip, so the clip weight
    // systematically undercounts the junction. They are visible on the PARTNER
    // locus, where the same reads carry an SA pointing back here, so that is
    // where we count them. Read-disjoint from the cluster by construction
    // (`exclude`), so the sum is honest evidence and not a relaxed threshold.
    //
    // This is the only way to reach this class of event: a short inserted
    // fragment is always a supplementary and never a primary with soft clips, so
    // it yields no clip cluster for the reciprocal BND pooling to pool with.
    if (!clipper.prov_bnds.empty() && !config->bam.empty()) {
      samFile *bam = hts_open(config->bam.c_str(), "r");
      hts_idx_t *idx = bam ? sam_index_load(bam, config->bam.c_str()) : nullptr;
      bam_hdr_t *hdr = bam ? sam_hdr_read(bam) : nullptr;
      if (bam && idx && hdr) {
        uint rescued = 0, germline = 0;
        for (const ClipBndCand &bc : clipper.prov_bnds) {
          unordered_set<string> excl(bc.sa_names.begin(), bc.sa_names.end());
          uint n_sup = count_partner_sa_reads(bam, idx, hdr, bc.sa_chrom,
                                              bc.sa_pos, bc.sa_ref_len,
                                              bc.chrom, bc.p, excl);
          if (!config->call_provenance.empty())
            _prov.push_back("EVAL\tbnd_rescue\t" + bc.prov.substr(1) + "\t" +
                            to_string(bc.clip_w) + "\t" +
                            to_string(bc.clip_w + n_sup) + "\t" +
                            (bc.clip_w + n_sup >= config->min_cluster_weight ? "1" : "0"));
          if (bc.clip_w + n_sup < config->min_cluster_weight)
            continue;
          // Germline veto, as in Mode B: the same junction supported in the
          // normal is germline. Counted the same way, on the normal's handles.
          if (_p_normal_bam &&
              count_partner_sa_reads(_p_normal_bam[0], _p_normal_idx[0],
                                     _p_normal_hdr[0], bc.sa_chrom, bc.sa_pos,
                                     bc.sa_ref_len, bc.chrom, bc.p, excl) >=
                  (uint)config->germline_min_reads) {
            ++germline;
            spdlog::debug("[CLIP_BNDRESCUE][GERMLINE] {}:{} -> {}:{} skipped",
                          bc.chrom, bc.p, bc.sa_chrom, bc.sa_pos);
            continue;
          }
          SV sv("BND", bc.chrom, bc.pos, bc.refbase, bc.alt,
                bc.clip_w + n_sup, 0, 0, 0, true, 0);
          // Same junction detail a directly emitted BND now carries. Done here
          // rather than in Clipper because the SV only exists once the rescue
          // has decided the weight.
          if (bc.dq > 0) {
            sv.ins_len = bc.dq;
            sv.ins_seq = bc.ins_seq;
          } else if (bc.dq < 0) {
            sv.hom_len = -bc.dq;
          }
          sv.add_reads(bc.names);
          sv.add_sa_reads(bc.sa_names);
          sv.prov = "bnd_rescue" + bc.prov + "|w=" + to_string(bc.clip_w + n_sup);
          clipped_svs.push_back(sv);
          ++rescued;
          spdlog::debug("[CLIP_BNDRESCUE] {}:{} -> {}:{} clip_w={} supp={} -> w={}",
                        bc.chrom, bc.p, bc.sa_chrom, bc.sa_pos, bc.clip_w,
                        n_sup, bc.clip_w + n_sup);
        }
        spdlog::info("[CLIP_BNDRESCUE] {}/{} sub-threshold clipped BNDs rescued "
                     "({} vetoed as germline)",
                     rescued, clipper.prov_bnds.size(), germline);
      } else {
        spdlog::warn("[CLIP_BNDRESCUE] could not open tumour BAM {}; skipping",
                     config->bam);
      }
      if (hdr) bam_hdr_destroy(hdr);
      if (idx) hts_idx_destroy(idx);
      if (bam) hts_close(bam);
    }
    // Junctions between two supplementary segments (see ChainJunction), which
    // no clip can represent. Aggregated per breakend pair, gated on the number
    // of distinct reads, and emitted as ONE breakend: pair_bnd_mates() builds
    // the mate, or pairs it with the record of the other side if one exists.
    // The BED/N exclusion and the germline check below apply as to every
    // clipped call.
    //
    // A junction already represented by a call is skipped: most such
    // junctions above the gate are events called from their other side,
    // several of them as INV/DEL/DUP, where a BND would be a second record for
    // the same event.
    if (!C.chain_junctions.empty()) {
      const uint TOL = 50;       // breakend aggregation, as the SA vote key
      const long DUP_TOL = 200;  // same event as an existing call
      struct Agg {
        string ca, cb;
        bool a_left, b_left;
        uint pa0, pb0;
        vector<uint> pas, pbs;
        vector<string> names;
      };
      vector<Agg> aggs;
      for (const ChainJunction &j : C.chain_junctions) {
        Agg *hit = nullptr;
        // Input is sorted by (ca, a_left, cb, b_left, pa, pb): candidates for a
        // junction are at the tail, so scan backwards and stop at another key.
        for (size_t k = aggs.size(); k-- > 0;) {
          Agg &g = aggs[k];
          if (g.ca != j.ca || g.a_left != j.a_left || g.cb != j.cb ||
              g.b_left != j.b_left)
            break;
          if (j.pa > g.pa0 + TOL)
            break;
          if ((uint)abs((long)j.pb - (long)g.pb0) <= TOL) {
            hit = &g;
            break;
          }
        }
        if (!hit) {
          aggs.push_back({j.ca, j.cb, j.a_left, j.b_left, j.pa, j.pb, {}, {}, {}});
          hit = &aggs.back();
        }
        hit->pas.push_back(j.pa);
        hit->pbs.push_back(j.pb);
        hit->names.push_back(j.name);
      }
      auto ends_of = [&](const SV &sv, vector<pair<string, long>> &out) {
        out.clear();
        out.push_back({sv.chrom, (long)sv.s});
        if (sv.type == "BND") {
          string mc;
          long mp;
          if (bnd_mate(sv, mc, mp))
            out.push_back({mc, mp});
        } else {
          out.push_back({sv.chrom, (long)sv.e});
        }
      };
      auto near = [&](const vector<pair<string, long>> &ends, const string &c,
                      long p) {
        for (const auto &e : ends)
          if (e.first == c && labs(e.second - p) <= DUP_TOL)
            return true;
        return false;
      };
      uint emitted = 0, dup = 0, low = 0;
      vector<SV> chain_svs;
      vector<pair<string, long>> ends;
      // A chain group that matches records already there (POA
      // calls, clipped calls, and the clipper's sub-threshold candidates) adds
      // its reads to EVERY one of them, before and whatever the group's own
      // gate: a junction seen through chain reads and through clips is one
      // event, and its support is the union. The sub-threshold candidates that
      // clear the gate with those reads are promoted after the loop. The match
      // rule is the one of the old duplicate check (both ends within DUP_TOL).
      vector<SV> sub_svs;
      vector<uint> sub_eff;
      // Ends of every record, sorted by (chrom, pos): the lookup must not scan
      // all records for each of the ~2,000 groups (tens of thousands of
      // sub-threshold candidates).
      struct EndRef {
        string chrom;
        long pos;
        int set; // 0 svs, 1 clipped_svs, 2 sub_svs
        size_t idx;
      };
      vector<EndRef> end_index;
      for (int t = 0; t < config->threads; ++t)
        for (const ClipSubCand &c : clipper._p_sub[t]) {
          sub_svs.push_back(c.sv);
          sub_eff.push_back(c.eff_w);
        }
      const vector<SV> *sets[3] = {&svs, &clipped_svs, &sub_svs};
      for (int k = 0; k < 3; ++k)
        for (size_t i = 0; i < sets[k]->size(); ++i) {
          ends_of((*sets[k])[i], ends);
          for (const auto &e : ends)
            end_index.push_back({e.first, e.second, k, i});
        }
      sort(end_index.begin(), end_index.end(),
           [](const EndRef &a, const EndRef &b) {
             if (a.chrom != b.chrom)
               return a.chrom < b.chrom;
             if (a.pos != b.pos)
               return a.pos < b.pos;
             if (a.set != b.set)
               return a.set < b.set;
             return a.idx < b.idx;
           });
      auto record = [&](int set, size_t idx) -> SV & {
        return set == 0 ? svs[idx] : set == 1 ? clipped_svs[idx] : sub_svs[idx];
      };
      uint added_reads = 0, matched_groups = 0;
      for (Agg &g : aggs) {
        sort(g.names.begin(), g.names.end());
        g.names.erase(unique(g.names.begin(), g.names.end()), g.names.end());
        string jsrc;
        if (!config->call_provenance.empty()) {
          vector<uint> sa = g.pas, sb = g.pbs;
          sort(sa.begin(), sa.end());
          sort(sb.begin(), sb.end());
          jsrc = "J:" + g.ca + ":" + to_string(sa[sa.size() / 2]) + ":" +
                 (g.a_left ? "L" : "R") + ">" + g.cb + ":" +
                 to_string(sb[sb.size() / 2]);
          _prov.push_back("EVAL\tchain_junction\t" + jsrc + "\t" +
                          to_string(g.names.size()) + "\t" +
                          to_string(g.names.size()) + "\t" +
                          (g.names.size() >= config->min_cluster_weight ? "1" : "0"));
        }
        sort(g.pas.begin(), g.pas.end());
        sort(g.pbs.begin(), g.pbs.end());
        const uint pa = g.pas[g.pas.size() / 2];
        const uint pb = g.pbs[g.pbs.size() / 2];
        bool is_dup = false;
        // every record with an end near (ca, pa) and one near (cb, pb)
        vector<pair<int, size_t>> hits;
        auto lo = lower_bound(end_index.begin(), end_index.end(),
                              pair<string, long>(g.ca, (long)pa - DUP_TOL),
                              [](const EndRef &a, const pair<string, long> &k) {
                                return a.chrom != k.first ? a.chrom < k.first
                                                          : a.pos < k.second;
                              });
        for (auto it = lo; it != end_index.end() && it->chrom == g.ca &&
                           it->pos <= (long)pa + DUP_TOL;
             ++it) {
          ends_of(record(it->set, it->idx), ends);
          if (near(ends, g.ca, pa) && near(ends, g.cb, pb))
            hits.push_back({it->set, it->idx});
        }
        sort(hits.begin(), hits.end());
        hits.erase(unique(hits.begin(), hits.end()), hits.end());
        for (const auto &h : hits) {
          SV &sv = record(h.first, h.second);
          const uint w_before = sv.w;
          const uint n_new = add_chain_support(sv, g.names);
          if (h.first == 2)
            sub_eff[h.second] += n_new;
          added_reads += n_new;
          spdlog::debug("[CLIP_CHAIN][W3_ADD] {}:{} <-> {}:{} group_w={} -> "
                        "{} {}:{} ({}) w {}->{}",
                        g.ca, pa, g.cb, pb, g.names.size(), sv.type, sv.chrom,
                        sv.s, h.first == 0 ? "poa" : h.first == 1 ? "clip"
                                                                  : "sub",
                        w_before, sv.w);
        }
        if (!hits.empty()) {
          ++matched_groups;
          is_dup = true;
        } else if (g.names.size() < config->min_cluster_weight) {
          ++low;
          continue;
        }
        if (is_dup) {
          ++dup;
          spdlog::debug("[CLIP_CHAIN][DUP] {}:{} <-> {}:{} w={}", g.ca, pa,
                        g.cb, pb, g.names.size());
          continue;
        }
        if (chromosome_seqs.find(g.ca) == chromosome_seqs.end() || pa == 0)
          continue;
        const string refbase(chromosome_seqs[g.ca] + pa - 1, 1);
        // Mate piece to the LEFT of its position ("]p]") or to the right ("[p[").
        const string br = g.b_left ? "]" : "[";
        const string m = br + g.cb + ":" + to_string(pb) + br;
        const string alt = g.a_left ? refbase + m : m + refbase;
        SV sv("BND", g.ca, pa, refbase, alt, (uint)g.names.size(), 0, 0, 0,
              true, 0);
        sv.add_reads(g.names);
        sv.add_sa_reads(g.names);
        sv.prov = "chain|" + jsrc + "|w=" + to_string(g.names.size());
        chain_svs.push_back(sv);
        ++emitted;
        spdlog::debug("[CLIP_CHAIN] {}:{} {} w={}", g.ca, pa, alt,
                      g.names.size());
      }
      clipped_svs.insert(clipped_svs.end(), chain_svs.begin(), chain_svs.end());
      spdlog::info("[CLIP_CHAIN] {} junction groups: {} emitted, {} already "
                   "called, {} below min_cluster_weight",
                   aggs.size(), emitted, dup, low);
      // Promote the sub-threshold candidates the chain reads lifted over the
      // gate, on both weights the clipper gates on. A candidate that is
      // already a record (a POA or clipped call of the same type whose two
      // ends match the candidate's two ends one to one, within DUP_TOL) is
      // not promoted: the chain group gave its reads to that record too, and
      // promoting the candidate would write the same event twice. One to
      // one, because a short event can have both ends near ONE end of a
      // longer record (a small INV at the start of a large one), and that is
      // a different event. Same rule against the candidates already promoted.
      vector<pair<string, long>> sends, pends;
      string sub_type;
      vector<size_t> promoted_idx;
      auto close =[&](const pair<string, long> &a,
                       const pair<string, long> &b) {
        return a.first == b.first && labs(a.second - b.second) <= DUP_TOL;
      };
      auto same_event = [&](const SV &rec, const vector<pair<string, long>> &r) {
        if (rec.type != sub_type || r.size() < 2)
          return false;
        return (close(r[0], sends[0]) && close(r[1], sends[1])) ||
               (close(r[0], sends[1]) && close(r[1], sends[0]));
      };
      auto represented = [&](const SV &sub) {
        ends_of(sub, sends);
        if (sends.size() < 2)
          return false;
        sub_type = sub.type;
        const string &c0 = sends[0].first;
        const long p0 = sends[0].second;
        auto lo = lower_bound(end_index.begin(), end_index.end(),
                              pair<string, long>(c0, p0 - DUP_TOL),
                              [](const EndRef &a, const pair<string, long> &k) {
                                return a.chrom != k.first ? a.chrom < k.first
                                                          : a.pos < k.second;
                              });
        for (auto it = lo; it != end_index.end() && it->chrom == c0 &&
                           it->pos <= p0 + DUP_TOL;
             ++it) {
          if (it->set == 2)
            continue;
          const SV &rec = record(it->set, it->idx);
          ends_of(rec, ends);
          if (same_event(rec, ends))
            return true;
        }
        for (size_t k : promoted_idx) {
          ends_of(sub_svs[k], pends);
          if (same_event(sub_svs[k], pends))
            return true;
        }
        return false;
      };
      uint promoted = 0, already = 0;
      for (size_t i = 0; i < sub_svs.size(); ++i) {
        SV &sv = sub_svs[i];
        if (sv.w < config->min_cluster_weight ||
            sub_eff[i] < config->min_cluster_weight)
          continue;
        if (represented(sv)) {
          ++already;
          spdlog::debug("[CLIP_CHAIN][W3_ALREADY] {} {}:{} w={} eff_w={}",
                        sv.type, sv.chrom, sv.s, sv.w, sub_eff[i]);
          continue;
        }
        promoted_idx.push_back(i);
        sv.prov = "w3lift|" + sv.prov + "|w=" + to_string(sv.w);
        spdlog::debug("[CLIP_CHAIN][W3_PROMOTE] {} {}:{} w={} eff_w={}",
                      sv.type, sv.chrom, sv.s, sv.w, sub_eff[i]);
        clipped_svs.push_back(sv);
        ++promoted;
      }
      spdlog::info("[CLIP_CHAIN][SUPPORT] {} groups matched existing records or "
                   "candidates, {} reads added; {} of {} sub-threshold "
                   "candidates promoted ({} over the gate already called)",
                   matched_groups, added_reads, promoted, sub_svs.size(),
                   already);
    }
    // Deduplicate clipped SVs by reciprocal overlap (RO >= 0.9).
    // Left-clip and right-clip SA paths independently call the same large
    // deletion from opposite breakpoints; RO with max() denominator merges
    // them while preserving truly distinct events of different sizes.
    sort(clipped_svs.begin(), clipped_svs.end(), sv_total_order);
    vector<bool> suppressed(clipped_svs.size(), false);
    for (size_t i = 0; i < clipped_svs.size(); i++) {
      if (suppressed[i]) continue;
      for (size_t j = i + 1; j < clipped_svs.size(); j++) {
        if (suppressed[j]) continue;
        const SV &a = clipped_svs[i];
        const SV &b = clipped_svs[j];
        if (a.chrom != b.chrom || a.type != b.type) continue;
        int la = abs(a.l), lb = abs(b.l);
        int isect = max(0, min(a.s + la, b.s + lb) - max(a.s, b.s));
        double ro = (double)isect / max(la, lb);
        if (ro >= 0.9) {
          // The survivor also takes the suppressed copy's
          // reads (union), so the two sides of a junction emitted by the two
          // clip loops end in one record with both read sets. WEIGHT stays
          // the survivor's: equal copies of one pooled event carry the same.
          if (b.w > a.w) {
            union_names(clipped_svs[j].reads, a.reads);
            union_names(clipped_svs[j].sa_reads, a.sa_reads);
            suppressed[i] = true;
            break;
          } else {
            union_names(clipped_svs[i].reads, b.reads);
            union_names(clipped_svs[i].sa_reads, b.sa_reads);
            suppressed[j] = true;
          }
        }
      }
    }
    // Two passes: first keep the records that survive every filter, then link
    // the BND mates among the SURVIVORS, then print. Linking before filtering
    // would let a MATEID name a record that is dropped a few lines later.
    vector<SV> kept;
    vector<SV> germline_bnds;
    for (size_t i = 0; i < clipped_svs.size(); i++) {
      const SV &sv = clipped_svs[i];
      if (suppressed[i]) continue;
      // BND breakends have no meaningful length (l == 0); exempt them from the
      // min_sv_length filter, otherwise every translocation is silently dropped.
      if (sv.type == "BND" || abs(sv.l) >= (int)config->min_sv_length) {
        if (excluded_by_bed_or_N(sv)) continue;
        // Germline filter on every clipped event. Clipped calls come from a
        // read split (clip+SA), so the germline signal is a normal contig split
        // the same way — checked via the contigs' SA, not CIGAR I/D ops.
        // Serial loop → t=0.
        if (_p_normal_bam && is_germline_breakend(sv, 0)) {
          if (!config->call_provenance.empty())
            _prov.push_back("DISCARD\tgermline\t" + sv.idx + "\t" + sv.prov);
          if (sv.type == "BND")
            germline_bnds.push_back(sv);
          continue;
        }
        kept.push_back(sv);
      }
    }
    // The germline check looks at one breakend at a time; a junction whose
    // normal split was caught on one side only goes with it on the other.
    if (!germline_bnds.empty()) {
      const size_t n = drop_vetoed_mates(kept, germline_bnds);
      spdlog::info("[BND] {} breakends dropped with their germline mate.", n);
    }
    // ---- Templated-insertion reclassification -------------------------------
    // A short fragment copied from a third locus and spliced into a junction is
    // reported by the POA path as a plain DELETION of the replaced segment: the
    // fragment is too short to survive into the consensus, so what is left is the
    // loss of the host sequence (e.g. ~120 bp of another chromosome in place of
    // ~4.5 kb, called as a ~4.5 kb DEL).
    //
    // The reads know better: a handful of them split across the fragment and
    // carry it as an SA. One SA segment is enough, because the fragment's two
    // ENDS are the two breakends of the event.
    //
    // THE HARD PART IS NOT FINDING A FRAGMENT, IT IS PICKING THE RIGHT ONE.
    // The strongest cross-contig group can be the wrong one: when a
    // NEIGHBOURING templated insertion sits 5-30 kb away, 20 kb reads crossing
    // it reach into these windows, and its fragment can show up from both
    // breakpoints with more reads than the fragment of this deletion. Both
    // fragments are real; only one belongs to this deletion. Counting cannot
    // separate them. What separates them is that the neighbour's fragment is
    // ALREADY ACCOUNTED FOR by two emitted breakends, and this one by nothing:
    // evidence that already has an owner must not be re-attributed.
    if (!config->bam.empty()) {
      samFile *bam = hts_open(config->bam.c_str(), "r");
      hts_idx_t *idx = bam ? sam_index_load(bam, config->bam.c_str()) : nullptr;
      bam_hdr_t *hdr = bam ? sam_hdr_read(bam) : nullptr;
      if (bam && idx && hdr) {
        // Loci already explained: every mate anchor of a breakend that will
        // actually be EMITTED. `kept` and not `clipped_svs`: a breakend dropped
        // as germline or lost to the reciprocal-overlap dedup does not own
        // anything, because it is not part of the answer.
        vector<pair<string, long>> owned;
        for (const SV &sv : kept) {
          if (sv.type != "BND")
            continue;
          size_t a = sv.altall.find_first_of("[]");
          if (a == string::npos)
            continue;
          size_t colon = sv.altall.find(':', a);
          size_t b = sv.altall.find_first_of("[]", a + 1);
          if (colon == string::npos || b == string::npos || colon > b)
            continue;
          owned.push_back({sv.altall.substr(a + 1, colon - a - 1),
                           atol(sv.altall.c_str() + colon + 1)});
        }
        uint recl = 0, ambiguous = 0;
        vector<bool> drop(svs.size(), false);
        vector<SV> split_svs;
        for (size_t i = 0; i < svs.size(); ++i) {
          const SV &sv = svs[i];
          if (sv.type != "DEL")
            continue;
          const uint dlen = (uint)abs(sv.l);
          if (dlen < TEMPL_MIN_DEL_LEN)
            continue;
          vector<SAFragment> fr = collect_sa_fragments(
              bam, idx, hdr, sv.chrom, (uint)sv.s, (uint)sv.e);
          vector<SAFragment> keep;
          for (const SAFragment &f : fr) {
            if (f.nreads < TEMPL_MIN_READS)
              continue;
            // A templated fragment is short relative to what it replaces; a
            // comparable or larger block is a different rearrangement.
            if (f.block == 0 || f.block * TEMPL_MAX_FRAG_RATIO >= dlen)
              continue;
            // An owning breakend's mate sits at EITHER end of the fragment
            // (bnd_alt picks sa_pos or sa_last by side and strand), so test
            // the whole segment, not just its start: with a block longer than
            // the tolerance, a mate on the far end went unrecognised.
            const long f_far = (long)f.pos + (long)f.block - 1;
            bool has_owner = false;
            for (const auto &o : owned)
              if (o.first == f.chrom &&
                  o.second >= (long)f.pos - PARTNER_SA_TOL &&
                  o.second <= f_far + PARTNER_SA_TOL)
                has_owner = true;
            if (has_owner)
              continue;
            keep.push_back(f);
          }
          if (keep.empty())
            continue;
          if (keep.size() > 1) {
            // Two unexplained fragments at one deletion: the geometry is not
            // determined by this evidence alone. Abstain rather than guess.
            ++ambiguous;
            spdlog::debug("[TEMPL_INS][AMBIGUOUS] {}:{} len={} {} candidates",
                          sv.chrom, sv.s, dlen, keep.size());
            continue;
          }
          const SAFragment &f = keep[0];
          // Germline veto, as everywhere else: a junction the normal also shows
          // is not somatic.
          if (_p_normal_bam &&
              count_partner_sa_reads(_p_normal_bam[0], _p_normal_idx[0],
                                     _p_normal_hdr[0], f.chrom, f.pos, f.block,
                                     sv.chrom, (uint)sv.s,
                                     unordered_set<string>()) >=
                  (uint)config->germline_min_reads) {
            spdlog::debug("[TEMPL_INS][GERMLINE] {}:{} -> {}:{} skipped",
                          sv.chrom, sv.s, f.chrom, f.pos);
            continue;
          }
          // The fragment spans [pos, pos+block). Which end joins which side
          // depends on its orientation. Inverted, the read
          // walks it backwards: the deletion START joins its FAR end and the
          // deletion END its near end (pos). Same strand, it is walked forwards:
          // the START joins pos and the END the far end. Pinning far/pos
          // regardless of orientation put both mates of a same-strand fragment
          // at the wrong end, off by the block length -- the bnd_alt() mate rule
          // (right clip: same_strand ? sa_pos : sa_last) says the same.
          //
          // The two brackets are MIRRORED, not equal. bnd_alt() in clipper.cpp
          // is the reference: a RIGHT clip (primary to the left of the
          // breakend, which is what the deletion start is) takes
          // same_strand ? "[" : "]", a LEFT clip (the deletion end) takes
          // same_strand ? "]" : "[". Emitting the same bracket on both sides
          // makes one of the two breakends unmatchable, because truvari
          // requires position AND direction to agree: one side of the event
          // matched and the other was missed.
          const bool same_strand = !f.reverse;
          const string brk_s = same_strand ? "[" : "]"; // deletion start
          const string brk_e = same_strand ? "]" : "["; // deletion end
          //
          // Coordinates are 1-based throughout. A POA deletion has POS = sv.s,
          // the anchor base before the deleted span, and END = sv.e, its last
          // deleted base: the deletion-start breakend is the anchor itself and
          // the deletion-end breakend is the first base after the span, sv.e + 1.
          // The fragment is the SA segment [f.pos, f.pos + f.block - 1].
          const long far = (long)f.pos + (long)f.block - 1;
          const long mate_s = same_strand ? (long)f.pos : far;
          const long mate_e = same_strand ? far : (long)f.pos;
          const uint pos_e = (uint)sv.e + 1;
          string rb_s(chromosome_seqs[sv.chrom] + sv.s - 1, 1);
          string rb_e(chromosome_seqs[sv.chrom] + pos_e - 1, 1);
          SV a("BND", sv.chrom, sv.s, rb_s,
               rb_s + brk_s + f.chrom + ":" + to_string(mate_s) + brk_s, sv.w,
               0, 0, 0, true, 0);
          SV b("BND", sv.chrom, pos_e, rb_e,
               brk_e + f.chrom + ":" + to_string(mate_e) + brk_e + rb_e,
               sv.w, 0, 0, 0, true, 0);
          // sv.reads is the already-joined string, not the vector add_reads()
          // builds: copy it across so the two breakends carry the deletion's
          // supporting reads verbatim.
          a.reads = sv.reads;
          b.reads = sv.reads;
          a.sa_reads = sv.sa_reads;
          b.sa_reads = sv.sa_reads;
          a.prov = b.prov = "templ|" + sv.prov + "|F:" + f.chrom + ":" +
                            to_string(f.pos) + "-" + to_string(far) +
                            "|DEL=" + sv.idx;
          split_svs.push_back(a);
          split_svs.push_back(b);
          drop[i] = true;
          ++recl;
          spdlog::debug("[TEMPL_INS] {}:{}-{} len={} -> fragment {}:{}+{} "
                        "({} reads, {})",
                        sv.chrom, sv.s, sv.e, dlen, f.chrom, f.pos, f.block,
                        f.nreads, f.reverse ? "-" : "+");
        }
        if (recl > 0) {
          vector<SV> kept;
          kept.reserve(svs.size());
          for (size_t i = 0; i < svs.size(); ++i)
            if (!drop[i])
              kept.push_back(svs[i]);
          svs.swap(kept);
          svs.insert(svs.end(), split_svs.begin(), split_svs.end());
        }
        spdlog::info("[TEMPL_INS] {} deletions reclassified as templated "
                     "insertions ({} abstained: several unexplained fragments)",
                     recl, ambiguous);
      } else {
        spdlog::warn("[TEMPL_INS] could not open tumour BAM {}; skipping",
                     config->bam);
      }
      if (hdr) bam_hdr_destroy(hdr);
      if (idx) hts_idx_destroy(idx);
      if (bam) hts_close(bam);
    }

    // Deferred POA output: now that `svs` is final, write it, then the clipped
    // records, preserving the original order.
    //
    // The breakends the templated-insertion reclassification put into `svs`
    // join the clipped ones, so that all BNDs are paired in one list: a mate is
    // looked for among every breakend that is written, not only those of the
    // same phase. They pass the exclusion write_vcf() would have applied.
    {
      vector<SV> poa;
      poa.reserve(svs.size());
      for (SV &sv : svs) {
        if (sv.type != "BND")
          poa.push_back(std::move(sv));
        else if (!excluded_by_bed_or_N(sv))
          kept.push_back(std::move(sv));
      }
      svs.swap(poa);
    }
    spdlog::info("Writing {} SVs.", svs.size());
    collect_call_stats(svs);
    apply_gates(svs);
    apply_min_vaf(svs);
    write_vcf();

    collect_call_stats(kept);
    apply_gates(kept);
    apply_min_vaf(kept);
    pair_bnd_mates(kept);
    prov_calls(kept);
    for (const SV &sv : kept)
      cout << sv << endl;
  }
  write_provenance();

  if (_p_normal_bam) {
    for (int i = 0; i < config->threads; i++) {
      sam_hdr_destroy(_p_normal_hdr[i]);
      hts_idx_destroy(_p_normal_idx[i]);
      sam_close(_p_normal_bam[i]);
    }
    delete[] _p_normal_bam; _p_normal_bam = nullptr;
    delete[] _p_normal_idx; _p_normal_idx = nullptr;
    delete[] _p_normal_hdr; _p_normal_hdr = nullptr;
  }

  destroy_chromosomes();
}

// ---- BND junctions --------------------------------------------------------
// VCF 4.2 §5.4 describes a junction by TWO records that name each other: A's ALT
// holds B's CHROM:POS, B's ALT holds A's, and the bracket/side of each follows
// from the other. The four shapes, and what the mate of each must look like:
//
//     A: t[p[   <->   B: ]a]t        A: ]p]t   <->   B: t[a[
//     A: t]p]   <->   B: t]a]        A: [p[t   <->   B: [a[t
//
// i.e. the mate is a LEFT breakend (ALT opens with the bracket) iff A's bracket
// is '[', and its bracket is '[' iff A is a left breakend. Consumers such as
// Minda pair two records only when the coordinates are exactly reciprocal, and
// fall back to reading each record as an event of its own otherwise, so a
// junction written with a 1 bp disagreement is counted twice.
namespace {
struct Breakend {
  bool left;     // ALT opens with the bracket: the joined piece precedes REF
  char br;       // '[' or ']'
  string mchrom; // locus named by the ALT
  long mpos;
};

bool parse_breakend(const string &alt, Breakend &b) {
  const size_t o = alt.find_first_of("[]");
  if (o == string::npos)
    return false;
  const size_t c = alt.find(alt[o], o + 1);
  if (c == string::npos || c <= o + 1)
    return false;
  const string inner = alt.substr(o + 1, c - o - 1);
  const size_t colon = inner.rfind(':');
  if (colon == string::npos || colon + 1 >= inner.size())
    return false;
  b.left = (o == 0);
  b.br = alt[o];
  b.mchrom = inner.substr(0, colon);
  try {
    b.mpos = stol(inner.substr(colon + 1));
  } catch (const std::exception &) {
    return false;
  }
  return true;
}

string breakend_alt(bool left, char br, const string &refbase,
                    const string &mchrom, long mpos) {
  const string m = br + mchrom + ":" + to_string(mpos) + br;
  return left ? m + refbase : refbase + m;
}

// Orientation the other record of the junction must have (see the table above).
bool mate_left(const Breakend &b) { return b.br == '['; }
char mate_br(const Breakend &b) { return b.left ? '[' : ']'; }
} // namespace

// Two breakends are the two sides of one junction when each names the other's
// locus within `tol` AND their orientations are the complementary pair. The
// orientation test is not a nicety: the two junctions of a balanced
// rearrangement can be a few bp apart on both sides, within any positional
// tolerance of each other, and pairing on position alone crossed them.
static bool bnd_mates(const SV &a, const Breakend &ba, const SV &b,
                      const Breakend &bb, long tol, long &dist) {
  if (ba.mchrom != b.chrom || bb.mchrom != a.chrom)
    return false;
  if (mate_left(ba) != bb.left || mate_br(ba) != bb.br)
    return false;
  const long da = labs(ba.mpos - (long)b.s), db = labs(bb.mpos - (long)a.s);
  if (da > tol || db > tol)
    return false;
  dist = da + db;
  return true;
}

// Reciprocal breakends are two independent estimates of the same junction (two
// clip clusters, two SA votes), so they are matched with a tolerance; once
// matched they are rewritten to agree exactly.
static const long BND_MATE_TOL = 100;

// Drop every BND of `records` whose mate is in `vetoed`. A filter that removes
// one side of a junction removes the other: the germline check is made per
// record, and the side that was not caught would otherwise survive (and, being
// alone, get its mate rebuilt by pair_bnd_mates).
static size_t drop_vetoed_mates(vector<SV> &records, const vector<SV> &vetoed) {
  vector<Breakend> vb(vetoed.size());
  vector<bool> vok(vetoed.size(), false);
  for (size_t j = 0; j < vetoed.size(); j++)
    vok[j] = vetoed[j].type == "BND" && parse_breakend(vetoed[j].altall, vb[j]);
  size_t dropped = 0;
  vector<SV> out;
  out.reserve(records.size());
  for (SV &sv : records) {
    Breakend b;
    bool veto = false;
    if (sv.type == "BND" && parse_breakend(sv.altall, b)) {
      long d;
      for (size_t j = 0; j < vetoed.size() && !veto; j++)
        veto = vok[j] && bnd_mates(sv, b, vetoed[j], vb[j], BND_MATE_TOL, d);
    }
    if (veto)
      ++dropped;
    else
      out.push_back(std::move(sv));
  }
  records.swap(out);
  return dropped;
}

// Turn the BND records into VCF junction pairs. Runs on the FINAL list (after
// every filter and gate), so no MATEID can name a record that is not written.
//
//   - Two records that are the two sides of a junction (bnd_mates) are linked
//     with MATEID and their ALTs rewritten to name each other's POS exactly.
//     Each side keeps its own POS: it is read off that side's primary
//     alignments, which the other side only estimates through an SA tag. The
//     pair gets one FILTER, PASS only if both sides passed, so a PASS-only
//     benchmark cannot keep half a junction.
//   - A junction seen from one side only gets its other record BUILT from the
//     same ALT: the locus it names, the complementary orientation, and an ALT
//     pointing back at the observed record. It carries the observed record's
//     evidence (WEIGHT, reads, stats, FILTER) and MATEINFERRED. Leaving it as a
//     single record is not neutral: a consumer that pairs by MATEID or by
//     reciprocal ALT, as Minda does once any pair in the file is reciprocal,
//     reads a lone BND with SVLEN=0 as a zero-length event on its own
//     chromosome and loses the translocation.
//   - A breakend whose partner locus is not in the reference cannot be built and
//     stays single, without MATEID.
void Caller::pair_bnd_mates(vector<SV> &records) {
  vector<size_t> bi;
  vector<Breakend> be;
  for (size_t i = 0; i < records.size(); i++) {
    if (records[i].type != "BND")
      continue;
    records[i].mate_id.clear();
    Breakend b;
    if (!parse_breakend(records[i].altall, b))
      continue;
    bi.push_back(i);
    be.push_back(b);
  }

  // Greedy in record order (deterministic: the list is sorted by
  // sv_total_order upstream), each breakend taking its closest free mate.
  vector<long> mate(bi.size(), -1);
  size_t pairs = 0, moved = 0, split_filter = 0;
  for (size_t a = 0; a < bi.size(); a++) {
    if (mate[a] >= 0)
      continue;
    long best = -1, best_d = 0;
    for (size_t b = a + 1; b < bi.size(); b++) {
      long d;
      if (mate[b] >= 0 ||
          !bnd_mates(records[bi[a]], be[a], records[bi[b]], be[b],
                     BND_MATE_TOL, d))
        continue;
      if (best < 0 || d < best_d) {
        best = (long)b;
        best_d = d;
      }
    }
    if (best < 0)
      continue;
    mate[a] = best;
    mate[best] = (long)a;
    SV &x = records[bi[a]];
    SV &y = records[bi[best]];
    if (best_d != 0)
      ++moved;
    x.altall = breakend_alt(be[a].left, be[a].br, x.refall, y.chrom, y.s);
    y.altall = breakend_alt(be[best].left, be[best].br, y.refall, x.chrom, x.s);
    x.mate_id = y.idx;
    y.mate_id = x.idx;
    if (x.filter != y.filter) {
      ++split_filter;
      const string f = x.filter != "PASS" ? x.filter : y.filter;
      x.filter = f;
      y.filter = f;
    }
    ++pairs;
  }

  unordered_set<string> ids;
  for (const SV &sv : records)
    ids.insert(sv.idx);
  vector<SV> built;
  size_t unbuildable = 0;
  for (size_t a = 0; a < bi.size(); a++) {
    if (mate[a] >= 0)
      continue;
    SV &x = records[bi[a]];
    const Breakend &b = be[a];
    auto it = chromosome_seqs.find(b.mchrom);
    if (it == chromosome_seqs.end() || it->second == nullptr || b.mpos < 1 ||
        b.mpos > (long)strlen(it->second)) {
      ++unbuildable;
      continue;
    }
    const string refbase(it->second + b.mpos - 1, 1);
    SV m("BND", b.mchrom, (uint)b.mpos, refbase,
         breakend_alt(mate_left(b), mate_br(b), refbase, x.chrom, x.s), x.w,
         x.cov, 0, 0, true, 0);
    if (ids.count(m.idx))
      m.idx += "_mate";
    ids.insert(m.idx);
    m.set_cov(x.cov, x.cov0, x.cov1, x.cov2);
    m.reads = x.reads;
    m.sa_reads = x.sa_reads;
    m.stats = x.stats;
    m.filter = x.filter;
    // Lengths only: the junction sequence read from the mate's side is the
    // reverse complement whenever the two pieces are joined inverted.
    m.ins_len = x.ins_len;
    m.hom_len = x.hom_len;
    m.mate_inferred = true;
    m.prov = "mate|" + x.prov + "|OBS=" + x.idx;
    m.mate_id = x.idx;
    x.mate_id = m.idx;
    built.push_back(std::move(m));
  }
  records.insert(records.end(), built.begin(), built.end());
  spdlog::info("[BND] {} breakends: {} reciprocal pairs ({} with coordinates "
               "reconciled, {} with FILTER unified), {} mates built from a "
               "single side, {} left single (partner locus not in reference).",
               bi.size(), pairs, moved, split_filter, built.size(),
               unbuildable);
}

void Caller::write_vcf() {
  // Exclusion first, pairing second: a mate is only linked to, or built for, a
  // record that is actually written.
  vector<SV> out;
  out.reserve(svs.size());
  for (const SV &sv : svs)
    if (!excluded_by_bed_or_N(sv))
      out.push_back(sv);
  svs.swap(out);
  pair_bnd_mates(svs);
  prov_calls(svs);
  print_vcf_header();
  for (const SV &sv : svs)
    cout << sv << endl;
}

void Caller::prov_calls(const vector<SV> &recs) {
  if (config->call_provenance.empty())
    return;
  for (const SV &sv : recs)
    _prov.push_back("CALL\t" + sv.idx + "\t" + sv.chrom + "\t" +
                    to_string(sv.s) + "\t" + to_string(sv.e) + "\t" + sv.type +
                    "\t" + to_string(sv.l) + "\t" + sv.filter + "\t" + sv.prov);
}

// --call-provenance: EVAL rows (every object compared with
// --min-cluster-weight, sorted, as threads fill them in any order), DISCARD
// rows (candidates dropped as germline during calling) and CALL rows (every
// written record, in output order). Leaves the calls untouched.
void Caller::write_provenance() {
  if (config->call_provenance.empty())
    return;
  vector<string> ev;
  for (const auto &rows : _p_prov)
    ev.insert(ev.end(), rows.begin(), rows.end());
  vector<string> calls;
  for (const string &r : _prov)
    (r.rfind("CALL\t", 0) == 0 ? calls : ev).push_back(r);
  sort(ev.begin(), ev.end());
  ofstream o(config->call_provenance);
  o << "#EVAL\tkind\tsource\tw_own\tw_used\tpass\n"
       "#DISCARD\treason\trecord\tprov\n"
       "#CALL\trecord_id\tchrom\tpos\tend\tsvtype\tsvlen\tfilter\tprov\n";
  for (const string &r : ev)
    o << r << "\n";
  for (const string &r : calls)
    o << r << "\n";
  spdlog::info("[PROVENANCE] {} EVAL/DISCARD and {} CALL rows written to {}",
               ev.size(), calls.size(), config->call_provenance);
}

void Caller::write_sam() {
  ofstream osam;
  osam.open(config->poa);
  osam << "@HD\tVN:1.4" << endl;
  for (size_t i = 0; i < chromosomes.size(); ++i)
    osam << "@SQ\tSN:" << chromosomes[i] << "\t"
         << "LN:" << strlen(chromosome_seqs[chromosomes[i]]) << endl;
  for (size_t j = 0; j < alignments.size(); j++)
    osam << alignments[j] << endl;
  osam.close();
}

// /* Split cluster in subclusters based on length */
vector<Cluster> Caller::split_cluster_by_len(const Cluster &cluster) {
  vector<Cluster> subclusters;
  for (uint c = 0; c < cluster.size(); ++c) {
    const SubRead &sr = cluster.get_subread(c);
    float sl = sr.size();
    size_t i;
    float ratio = -1.0f;
    for (i = 0; i < subclusters.size(); i++) {
      float cl = subclusters[i].get_len();
      float current_ratio = min(cl, sl) / max(cl, sl);
      ratio = current_ratio;
      if (current_ratio >= config->min_ratio)
        break;
    }
    if (i == subclusters.size()) {
      spdlog::debug(
          "[CALLER_FILTER][SPLIT_BY_LEN][NEW_SUBCLUSTER] chrom={} interval={}-{} read={} len={} subclusters={} min_ratio={}",
          cluster.chrom, cluster.s, cluster.e, sr.name, sl, subclusters.size(),
          config->min_ratio);
      subclusters.push_back(Cluster(cluster.chrom, cluster.s, cluster.e,
                                    cluster.cov, cluster.cov0, cluster.cov1,
                                    cluster.cov2));
    } else {
      spdlog::debug(
          "[CALLER_FILTER][SPLIT_BY_LEN][ASSIGNED] chrom={} interval={}-{} read={} len={} subcluster_index={} ratio={:.2f}",
          cluster.chrom, cluster.s, cluster.e, sr.name, sl, i, ratio);
    }
    subclusters[i].add_subread(sr);
  }
  return subclusters;
}

// Split of a cluster with reads on BOTH haplotypes.
//
// The default branch of split_cluster() keeps the largest length subcluster of
// each haplotype and DROPS every untagged read that does not land in one of
// them: a read whose length matches both haplotypes equally (the rule when the
// two carry the same allele) or neither. A somatic event seen on both
// haplotypes -- homozygous in a LOH region, or reads mis-phased -- is one
// allele, so it was called from one haplotype's reads only, and not at all when
// each haplotype alone is below min_cluster_weight (e.g. 3 HP1, 2 HP2 and 18
// untagged reads gave WEIGHT 3).
//
// Here:
// 1. length subclusters of HP1 and HP2 whose mean lengths are within min_ratio
//    are the same allele and are merged (greedy on decreasing ratio, ties by
//    index: a function of the cluster only, so independent of --threads);
// 2. each untagged read joins the candidate with the best ratio >= min_ratio,
//    ties to the lowest index (merged candidates come first);
// 3. untagged reads matching nothing are split by length as in the one-
//    haplotype fallback;
// 4. of {largest merged, largest HP1-only, largest HP2-only, largest
//    fallback}, the two largest are kept (ties in that order), so at most two
//    subclusters leave, as split_cluster() guarantees. HP1-only (HP2-only)
//    subclusters are not eligible when HP1 (HP2) has a merged subcluster.
// With no merge and no unmatched untagged read this returns what the default
// branch returns, except that an untagged read tied between HP1 and HP2 is
// now kept (it can only tie if the two have the same mean length, i.e. if they
// were merged in step 1).
vector<Cluster> Caller::split_cluster_both_hp(const Cluster &cluster,
                                              const Cluster &cluster_0,
                                              const Cluster &cluster_1,
                                              const Cluster &cluster_2) {
  const vector<Cluster> sub1 = split_cluster_by_len(cluster_1);
  const vector<Cluster> sub2 = split_cluster_by_len(cluster_2);
  auto len_ratio = [](float a, float b) {
    return (a <= 0 || b <= 0) ? 0.0f : min(a, b) / max(a, b);
  };

  // 1. same-allele pairs across the two haplotypes
  struct Pair {
    float r;
    size_t i, j;
  };
  vector<Pair> pairs;
  for (size_t i = 0; i < sub1.size(); ++i)
    for (size_t j = 0; j < sub2.size(); ++j) {
      const float r = len_ratio(sub1[i].get_len(), sub2[j].get_len());
      if (r >= config->min_ratio)
        pairs.push_back({r, i, j});
    }
  sort(pairs.begin(), pairs.end(), [](const Pair &a, const Pair &b) {
    if (a.r != b.r)
      return a.r > b.r;
    if (a.i != b.i)
      return a.i < b.i;
    return a.j < b.j;
  });
  enum Kind { MERGED = 0, HP1 = 1, HP2 = 2, FALLBACK = 3 };
  static const char *kind_name[] = {"merged", "hp1", "hp2", "fallback"};
  vector<Cluster> cands;
  vector<int> kinds;
  vector<bool> used1(sub1.size(), false), used2(sub2.size(), false);
  for (const Pair &p : pairs) {
    if (used1[p.i] || used2[p.j])
      continue;
    used1[p.i] = used2[p.j] = true;
    // Spans both haplotypes: keep the region's per-haplotype coverages.
    Cluster m(cluster.chrom, cluster.s, cluster.e, cluster.cov, cluster.cov0,
              cluster.cov1, cluster.cov2);
    for (const SubRead &sr : sub1[p.i].subreads)
      m.add_subread(sr);
    for (const SubRead &sr : sub2[p.j].subreads)
      m.add_subread(sr);
    spdlog::debug("[CALLER_SPLIT][W1_MERGE] chrom={} interval={}-{} hp1_idx={} "
                  "hp1_size={} hp1_len={} hp2_idx={} hp2_size={} hp2_len={} "
                  "ratio={:.3f}",
                  cluster.chrom, cluster.s, cluster.e, p.i, sub1[p.i].size(),
                  sub1[p.i].get_len(), p.j, sub2[p.j].size(),
                  sub2[p.j].get_len(), p.r);
    cands.push_back(m);
    kinds.push_back(MERGED);
  }
  for (size_t i = 0; i < sub1.size(); ++i)
    if (!used1[i]) {
      cands.push_back(sub1[i]);
      kinds.push_back(HP1);
    }
  for (size_t j = 0; j < sub2.size(); ++j)
    if (!used2[j]) {
      cands.push_back(sub2[j]);
      kinds.push_back(HP2);
    }
  // A haplotype one of whose subclusters was merged is represented by the
  // merged candidate: its other length subclusters still take the untagged
  // reads of their length (so that those reads do not build a fallback copy of
  // the same minor allele) but are never kept. Otherwise a minor subcluster of
  // a merged haplotype could take the second slot and emit a second record of
  // nearly the same allele, a few percent longer or shorter. The default
  // branch keeps one subcluster per haplotype; so does this.
  const bool merged1 = find(used1.begin(), used1.end(), true) != used1.end();
  const bool merged2 = find(used2.begin(), used2.end(), true) != used2.end();
  vector<bool> eligible(cands.size());
  for (size_t c = 0; c < cands.size(); ++c)
    eligible[c] = !(kinds[c] == HP1 && merged1) && !(kinds[c] == HP2 && merged2);

  // 2. untagged reads
  Cluster new_cluster(cluster.chrom, cluster.s, cluster.e, cluster.cov,
                      cluster.cov0, -1, -1);
  size_t n_assigned = 0;
  for (const SubRead &sr : cluster_0.subreads) {
    const float sl = sr.size();
    int best = -1;
    float best_r = -1.0f;
    for (size_t c = 0; c < cands.size(); ++c) {
      const float r = len_ratio(cands[c].get_len(), sl);
      if (r >= config->min_ratio && r > best_r) {
        best = (int)c;
        best_r = r;
      }
    }
    if (best == -1) {
      new_cluster.add_subread(sr);
      spdlog::debug("[CALLER_SPLIT][W1_UNASSIGNED] chrom={} interval={}-{} "
                    "read={} len={}",
                    cluster.chrom, cluster.s, cluster.e, sr.name, sl);
    } else {
      cands[best].add_subread(sr);
      ++n_assigned;
      spdlog::debug("[CALLER_SPLIT][W1_ASSIGNED] chrom={} interval={}-{} "
                    "read={} len={} cand={} kind={} ratio={:.3f}",
                    cluster.chrom, cluster.s, cluster.e, sr.name, sl, best,
                    kind_name[kinds[best]], best_r);
    }
  }

  // 3. untagged reads that match no haplotype subcluster
  if (new_cluster.size() > 0) {
    vector<Cluster> fb = split_cluster_by_len(new_cluster);
    int i_max = -1;
    uint v_max = 0;
    for (size_t i = 0; i < fb.size(); ++i)
      if (fb[i].size() > v_max) {
        v_max = fb[i].size();
        i_max = (int)i;
      }
    if (i_max != -1) {
      cands.push_back(fb[i_max]);
      kinds.push_back(FALLBACK);
      eligible.push_back(true);
    }
  }

  // 4. largest of each kind (eligible only), then the two largest overall
  vector<int> best_of(4, -1);
  for (size_t c = 0; c < cands.size(); ++c) {
    if (!eligible[c])
      continue;
    int &b = best_of[kinds[c]];
    if (b == -1 || cands[c].size() > cands[b].size())
      b = (int)c;
  }
  vector<int> order;
  for (int k = 0; k < 4; ++k)
    if (best_of[k] != -1)
      order.push_back(best_of[k]);
  stable_sort(order.begin(), order.end(), [&](int a, int b) {
    return cands[a].size() > cands[b].size();
  });
  string desc;
  for (size_t k = 0; k < order.size(); ++k) {
    const int c = order[k];
    if (!desc.empty())
      desc += ",";
    desc += string(kind_name[kinds[c]]) + ":" + to_string(cands[c].size()) +
            (k < 2 ? "" : "(dropped)");
  }
  // The two kept leave in kind order (merged, HP1, HP2, fallback), as the
  // default branch emits HP1 before HP2.
  if (order.size() > 2)
    order.resize(2);
  sort(order.begin(), order.end(),
       [&](int a, int b) { return kinds[a] < kinds[b]; });
  vector<Cluster> out;
  for (int c : order)
    out.push_back(cands[c]);
  spdlog::debug("[CALLER_SPLIT][W1_RESULT] chrom={} interval={}-{} hap0={} "
                "hap1={} hap2={} untagged_assigned={} untagged_unmatched={} "
                "candidates={}",
                cluster.chrom, cluster.s, cluster.e, cluster_0.size(),
                cluster_1.size(), cluster_2.size(), n_assigned,
                new_cluster.size(), desc);
  assert(out.size() > 0 && out.size() <= 2);
  return out;
}

// Split cluster in subclusters
vector<Cluster> Caller::split_cluster(const Cluster &cluster) {
  // Step 1: split cluster by haplotype tag
  Cluster cluster_0 = cluster;
  cluster_0.clear();
  Cluster cluster_1 = cluster;
  cluster_1.clear();
  Cluster cluster_2 = cluster;
  cluster_2.clear();
  for (const SubRead &sr : cluster.subreads) {
    if (config->useht) {
      if (sr.htag == 1)
        cluster_1.add_subread(sr);
      else if (sr.htag == 2)
        cluster_2.add_subread(sr);
      else
        // 0 or no tag
        cluster_0.add_subread(sr);
    } else {
      cluster_0.add_subread(sr);
    }
  }
  cluster_0.cov1 = -1;
  cluster_0.cov2 = -1;
  cluster_1.cov0 = -1;
  cluster_1.cov2 = -1;
  cluster_2.cov0 = -1;
  cluster_2.cov1 = -1;

  spdlog::debug("[CALLER_SPLIT][HAP_DISTRIBUTION] chrom={} interval={}-{} hap0={} hap1={} hap2={}",
                cluster.chrom, cluster.s, cluster.e, cluster_0.size(),
                cluster_1.size(), cluster_2.size());

  vector<Cluster> out_subclusters;
  if (cluster_1.size() == 0 && cluster_2.size() == 0) {
    // no alignment is tagged, use length
    vector<Cluster> subclusters = split_cluster_by_len(cluster_0);
    int i_max1 = -1, i_max2 = -1;
    uint v_max1 = 0, v_max2 = 0;
    for (uint i = 0; i < subclusters.size(); ++i) {
      if (subclusters[i].size() > v_max1) {
        v_max2 = v_max1;
        i_max2 = i_max1;
        v_max1 = subclusters[i].size();
        i_max1 = i;
      } else if (subclusters[i].size() > v_max2) {
        v_max2 = subclusters[i].size();
        i_max2 = i;
      }
    }
    string subcluster_sizes;
    for (const auto &sub : subclusters) {
      if (!subcluster_sizes.empty())
        subcluster_sizes += ",";
      subcluster_sizes += to_string(sub.size());
    }
    string kept1_desc = (i_max1 != -1)
                             ? "idx=" + to_string(i_max1) + " size=" +
                                   to_string(subclusters[i_max1].size())
                             : "none";
    string kept2_desc = (i_max2 != -1)
                             ? "idx=" + to_string(i_max2) + " size=" +
                                   to_string(subclusters[i_max2].size())
                             : "none";
    spdlog::debug(
        "[CALLER_SPLIT][LEN_ONLY] chrom={} interval={}-{} subclusters={} sizes={} kept1={} kept2={}",
        cluster.chrom, cluster.s, cluster.e, subclusters.size(),
        subcluster_sizes, kept1_desc, kept2_desc);
    if (i_max1 != -1)
      out_subclusters.push_back(subclusters[i_max1]);
    if (i_max2 != -1)
      out_subclusters.push_back(subclusters[i_max2]);
  } else {
    int both = (cluster_1.size() > 0 ? 1 : 0) + (cluster_2.size() > 0 ? 2 : 0);
    if (both == 3)
      return split_cluster_both_hp(cluster, cluster_0, cluster_1, cluster_2);
    // One haplotype only (both == 1 or 2) from here on.
    vector<Cluster> subclusters_1 = split_cluster_by_len(cluster_1);
    vector<Cluster> subclusters_2 = split_cluster_by_len(cluster_2);
    Cluster new_cluster(cluster.chrom, cluster.s, cluster.e, cluster.cov,
                        cluster.cov0, -1, -1);

    for (uint c = 0; c < cluster_0.size(); ++c) {
      const SubRead &sr = cluster_0.get_subread(c);
      float sl = sr.size();

      int best_1 = -1;
      float best_ratio_1 = -1.0f;
      for (uint i = 0; i < subclusters_1.size(); i++) {
        float cl = subclusters_1[i].get_len();
        float r = min(cl, sl) / max(cl, sl);
        if (r >= config->min_ratio && r > best_ratio_1) {
          best_1 = i;
          best_ratio_1 = r;
        }
      }

      int best_2 = -1;
      float best_ratio_2 = -1.0f;
      for (uint i = 0; i < subclusters_2.size(); i++) {
        float cl = subclusters_2[i].get_len();
        float r = min(cl, sl) / max(cl, sl);
        if (r >= config->min_ratio && r > best_ratio_2) {
          best_2 = i;
          best_ratio_2 = r;
        }
      }

      if (both == 1) {
        assert(best_2 == -1);
        if (best_1 == -1) {
          new_cluster.add_subread(sr);
          spdlog::debug(
              "[CALLER_SPLIT][UNASSIGNED_HP1_ONLY] chrom={} interval={}-{} read={} len={} new_cluster_reads={} ratio1={:.2f}",
              cluster.chrom, cluster.s, cluster.e, sr.name, sl,
              new_cluster.size(), best_ratio_1);
        } else {
          subclusters_1[best_1].add_subread(sr);
          ++subclusters_1[best_1].cov1;
          --new_cluster.cov0;
          spdlog::debug(
              "[CALLER_SPLIT][ASSIGNED_HP1_ONLY] chrom={} interval={}-{} read={} len={} hap1_subcluster={} ratio1={:.2f}",
              cluster.chrom, cluster.s, cluster.e, sr.name, sl, best_1,
              best_ratio_1);
        }
      } else {
        assert(both == 2 && best_1 == -1);
        if (best_2 == -1) {
          new_cluster.add_subread(sr);
          spdlog::debug(
              "[CALLER_SPLIT][UNASSIGNED_HP2_ONLY] chrom={} interval={}-{} read={} len={} new_cluster_reads={} ratio2={:.2f}",
              cluster.chrom, cluster.s, cluster.e, sr.name, sl,
              new_cluster.size(), best_ratio_2);
        } else {
          subclusters_2[best_2].add_subread(sr);
          ++subclusters_2[best_2].cov2;
          --new_cluster.cov0;
          spdlog::debug(
              "[CALLER_SPLIT][ASSIGNED_HP2_ONLY] chrom={} interval={}-{} read={} len={} hap2_subcluster={} ratio2={:.2f}",
              cluster.chrom, cluster.s, cluster.e, sr.name, sl, best_2,
              best_ratio_2);
        }
      }
    }

    spdlog::debug(
        "[CALLER_SPLIT][UNASSIGNED_SUMMARY] chrom={} interval={}-{} both={} shared_reads={} cov0={}",
        cluster.chrom, cluster.s, cluster.e, both, new_cluster.size(),
        new_cluster.cov0);

    uint v_max = 0;
    int i_max = -1;
    for (uint i = 0; i < subclusters_1.size(); ++i) {
      if (subclusters_1[i].size() > v_max) {
        v_max = subclusters_1[i].size();
        i_max = i;
      }
    }
    string hap1_sizes;
    for (const auto &sub : subclusters_1) {
      if (!hap1_sizes.empty())
        hap1_sizes += ",";
      hap1_sizes += to_string(sub.size());
    }
    string hap1_kept_desc = (i_max != -1)
                                  ? "idx=" + to_string(i_max) + " size=" +
                                        to_string(subclusters_1[i_max].size())
                                  : "none";
    spdlog::debug(
        "[CALLER_SPLIT][HAP1_FINAL] chrom={} interval={}-{} hap1_subclusters={} sizes={} kept={}",
        cluster.chrom, cluster.s, cluster.e, subclusters_1.size(), hap1_sizes,
        hap1_kept_desc);
    if (i_max != -1)
      out_subclusters.push_back(subclusters_1[i_max]);
    v_max = 0, i_max = -1;
    for (uint i = 0; i < subclusters_2.size(); ++i) {
      if (subclusters_2[i].size() > v_max) {
        v_max = subclusters_2[i].size();
        i_max = i;
      }
    }
    string hap2_sizes;
    for (const auto &sub : subclusters_2) {
      if (!hap2_sizes.empty())
        hap2_sizes += ",";
      hap2_sizes += to_string(sub.size());
    }
    string hap2_kept_desc = (i_max != -1)
                                  ? "idx=" + to_string(i_max) + " size=" +
                                        to_string(subclusters_2[i_max].size())
                                  : "none";
    spdlog::debug(
        "[CALLER_SPLIT][HAP2_FINAL] chrom={} interval={}-{} hap2_subclusters={} sizes={} kept={}",
        cluster.chrom, cluster.s, cluster.e, subclusters_2.size(), hap2_sizes,
        hap2_kept_desc);
    if (i_max != -1)
      out_subclusters.push_back(subclusters_2[i_max]);

    vector<Cluster> new_subclusters = split_cluster_by_len(new_cluster);
    string new_sizes;
    for (const auto &sub : new_subclusters) {
      if (!new_sizes.empty())
        new_sizes += ",";
      new_sizes += to_string(sub.size());
    }
    spdlog::debug(
        "[CALLER_SPLIT][UNASSIGNED_FALLBACK] chrom={} interval={}-{} both={} new_cluster_reads={} new_subclusters={} sizes={}",
        cluster.chrom, cluster.s, cluster.e, both, new_cluster.size(),
        new_subclusters.size(), new_sizes);
    v_max = 0, i_max = -1;
    for (uint i = 0; i < new_subclusters.size(); ++i) {
      if (new_subclusters[i].size() > v_max) {
        v_max = new_subclusters[i].size();
        i_max = i;
      }
    }
    if (i_max != -1) {
      if (both == 1)
        new_subclusters[i_max].cov1 = -1;
      else
        new_subclusters[i_max].cov2 = -1;
      spdlog::debug(
          "[CALLER_SPLIT][UNASSIGNED_FALLBACK_KEEP] chrom={} interval={}-{} selected_idx={} size={}",
          cluster.chrom, cluster.s, cluster.e, i_max,
          new_subclusters[i_max].size());
      out_subclusters.push_back(new_subclusters[i_max]);
    } else {
      spdlog::debug(
          "[CALLER_SPLIT][UNASSIGNED_FALLBACK_DROP] chrom={} interval={}-{} no subcluster selected from fallback",
          cluster.chrom, cluster.s, cluster.e);
    }
  }

  string result_sizes;
  for (const auto &sub : out_subclusters) {
    if (!result_sizes.empty())
      result_sizes += ",";
    result_sizes += to_string(sub.size());
  }
  spdlog::debug(
      "[CALLER_SPLIT][RESULT] chrom={} interval={}-{} final_subclusters={} sizes={}",
      cluster.chrom, cluster.s, cluster.e, out_subclusters.size(), result_sizes);

  assert(out_subclusters.size() > 0 && out_subclusters.size() <= 2);
  return out_subclusters;
}

vector<PoaCons> Caller::run_poa(const vector<string> &seqs) {
  uint n_seqs = seqs.size();
  abpoa_t *ab = abpoa_init();
  abpoa_para_t *abpt = abpoa_init_para();
  abpt->align_mode = 0; // global
  abpt->disable_seeding = 1;
  abpt->progressive_poa = 0;
  abpt->amb_strand = 0;
  abpt->out_msa = 0;
  abpt->out_cons = 1;
  abpt->out_gfa = 0;
  // Diploid mode: let abPOA emit up to two consensus sequences (one per allele)
  // when a heterozygous variant exceeds poa_min_freq. Splits blended VNTR/multi-
  // allele clusters that a single consensus averages into a phantom size.
  if (config->diploid_poa) {
    abpt->max_n_cons = 2;
    abpt->min_freq = config->poa_min_freq;
  }
  abpoa_post_set_para(abpt);

  // abpt->match = 2;      // match score
  // abpt->mismatch = 4;   // mismatch penalty
  // abpt->gap_mode = ABPOA_CONVEX_GAP; // gap penalty mode
  // abpt->gap_open1 = 4;  // gap open penalty #1
  // abpt->gap_ext1 = 2;   // gap extension penalty #1
  // abpt->gap_open2 = 24; // gap open penalty #2
  // abpt->gap_ext2 = 1;   // gap extension penalty #2
  // gap_penalty = min{gap_open1 + gap_len*gap_ext1, gap_open2+gap_len*gap_ext2}

  int *seq_lens = (int *)malloc(sizeof(int) * n_seqs);
  uint8_t **bseqs = (uint8_t **)malloc(sizeof(uint8_t *) * n_seqs);
  for (uint i = 0; i < n_seqs; ++i) {
    seq_lens[i] = seqs[i].size();
    bseqs[i] = (uint8_t *)malloc(sizeof(uint8_t) * seq_lens[i]);
    for (int j = 0; j < seq_lens[i]; ++j)
      bseqs[i][j] = _char26_table[(int)seqs[i][j]];
  }

  abpoa_msa(ab, abpt, n_seqs, NULL, seq_lens, bseqs, NULL, NULL);
  abpoa_cons_t *abc = ab->abc;

  vector<PoaCons> out;
  for (int c = 0; c < abc->n_cons; ++c) {
    PoaCons pc;
    for (int j = 0; j < abc->cons_len[c]; ++j)
      pc.seq += "ACGTN"[abc->cons_base[c][j]];
    // Read membership: abPOA fills clu_read_ids only when it emits >1 consensus;
    // with a single consensus every read belongs to it.
    if (abc->n_cons > 1 && abc->clu_n_seq && abc->clu_read_ids) {
      for (int r = 0; r < abc->clu_n_seq[c]; ++r)
        pc.read_ids.push_back(abc->clu_read_ids[c][r]);
    } else {
      for (uint r = 0; r < n_seqs; ++r)
        pc.read_ids.push_back((int)r);
    }
    out.push_back(std::move(pc));
  }

  for (uint i = 0; i < n_seqs; ++i)
    free(bseqs[i]);
  free(bseqs);
  free(seq_lens);
  abpoa_free(ab);
  abpoa_free_para(abpt);

  // Safeguard: two consensuses that differ in length by less than min_sv_length
  // cannot yield distinct SVs (the size difference is below what we'd call). We
  // have no evidence to separate them, so merge into the higher-support one and
  // pool the reads (full weight). Prevents phantom pairs from spurious 1-2 bp
  // abPOA splits of unimodal clusters (e.g. the 120-vs-121 bp case).
  if (out.size() == 2 &&
      abs((int)out[0].seq.size() - (int)out[1].seq.size()) <
          (int)config->min_sv_length) {
    size_t maj = out[0].read_ids.size() >= out[1].read_ids.size() ? 0 : 1;
    size_t mnr = 1 - maj;
    out[maj].read_ids.insert(out[maj].read_ids.end(), out[mnr].read_ids.begin(),
                             out[mnr].read_ids.end());
    PoaCons keep = std::move(out[maj]);
    out.clear();
    out.push_back(std::move(keep));
  }
  return out;
}

// Align query to ref with the SAME ksw2 scoring/mode as the tumor consensus
// (global, asm20-like: match 1, mis -4, gap 6/26, ext 2/1). Returns the CIGAR as
// (length, op) pairs with op 0=M, 1=I, 2=D. Re-aligning normal reads through this
// makes their repeat gap-fragmentation match the tumor side.
vector<pair<int, int>> Caller::ksw_align(const string &ref, const string &query) {
  vector<pair<int, int>> ops;
  uint tl = ref.size(), ql = query.size();
  if (tl == 0 || ql == 0)
    return ops;
  int gapo = 6, gape = 2, gapo2 = 26, gape2 = 1;
  int8_t a = 1, b = -4;
  int8_t mat[25] = {a, b, b, b, 0, b, a, b, b, 0, b, b, a,
                    b, 0, b, b, b, a, 0, 0, 0, 0, 0, 0};
  uint8_t *ts = (uint8_t *)malloc(tl);
  uint8_t *qs = (uint8_t *)malloc(ql);
  for (uint i = 0; i < tl; ++i)
    ts[i] = _char26_table[(uint8_t)ref[i]];
  for (uint i = 0; i < ql; ++i)
    qs[i] = _char26_table[(uint8_t)query[i]];
  ksw_extz_t ez;
  memset(&ez, 0, sizeof(ksw_extz_t));
  ksw_extd2_sse(0, ql, qs, tl, ts, 5, mat, gapo, gape, gapo2, gape2, -1, -1, -1,
                0, &ez);
  for (int i = 0; i < ez.n_cigar; ++i)
    ops.push_back({(int)(ez.cigar[i] >> 4), (int)(ez.cigar[i] & 0xf)});
  free(ts);
  free(qs);
  free(ez.cigar);
  return ops;
}

// Best-scoring extension of `query` along `target`, both anchored at their
// first base (ksw2 extension mode, the scoring of ksw_align). Returns the
// query bases it covers; *t_len gets the target bases.
static int ksw_ext_len(const string &target, const string &query, int *t_len) {
  *t_len = 0;
  const int tl = (int)target.size(), ql = (int)query.size();
  if (tl == 0 || ql == 0)
    return 0;
  int gapo = 6, gape = 2, gapo2 = 26, gape2 = 1;
  int8_t a = 1, b = -4;
  int8_t mat[25] = {a, b, b, b, 0, b, a, b, b, 0, b, b, a,
                    b, 0, b, b, b, a, 0, 0, 0, 0, 0, 0};
  uint8_t *ts = (uint8_t *)malloc(tl);
  uint8_t *qs = (uint8_t *)malloc(ql);
  for (int i = 0; i < tl; ++i)
    ts[i] = _char26_table[(uint8_t)target[i]];
  for (int i = 0; i < ql; ++i)
    qs[i] = _char26_table[(uint8_t)query[i]];
  ksw_extz_t ez;
  memset(&ez, 0, sizeof(ksw_extz_t));
  ksw_extd2_sse(0, ql, qs, tl, ts, 5, mat, gapo, gape, gapo2, gape2, -1, -1, 0,
                KSW_EZ_EXTZ_ONLY | KSW_EZ_SCORE_ONLY, &ez);
  int q_len = 0;
  if (ez.mqe_t >= 0 && ez.mqe >= (int)ez.max) { // the whole query extends
    q_len = ql;
    *t_len = ez.mqe_t + 1;
  } else if (ez.max > 0) {
    q_len = ez.max_q + 1;
    *t_len = ez.max_t + 1;
  }
  free(ts);
  free(qs);
  free(ez.cigar);
  return q_len;
}

// A tandem duplication found by the POA path as an insertion.
//
// When the tumour carries two copies of a segment [a, b] that the reference
// has once, the consensus aligns to the reference with the extra copy as an
// insertion, and the aligner places it anywhere inside [a, b]: the inserted
// sequence S, at a point x, is then ref[x+1, b] followed by ref[a, x], a
// rotation of the copy. The same allele written at x is a different interval
// for every benchmark (an INS is read as [POS, POS+SVLEN]) and a second record
// when the clipped path also calls the duplication.
//
// The test is by alignment, because the consensus carries small indels that
// stop any exact comparison: S's prefix is extended along the reference right
// of x, S's suffix (reversed) along the reference left of x. S is a copy of
// the segment around x when the two extensions cover it, up to min_ratio (the
// fraction that already makes two lengths the same allele). Then:
//   - the record moves to the left end of the copy, S rotated accordingly (its
//     bases are kept). The move is at most |S|, by construction: full
//     left-alignment could run through a whole tandem array;
//   - if the segment is a single copy in the reference, the record is written
//     as the DUP it is (POS before the segment, END its last base), and keeps
//     being measured as the insertion it was called as (measured_as_ins); if
//     the segment is one unit of a longer tandem array (the unit next to it
//     aligns to it, same criterion), this is a repeat expansion and stays INS.
// Runs on the POA records after the germline and SFS-overlap checks, before
// the clipped path, so that the clip exclusion around the record covers both
// breakpoints of the duplication.
void Caller::normalize_tandem_ins(SV &sv) {
  if (sv.type != "INS" || sv.altall.size() < 2 || sv.refall.size() != 1)
    return;
  auto cs = chromosome_seqs.find(sv.chrom);
  auto cl = chrom_len.find(sv.chrom);
  if (cs == chromosome_seqs.end() || cs->second == nullptr ||
      cl == chrom_len.end())
    return;
  const char *seq = cs->second;
  const long clen = cl->second;
  const string S = sv.altall.substr(1);
  const long L = (long)S.size();
  const long x = sv.s; // 1-based; the insertion follows base x
  if (x < 1 || x > clen)
    return;
  // right of x: 1-based x+1.. = 0-based x..; left of x: 1-based ..x = 0-based ..x-1
  const long rlen = min(2 * L, clen - x);
  const long lbeg = max(0L, x - 2 * L);
  const string right(seq + x, rlen);
  string left(seq + lbeg, x - lbeg);
  int t1 = 0, t2 = 0;
  const int m1 = ksw_ext_len(right, S, &t1);
  string rS(S.rbegin(), S.rend()), rleft(left.rbegin(), left.rend());
  const int m2 = ksw_ext_len(rleft, rS, &t2);
  if ((double)(m1 + m2) < config->min_ratio * L)
    return;
  // S = S[0, m1) (right of x) + S[m1, L) (left of x): the copy starts L - m1
  // bases before x.
  const long r = L - m1;
  const long pos = x - r; // the insertion now follows base pos
  if (pos < 1 || pos + 2 * L > clen)
    return;
  const string rot = S.substr(m1) + S.substr(0, m1);
  // Is the segment ref[pos+1, pos+L] one unit of a tandem array?
  const string seg(seq + pos, L);
  const string next(seq + pos + L, L);
  const long pbeg = max(0L, pos - L);
  const string prev(seq + pbeg, pos - pbeg);
  string rseg(seg.rbegin(), seg.rend()), rprev(prev.rbegin(), prev.rend());
  int u1 = 0, u2 = 0;
  const bool array = ksw_ext_len(next, seg, &u1) >= config->min_ratio * L ||
                     ksw_ext_len(rprev, rseg, &u2) >= config->min_ratio * L;
  const string refbase(seq + pos - 1, 1);
  sv.s = (uint)pos;
  sv.refall = refbase;
  if (array) {
    sv.altall = refbase + rot;
    sv.e = sv.s;
  } else {
    sv.type = "DUP";
    sv.altall = "<DUP>";
    sv.e = sv.s + (int)L;
    sv.measured_as_ins = true;
  }
  sv.idx = sv.type + "_" + sv.chrom + ":" + to_string(sv.s) + "-" +
           to_string(sv.e) + "_" + to_string(abs(sv.l));
  spdlog::debug("[TANDEM_INS] {}:{} len={} m1={} m2={} -> {} {}:{}", sv.chrom,
                x, L, m1, m2, array ? "INS" : "DUP", sv.chrom, sv.s);
#pragma omp critical(tandem_log)
  {
    if (array)
      ++n_tandem_ins;
    else
      ++n_tandem_dup;
    tandem_shifts.push_back(r);
  }
}

// Re-align a single normal read's window around sv with ksw_align and report
// whether it carries an indel of sv's type with concordant size. This defeats the
// minimap2-vs-ksw2 gap-placement mismatch that lets fragmented repeat calls evade
// the germline filter.
bool Caller::normal_read_concordant(bam1_t *aln, const string &chrom,
                                    const SV &sv, int cl_s, int cl_e, int want,
                                    float min_ratio_len, int diff_max,
                                    int diff_min_len) {
  auto it = chromosome_seqs.find(chrom);
  if (it == chromosome_seqs.end() || it->second == nullptr)
    return false;
  const char *cseq = it->second;
  long clen = (long)strlen(cseq);
  int sv_len = abs(sv.l);
  // Align over the SAME window the tumor consensus used ([cl_s, cl_e]) so the
  // gap fragmentation in repeats is reproduced identically. Sizing the window to
  // the cluster (not a fixed margin) keeps it tight where clusters are small (so
  // most reads still span it) and wide only in the long repeats that fragment.
  long win_s = (long)cl_s;
  if (win_s < 0)
    win_s = 0;
  long win_e = (long)cl_e + 1;
  if (win_e > clen)
    win_e = clen;
  if (win_e <= win_s)
    return false;
  // read must fully span the window for a clean local re-alignment
  if ((long)aln->core.pos > win_s || (long)(bam_endpos(aln) - 1) < win_e - 1)
    return false;

  // extract the read bases aligned within [win_s, win_e)
  auto cigar_ops = decode_cigar(aln);
  uint8_t *qseq = bam_get_seq(aln);
  long rpos = aln->core.pos; // ref (0-based)
  long qpos = 0;             // query index
  string read_win;
  for (const auto &op : cigar_ops) {
    int l = op.first, bam_op = op.second;
    if (bam_op == BAM_CMATCH || bam_op == BAM_CEQUAL || bam_op == BAM_CDIFF) {
      for (int k = 0; k < l; ++k) {
        if (rpos >= win_s && rpos < win_e)
          read_win += seq_nt16_str[bam_seqi(qseq, qpos)];
        rpos++;
        qpos++;
      }
    } else if (bam_op == BAM_CINS) {
      if (rpos > win_s && rpos <= win_e)
        for (int k = 0; k < l; ++k)
          read_win += seq_nt16_str[bam_seqi(qseq, qpos + k)];
      qpos += l;
    } else if (bam_op == BAM_CDEL || bam_op == BAM_CREF_SKIP) {
      rpos += l;
    } else if (bam_op == BAM_CSOFT_CLIP) {
      qpos += l;
    } // BAM_CHARD_CLIP/PAD: consume nothing
    if (rpos >= win_e)
      break;
  }
  if (read_win.empty())
    return false;

  string ref_win(cseq + win_s, win_e - win_s);
  auto ops2 = ksw_align(ref_win, read_win);

  long rp = win_s; // absolute ref position while walking the re-aligned CIGAR
  for (const auto &o : ops2) {
    int l = o.first, op = o.second; // op: 0=M, 1=I(=BAM_CINS), 2=D(=BAM_CDEL)
    if (op == want) {
      const int nl = l;
      const bool ratio_ok =
          nl >= (int)config->min_sv_length &&
          (float)min(nl, sv_len) / (float)max(nl, sv_len) >= min_ratio_len;
      const bool diff_ok = diff_max > 0 && nl >= diff_min_len &&
                           abs(sv_len - nl) < diff_max;
      if (ratio_ok || diff_ok)
        return true;
    }
    if (op == 0 || op == BAM_CDEL) // M or D consume reference
      rp += l;
  }
  return false;
}

// Read-based germline filter. An SV (INS/DEL) is called germline when at least
// config.germline_min_reads normal reads carry a concordant indel near the
// breakpoint: same type and length ratio >= config.germline_min_ro. Only reads
// with MAPQ >= config.min_mapq (the call threshold) are considered, and at
// most config.germline_max_reads reads are examined per SV to bound cost in
// high-depth/repeat loci (early-exit once enough support is found). The normal
// BAM (config.normal_contigs_bam) may be a normal *reads* BAM; unlike the old
// contig-CIGAR check this sees per-haplotype/per-allele read evidence that the
// assembled contigs miss (e.g. VNTR alleles absent from the unitig set).
bool Caller::is_germline(const SV &sv, const string &chrom, int cl_s, int cl_e,
                         int t) {
  const int want = (sv.type == "INS") ? BAM_CINS
                   : (sv.type == "DEL") ? BAM_CDEL
                                        : -1;
  if (want == -1)
    return false; // read-based filter only handles INS/DEL

  int sv_len = abs(sv.l);
  int sv_end = sv.s + sv_len;
  const int win = 150; // window around the breakpoint
  string region = chrom + ":" + to_string(max(0, sv.s - win)) + "-" +
                  to_string(sv_end + win);
  hts_itr_t *itr =
      sam_itr_querys(_p_normal_idx[t], _p_normal_hdr[t], region.c_str());
  if (!itr)
    return false;

  const float min_ratio_len = config->germline_min_ro;
  // Difference-based germline test (union with the ratio test). diff_max of 0
  // means "use min_sv_length" (so it scales with the calling threshold).
  const int diff_max = config->germline_diff
                           ? (config->germline_diff_max > 0
                                  ? config->germline_diff_max
                                  : (int)config->min_sv_length)
                           : 0;
  const int diff_min_len = config->germline_diff_min_len;
  bam1_t *aln = bam_init1();
  int support = 0;  // normal reads carrying a concordant indel
  int examined = 0; // normal reads passing the flag/MAPQ filter
  bool germline = false;

  while (!germline && sam_itr_next(_p_normal_bam[t], itr, aln) > 0) {
    if (aln->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FUNMAP))
      continue;
    if ((int)aln->core.qual < (int)config->min_mapq)
      continue; // only reads with at least the call min mapq
    if (++examined > config->germline_max_reads)
      break; // cap: bound cost in high-depth/repeat loci
    // read must span the breakpoint to carry the event
    if (aln->core.pos > sv.s || (int)(bam_endpos(aln) - 1) < sv.s)
      continue;

    // A read is concordant if its BAM (minimap2) CIGAR carries the indel OR, with
    // --germline-realign, re-aligning its window with the tumor's ksw2 does. The
    // realign is ADDITIVE (only a fallback when the BAM scan fails), so it can only
    // ADD detections (repeat calls the tumor fragments and the map-hifi CIGAR
    // misses) and never filters fewer reads than the baseline.
    bool read_concordant = false;
    auto cigar_ops = decode_cigar(aln);
    uint rpos = aln->core.pos;
    for (const auto &op : cigar_ops) {
      uint l = op.first;
      int bam_op = op.second;
      bool consumes_ref =
          (bam_op == BAM_CMATCH || bam_op == BAM_CEQUAL ||
           bam_op == BAM_CDIFF || bam_op == BAM_CDEL || bam_op == BAM_CREF_SKIP);
      if (bam_op == want && (int)rpos >= sv.s - win &&
          (int)rpos <= sv_end + win) {
        const int nl = (int)l;
        // Ratio test: normal indel of comparable relative length (>= min_sv_length).
        const bool ratio_ok =
            nl >= (int)config->min_sv_length &&
            (float)min(nl, sv_len) / (float)max(nl, sv_len) >= min_ratio_len;
        // Difference test: normal indel present but a different number of repeat
        // units; catches VNTR/low-complexity jitter the ratio test misses.
        const bool diff_ok = diff_max > 0 && nl >= diff_min_len &&
                             abs(sv_len - nl) < diff_max;
        if (ratio_ok || diff_ok) {
          read_concordant = true;
          break; // one concordant indel per read is enough
        }
      }
      if (consumes_ref)
        rpos += l;
      if ((int)rpos > sv_end + win)
        break; // past the region
    }
    if (!read_concordant && config->germline_realign &&
        (cl_e - cl_s) <= config->germline_realign_max_len)
      read_concordant = normal_read_concordant(
          aln, chrom, sv, cl_s, cl_e, want, min_ratio_len, diff_max, diff_min_len);
    if (read_concordant)
      ++support;
    if (support >= config->germline_min_reads)
      germline = true;
  }

  spdlog::debug("[GERMLINE_CHECK] sv={}:{} type={} sv_len={} | normal_examined={} "
                "concordant={} (min_reads={} min_ratio={:.2f} mapq>={}) -> {}",
                chrom, sv.s, sv.type, sv_len, examined, support,
                config->germline_min_reads, min_ratio_len, config->min_mapq,
                germline ? "GERMLINE" : "somatic");

  bam_destroy1(aln);
  hts_itr_destroy(itr);
  return germline;
}

// Descriptive evidence for the records that will actually be written (see
// CallStats in sv.hpp). Nothing here decides anything.
//
// Why a separate pass instead of collecting inside is_germline(): that function
// is a decision, and it is cheap because it stops at the first concordant
// normal read. Gathering full counts there meant scanning the whole locus for
// every candidate cluster and cost 2.1x runtime. Here the scan runs once and
// reaches the clipped path, which never goes through is_germline() at all and
// accounts for every BND/DUP/INV plus the Mode-B deletions.
static void _read_set(const SV &sv, unordered_set<string> &out) {
  out.clear();
  for (const string *src : {&sv.reads, &sv.sa_reads}) {
    size_t b = 0;
    while (b < src->size()) {
      size_t e = src->find(',', b);
      if (e == string::npos)
        e = src->size();
      if (e > b)
        out.insert(src->substr(b, e - b));
      b = e + 1;
    }
  }
}

// Deletions that two DIFFERENT consensus alignments split apart.
//
// merge_del (see the POA walk) rejoins D ops inside ONE consensus and stops
// there on purpose: "two nearby calls backed by different reads are two events,
// not one". This is the converse case -- two calls backed by the SAME reads are
// one event that the clustering happened to cut in two, because each SFS anchor
// grew its own tiny cluster with its own tiny consensus.
//
// The configuration this addresses is a low-VAF deletion that the alignment
// fragments into pieces: the caller emits two short records whose supporting
// read sets are identical, and neither reproduces the event while their union
// does.
//
// Read-set identity is the entire safety argument, and it is a strict one:
// distinct events are not normally carried by exactly the same molecules. A gap
// cap is still applied, so that two genuinely separate deletions that happen to
// sit on the same molecules do not collapse into one.
void Caller::merge_fragmented_dels(vector<SV> &recs) {
  if (!config->merge_del_xc || recs.size() < 2)
    return;
  vector<SV> out;
  out.reserve(recs.size());
  unordered_set<string> ra, rb;
  size_t n_merged = 0;
  for (size_t i = 0; i < recs.size();) {
    if (recs[i].type != "DEL") {
      out.push_back(recs[i]);
      ++i;
      continue;
    }
    size_t last = i;
    int deleted = abs(recs[i].l);
    _read_set(recs[i], ra);
    while (!ra.empty() && last + 1 < recs.size()) {
      const SV &nxt = recs[last + 1];
      if (nxt.type != "DEL" || nxt.chrom != recs[last].chrom)
        break;
      const int gap = nxt.s - recs[last].e;
      if (gap < 0 || gap > config->merge_del_xc_max_gap)
        break;
      _read_set(nxt, rb);
      if (rb != ra)
        break;
      deleted += abs(nxt.l);
      ++last;
    }
    if (last == i) {
      out.push_back(recs[i]);
      ++i;
      continue;
    }
    const uint start = recs[i].s;
    const uint span = recs[last].e - start;
    // REF = padding base at POS + the span deleted bases (span + 1), as in
    // upstream eb4dcb1; END = POS + span follows from it (SV::SV).
    SV sv = SV("DEL", recs[i].chrom, start,
               string(chromosome_seqs[recs[i].chrom] + start - 1, span + 1),
               string(chromosome_seqs[recs[i].chrom] + start - 1, 1), recs[i].w,
               recs[i].cov, recs[i].ngaps, recs[i].score, recs[i].imprecise,
               span, recs[i].cigar);
    sv.set_cov(recs[i].cov, recs[i].cov0, recs[i].cov1, recs[i].cov2);
    sv.gt = recs[i].gt;
    sv.gtq = recs[i].gtq;
    sv.rvec = recs[i].rvec;
    sv.reads = recs[i].reads;
    sv.sa_reads = recs[i].sa_reads;
    // Additive, like the in-consensus merge: SVLEN stays the full POS..END span
    // and del_kept says how many of those bases the alignments did NOT delete.
    sv.del_parts = (int)(last - i + 1);
    sv.del_kept = (int)span - deleted;
    sv.prov = "merge_del";
    for (size_t k = i; k <= last; ++k)
      sv.prov += "+" + recs[k].prov;
    spdlog::info("[MERGE_DEL_XC] {} + {} more -> {}:{}-{} span={} deleted={} "
                 "kept={} reads={}",
                 recs[i].idx, last - i, sv.chrom, sv.s, sv.e, span, deleted,
                 sv.del_kept, ra.size());
    out.push_back(sv);
    n_merged += last - i;
    i = last + 1;
  }
  if (n_merged) {
    spdlog::info("[MERGE_DEL_XC] {} fragmented deletion(s) absorbed, {} -> {} "
                 "records",
                 n_merged, recs.size(), out.size());
    recs.swap(out);
  }
}

void Caller::collect_call_stats(vector<SV> &recs) {
  if (recs.empty())
    return;
  samFile *tbam = nullptr;
  hts_idx_t *tidx = nullptr;
  bam_hdr_t *thdr = nullptr;
  if (!config->bam.empty()) {
    tbam = hts_open(config->bam.c_str(), "r");
    tidx = tbam ? sam_index_load(tbam, config->bam.c_str()) : nullptr;
    thdr = tbam ? sam_hdr_read(tbam) : nullptr;
  }
  if (!tbam || !tidx || !thdr)
    spdlog::warn("[CALL_STATS] tumour BAM unavailable; HP*/ALEN* left at 0");

  bam1_t *aln = bam_init1();
  // Two independent half-windows, both documented in config.hpp: `win` is gate
  // A's (length-matched germline evidence, plus the alen_med search), `pwin` is
  // gate C's (any same-type indel, centred on the breakpoint). Both were a
  // single hardcoded 150 before. The fetch region must cover the wider of the
  // two or gate C loses reads.
  const int win = config->gate_win;
  const int pwin = config->gate_poly_win;
  const int fwin = max(win, pwin);

  for (SV &sv : recs) {
    // A tandem duplication written as DUP by normalize_tandem_ins is measured
    // as the insertion it was called as (one breakpoint, CIGAR I evidence).
    const string mtype = sv.measured_as_ins ? string("INS") : sv.type;
    const int want = (mtype == "INS")   ? BAM_CINS
                     : (mtype == "DEL") ? BAM_CDEL
                                        : -1;
    const int sv_len = abs(sv.l);
    const string region = sv.chrom + ":" + to_string(max(0, sv.s - fwin)) + "-" +
                          to_string(sv.s + sv_len + fwin);

    // ---- tumour: haplotype and carried length of the supporting reads ----
    // The read set is the one named in the record, so anyone can re-derive
    // these from the VCF plus the BAM.
    //
    // The same pass also counts the REFERENCE reads behind the VAF: primary
    // alignments passing --min-mapq that span a breakpoint and are NOT in the
    // read set. Counting "spanning minus supporting" rather than "spanning"
    // matters for split-read calls: a clipped supporting read usually does not
    // span the breakpoint in its primary alignment, so NSUP/spanning would
    // undercount, or exceed 1. Events with two breakpoints on this record
    // (DEL/DUP/INV) average the two counts, as Severus does; INS and BND have
    // one. The criteria are those of n_exam on the normal side.
    const bool two_bp = sv_len > 0 && (mtype == "DEL" || mtype == "DUP" ||
                                       mtype == "INV");
    const int bp2 = sv.s + sv_len;
    if (tbam && tidx && thdr) {
      unordered_set<string> want_names;
      _read_set(sv, want_names);
      if (!want_names.empty()) {
        hts_itr_t *it = sam_itr_querys(tidx, thdr, region.c_str());
        if (it) {
          unordered_set<string> seen; // a read can have several alignments here
          vector<int> lens;
          int ref1 = 0, ref2 = 0;
          // HP of a supporting read from its PRIMARY alignment in this region
          // only. When the alignments are tagged by read name
          // (whatshap haplotag --tag-supplementary), a supplementary carries the
          // HP/PS of its primary, i.e. of the phase block of the OTHER breakend.
          // Once a junction record lists the reads of both sides, the partner
          // side's reads sit here as supplementaries only, and their HP -- for a
          // BND, the phasing of another chromosome -- would mislead gate B's
          // choice of homologue, and can turn a supported call into LOWPOWER.
          // Such reads count as HP0. DEL, DUP and INV records are unaffected
          // in practice: their region holds the primaries of both sides.
          unordered_map<string, int> primary_hp;
          while (sam_itr_next(tbam, it, aln) > 0) {
            if (aln->core.flag & (BAM_FSECONDARY | BAM_FUNMAP))
              continue;
            string qn = bam_get_qname(aln);
            if (!want_names.count(qn)) {
              // One primary per read, so no deduplication is needed here.
              if (!(aln->core.flag & BAM_FSUPPLEMENTARY) &&
                  (int)aln->core.qual >= (int)config->min_mapq) {
                const int a0 = aln->core.pos, a1 = (int)bam_endpos(aln) - 1;
                if (a0 <= sv.s && a1 >= sv.s)
                  ++ref1;
                if (two_bp && a0 <= bp2 && a1 >= bp2)
                  ++ref2;
              }
              continue;
            }
            if (!(aln->core.flag & BAM_FSUPPLEMENTARY)) {
              uint8_t *hp_aux = bam_aux_get(aln, "HP");
              primary_hp[qn] = hp_aux ? bam_aux2i(hp_aux) : 0;
            }
            if (!seen.insert(qn).second)
              continue;
            if (want == -1)
              continue; // BND/DUP/INV carry no indel to measure
            int best = 0;
            uint rpos = aln->core.pos;
            for (const auto &op : decode_cigar(aln)) {
              const int bam_op = op.second;
              const int l = (int)op.first;
              if (bam_op == want && (int)rpos >= sv.s - win &&
                  (int)rpos <= sv.s + sv_len + win && l > best)
                best = l;
              if (bam_op == BAM_CMATCH || bam_op == BAM_CEQUAL ||
                  bam_op == BAM_CDIFF || bam_op == BAM_CDEL ||
                  bam_op == BAM_CREF_SKIP)
                rpos += l;
            }
            if (best > 0)
              lens.push_back(best);
          }
          for (const string &qn : seen) {
            auto ph = primary_hp.find(qn);
            const int hp = ph == primary_hp.end() ? 0 : ph->second;
            ++(hp == 1 ? sv.stats.hp1 : hp == 2 ? sv.stats.hp2 : sv.stats.hp0);
          }
          sv.stats.n_sup = (int)seen.size();
          // Integer mean, as Severus' DR. Left unset (and VAF absent) when no
          // supporting read was found here: that is a failure to measure, and
          // --min-vaf must not read it as a VAF of 0.
          if (sv.stats.n_sup > 0) {
            sv.stats.t_ref = two_bp ? (ref1 + ref2) / 2 : ref1;
            // A tandem duplication keeps both reference junctions (A|s and
            // e|B) on the ALT allele too: only e|s is new. So t_ref counts the
            // ALT molecules as well, R + V instead of R, and NSUP/(NSUP+t_ref)
            // reads V/(2V+R). Take V back out: against svviz2's VAF this moves
            // the median difference of DUPs from about -0.20 to -0.12, closer
            // to DEL and BND, which have no such ambiguity (about 0). INV does
            // not need it: an ALT read crossing s is
            // clipped there, so it is a supporting read, not a spanning one.
            const int ref = mtype == "DUP"
                                ? max(0, sv.stats.t_ref - sv.stats.n_sup)
                                : sv.stats.t_ref;
            sv.stats.vaf =
                (float)sv.stats.n_sup / (float)(sv.stats.n_sup + ref);
          }
          if (!lens.empty()) {
            sort(lens.begin(), lens.end());
            sv.stats.alen_min = lens.front();
            sv.stats.alen_max = lens.back();
            sv.stats.alen_med = lens[lens.size() / 2];
          }
          hts_itr_destroy(it);
        }
      }
    }

    // ---- normal: how much of each haplotype we sampled, and what it holds ----
    if (!_p_normal_bam)
      continue;
    hts_itr_t *it = sam_itr_querys(_p_normal_idx[0], _p_normal_hdr[0],
                                   region.c_str());
    if (!it)
      continue;
    int spanning = 0, lowq = 0, conc = 0, poly = 0, pclip = 0,
        nhp[3] = {0, 0, 0};
    vector<int> seen_lens;
    while (sam_itr_next(_p_normal_bam[0], it, aln) > 0) {
      if (aln->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FUNMAP))
        continue;
      if ((int)aln->core.qual < (int)config->min_mapq) {
        ++lowq; // counted, not silently dropped: min_mapq can be set high, and
                // in repeats it can hide the germline evidence itself
        continue;
      }
      // Gate C, clipped evidence: a soft clip of at least min_sv_length whose
      // clipped end lies within pwin of the breakpoint. Gate C asks whether the
      // locus is polymorphic in the normal, and a read carrying another allele
      // of it is often clipped there rather than aligned through it (a long
      // insertion, or one whose sequence maps elsewhere): counting CIGAR ops of
      // spanning reads alone misses it. Types gate C covers only (want != -1).
      bool clip_poly = false;
      if (want != -1 && aln->core.n_cigar > 0) {
        const uint32_t *cg = bam_get_cigar(aln);
        const int nc = aln->core.n_cigar;
        const int minl = (int)config->min_sv_length;
        if (bam_cigar_op(cg[0]) == BAM_CSOFT_CLIP &&
            (int)bam_cigar_oplen(cg[0]) >= minl &&
            abs((int)aln->core.pos - sv.s) <= pwin)
          clip_poly = true;
        if (bam_cigar_op(cg[nc - 1]) == BAM_CSOFT_CLIP &&
            (int)bam_cigar_oplen(cg[nc - 1]) >= minl &&
            abs((int)bam_endpos(aln) - sv.s) <= pwin)
          clip_poly = true;
      }
      if (aln->core.pos > sv.s || (int)(bam_endpos(aln) - 1) < sv.s) {
        if (clip_poly)
          ++pclip;
        continue; // must span the breakpoint to carry the event
      }
      ++spanning;
      // Counted for every spanning read, not just the concordant ones: what
      // this answers is how much of each haplotype we sampled, which is what
      // decides whether "absent from the normal" means anything.
      uint8_t *hp_aux = bam_aux_get(aln, "HP");
      int hp = hp_aux ? bam_aux2i(hp_aux) : 0;
      ++nhp[(hp == 1 || hp == 2) ? hp : 0];
      if (want == -1)
        continue;
      bool hit = false;
      bool poly_hit = false;
      uint rpos = aln->core.pos;
      for (const auto &op : decode_cigar(aln)) {
        const int bam_op = op.second;
        const int l = (int)op.first;
        // Gate C numerator. Same op and same size floor as the length-matched
        // test above, but the window is centred on the BREAKPOINT and does NOT
        // span the event: `hit` above may legitimately look across sv_len,
        // because a germline deletion of the same length has its op anywhere in
        // that range, while gate C asks whether THIS LOCUS is polymorphic. With
        // the spanning window a large (tens of kb) deletion is flagged because
        // somewhere inside it the normal carries unrelated germline indels,
        // which says nothing about its breakpoints.
        if (bam_op == want && l >= (int)config->min_sv_length &&
            abs((int)rpos - sv.s) <= pwin)
          poly_hit = true;
        if (bam_op == want && (int)rpos >= sv.s - win &&
            (int)rpos <= sv.s + sv_len + win &&
            l >= (int)config->min_sv_length) {
          // The length is kept whatever it is. is_germline() only reports
          // whether SOME normal indel matched sv.l, so a locus where the normal
          // plainly carries the event at a different length is indistinguishable
          // from an empty one. These lengths make that case visible and let the
          // test be re-run against ALEN instead of SVLEN.
          if (seen_lens.size() < 32)
            seen_lens.push_back(l);
          hit = true;
        }
        if (bam_op == BAM_CMATCH || bam_op == BAM_CEQUAL ||
            bam_op == BAM_CDIFF || bam_op == BAM_CDEL ||
            bam_op == BAM_CREF_SKIP)
          rpos += l;
      }
      if (hit)
        ++conc;
      if (poly_hit || clip_poly)
        ++poly;
    }
    hts_itr_destroy(it);
    sv.stats.n_exam = spanning;
    sv.stats.n_pclip = pclip;
    sv.stats.n_lowq = lowq;
    sv.stats.n_conc = conc;
    sv.stats.n_poly = poly;
    sv.stats.nhp0 = nhp[0];
    sv.stats.nhp1 = nhp[1];
    sv.stats.nhp2 = nhp[2];
    sv.stats.n_lens = seen_lens;
  }

  bam_destroy1(aln);
  if (thdr)
    bam_hdr_destroy(thdr);
  if (tidx)
    hts_idx_destroy(tidx);
  if (tbam)
    hts_close(tbam);
}

// The two post-call gates. Kept apart from collect_call_stats() on purpose:
// that one only describes, this one only decides, so the INFO fields stay
// meaningful even with --no-gates and the thresholds can be re-tuned on the VCF
// without rebuilding.
//
// GATE A -- GERMLINE. The normal carries the same allele, so the call is not
// somatic. Tested against ALEN (what the supporting reads carry) and only
// against SVLEN when no ALEN exists, because the two disagree exactly where the
// in-call germline filter fails: at a VNTR the reported length can differ from
// the length the reads carry, and the normal is then compared against a length
// no read holds. Records that fail the gate are FLAGGED, not dropped -- the
// threshold is empirical -- so the call stays in the file where it can be
// audited, and `bcftools view -f PASS` gives the same set a hard drop would.
//
// GATE B -- LOWPOWER. A germline het sits on ONE haplotype, so the power to
// exclude it is set by the normal depth on THAT haplotype. Zero reads from the
// event's haplotype means "absent from the normal" carries no information, no
// matter how deep the locus looks in total: a locus with several spanning normal
// reads, all of them from the other haplotype, tests nothing. These records are
// NOT dropped -- the
// evidence is missing, not contrary -- they are flagged so that PASS keeps its
// meaning and the record survives in the full callset.
//
// B is evaluated only where A found nothing: power qualifies silence, and there
// is no silence to qualify once the normal has spoken.
void Caller::apply_gates(vector<SV> &recs) {
  if (!config->gates)
    return;
  size_t n_germ = 0, n_low = 0, n_poly_g = 0, n_depth = 0;
  // Gate D needs a reference depth for THIS sample. The median of n_exam over
  // the records of the run gives it without a second pass over the BAM and
  // without any external annotation, and it follows the coverage on its own.
  int depth_ref = 0;
  {
    vector<int> ex;
    for (const SV &sv : recs)
      if (sv.stats.n_exam > 0)
        ex.push_back(sv.stats.n_exam);
    if (!ex.empty()) {
      sort(ex.begin(), ex.end());
      depth_ref = ex[ex.size() / 2];
    }
  }
  for (SV &sv : recs) {
    // ---- gate A ----
    const int L = sv.stats.alen_med > 0 ? sv.stats.alen_med : abs(sv.l);
    int matching = 0;
    if (L > 0) {
      const double tol = max((double)config->min_sv_length,
                             (double)config->gate_tol_frac * L);
      for (int x : sv.stats.n_lens)
        if (abs(x - L) <= tol)
          ++matching;
    }
    if (matching >= config->gate_min_reads) {
      sv.filter = "GERMLINE";
      ++n_germ;
      spdlog::debug("[GATE_A][GERMLINE] {} len_used={} matching_normal={} "
                    "nlens={}",
                    sv.idx, L, matching, sv.stats.n_lens.size());
      continue; // the normal has spoken; gate B only qualifies silence
    }
    // ---- gate C: the locus is length-polymorphic in the normal --------------
    // Gate A above compares LENGTHS, so it cannot fire where the normal carries
    // the locus at a different length -- which at a length-polymorphic locus is
    // the rule, not the exception. Ask a different question: what fraction of
    // spanning normal reads carries a same-type indel AT ALL. Somatic events sit
    // at or near 0; see gate_poly_frac in config.hpp for the threshold and what
    // it deliberately gives up.
    // Normal reads clipped at the breakpoint (n_pclip) are examined and
    // polymorphic: see CallStats::n_pclip.
    const int c_exam = sv.stats.n_exam + max(0, sv.stats.n_pclip);
    const int c_poly = sv.stats.n_poly + max(0, sv.stats.n_pclip);
    if (c_exam > 0 && c_poly >= config->gate_poly_min_reads &&
        (float)c_poly / (float)c_exam >= config->gate_poly_frac) {
      sv.filter = "POLYNORMAL";
      ++n_poly_g;
      spdlog::debug("[GATE_C][POLYNORMAL] {} poly={}/{} (clipped {}) = {:.2f} "
                    "(>= {:.2f})",
                    sv.idx, c_poly, c_exam, sv.stats.n_pclip,
                    (float)c_poly / (float)c_exam, config->gate_poly_frac);
      continue;
    }
    // ---- gate D: mismapping sink -------------------------------------------
    // Where the normal piles up hundreds of times its usual depth, gate C is
    // diluted into silence (hundreds of germline reads out of tens of thousands
    // of spanning reads read as 0.01) and no call at that locus is trustworthy anyway. Distinct FILTER
    // from GERMLINE on purpose: this says the locus is not callable, not that
    // the normal carries the allele.
    if (depth_ref > 0 && sv.stats.n_exam > depth_ref * config->gate_depth_factor) {
      sv.filter = "REPEATDEPTH";
      ++n_depth;
      spdlog::debug("[GATE_D][REPEATDEPTH] {} n_exam={} vs {}x median {}",
                    sv.idx, sv.stats.n_exam, config->gate_depth_factor,
                    depth_ref);
      continue;
    }
    // ---- gate B ----
    // Unphased normal reads do come from one of the two haplotypes: split them
    // in proportion, but with a Beta(1,1) pseudocount. Raw proportions turn a
    // 2-vs-0 count into "the other haplotype has zero depth", and 2 vs 0 is
    // noise, not skew.
    const int a = max(0, sv.stats.nhp1), b = max(0, sv.stats.nhp2),
              u = max(0, sv.stats.nhp0);
    const double d1 = a + u * (double)(a + 1) / (a + b + 2);
    const double d2 = b + u * (double)(b + 1) / (a + b + 2);
    const double miss1 = pow(1.0 - config->gate_q, d1);
    const double miss2 = pow(1.0 - config->gate_q, d2);
    // Which haplotype the event sits on, from its own supporting reads. Reads
    // on both (a homozygous variant, or a repeat where the tagging blends) name
    // no single haplotype, and neither does an untagged record: in both cases
    // average the two, which is the conservative reading.
    const int h1 = sv.stats.hp1, h2 = sv.stats.hp2;
    const int lo = min(h1, h2);
    double p_miss;
    if (h1 + h2 == 0 || (lo >= 2 && (double)lo / (h1 + h2) >= 0.25))
      p_miss = 0.5 * miss1 + 0.5 * miss2;
    else
      p_miss = (h1 > h2) ? miss1 : miss2;
    if (1.0 - p_miss < config->gate_conf) {
      sv.filter = "LOWPOWER";
      ++n_low;
      spdlog::debug("[GATE_B][LOWPOWER] {} hp={}/{} normal_hp={}/{}/{} "
                    "conf={:.4f}",
                    sv.idx, h1, h2, a, b, u, 1.0 - p_miss);
    }
  }
  spdlog::info("[GATES] {} GERMLINE (A), {} POLYNORMAL (C), {} REPEATDEPTH (D), "
               "{} LOWPOWER (B), {} PASS",
               n_germ, n_poly_g, n_depth, n_low,
               recs.size() - n_germ - n_poly_g - n_depth - n_low);
}

// --min-vaf: the tumour-side counterpart of --min-cluster-weight, as a fraction
// of the locus instead of a read count (nanomonsv --min_tumor_VAF, Severus
// --vaf-thr, both 0.05). Independent of --no-gates: it says nothing about the
// normal. Flags, does not drop, for the same reason as the gates: with VAF in
// INFO the threshold can be swept on the VCF without re-running. Only PASS
// records are touched, so LOWVAF means "would otherwise pass", and a record
// whose VAF could not be measured is left as it is.
void Caller::apply_min_vaf(vector<SV> &recs) {
  if (config->min_vaf <= 0)
    return;
  size_t n_low = 0, n_unmeasured = 0;
  for (SV &sv : recs) {
    if (sv.stats.vaf < 0) {
      ++n_unmeasured;
      continue;
    }
    if (sv.filter != "PASS" || sv.stats.vaf >= config->min_vaf)
      continue;
    sv.filter = "LOWVAF";
    ++n_low;
    spdlog::debug("[MIN_VAF][LOWVAF] {} nsup={} tdr={} vaf={:.3f} (< {:.3f})",
                  sv.idx, sv.stats.n_sup, sv.stats.t_ref, sv.stats.vaf,
                  config->min_vaf);
  }
  spdlog::info("[MIN_VAF] {} LOWVAF (VAF < {}), {} without a VAF left as is",
               n_low, config->min_vaf, n_unmeasured);
}

// True if the reference has an N within +-window bp of a (1-based) position.
// chromosome_seqs holds 0-based, null-terminated sequences; a missing chrom
// (e.g. an ALT-contig mate absent from the reference) yields false.
bool Caller::ref_has_N_near(const string &chrom, long pos, int window) const {
  auto it = chromosome_seqs.find(chrom);
  if (it == chromosome_seqs.end() || it->second == nullptr)
    return false;
  const char *seq = it->second;
  long len = (long)strlen(seq);
  if (len == 0)
    return false;
  long c = pos - 1; // 1-based VCF pos -> 0-based index
  long s = c - window; if (s < 0) s = 0;
  long e = c + window; if (e > len - 1) e = len - 1;
  for (long i = s; i <= e; i++)
    if (seq[i] == 'N' || seq[i] == 'n')
      return true;
  return false;
}

// Parse the mate chrom:pos out of a BND ALT such as "N]chr5:1234]" or
// "[chr5:1234[T". Returns false for non-BND or unparseable ALTs.
bool Caller::bnd_mate(const SV &sv, string &mate_chrom, long &mate_pos) const {
  if (sv.type != "BND")
    return false;
  size_t lb = sv.altall.find_first_of("[]");
  size_t rb = sv.altall.find_first_of("[]", lb + 1);
  if (lb == string::npos || rb == string::npos)
    return false;
  string inside = sv.altall.substr(lb + 1, rb - lb - 1); // chrom:pos
  size_t colon = inside.rfind(':');
  if (colon == string::npos)
    return false;
  mate_chrom = inside.substr(0, colon);
  try {
    mate_pos = stol(inside.substr(colon + 1));
  } catch (...) {
    return false;
  }
  return true;
}

// Central exclusion test for a called SV. Drops it when either breakpoint falls
// in the exclusion bed OR lies within +-100 bp of a reference N gap. For BND
// both the primary and the mate breakpoint are tested (the bed check historically
// looked only at the primary end, letting subtelomeric cross-mapping BNDs whose
// mate lands in a gap slip through).
bool Caller::excluded_by_bed_or_N(const SV &sv) const {
  const int NWIN = 100;
  // primary breakpoint(s): sv.s and sv.e cover both ends of DEL/DUP/INV.
  if (config->bed_filter.overlaps(sv.chrom, sv.s, sv.e))
    return true;
  if (ref_has_N_near(sv.chrom, sv.s, NWIN) ||
      ref_has_N_near(sv.chrom, sv.e, NWIN))
    return true;
  if (sv.type == "BND") {
    string mc;
    long mp;
    if (bnd_mate(sv, mc, mp)) {
      if (config->bed_filter.overlaps(mc, mp, mp))
        return true;
      if (ref_has_N_near(mc, mp, NWIN))
        return true;
    }
  }
  return false;
}

// Germline check for clipped-SFS calls (any type). SVDSS called these from a
// read clip whose SA defines the event; the germline equivalent is a normal
// CONTIG split the same way: clipped near the breakpoint with an SA reaching the
// same partner. We confirm germline if some normal contig near sv.s has an SA
// congruent with the SA SVDSS chose. The partner and the required strand
// relationship are reconstructed from the SV geometry per type:
//   - BND: mate chrom:pos from the breakend ALT ("N]chr5:1234]"); any strand.
//   - INV: same chrom, sv.s + |l|; opposite strand (inverted junction).
//   - DEL/DUP: same chrom, sv.s + |l|; same strand.
//   - INS: same chrom, ~sv.s; same strand.
bool Caller::is_germline_breakend(const SV &sv, int t) {
  if (!_p_normal_bam || !_p_normal_idx[t] || !_p_normal_hdr[t])
    return false;

  string mate_chrom;
  long mate_pos = -1;
  // required strand relationship of the contig split: 0 = any, 1 = same, 2 = flip
  int strand_req = 1;
  if (sv.type == "BND") {
    // parse "chrom:pos" inside the bracket notation of altall
    size_t lb = sv.altall.find_first_of("[]");
    size_t rb = sv.altall.find_first_of("[]", lb + 1);
    if (lb == string::npos || rb == string::npos)
      return false;
    string inside = sv.altall.substr(lb + 1, rb - lb - 1); // chrom:pos
    size_t colon = inside.rfind(':');
    if (colon == string::npos)
      return false;
    mate_chrom = inside.substr(0, colon);
    try {
      mate_pos = stol(inside.substr(colon + 1));
    } catch (...) {
      return false;
    }
    strand_req = 0; // translocation orientation not constrained
  } else if (sv.type == "INV") {
    mate_chrom = sv.chrom;
    mate_pos = (long)sv.s + abs(sv.l);
    strand_req = 2;
  } else if (sv.type == "DEL" || sv.type == "DUP") {
    mate_chrom = sv.chrom;
    mate_pos = (long)sv.s + abs(sv.l);
    strand_req = 1;
  } else { // INS
    mate_chrom = sv.chrom;
    // A clipped insertion is a replacement: the SA segment resumes ref_gap bases
    // downstream, not at POS. Assuming adjacency makes the filter blind to any
    // germline replacement whose gap exceeds the search window, however many
    // split reads support it in the normal. ref_gap is 0 for a pure insertion,
    // so this is inert on the POA path.
    mate_pos = (long)sv.s + sv.ref_gap;
    strand_req = 1;
  }
  if (mate_pos < 0)
    return false;

  const int W = 500; // position tolerance (contig vs read, HPC, breakpoint)
  int qs = sv.s > W ? sv.s - W : 0;
  string region =
      sv.chrom + ":" + to_string(qs) + "-" + to_string(sv.s + W);
  hts_itr_t *itr =
      sam_itr_querys(_p_normal_idx[t], _p_normal_hdr[t], region.c_str());
  if (!itr)
    return false;

  bam1_t *aln = bam_init1();
  bool germline = false;
  while (!germline && sam_itr_next(_p_normal_bam[t], itr, aln) > 0) {
    if (aln->core.flag & BAM_FSECONDARY)
      continue;
    uint8_t *sa_tag = bam_aux_get(aln, "SA");
    if (sa_tag == NULL)
      continue;
    bool contig_reverse = (aln->core.flag & BAM_FREVERSE) != 0;
    // Each SA entry: "chrom,pos,strand,CIGAR,mapQ,NM;"
    string sa(bam_aux2Z(sa_tag));
    size_t s = 0;
    while (!germline && s < sa.size()) {
      size_t e = sa.find(';', s);
      if (e == string::npos)
        break;
      string entry = sa.substr(s, e - s);
      s = e + 1;
      // split the 6 comma fields
      size_t c1 = entry.find(','), c2 = entry.find(',', c1 + 1),
             c3 = entry.find(',', c2 + 1), c4 = entry.find(',', c3 + 1);
      if (c1 == string::npos || c2 == string::npos || c3 == string::npos ||
          c4 == string::npos)
        continue;
      string sa_chrom = entry.substr(0, c1);
      long sa_pos;
      try {
        sa_pos = stol(entry.substr(c1 + 1, c2 - c1 - 1));
      } catch (...) {
        continue;
      }
      bool sa_reverse = (entry[c2 + 1] == '-');
      // reference span of the SA from its CIGAR (M/=/X/D/N consume reference)
      string sa_cigar = entry.substr(c3 + 1, c4 - c3 - 1);
      long sa_ref_len = 0, num = 0;
      for (char ch : sa_cigar) {
        if (isdigit((unsigned char)ch))
          num = num * 10 + (ch - '0');
        else {
          if (ch == 'M' || ch == '=' || ch == 'X' || ch == 'D' || ch == 'N')
            sa_ref_len += num;
          num = 0;
        }
      }
      if (sa_chrom != mate_chrom)
        continue;
      bool flip = (sa_reverse != contig_reverse);
      if (strand_req == 2 && !flip) // need an inverted junction
        continue;
      if (strand_req == 1 && flip) // need a same-strand junction
        continue;
      // does the SA alignment reach the partner breakpoint?
      if (sa_pos - W <= mate_pos && mate_pos <= sa_pos + sa_ref_len + W)
        germline = true;
    }
  }
  bam_destroy1(aln);
  hts_itr_destroy(itr);
  return germline;
}

// Call SVs by POA+realignment
void Caller::pcall(const vector<Cluster> &clusters) {
  // Aggregate statistics (info-level summary at the end of the step).
  size_t n_bed_excluded = 0;   // clusters dropped by the BED filter
  size_t n_below_weight = 0;   // clusters with size < min_cluster_weight
  size_t n_passed_weight = 0;  // clusters surviving both filters (eligible)
  size_t n_with_call = 0;      // clusters that produced >=1 reported SV
  // Sub-cluster level breakdown of what happens to eligible clusters.
  size_t n_subclusters = 0;        // sub-clusters produced by the split
  size_t n_sub_below_weight = 0;   // sub-clusters below threshold after split
  size_t n_sub_no_sv = 0;          // sub-clusters whose POA yielded no SV >=min_sv_length
  size_t n_cand_svs = 0;           // candidate SVs from POA (before SV-level filters)
  size_t n_filt_lowoverlap = 0;    // candidate SVs dropped: low original-SFS overlap
  size_t n_filt_germline = 0;      // candidate SVs dropped: germline match
#pragma omp parallel for num_threads(config->threads) schedule(static, 1)
  for (size_t i = 0; i < clusters.size(); i++) {
    int t = omp_get_thread_num();
    const Cluster &cluster = clusters[i];

    if (config->bed_filter.overlaps(cluster.chrom, cluster.s, cluster.e)) {
      spdlog::debug(
          "[CALLER_FILTER][BED_EXCLUSION] chrom={} interval={}-{} reads={}",
          cluster.chrom, cluster.s, cluster.e, cluster.size());
#pragma omp atomic
      ++n_bed_excluded;
      continue;
    }

    if (cluster.size() < config->min_cluster_weight) {
      spdlog::debug(
          "[CALLER_FILTER][MIN_CLUSTER_WEIGHT] chrom={} interval={}-{} reads={} threshold={}",
          cluster.chrom, cluster.s, cluster.e, cluster.size(),
          config->min_cluster_weight);
#pragma omp atomic
      ++n_below_weight;
      continue;
    }
#pragma omp atomic
    ++n_passed_weight;
    size_t svs_before = _p_svs[t].size(); // to detect if this cluster calls
    string chrom = cluster.chrom;

    const vector<Cluster> &subclusters = split_cluster(cluster);
    string split_sizes;
    for (const auto &sub : subclusters) {
      if (!split_sizes.empty())
        split_sizes += ",";
      split_sizes += to_string(sub.size());
    }
    spdlog::debug(
        "[CALLER_SPLIT][RESULT] chrom={} interval={}-{} original_reads={} subclusters={} sizes={}",
        cluster.chrom, cluster.s, cluster.e, cluster.size(), subclusters.size(),
        split_sizes);
#pragma omp atomic
    n_subclusters += subclusters.size();

    // Calling from one or two clusters
    for (const Cluster &cl : subclusters) {
      const string psrc = "S:" + chrom + ":" + to_string(cl.s) + "-" + to_string(cl.e);
      if (!config->call_provenance.empty())
        _p_prov[t].push_back("EVAL\tsfs_subcluster\t" + psrc + "\t" +
                             to_string(cl.size()) + "\t" + to_string(cl.size()) +
                             "\t" + (cl.size() >= config->min_cluster_weight ? "1" : "0"));
      if (cl.size() < config->min_cluster_weight) {
        spdlog::debug(
            "[CALLER_FILTER][MIN_CLUSTER_WEIGHT_POST_SPLIT] chrom={} interval={}-{} subcluster_reads={} threshold={}",
            cluster.chrom, cluster.s, cluster.e, cl.size(),
            config->min_cluster_weight);
#pragma omp atomic
        ++n_sub_below_weight;
        continue; // subcluster below threshold: discard, do not call
      }

      string ref = string(chromosome_seqs[chrom] + cl.s, cl.e - cl.s + 1);
      const vector<string> cl_seqs = cl.get_seqs();
      const vector<string> cl_names = cl.get_names();

      // One iteration per POA consensus. Without diploid_poa this runs once with
      // all reads (identical to the previous single-consensus behaviour); with
      // it, a heterozygous cluster yields one iteration per allele, each carrying
      // only its own reads so weight/germline are computed per allele.
      for (const PoaCons &pc : run_poa(cl_seqs)) {
      const int allele_w = (int)pc.read_ids.size();
      if (allele_w < config->min_cluster_weight) {
#pragma omp atomic
        ++n_sub_below_weight;
        continue; // allele below threshold after splitting
      }
      vector<string> allele_names;
      allele_names.reserve(pc.read_ids.size());
      for (int _idx : pc.read_ids)
        if (_idx >= 0 && _idx < (int)cl_names.size())
          allele_names.push_back(cl_names[_idx]);

      vector<SV> _svs;
      const string &consensus = pc.seq;

      // ksw2 stuff - TODO: move to a separate function
      // asm20 scoring (minimap2): match=1 mis=-4 gapo=6,26 gape=2,1.
      // Matches the map-hifi read aligner; avoids asm10's harsh -9 mismatch
      // that fragments single insertions in tandem repeats into spurious pairs.
      int sc_mch = 1, sc_mis = -4, gapo = 6, gape = 2, gapo2 = 26, gape2 = 1;
      int8_t a = (int8_t)sc_mch,
             b = sc_mis < 0 ? (int8_t)sc_mis : -(int8_t)sc_mis; // a>0 and b<0
      int8_t mat[25] = {a, b, b, b, 0, b, a, b, b, 0, b, b, a,
                        b, 0, b, b, b, a, 0, 0, 0, 0, 0, 0};
      uint tl = ref.size(), ql = consensus.size();
      uint8_t *ts = (uint8_t *)malloc(tl);
      uint8_t *qs = (uint8_t *)malloc(ql);
      for (i = 0; i < tl; ++i)
        ts[i] = _char26_table[(uint8_t)ref[i]]; // encode to 0/1/2/3
      for (i = 0; i < ql; ++i)
        qs[i] = _char26_table[(uint8_t)consensus[i]];

      ksw_extz_t ez;
      memset(&ez, 0, sizeof(ksw_extz_t));
      ksw_extd2_sse(0, ql, qs, tl, ts, 5, mat, gapo, gape, gapo2, gape2, -1, -1,
                    -1, 0, &ez);

      int score = ez.score;
      string cigar_str = "";
      for (int i = 0; i < ez.n_cigar; ++i) {
        cigar_str += to_string(ez.cigar[i] >> 4) + "MID"[ez.cigar[i] & 0xf];
      }
      _p_alignments[t].push_back(
          Consensus(consensus, cigar_str, chrom, cl.s, cl.e));

      // -- Extracting SVs
      uint rpos = cl.s; // position on reference
      uint cpos = 0;    // position on consensus
      CIGAR cigar;
      cigar.parse_cigar(cigar_str.c_str());
      int nv = 0;
      // Deletions are collected first and emitted after the walk, so that D ops
      // split apart by a short aligned stretch can be joined back into one
      // event (see config.merge_del). Everything here belongs to one consensus
      // alignment, which is exactly the scope the merge must not exceed: two
      // nearby calls backed by different reads are two events, not one.
      struct DelOp {
        uint rpos;
        uint len;
        uint kept_before; // M/=/X bases since the previous qualifying D op
      };
      vector<DelOp> del_ops;
      uint kept_run = 0; // aligned bases seen since the last qualifying D op
      for (const auto &cigar_pair : cigar.ops) {
        uint l = cigar_pair.first;
        char op = cigar_pair.second;
        if (op == '=' || op == 'M') {
          rpos += l;
          cpos += l;
          kept_run += l;
        } else if (op == 'I') {
          if (l >= config->min_sv_length) {
            SV sv = SV("INS", cl.chrom, rpos,
                       string(chromosome_seqs[chrom] + rpos - 1, 1),
                       string(chromosome_seqs[chrom] + rpos - 1, 1) +
                           consensus.substr(cpos, l),
                       allele_w, cl.cov, nv, score, false, l, cigar_str);
            sv.add_reads(allele_names);
            sv.prov = "poa|" + psrc + "|w=" + to_string(allele_w);
            _svs.push_back(sv);
            nv++;
          }
          cpos += l;
        } else if (op == 'D') {
          if (l >= config->min_sv_length) {
            del_ops.push_back({rpos, l, kept_run});
            kept_run = 0;
          }
          // A D op below min_sv_length deletes reference bases just like a big
          // one: it must not count towards kept_run, or DELKEPT would claim the
          // alignment kept bases it dropped.
          rpos += l;
        }
      }
      for (size_t d = 0; d < del_ops.size();) {
        size_t last = d;
        uint deleted = del_ops[d].len; // deleted bases in the group so far
        uint kept = 0;
        while (config->merge_del && last + 1 < del_ops.size()) {
          const DelOp &nxt = del_ops[last + 1];
          uint gap = nxt.rpos - (del_ops[last].rpos + del_ops[last].len);
          if ((int)gap > config->merge_del_max_gap ||
              gap > config->merge_del_max_gap_frac * deleted)
            break;
          deleted += nxt.len;
          kept += nxt.kept_before;
          ++last;
        }
        const uint start = del_ops[d].rpos;
        const uint span = del_ops[last].rpos + del_ops[last].len - start;
        // REF = padding base + span deleted bases (upstream eb4dcb1)
        SV sv = SV("DEL", cl.chrom, start,
                   string(chromosome_seqs[chrom] + start - 1, span + 1),
                   string(chromosome_seqs[chrom] + start - 1, 1), allele_w,
                   cl.cov, nv, score, false, span, cigar_str);
        if (last > d) {
          sv.del_parts = (int)(last - d + 1);
          sv.del_kept = (int)kept;
          spdlog::debug("[CALLER_MERGE_DEL] chrom={} start={} span={} parts={} "
                        "kept={} w={}",
                        cl.chrom, start, span, sv.del_parts, sv.del_kept,
                        allele_w);
        }
        sv.add_reads(allele_names);
        sv.prov = "poa|" + psrc + "|w=" + to_string(allele_w);
        _svs.push_back(sv);
        nv++;
        d = last + 1;
      }
      if (_svs.empty()) {
#pragma omp atomic
        ++n_sub_no_sv;
      } else {
#pragma omp atomic
        n_cand_svs += _svs.size();
      }
      for (size_t v = 0; v < _svs.size(); v++) {
        _svs[v].ngaps = nv;
        _svs[v].set_gt("0/1", 100);
        _svs[v].set_cov(cl.cov, cl.cov0, cl.cov1, cl.cov2);
        _svs[v].set_rvec(cluster.reads);
      }
      for (const SV &sv : _svs) {
        if (config->require_sfs_overlap &&
            count_overlapping_original_sfs(cluster, cl, sv) <
                2) {
          spdlog::debug(
              "[CALLER_FILTER][LOW_ORIG_SFS_OVERLAP] chrom={} sv_start={} sv_end={} type={} cluster_interval={}:{}-{}",
              sv.chrom, sv.s, sv.e, sv.type, cluster.chrom, cluster.s,
              cluster.e);
#pragma omp atomic
          ++n_filt_lowoverlap;
          continue;
        }
        if (_p_normal_bam && is_germline(sv, chrom, cl.s, cl.e, t)) {
          spdlog::debug(
              "[CALLER_FILTER][GERMLINE] chrom={} sv_start={} sv_end={} type={} len={}",
              sv.chrom, sv.s, sv.e, sv.type, sv.l);
#pragma omp atomic
          ++n_filt_germline;
          if (!config->call_provenance.empty())
            _p_prov[t].push_back("DISCARD\tgermline\t" + sv.idx + "\t" + sv.prov);
          // Record the germline region so that clip-based calls near this
          // event are also suppressed by filter_tooclose_clips().
          _p_germline_regions[t].push_back(
              std::make_tuple(sv.chrom, sv.s, sv.s + abs(sv.l)));
          continue;
        }
        SV out = sv;
        normalize_tandem_ins(out);
        _p_svs[t].push_back(out);
      }
      free(ts);
      free(qs);
      free(ez.cigar); // ksw allocates with km=0 -> standard malloc
      } // end per-consensus loop
    }
    if (_p_svs[t].size() > svs_before) {
#pragma omp atomic
      ++n_with_call;
    }
  }
  spdlog::info(
      "[CALLER_STATS] clusters: total={} bed_excluded={} below_weight(<{})={} "
      "passed_weight={} produced_call={}",
      clusters.size(), n_bed_excluded, config->min_cluster_weight,
      n_below_weight, n_passed_weight, n_with_call);
  spdlog::info(
      "[CALLER_STATS] subclusters: total={} below_weight_post_split={} "
      "no_sv_from_poa={} | candidate_svs={} filtered_lowoverlap={} "
      "filtered_germline={} kept={}",
      n_subclusters, n_sub_below_weight, n_sub_no_sv, n_cand_svs,
      n_filt_lowoverlap, n_filt_germline,
      n_cand_svs - n_filt_lowoverlap - n_filt_germline);
}

int Caller::count_overlapping_original_sfs(const Cluster &cluster,
                                           const Cluster &subcluster,
                                           const SV &sv) const {
  const vector<string> sub_reads = subcluster.get_names();
  if (sub_reads.empty())
    return 0;
  unordered_set<string> subread_set(sub_reads.begin(), sub_reads.end());
  int count = 0;
  for (const SFS &sfs : cluster.SFSs) {
    if (subread_set.find(sfs.qname) == subread_set.end())
      continue;
    bool overlaps = false;
    if (!sfs.orig_intervals.empty()) {
      for (const auto &interval : sfs.orig_intervals) {
        if (interval.first <= sv.e && interval.second >= sv.s) {
          overlaps = true;
          break;
        }
      }
    } else {
      if (sfs.rs <= sv.e && sfs.re >= sv.s)
        overlaps = true;
    }
    if (overlaps)
      count++;
  }
  return count;
}

// Clean same SV reported twice
// Two POA records of one event (two haplotype subclusters,
// or two clusters of the same event) become one record whose supporting reads
// are the UNION of the two, never the sum, so that a read is counted once.
// `keep` keeps every other field. WEIGHT, the number of supporting reads on the
// POA path, becomes the size of the union; it never drops below keep's own
// weight (a read can contribute two subreads to one cluster, so |reads| may be
// below allele_w).
static void merge_poa_support(SV &keep, const SV &other) {
  union_names(keep.reads, other.reads);
  union_names(keep.sa_reads, other.sa_reads);
  keep.w = max(keep.w, (uint)count_names(keep.reads));
}

void Caller::clean_dups() {
  vector<SV> _svs;
  string last_chrom = "";
  int last_pos = -1;
  string last_refall = "";
  string last_altall = "";
  for (size_t i = 0; i < svs.size(); i++) {
    if (last_chrom != svs[i].chrom || last_pos != svs[i].s ||
        last_refall != svs[i].refall || last_altall != svs[i].altall)
      _svs.push_back(svs[i]);
    else {
      // sv_total_order puts the larger WEIGHT first: the kept record is it.
      const uint w_before = _svs.back().w;
      merge_poa_support(_svs.back(), svs[i]);
      spdlog::debug("[CALLER_DUPS][W1_UNION] {}:{} {} w={}+{} -> {}",
                    svs[i].chrom, svs[i].s, svs[i].type, w_before, svs[i].w,
                    _svs.back().w);
    }
    last_chrom = svs[i].chrom;
    last_pos = svs[i].s;
    last_refall = svs[i].refall;
    last_altall = svs[i].altall;
  }
  svs.clear();
  svs.insert(svs.begin(), _svs.begin(), _svs.end());
}

/* Merge close and similar SVs */
void Caller::filter_sv_chains() {
  if (svs.size() < 2)
    return;

  vector<SV> _svs;
  SV prev = svs[0];
  // prev's OWN weight. Every comparison below uses it, not prev.w: the merged
  // record's WEIGHT grows to the union of the reads, and comparing a third
  // duplicate against that would stop chains of 3+ duplicates from merging.
  uint prev_w0 = prev.w;
  // Merge sv into the chain: the winner (larger own weight) carries on as prev
  // and takes the loser's reads.
  auto absorb = [&](const SV &sv) {
    if (sv.w > prev_w0) {
      SV np = sv;
      merge_poa_support(np, prev);
      prev = np;
      prev_w0 = sv.w;
    } else {
      merge_poa_support(prev, sv);
    }
  };
  for (size_t i = 1; i < svs.size(); i++) {
    const SV &sv = svs[i];
    bool merged = false;
    if (sv.chrom == prev.chrom && sv.s - prev.e < 2 * sv.l &&
        prev.type == sv.type) {
      double w_r =
          min((double)sv.w, (double)prev_w0) / max((double)sv.w, (double)prev_w0);
      double l_r =
          min((double)sv.l, (double)prev.l) / max((double)sv.l, (double)prev.l);
      int d = sv.s - prev.s;
      // bypass weight ratio check when calls land at the same position:
      // they are duplicates from different clusters of the same event
      bool weight_ok = (d == 0) || (w_r >= 0.9);
      if (d < 100 && weight_ok &&
          l_r >= config->min_ratio) {
        double sim;
        if (sv.type == "DEL")
          sim = rapidfuzz::fuzz::ratio(sv.refall, prev.refall);
        else
          sim = rapidfuzz::fuzz::ratio(sv.altall, prev.altall);
        if (sim > 70) {
          spdlog::debug("[CALLER_CHAIN][MERGE] chrom={} prev_start={} prev_w={} new_start={} new_w={} type={} sim={:.1f} keep={}",
                        sv.chrom, prev.s, prev_w0, sv.s, sv.w, sv.type, sim,
                        sv.w > prev_w0 ? "new" : "prev");
          // keep the winner as prev and continue comparing — this correctly
          // handles chains of 3+ duplicates without the reset-skip bug
          absorb(sv);
          merged = true;
        }
      }
    }
    // Reciprocal-overlap merge for imprecise (clipped) duplicates of the same
    // event. The length-ratio gate above is too strict for clipped calls, whose
    // breakpoints/lengths are approximate: a real DEL detected from both clip
    // sides can land at slightly different coordinates (length ratio just below
    // min_ratio) and survive as a redundant call. Here we merge same-type
    // imprecise SVs whose reference intervals reciprocally overlap (>= 0.7).
    if (!merged && sv.imprecise && prev.imprecise && sv.type == prev.type &&
        sv.chrom == prev.chrom) {
      long long ov = (long long)min(sv.e, prev.e) - (long long)max(sv.s, prev.s);
      long long un = (long long)max(sv.e, prev.e) - (long long)min(sv.s, prev.s);
      double ro = (un > 0) ? (double)ov / (double)un : 0.0;
      if (ov > 0 && ro >= 0.7) {
        spdlog::debug("[CALLER_CHAIN][RO_MERGE] chrom={} prev_start={} prev_w={} "
                      "new_start={} new_w={} type={} ro={:.2f} keep={}",
                      sv.chrom, prev.s, prev_w0, sv.s, sv.w, sv.type, ro,
                      sv.w > prev_w0 ? "new" : "prev");
        absorb(sv);
        merged = true;
      }
    }
    if (!merged) {
      _svs.push_back(prev);
      prev = sv;
      prev_w0 = sv.w;
    }
  }
  _svs.push_back(prev);
  svs.clear();
  svs.insert(svs.begin(), _svs.begin(), _svs.end());
}

void Caller::print_vcf_header() {
  cout << "##fileformat=VCFv4.2" << endl;
  cout << "##source=VESPA " << VESPA_VERSION << endl;
  cout << "##reference=ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/"
          "data_collections/HGSVC2/technical/reference/"
          "20200513_hg38_NoALT/"
          "hg38.no_alt.fa.gz"
       << endl;
  for (size_t i = 0; i < chromosomes.size(); ++i) {
    cout << "##contig=<ID=" << chromosomes[i]
         << ",length=" << strlen(chromosome_seqs[chromosomes[i]]) << ">"
         << endl;
  }
  cout << "##FILTER=<ID=PASS,Description=\"All filters passed\">" << endl;
  cout << "##FILTER=<ID=GERMLINE,Description=\"At least --gate-min-reads "
          "normal reads carry the same allele (compared against ALEN, or SVLEN "
          "when no ALEN exists): the call is not somatic\">"
       << endl;
  cout << "##FILTER=<ID=LOWPOWER,Description=\"Too few normal reads on the "
          "haplotype the event sits on for its absence from the normal to be "
          "informative: not evidence of germline, absence of evidence\">"
       << endl;
  cout << "##FILTER=<ID=POLYNORMAL,Description=\"The locus is length-polymorphic in the normal: at least gate_poly_frac of the spanning normal reads carry a same-type indel, regardless of its size (gate C).\">"
       << endl;
  cout << "##FILTER=<ID=LOWVAF,Description=\"Tumour VAF (INFO/VAF) below "
          "--min-vaf\">"
       << endl;
  cout << "##FILTER=<ID=REPEATDEPTH,Description=\"Normal spanning depth exceeds gate_depth_factor times the median over the run: a mismapping sink, not a callable locus (gate D).\">"
       << endl;
  cout << "##INFO=<ID=VARTYPE,Number=A,Type=String,Description=\"Variant "
          "class\">"
       << endl;
  cout << "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Variant "
          "type\">"
       << endl;
  cout << "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="
          "\"Number of inserted, duplicated, inverted or deleted bases "
          "(negative for DEL), per VCF 4.4. For a deletion this is the "
          "deleted reference span; any bases inserted at the junction are "
          "reported separately in SVINSLEN/SVINSSEQ and are NOT netted out "
          "of SVLEN or END\">"
       << endl;
  cout << "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End "
          "position of "
          "the variant described in this record\">"
       << endl;
  cout << "##INFO=<ID=SVINSLEN,Number=1,Type=Integer,Description=\"Length "
          "of insertion\">"
       << endl;
  cout << "##INFO=<ID=SVINSSEQ,Number=1,Type=String,Description=\"Sequence "
          "of insertion. For clipped-read calls this is taken from the "
          "supporting read whose insertion length matches SVINSLEN, not from "
          "a consensus: the clipped path performs no assembly\">"
       << endl;
  cout << "##INFO=<ID=REFGAP,Number=1,Type=Integer,Description=\"Reference "
          "bases replaced by a clipped insertion. The two split alignments "
          "resume REFGAP bases apart, so POS+REFGAP is the partner breakpoint; "
          "SVLEN reports only the net inserted length (query gap minus REFGAP). "
          "Absent for pure insertions\">"
       << endl;
  cout << "##INFO=<ID=HOMLEN,Number=1,Type=Integer,Description=\"Length of "
          "base pair identical homology at event breakpoints\">"
       << endl;
  cout << "##INFO=<ID=HOMSEQ,Number=1,Type=String,Description=\"Sequence of "
          "base pair identical homology at event breakpoints\">"
       << endl;
  cout << "##INFO=<ID=DELPARTS,Number=1,Type=Integer,Description=\"Number of "
          "D operations of the same consensus alignment merged into this "
          "deletion. Absent when the record came from a single D operation\">"
       << endl;
  cout << "##INFO=<ID=DELKEPT,Number=1,Type=Integer,Description=\"Reference "
          "bases between the merged D operations that the alignment does not "
          "delete. SVLEN and END span the whole POS..END interval, so DELKEPT "
          "of them are retained; CIGAR holds the exact structure\">"
       << endl;
  cout << "##INFO=<ID=WEIGHT,Number=1,Type=Integer,Description=\"Number "
          "of "
          "alignments supporting this record\">"
       << endl;
  cout << "##INFO=<ID=COV,Number=1,Type=Integer,Description=\"Total "
          "number of "
          "alignments covering this locus\">"
       << endl;
  cout << "##INFO=<ID=COV0,Number=1,Type=Integer,Description=\"Total "
          "number of "
          "alignments covering this locus (no HP)\">"
       << endl;
  cout << "##INFO=<ID=COV1,Number=1,Type=Integer,Description=\"Total "
          "number of "
          "alignments covering this locus (HP=1)\">"
       << endl;
  cout << "##INFO=<ID=COV2,Number=1,Type=Integer,Description=\"Total "
          "number of "
          "alignments covering this locus (HP=2)\">"
       << endl;
  // Germline/somatic evidence (see CallStats in sv.hpp). Descriptive only: no
  // record is filtered on any of these.
  cout << "##INFO=<ID=HP1,Number=1,Type=Integer,Description=\"Supporting "
          "reads of this record with HP=1\">"
       << endl;
  cout << "##INFO=<ID=HP2,Number=1,Type=Integer,Description=\"Supporting "
          "reads of this record with HP=2\">"
       << endl;
  cout << "##INFO=<ID=HP0,Number=1,Type=Integer,Description=\"Supporting "
          "reads of this record with no HP tag\">"
       << endl;
  cout << "##INFO=<ID=NSUP,Number=1,Type=Integer,Description=\"Supporting "
          "reads located in the tumour BAM at this locus\">"
       << endl;
  cout << "##INFO=<ID=TDR,Number=1,Type=Integer,Description=\"Tumour reads "
          "passing --min-mapq that span the breakpoint and do not support this "
          "record (primary alignments; mean of the two breakpoints for "
          "DEL/DUP/INV)\">"
       << endl;
  cout << "##INFO=<ID=VAF,Number=1,Type=Float,Description=\"Tumour variant "
          "allele fraction, NSUP/(NSUP+TDR); for DUP NSUP/(NSUP+max(0,TDR-NSUP)), "
          "since a tandem duplication keeps both reference junctions on the "
          "ALT allele. Absent when no supporting read was found in the tumour "
          "BAM\">"
       << endl;
  cout << "##INFO=<ID=ALEN,Number=1,Type=Integer,Description=\"Median "
          "same-type indel length carried by the supporting reads (0 for "
          "BND/DUP/INV). Comparable with NLENS; may differ from SVLEN\">"
       << endl;
  cout << "##INFO=<ID=ALENMIN,Number=1,Type=Integer,Description=\"Shortest "
          "indel length among the supporting reads\">"
       << endl;
  cout << "##INFO=<ID=ALENMAX,Number=1,Type=Integer,Description=\"Longest "
          "indel length among the supporting reads\">"
       << endl;
  cout << "##INFO=<ID=NEXAM,Number=1,Type=Integer,Description=\"Normal reads "
          "passing MAPQ and spanning the breakpoint (germline filter)\">"
       << endl;
  cout << "##INFO=<ID=NLOWQ,Number=1,Type=Integer,Description=\"Normal reads "
          "discarded for MAPQ below --min-mapq\">"
       << endl;
  cout << "##INFO=<ID=NCONC,Number=1,Type=Integer,Description=\"Normal reads "
          "carrying a same-type indel of at least --min-sv-length, whatever "
          "its length\">"
       << endl;
  cout << "##INFO=<ID=NHP1,Number=1,Type=Integer,Description=\"Spanning normal "
          "reads with HP=1\">"
       << endl;
  cout << "##INFO=<ID=NHP2,Number=1,Type=Integer,Description=\"Spanning normal "
          "reads with HP=2\">"
       << endl;
  cout << "##INFO=<ID=NHP0,Number=1,Type=Integer,Description=\"Spanning normal "
          "reads with no HP tag\">"
       << endl;
  cout << "##INFO=<ID=NPOLY,Number=1,Type=Integer,Description=\"Spanning "
          "normal reads carrying a same-type indel >= min_sv_length anywhere in "
          "the window, with no length comparison against this call. NPOLY/NEXAM "
          "is what gate C thresholds (with NPCLIP).\">" << endl;
  cout << "##INFO=<ID=NPCLIP,Number=1,Type=Integer,Description=\"Normal reads "
          "soft-clipped (>= min_sv_length) at the breakpoint that do not span it. "
          "Gate C: (NPOLY+NPCLIP)/(NEXAM+NPCLIP)\">" << endl;
  cout << "##INFO=<ID=NLENS,Number=.,Type=Integer,Description=\"Lengths of "
          "same-type indels seen in normal reads near the breakpoint\">"
       << endl;
  cout << "##INFO=<ID=AS,Number=1,Type=Integer,Description=\"Alignment "
          "score\">"
       << endl;
  cout << "##INFO=<ID=NV,Number=1,Type=Integer,Description=\"Number of "
          "variations on same consensus\">"
       << endl;
  cout << "##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="
          "\"Imprecise "
          "structural variation\">"
       << endl;
  cout << "##INFO=<ID=CIGAR,Number=A,Type=String,Description=\"CIGAR of "
          "consensus\">"
       << endl;
  cout << "##INFO=<ID=READS,Number=.,Type=String,Description=\"Reads "
          "identifiers supporting the call\">"
       << endl;
    cout << "##INFO=<ID=SA_READS,Number=.,Type=String,Description=\"Reads "
      "with supplementary alignments supporting the call\">"
         << endl;
  cout << "##INFO=<ID=RVEC,Number=.,Type=String,Description=\"Reads vector "
          "used by genotyper\">"
       << endl;
  cout << "##INFO=<ID=MATEID,Number=.,Type=String,Description=\"ID of the "
          "record holding the other breakend of this BND junction\">"
       << endl;
  cout << "##INFO=<ID=MATEINFERRED,Number=0,Type=Flag,Description=\"BND "
          "breakend not observed: built as the other side of a junction seen "
          "from its MATEID record only, whose evidence it carries\">"
       << endl;
  cout << "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
       << endl;
  cout << "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype "
          "quality\">"
       << endl;
  cout << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDEFAULT"
       << endl;
}
