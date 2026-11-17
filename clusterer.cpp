#include "clusterer.hpp"
#include "io_check.hpp"

#include <algorithm>
#include <cassert>
#include <numeric>

namespace {

// Max query gap (or overlap) between two consecutive segments of a read for
// their junction to be considered (see ChainJunction), and for a segment below
// min_mapq to count as bracketed by its neighbours. A larger gap hides an
// unaligned piece of the read (too short for an SA, or below min_mapq and not
// bracketed), so the junction is composite. Real junctions have gaps up to
// ~20 bp.
constexpr uint CHAIN_MAX_QGAP = 50;

// Min mapq of a bracketed segment (see `bracketed` in extend_alignment). Below
// it the aligner has an equally good or nearly equally good placement
// elsewhere, so the segment's position does not locate its junctions.
#ifndef BRACKET_MIN_MAPQ_VALUE
#define BRACKET_MIN_MAPQ_VALUE 1
#endif
constexpr int BRACKET_MIN_MAPQ = BRACKET_MIN_MAPQ_VALUE;

struct SAEntry {
  string chrom;
  uint pos;       // 1-based (SAM spec)
  bool reverse;
  int mapq;
  uint ref_len;
  uint query_start; // offset in SA's own (aligned) orientation
  uint query_len;
};

// Parse a single SA entry "chr,pos,strand,CIGAR,mapQ,NM".
// Returns false if malformed or below min_mapq.
static bool parse_sa_entry(const string &entry, int min_mapq, SAEntry &out) {
  size_t p1 = entry.find(',');
  if (p1 == string::npos) return false;
  size_t p2 = entry.find(',', p1 + 1);
  if (p2 == string::npos) return false;
  size_t p3 = entry.find(',', p2 + 1);
  if (p3 == string::npos) return false;
  size_t p4 = entry.find(',', p3 + 1);
  if (p4 == string::npos) return false;
  size_t p5 = entry.find(',', p4 + 1);
  if (p5 == string::npos) return false;

  out.chrom = entry.substr(0, p1);
  try {
    out.pos = stoul(entry.substr(p1 + 1, p2 - p1 - 1));
    out.mapq = stoi(entry.substr(p4 + 1, p5 - p4 - 1));
  } catch (...) { return false; }
  if (out.mapq < min_mapq) return false;
  out.reverse = (entry[p2 + 1] == '-');

  string sa_cigar = entry.substr(p3 + 1, p4 - p3 - 1);
  out.ref_len = 0;
  out.query_start = 0;
  out.query_len = 0;
  int num = 0;
  bool first_clip_seen = false;
  for (char c : sa_cigar) {
    if (isdigit(c)) {
      num = num * 10 + (c - '0');
    } else {
      if (c == 'S' || c == 'H') {
        if (!first_clip_seen && out.query_len == 0)
          out.query_start = num;
        first_clip_seen = true;
      } else if (c == 'M' || c == '=' || c == 'X') {
        out.ref_len += num;
        out.query_len += num;
        first_clip_seen = true;
      } else if (c == 'I') {
        out.query_len += num;
        first_clip_seen = true;
      } else if (c == 'D' || c == 'N') {
        out.ref_len += num;
        first_clip_seen = true;
      }
      num = 0;
    }
  }
  return true;
}

} // namespace

Clusterer::Clusterer(unordered_map<string, vector<SFS>> *_SFSs,
                     bool _sfs_from_fasta) {
  SFSs = _SFSs;
  sfs_from_fasta = _sfs_from_fasta;
  config = Configuration::getInstance();
}

void Clusterer::run() {
  // 0. Open BAM
  bam_file = hts_open(config->bam.c_str(), "r");
  bam_index = sam_index_load(bam_file, config->bam.c_str());
  bam_header = sam_hdr_read(bam_file);
  bgzf_mt(bam_file->fp.bgzf, 8, 1);

  // 1. Place SFSs on reference genome by extracting subalignments from read
  // alignments and extending them using unique k-mers
  spdlog::info("Placing SFSs on reference genome");
  _p_clips.resize(config->threads);
  _p_chain.resize(config->threads);
  _p_extended_sfs.resize(config->threads);
  align_and_extend();
  for (int i = 0; i < config->threads; i++) {
    for (const auto &extsfs : _p_extended_sfs[i]) {
      spdlog::debug("[SFS_FILTER][PLACED] chrom={} read={} sfs_qs={} "
                    "sfs_len={} rs={} re={} qs={} qe={}",
                    extsfs.chrom, extsfs.qname, extsfs.qs, extsfs.l, extsfs.rs,
                    extsfs.re, extsfs.qs, extsfs.qe);
      extended_SFSs.push_back(extsfs);
    }
    // Append: prepending shifts the whole Clip vector for every thread block.
    clips.insert(clips.end(), _p_clips[i].begin(), _p_clips[i].end());
    chain_junctions.insert(chain_junctions.end(), _p_chain[i].begin(),
                           _p_chain[i].end());
  }
  // Same reason as the clips below: the per-thread concatenation depends on
  // --threads, and the aggregation downstream is greedy in input order.
  sort(chain_junctions.begin(), chain_junctions.end(),
       [](const ChainJunction &a, const ChainJunction &b) {
         return tie(a.ca, a.a_left, a.cb, a.b_left, a.pa, a.pb, a.name) <
                tie(b.ca, b.a_left, b.cb, b.b_left, b.pa, b.pb, b.name);
       });
  spdlog::info("[CLIP_CHAIN] {} SFS-crossed junctions between supplementary "
               "segments",
               chain_junctions.size());
  // Canonical (thread-independent) order for the clips: the first consumers in
  // Clipper::call are order-sensitive (remove_duplicates() keeps the first clip
  // per read; combine() iterates an unordered_map filled in input order).
  // Clip::operator< compares `p` alone, so it is not a total order.
  sort(clips.begin(), clips.end(), [](const Clip &a, const Clip &b) {
    if (a.chrom != b.chrom)
      return a.chrom < b.chrom;
    if (a.p != b.p)
      return a.p < b.p;
    if (a.starting != b.starting)
      return a.starting < b.starting;
    if (a.l != b.l)
      return a.l < b.l;
    return a.name < b.name;
  });
  spdlog::info("{}/{}/{} unplaced SFSs. {} erroneus SFSs. {} clipped SFSs.",
               unplaced, s_unplaced, e_unplaced, unknown, clips.size());
  spdlog::info("[CLIP_SA_OVERLAP] {} SFSs placed on the primary but running "
               "into the bases it shares with the joined segment: sent to the "
               "clips.",
               sa_overlap);

  // 2. Cluster SFSs by proximity
  spdlog::info("Clustering {} SFSs..", extended_SFSs.size());
  cluster_by_proximity();
  // Clipped SFSs inside a sink go too (the chain junctions stay: a junction
  // with one end in a sink can still be a real event).
  if (!sink_mask.empty()) {
    const size_t before = clips.size();
    clips.erase(remove_if(clips.begin(), clips.end(),
                          [&](const Clip &c) {
                            return sink_mask.contains(c.chrom, (int)c.p);
                          }),
                clips.end());
    spdlog::info("[SINK] {} of {} clipped SFSs masked.", before - clips.size(),
                 before);
  }
  map<pair<int, int>, Cluster> _ext_clusters;
  for (const auto &cluster : _p_sfs_clusters)
    clusters.push_back(Cluster(cluster));

  // 3. Extend SFSs inside each cluster to force them to start/end at same
  // reference position
  spdlog::info("Extending {} clusters..", clusters.size());
  fill_clusters();
  spdlog::info(
      "Filtered {} SFSs. Filtered {} clusters. Filtered {} global clusters.",
      unextended, small_clusters, small_clusters_2);

  // 4. Store clusters to file
  if (config->clusters.compare("") != 0) {
    spdlog::info("Storing clusters to {}", config->clusters);
    store_clusters();
  }

  sam_close(bam_file);
}

/* Extract alignment of SFSs from corresponding read alignment and extend them
 * using unique k-mers in the w-bp flanking regions */
void Clusterer::align_and_extend() {
  // Initializing
  for (int i = 0; i < 2; i++) {
    bam_entries.push_back(vector<vector<bam1_t *>>(config->threads));
    for (int j = 0; j < config->threads; j++)
      for (int k = 0; k < config->batch_size / config->threads; k++)
        bam_entries[i][j].push_back(bam_init1());
  }

  int p = 0;
  int b = 0;
  load_batch(p);
  time_t start_time;
  time_t curr_time;
  time(&start_time);
  bool should_load = true;
  bool should_process = true;
  while (should_process) {
    if (!should_load)
      should_process = false;
#pragma omp parallel for num_threads(config->threads + 1)
    // TODO: avoid additional thread. Make -1 before (same in other classes,
    // with -2)
    for (int i = 0; i < config->threads + 1; i++) {
      int t = omp_get_thread_num();
      if (t == 0) {
        // First thread loads next batch
        if (should_load)
          should_load = load_batch((p + 1) % 2);
      } else
        // Other threads process batch
        process_batch(p, t - 1);
    }
    p += 1;
    p %= 2;
    b += 1;
    time(&curr_time);
    if (curr_time - start_time == 0)
      ++curr_time;
    cerr << "Extended batch " << b << ". Time: " << curr_time - start_time
         << "\r";
  }

  // cleanup
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < config->threads; j++)
      for (int k = 0; k < config->batch_size / config->threads; k++)
        bam_destroy1(bam_entries[i][j][k]);
}

/* Load batch from BAM file and store to input entry p. The logic behind is:
 * fill position i per each thread, then move to position i+1.. */
bool Clusterer::load_batch(int p) {
  int i = 0;
  int nseqs = 0;
  int read_rc = 0;
  while ((read_rc = sam_read1(bam_file, bam_header,
                   bam_entries[p][nseqs % config->threads][i])) >= 0) {
    bam1_t *aln = bam_entries[p][nseqs % config->threads][i];
    if (aln == nullptr) {
      spdlog::critical("nullptr. Why are we here? Please check");
      exit(1);
    }
    if (aln->core.flag & BAM_FUNMAP || aln->core.flag & BAM_FSUPPLEMENTARY ||
        aln->core.flag & BAM_FSECONDARY) {
      spdlog::debug("Non primary alignment.. Is bam file smoothed?");
      continue;
    }
    if (aln->core.qual < config->min_mapq)
      continue;
    char *qname = bam_get_qname(aln);
    if (SFSs->find(qname) == SFSs->end())
      continue;
    ++nseqs;
    if (nseqs % config->threads == 0)
      ++i;
    if (nseqs == config->batch_size)
      return true;
  }
  check_sam_read(read_rc, bam_file);
  // last batch is incomplete since we reached the end of .bam file
  // TODO: can we do like in ping_pong?
  if (nseqs != config->batch_size) {
    for (int j = nseqs % config->threads; j < config->threads; j++)
      for (int _ = i; _ < config->batch_size / config->threads; _++)
        bam_entries[p][j][_] = nullptr;
    for (int j = 0; j < nseqs % config->threads; j++)
      for (int _ = i + 1; _ < config->batch_size / config->threads; _++)
        bam_entries[p][j][_] = nullptr;
  }
  return false;
}

/* Extend the batch of alignments assigned to thread t */
void Clusterer::process_batch(int p, int t) {
  bam1_t *aln;
  for (size_t b = 0; b < bam_entries[p][t].size(); b++) {
    aln = bam_entries[p][t][b];
    if (aln == nullptr)
      break;
    extend_alignment(aln, t);
  }
}

/* Place SFSs on the alignment and extend them using k-mers */
void Clusterer::extend_alignment(bam1_t *aln, int index) {
  char *qname = bam_get_qname(aln);
  uint32_t *cigar = bam_get_cigar(aln);
  int strand = (aln->core.flag & BAM_FREVERSE) ? -1 : 1;
  vector<pair<int, int>> alpairs = get_aligned_pairs(aln);
  string chrom(bam_header->target_name[aln->core.tid]);
  // TODO: do this check while loading the alignments
  if (chromosome_seqs.find(chrom) == chromosome_seqs.end())
    return;
  // DCM: fix rev compl
  // NOTE: we may have more sfs on a clipped read, but all of them will produce
  // the same clip
  pair<uint, uint> lclip = make_pair(0, 0);
  pair<uint, uint> rclip = make_pair(0, 0);
  int last_pos = 0;
  vector<SFS> local_extended_sfs;
  // SFSs with one or both boundaries unplaceable on the primary. Dropped for
  // the primary, but they may cross a junction between two supplementary
  // segments (see ChainJunction).
  vector<pair<int, int>> unplaced_sfs;
  // SFS coordinates from FASTA are forward-strand: flip them on reverse reads
  // and re-sort by qs (last_pos relies on it). From BAM they already match.
  vector<SFS> &read_sfss = SFSs->at(qname);
  if (strand == -1 && sfs_from_fasta) {
    int read_len = aln->core.l_qseq;
    for (SFS &sfs : read_sfss) {
      int old_qs = sfs.qs;
      int old_qe = sfs.qe;
      sfs.qs = read_len - old_qe;
      sfs.qe = read_len - old_qs;
      spdlog::debug("[SFS_FILTER][REV_STRAND] read={} sfs_qs={} sfs_qe={} "
                    "old_qs={} old_qe={} read len={} sfs len={}",
                    qname, sfs.qs, sfs.qe, old_qs, old_qe, read_len, sfs.l);
    }
    sort(read_sfss.begin(), read_sfss.end(),
         [](const SFS &a, const SFS &b) { return a.qs < b.qs; });
  }

  // Parse all SA entries from the SA tag (one read may have multiple
  // supplementary alignments, e.g. complex rearrangements). sa_all keeps every
  // well-formed entry, whatever its mapq: which segment is next to a clip, and
  // whether it can be used, is decided below (pick_best_sa, `bracketed`).
  bool primary_reverse = (aln->core.flag & BAM_FREVERSE) != 0;
  vector<SAEntry> sa_all;
  uint8_t *sa_tag = bam_aux_get(aln, "SA");
  if (sa_tag != NULL) {
    string sa_str(bam_aux2Z(sa_tag));
    size_t s = 0;
    while (s < sa_str.size()) {
      size_t e = sa_str.find(';', s);
      if (e == string::npos) break;
      if (e > s) {
        SAEntry sae;
        if (parse_sa_entry(sa_str.substr(s, e - s), 0, sae))
          sa_all.push_back(sae);
      }
      s = e + 1;
    }
  }

  // Compute primary's aligned query span from CIGAR (independent of SFS).
  uint read_len = aln->core.l_qseq;
  uint primary_q_start = 0;
  uint primary_q_end = read_len;
  if (aln->core.n_cigar > 0) {
    uint first_op = bam_cigar_op(*(cigar + 0));
    uint first_l = bam_cigar_oplen(*(cigar + 0));
    if (first_op == BAM_CSOFT_CLIP || first_op == BAM_CHARD_CLIP)
      primary_q_start = first_l;
    uint last_op = bam_cigar_op(*(cigar + aln->core.n_cigar - 1));
    uint last_l = bam_cigar_oplen(*(cigar + aln->core.n_cigar - 1));
    if (last_op == BAM_CSOFT_CLIP || last_op == BAM_CHARD_CLIP)
      primary_q_end = (read_len > last_l) ? (read_len - last_l) : 0;
  }

  // Convert an SA's query span into the primary's read orientation, so we can
  // compare it against primary_q_start / primary_q_end directly. SA CIGAR is
  // expressed in SA's own aligned orientation; if SA strand differs from primary,
  // its query coordinates need to be flipped onto the primary frame.
  auto sa_qspan_in_primary = [&](const SAEntry &sa) -> pair<uint, uint> {
    if (sa.reverse == primary_reverse)
      return {sa.query_start, sa.query_start + sa.query_len};
    uint sa_end = sa.query_start + sa.query_len;
    uint flipped_end = (read_len > sa.query_start) ? (read_len - sa.query_start) : 0;
    uint flipped_start = (read_len > sa_end) ? (read_len - sa_end) : 0;
    return {flipped_start, flipped_end};
  };

  // The SA whose query span is most adjacent to a primary end on the read
  // (ties: higher mapq, then longer SA reference span), among ALL the entries:
  // it is the segment joined to the primary there, whatever its mapq.
  auto adjacent_sa = [&](uint target, bool match_end) -> int {
    int best = -1;
    long long best_dist = 0;
    for (size_t k = 0; k < sa_all.size(); k++) {
      auto span = sa_qspan_in_primary(sa_all[k]);
      long long d = match_end
          ? abs((long long)span.second - (long long)target)
          : abs((long long)span.first - (long long)target);
      if (best < 0 || d < best_dist) {
        best = (int)k;
        best_dist = d;
      } else if (d == best_dist) {
        const SAEntry &b = sa_all[best];
        const SAEntry &c = sa_all[k];
        if (c.mapq > b.mapq ||
            (c.mapq == b.mapq && c.ref_len > b.ref_len))
          best = (int)k;
      }
    }
    return best;
  };

  // Segments of the read in query order (primary and every SA entry), to tell
  // whether a segment below min_mapq is anchored on both sides.
  struct ReadSeg {
    uint qs, qe;
    int sa; // index in sa_all, -1 for the primary
  };
  vector<ReadSeg> read_segs;
  read_segs.push_back({primary_q_start, primary_q_end, -1});
  for (size_t k = 0; k < sa_all.size(); ++k) {
    auto span = sa_qspan_in_primary(sa_all[k]);
    read_segs.push_back({span.first, span.second, (int)k});
  }
  sort(read_segs.begin(), read_segs.end(),
       [](const ReadSeg &a, const ReadSeg &b) {
         return a.qs != b.qs ? a.qs < b.qs : a.sa < b.sa;
       });
  auto usable = [&](const ReadSeg &g) {
    return g.sa < 0 || sa_all[g.sa].mapq >= config->min_mapq;
  };
  auto qgap = [](uint a, uint b) { return a > b ? a - b : b - a; };
  // A segment below min_mapq is placed with too little confidence to show by
  // itself that the read joins two loci. When the segments next to it on the
  // read (the primary or usable SAs, CHAIN_MAX_QGAP apart at most) are usable,
  // those anchors already show the rearrangement, and the segment only tells
  // where its junctions are: it is "bracketed" and used as a partner.
  auto bracketed = [&](int sa_idx) -> bool {
    for (size_t i = 0; i < read_segs.size(); ++i) {
      if (read_segs[i].sa != sa_idx)
        continue;
      if (i == 0 || i + 1 >= read_segs.size())
        return false;
      const ReadSeg &l = read_segs[i - 1], &m = read_segs[i],
                    &r = read_segs[i + 1];
      return sa_all[sa_idx].mapq >= BRACKET_MIN_MAPQ && usable(l) &&
             usable(r) && qgap(l.qe, m.qs) <= CHAIN_MAX_QGAP &&
             qgap(m.qe, r.qs) <= CHAIN_MAX_QGAP;
    }
    return false;
  };

  // The partner of a clip: the adjacent SA. If its mapq is below min_mapq and
  // it is not bracketed, the partner is unknown and the clip gets no SA (-1).
  // The next usable SA along the read is not a substitute: it is joined to that
  // unplaced segment, not to the clip, and would predict a junction that is not
  // there.
  auto pick_best_sa = [&](uint target, bool match_end) -> int {
    int best = adjacent_sa(target, match_end);
    if (best >= 0 && sa_all[best].mapq < config->min_mapq && !bracketed(best))
      return -1;
    return best;
  };

  // Query interval shared by the primary and the segment joined to it at each
  // soft-clipped end, in the primary's frame: [lov_s, lov_e) at the left end,
  // [rov_s, rov_e) at the right end; empty when the two segments do not
  // overlap on the read. The aligner gives these bases to both segments, so
  // the junction lies inside them.
  uint lov_s = 0, lov_e = 0, rov_s = 0, rov_e = 0;
  if (config->clipped && !sa_all.empty() && aln->core.n_cigar > 0) {
    if (bam_cigar_op(*(cigar + 0)) == BAM_CSOFT_CLIP) {
      int k = adjacent_sa(primary_q_start, true);
      auto span = sa_qspan_in_primary(sa_all[k]);
      // the segment must continue the read past the clip, not lie inside it
      if (span.first < primary_q_start && span.second > primary_q_start) {
        lov_s = primary_q_start;
        lov_e = span.second;
      }
    }
    if (bam_cigar_op(*(cigar + aln->core.n_cigar - 1)) == BAM_CSOFT_CLIP) {
      int k = adjacent_sa(primary_q_end, false);
      auto span = sa_qspan_in_primary(sa_all[k]);
      if (span.second > primary_q_end && span.first < primary_q_end) {
        rov_s = span.first;
        rov_e = primary_q_end;
      }
    }
  }

  for (SFS &sfs : read_sfss) {

    int s = sfs.qs;
    int e = sfs.qs + sfs.l - 1;
    int hp_tag = sfs.htag;
    int aln_start = -1;
    int aln_end = -1;
    vector<pair<int, int>> local_alpairs; // subalignment
    // find start and end of SFS in read's alignment
    int refs = -1;
    int refe = -1;
    for (size_t i = last_pos; i < alpairs.size(); i++) {
      int q = alpairs[i].first;
      int r = alpairs[i].second;
      if (q == -1 || r == -1)
        continue;
      else if (q < s) {
        // here we are getting the last "placed" base before the SFS
        // <= seems more correct to me but using < we are more flexible
        last_pos = i;
        refs = r;
        aln_start = i;
      } else if (q > e) {
        // here we are getting the first "placed" base after the SFS
        // >= seems more correct but using > we are more flexible
        refe = r;
        aln_end = i;
        break;
      }
    }
    // Current SFS is aligned from refs to refe. In case of an insertion, the
    // interval will cover the entire insertion

    // We extract the local alignment of the region of interest
    if (refs == -1 && refe == -1) {
      // we couldn't place the first and the last base, so we skip this -
      // otherwise we'll end up considering the entire read
      spdlog::debug("[SFS_FILTER][UNPLACED] read={} chrom={} sfs_qs={} "
                    "sfs_len={} (both boundaries missing)",
                    qname, chrom, sfs.qs, sfs.l);
      if (config->clipped)
        unplaced_sfs.push_back({s, e});
      // book-keeping only; racy without this (see fill_clusters)
#pragma omp atomic
      ++unplaced;
      continue;
    } else if (refs == -1) {
      if (config->clipped)
        unplaced_sfs.push_back({s, e});
      uint op = bam_cigar_op(*(cigar + 0));
      uint l = bam_cigar_oplen(*(cigar + 0));
      if (op == BAM_CSOFT_CLIP && config->clipped)
        lclip = make_pair(aln->core.pos, l);
      else {
        spdlog::debug("[SFS_FILTER][START_UNPLACED] read={} chrom={} sfs_qs={} "
                      "sfs_len={} (no left boundary)",
                      qname, chrom, sfs.qs, sfs.l);
#pragma omp atomic
        ++s_unplaced;
      }
      continue; // in any case, we skip this SFS
    } else if (refe == -1) {
      if (config->clipped)
        unplaced_sfs.push_back({s, e});
      uint op = bam_cigar_op(*(cigar + aln->core.n_cigar - 1));
      uint l = bam_cigar_oplen(*(cigar + aln->core.n_cigar - 1));
      if (op == BAM_CSOFT_CLIP && config->clipped)
        rclip = make_pair(bam_endpos(aln), l);
      else {
        spdlog::debug("[SFS_FILTER][END_UNPLACED] read={} chrom={} sfs_qs={} "
                      "sfs_len={} (no right boundary)",
                      qname, chrom, sfs.qs, sfs.l);
#pragma omp atomic
        ++e_unplaced;
      }
      continue; // in any case, we skip this SFS
    } else if ((lov_e > lov_s && s < (int)lov_e && e >= (int)lov_e) ||
               (rov_e > rov_s && s < (int)rov_s && e >= (int)rov_s)) {
      // Placed on the primary, but it runs from the bases only the primary
      // aligns into those it shares with the segment joined to it: it crosses
      // the junction, as an SFS running into the soft clip does when the
      // segments do not overlap. An SFS wholly inside the shared bases does
      // not: the read is aligned there at both loci.
      unplaced_sfs.push_back({s, e});
      if (lov_e > lov_s && s < (int)lov_e && e >= (int)lov_e)
        lclip = make_pair(aln->core.pos, bam_cigar_oplen(*(cigar + 0)));
      if (rov_e > rov_s && s < (int)rov_s && e >= (int)rov_s)
        rclip = make_pair(bam_endpos(aln),
                          bam_cigar_oplen(*(cigar + aln->core.n_cigar - 1)));
#pragma omp atomic
      ++sa_overlap;
      continue;
    } else {
      // we placed the first and last base, so we extract the subalignment
      int last_r = refs - 1;
      for (int i = aln_start; i <= aln_end; i++) {
        int q = alpairs[i].first;
        int r = alpairs[i].second;
        if (r == -1) {
          if (refs <= last_r && last_r <= refe)
            local_alpairs.push_back(make_pair(q, r));
        } else {
          last_r = r;
          if (refs <= r && r <= refe)
            local_alpairs.push_back(make_pair(q, r));
        }
        // We break when we found a placed base at or after the reference end
        if (q != -1 && r != -1 && r >= refe)
          break;
      }
    }

    // SFS has been placed and local_alpairs contains the subalignment

    // extract the config->flank pairs preceding the region of interest
    vector<pair<int, int>> pre_alpairs;
    uint n = 0;
    for (int i = aln_start - 1; i >= 0; --i) {
      int q = alpairs[i].first;
      int r = alpairs[i].second;
      pre_alpairs.push_back(make_pair(q, r));
      ++n;
      if (n == config->flank)
        break;
    }
    reverse(pre_alpairs.begin(), pre_alpairs.end());
    // extract the config->flank pairs following the region of interest
    vector<pair<int, int>> post_alpairs;
    n = 0;
    for (uint i = aln_end + 1; i < alpairs.size(); i++) {
      int q = alpairs[i].first;
      int r = alpairs[i].second;
      post_alpairs.push_back(make_pair(q, r));
      ++n;
      if (n == config->flank)
        break;
    }

    // get the unique kmer in the upstream and downstream config->flank bp
    // regions
    pair<int, int> prekmer =
        get_unique_kmers(pre_alpairs, config->ksize, true,
                         chrom); // true for first kmer found (shorter cluster)
    pair<int, int> postkmer =
        get_unique_kmers(post_alpairs, config->ksize, false,
                         chrom); // false for first kmer found (shorter cluster)

    // if we couldn't place a kmer, we just get the entire region
    if (prekmer.first == -1 || prekmer.second == -1) {
      prekmer.first = local_alpairs.front().first;
      prekmer.second = local_alpairs.front().second;
    }
    if (postkmer.first == -1 || postkmer.second == -1) {
      postkmer.first = local_alpairs.back().first;
      postkmer.second = local_alpairs.back().second;
    }
    // if also the entire region is not correctly placed, then we skip it
    // NOTE: I think we can solve this by increasing config->flank.
    if (prekmer.first == -1 || prekmer.second == -1 || postkmer.first == -1 ||
        postkmer.second == -1) {
      spdlog::warn("[SFS_FILTER][UNKNOWN] read={} chrom={} sfs_qs={} "
                   "sfs_len={} (failed fallback placement)",
                   qname, chrom, sfs.qs, sfs.l);
#pragma omp atomic
      ++unknown;
      continue;
    }
    // FIXME: understand why this is happening (seen on whole-genome runs)
    if ((uint)prekmer.second > postkmer.second + config->ksize) {
      spdlog::warn("Error on {}. SFS starting at {} (length {})", qname, sfs.qs,
                   sfs.l);
    } else {
      SFS ext_sfs(string(chrom), string(qname), prekmer.second,
                  postkmer.second + config->ksize, prekmer.first,
                  postkmer.first + config->ksize, hp_tag);
      ext_sfs.add_orig_interval(refs, refe);
      local_extended_sfs.push_back(ext_sfs);
    }
  }
  // When two SFSs are close but not overlapping, we may end up with two
  // overlapping extended SFSs. We need to merge SFSs two by two until we don't
  // need to merge anything
  vector<SFS> merged_extended_sfs;
  for (size_t i = 0; i < local_extended_sfs.size(); ++i) {
    size_t j;
    for (j = 0; j < merged_extended_sfs.size(); ++j) {
      if ((local_extended_sfs.at(i).rs <= merged_extended_sfs.at(j).rs &&
           merged_extended_sfs.at(j).rs <= local_extended_sfs.at(i).re) ||
          (merged_extended_sfs.at(j).rs <= local_extended_sfs.at(i).rs &&
           local_extended_sfs.at(i).rs <= merged_extended_sfs.at(j).re))
        break;
    }
    if (j < merged_extended_sfs.size()) {
      merged_extended_sfs[j].rs =
          min(merged_extended_sfs.at(j).rs, local_extended_sfs.at(i).rs);
      merged_extended_sfs[j].re =
          max(merged_extended_sfs.at(j).re, local_extended_sfs.at(i).re);
      merged_extended_sfs[j].qs =
          min(merged_extended_sfs.at(j).qs, local_extended_sfs.at(i).qs);
      merged_extended_sfs[j].qe =
          max(merged_extended_sfs.at(j).qe, local_extended_sfs.at(i).qe);
      merged_extended_sfs[j].orig_intervals.insert(
          merged_extended_sfs[j].orig_intervals.end(),
          local_extended_sfs.at(i).orig_intervals.begin(),
          local_extended_sfs.at(i).orig_intervals.end());
    } else {
      merged_extended_sfs.push_back(local_extended_sfs.at(i));
    }
  }
  for (const auto &mes : merged_extended_sfs)
    _p_extended_sfs[index].push_back(mes);

  // Junctions between consecutive supplementary segments crossed by an SFS.
  // All spans are in the primary's frame (sa_qspan_in_primary; the SFS were
  // moved into it above), where the primary is forward and an SA is reversed
  // iff its strand differs from the primary's.
  if (config->clipped && sa_all.size() >= 2 && !unplaced_sfs.empty()) {
    struct Seg {
      uint qs, qe;
      const SAEntry *sa;
    };
    // Usable segments and bracketed ones (see `bracketed`); the primary takes
    // part only as a separator: a junction touching it is a clip, already
    // handled below.
    vector<Seg> segs;
    for (const ReadSeg &g : read_segs) {
      if (g.sa < 0)
        segs.push_back({g.qs, g.qe, nullptr});
      else if (usable(g) || bracketed(g.sa))
        segs.push_back({g.qs, g.qe, &sa_all[g.sa]});
    }
    for (size_t k = 0; k + 1 < segs.size(); ++k) {
      const Seg &a = segs[k];
      const Seg &b = segs[k + 1];
      if (a.sa == nullptr || b.sa == nullptr)
        continue;
      const uint lo = min(a.qe, b.qs), hi = max(a.qe, b.qs);
      if (hi - lo > CHAIN_MAX_QGAP)
        continue;
      bool crossed = false;
      for (const auto &u : unplaced_sfs)
        if (u.first <= (int)hi && u.second + 1 >= (int)lo) {
          crossed = true;
          break;
        }
      if (!crossed)
        continue;
      // Leaving `a` and entering `b` along the read. A forward segment is left
      // at its last base (segment to the left of it) and entered at its first;
      // a reversed one the other way round.
      const bool a_rev = a.sa->reverse != primary_reverse;
      const bool b_rev = b.sa->reverse != primary_reverse;
      const uint a_last = a.sa->pos + a.sa->ref_len - 1;
      const uint b_last = b.sa->pos + b.sa->ref_len - 1;
      ChainJunction j;
      j.ca = a.sa->chrom;
      j.pa = a_rev ? a.sa->pos : a_last;
      j.a_left = !a_rev;
      j.cb = b.sa->chrom;
      j.pb = b_rev ? b_last : b.sa->pos;
      j.b_left = b_rev;
      if (tie(j.cb, j.pb) < tie(j.ca, j.pa)) {
        swap(j.ca, j.cb);
        swap(j.pa, j.pb);
        swap(j.a_left, j.b_left);
      }
      j.name = qname;
      _p_chain[index].push_back(std::move(j));
    }
  }

  // Junction geometry: dq (inner unaligned query bases, in the primary's frame;
  // the Clip constructor's fallback is only valid for a same-strand split) and,
  // when dq > 0, the inserted bases.
  //   left  clip: dq = l - span.second;  right clip: dq = span.first - primary_q_end
  // dq > 0 is novel sequence (SVINSLEN/SVINSSEQ), dq < 0 is microhomology
  // (HOMLEN/HOMSEQ, recoverable from the reference).
  auto set_junction = [&](Clip &c, const SAEntry &sa, uint clip_len,
                          bool is_left) {
    auto span = sa_qspan_in_primary(sa);
    long long dq = is_left ? (long long)clip_len - (long long)span.second
                           : (long long)span.first - (long long)primary_q_end;
    c.dq = (int)dq;
    c.dqs.assign(1, c.dq);
    if (dq <= 0)
      return; // microhomology or blunt: nothing novel to store
    // Novel bases, in primary-frame query coordinates. bam_get_seq is stored in
    // the primary's orientation too, so the two frames agree.
    long long qs = is_left ? (long long)span.second : (long long)primary_q_end;
    if (qs < 0 || qs + dq > (long long)read_len)
      return;
    const uint8_t *seq = bam_get_seq(aln);
    string ins;
    ins.reserve((size_t)dq);
    for (long long k = 0; k < dq; k++)
      ins.push_back(seq_nt16_str[bam_seqi(seq, qs + k)]);
    c.ins_seq = std::move(ins);
  };

  if (lclip.second > 0) {
    int best = sa_all.empty() ? -1 : pick_best_sa(primary_q_start, true);
    if (best >= 0) {
      const SAEntry &sa = sa_all[best];
      Clip c(qname, chrom, lclip.first, lclip.second, true, primary_reverse,
             sa.reverse, sa.chrom, sa.pos, sa.ref_len, sa.query_start,
             sa.query_len);
      set_junction(c, sa, lclip.second, true);
      _p_clips[index].push_back(std::move(c));
    } else {
      _p_clips[index].push_back(
          Clip(qname, chrom, lclip.first, lclip.second, true));
    }
  }
  if (rclip.second > 0) {
    int best = sa_all.empty() ? -1 : pick_best_sa(primary_q_end, false);
    if (best >= 0) {
      const SAEntry &sa = sa_all[best];
      Clip c(qname, chrom, rclip.first, rclip.second, false, primary_reverse,
             sa.reverse, sa.chrom, sa.pos, sa.ref_len, sa.query_start,
             sa.query_len);
      set_junction(c, sa, rclip.second, false);
      _p_clips[index].push_back(std::move(c));
    } else {
      _p_clips[index].push_back(
          Clip(qname, chrom, rclip.first, rclip.second, false));
    }
  }
}

/* Get first/last kmer entirely mapped and with a single occurrence in a
 * subalignment of interest. Return the kmer as the initial pair of positions in
 * the alignment */
pair<int, int>
Clusterer::get_unique_kmers(const vector<pair<int, int>> &alpairs, const uint k,
                            const bool from_end, string chrom) {
  if (alpairs.size() < k)
    return make_pair(-1, -1);

  // Do kmer counting in region
  map<string, int> kmers;
  string kmer_seq;
  size_t i = 0;
  while (i < alpairs.size() - k + 1) {
    bool skip = false;
    for (size_t j = i; j < i + k; j++) {
      if (alpairs[j].first == -1 || alpairs[j].second == -1) {
        // we want clean kmers only - ie placed kmers, no insertions or
        // deletions
        skip = true;
        i = j + 1; // jump to next clean/placed position
        break;
      }
    }
    if (skip)
      continue;
    string kmer(chromosome_seqs[chrom] + alpairs[i].second, k);
    ++kmers[kmer];
    ++i;
  }
  // Get first/last kmer with single occurrence
  pair<int, int> last_kmer = make_pair(-1, -1);
  i = 0;
  while (i < alpairs.size() - k + 1) {
    int offset = i;
    if (from_end)
      offset = alpairs.size() - k - i;
    assert(offset >= 0);
    bool skip = false;
    for (size_t j = offset; j < offset + k; j++) {
      if (alpairs[j].first == -1 || alpairs[j].second == -1) {
        skip = true;
        i += (j - offset); // jump to next possible start position
        break;
      }
    }
    if (skip) {
      ++i;
      continue;
    }
    last_kmer = alpairs[offset];
    string kmer(chromosome_seqs[chrom] + alpairs[offset].second, k);
    if (kmers[kmer] == 1)
      break;
    ++i;
  }
  return last_kmer;
}

/* Sink mask (gate D applied before clustering, see sink.hpp). Needs the normal
 * BAM and the gates on. */
void Clusterer::build_sink_mask(const vector<pair<int, int>> &intervals,
                                const vector<Hull> &hulls) {
  sink_mask = SinkMask();
  if (config->normal_contigs_bam.empty() || !config->gates ||
      config->gate_depth_factor <= 0) {
    spdlog::info("[SINK] mask of mismapping sinks off ({}).",
                 config->normal_contigs_bam.empty() ? "no --normal-contigs-bam"
                                                    : "gates off");
    return;
  }
  const double t0 = omp_get_wtime();
  const int ref = SinkMask::reference_depth(
      config->normal_contigs_bam, config->threads, (int)config->min_mapq,
      config->bed_filter);
  if (ref <= 0) {
    spdlog::warn("[SINK] no reference depth: mask off.");
    return;
  }
  // Window centres of the dense intervals.
  vector<pair<string, int>> centres;
  size_t n_dense = 0;
  for (const auto &iv : intervals) {
    if ((size_t)(iv.second - iv.first + 1) < SINK_MIN_SFS)
      continue;
    ++n_dense;
    int lo = numeric_limits<int>::max(), hi = 0;
    for (int j = iv.first; j <= iv.second; ++j) {
      lo = min(lo, hulls[j].s);
      hi = max(hi, hulls[j].e);
    }
    const string &chrom = extended_SFSs[iv.first].chrom;
    for (int w = lo / SINK_WIN; w <= (hi - 1) / SINK_WIN; ++w)
      centres.emplace_back(chrom, w * SINK_WIN + SINK_WIN / 2);
  }
  const vector<int> depth = SinkMask::depth_at(
      config->normal_contigs_bam, config->threads, (int)config->min_mapq,
      centres);
  const long limit = (long)ref * config->gate_depth_factor;
  for (size_t k = 0; k < centres.size(); ++k)
    if (depth[k] > limit)
      sink_mask.add_window(centres[k].first, centres[k].second / SINK_WIN);

  const auto regions = sink_mask.regions();
  for (const auto &r : regions)
    spdlog::info("[SINK] sink {}:{}-{}", r.first, r.second.first,
                 r.second.second);
  spdlog::info("[SINK] {} intervals with >= {} SFSs, {} windows of {} bp "
               "queried; {} sink windows (normal depth > {} x {} = {}) in {} "
               "regions, {} kb. {:.1f} s.",
               n_dense, SINK_MIN_SFS, centres.size(), SINK_WIN,
               sink_mask.size(), config->gate_depth_factor, ref, limit,
               regions.size(), sink_mask.size() * SINK_WIN / 1000,
               omp_get_wtime() - t0);
}

void Clusterer::cluster_by_proximity() {
  if (extended_SFSs.empty()) {
    spdlog::warn(
        "[CLUSTERING] No extended SFSs available. Skipping clustering.");
    _p_sfs_clusters.clear();
    return;
  }

  // Total order on content: SFS::operator< compares (chrom, rs) only, and the
  // input order depends on --threads. Ties would reach the interval anchor
  // `prev_e` and the HAC tie-break. SFS::operator< stays as is: the assembler
  // relies on its empty-chrom special case.
  sort(extended_SFSs.begin(), extended_SFSs.end(),
       [](const SFS &a, const SFS &b) {
         if (a.chrom != b.chrom)
           return a.chrom < b.chrom;
         if (a.rs != b.rs)
           return a.rs < b.rs;
         if (a.re != b.re)
           return a.re < b.re;
         if (a.qs != b.qs)
           return a.qs < b.qs;
         if (a.qe != b.qe)
           return a.qe < b.qe;
         return a.qname < b.qname;
       });
  auto r = max_element(extended_SFSs.begin(), extended_SFSs.end(),
                       [](const SFS &lhs, const SFS &rhs) {
                         return lhs.re - lhs.rs < rhs.re - rhs.rs;
                       });
  int dist;
  if (config->max_cluster_dist > 0) {
    dist = config->max_cluster_dist;
    spdlog::info("Maximum extended SFS length: {}bp. Using user-defined "
                 "separation distance: {}bp.",
                 r->re - r->rs, dist);
  } else {
    dist = (r->re - r->rs) * 1.1;
    spdlog::info(
        "Maximum extended SFS length: {}bp. Using separation distance: {}bp.",
        r->re - r->rs, dist);
  }
  spdlog::debug(
      "[CLUSTERING] Start proximity clustering on {} SFSs with distance={}.",
      extended_SFSs.size(), dist);

  // Cluster SFSs inside dist-bp windows
  int prev_i = 0;
  int prev_e = extended_SFSs[0].re;
  string prev_chrom = extended_SFSs[0].chrom;
  vector<pair<int, int>> intervals;
  for (size_t i = 1; i < extended_SFSs.size(); i++) {
    const auto &sfs = extended_SFSs[i];
    // new chromosome
    if (sfs.chrom != prev_chrom) {
      spdlog::debug("[CLUSTERING][NEW_CHROM] closing interval {}:{}-{} (idx "
                    "{}-{}; n_sfs={})",
                    extended_SFSs[prev_i].chrom, extended_SFSs[prev_i].rs,
                    extended_SFSs[i - 1].re, prev_i, i - 1, (i - prev_i));
      prev_chrom = sfs.chrom;
      intervals.push_back(make_pair(prev_i, i - 1));
      prev_i = i;
      prev_e = sfs.re;
      continue;
    } else {
      if (sfs.rs - prev_e > dist) {
        spdlog::debug("[CLUSTERING][DIST_SPLIT] closing interval {}:{}-{} (idx "
                      "{}-{}; n_sfs={}) gap={} > dist={}",
                      extended_SFSs[prev_i].chrom, extended_SFSs[prev_i].rs,
                      extended_SFSs[i - 1].re, prev_i, i - 1, (i - prev_i),
                      sfs.rs - prev_e, dist);
        intervals.push_back(make_pair(prev_i, i - 1));
        prev_e = sfs.re;
        prev_i = i;
      }
      // else {
      //   prev_e = max(prev_e, sfs.re);
      // }
    }
  }
  intervals.push_back(make_pair(prev_i, extended_SFSs.size() - 1));
  spdlog::debug("[CLUSTERING] Built {} coarse intervals. Last interval "
                "{}:{}-{} (idx {}-{}; n_sfs={})",
                intervals.size(), extended_SFSs[prev_i].chrom,
                extended_SFSs[prev_i].rs, extended_SFSs.back().re, prev_i,
                extended_SFSs.size() - 1, (extended_SFSs.size() - prev_i));

  // Cluster SFS inside each interval: agglomerative clustering on the hulls of
  // the orig_intervals (see hac.hpp). Hulls computed once.
  vector<Hull> hulls(extended_SFSs.size());
  for (size_t j = 0; j < extended_SFSs.size(); ++j) {
    const SFS &sfs = extended_SFSs[j];
    assert(!sfs.orig_intervals.empty());
    int rs = numeric_limits<int>::max();
    int re = 0;
    for (const auto &interval : sfs.orig_intervals) {
      rs = min(rs, interval.first);
      re = max(re, interval.second);
    }
    hulls[j] = {rs, re};
  }

  // Largest intervals first, scheduled dynamically. Results are stored per
  // interval, so the output does not depend on the schedule.
  vector<size_t> by_size(intervals.size());
  iota(by_size.begin(), by_size.end(), 0);
  stable_sort(by_size.begin(), by_size.end(), [&](size_t a, size_t b) {
    return intervals[a].second - intervals[a].first >
           intervals[b].second - intervals[b].first;
  });
  if (!intervals.empty()) {
    const auto &big = intervals[by_size[0]];
    spdlog::info("[CLUSTERING] {} intervals. Largest: {}:{}-{}, {} SFSs.",
                 intervals.size(), extended_SFSs[big.first].chrom,
                 extended_SFSs[big.first].rs, extended_SFSs[big.second].re,
                 big.second - big.first + 1);
  }

  build_sink_mask(intervals, hulls);

  // Use a per-interval vector instead of per-thread maps to avoid
  // thread-dependent clustering results
  vector<map<pair<int, int>, vector<SFS>>> _interval_sfs_clusters(
      intervals.size());
  // Distinct HAC clusters of one interval sharing a span land on the same key
  // below and get merged; counted for the log.
  vector<size_t> _interval_span_merges(intervals.size(), 0);
  vector<HacStats> _interval_hac(intervals.size());
  vector<double> _interval_secs(intervals.size(), 0.0);
  vector<char> _interval_mismatch(intervals.size(), 0); // --hac-check
  vector<size_t> _interval_masked(intervals.size(), 0);  // SFSs in sinks
  const double hac_t0 = omp_get_wtime();
#pragma omp parallel for num_threads(config->threads) schedule(dynamic, 1)
  for (size_t oi = 0; oi < by_size.size(); oi++) {
    const size_t i = by_size[oi];
    int start_j = intervals[i].first;
    int end_j = intervals[i].second;

    // SFSs of the interval that survive the sink mask, in index order.
    vector<int> keep;
    keep.reserve(end_j - start_j + 1);
    for (int j = start_j; j <= end_j; ++j)
      if (sink_mask.empty() ||
          !sink_mask.overlaps(extended_SFSs[j].chrom, hulls[j].s, hulls[j].e))
        keep.push_back(j);
    _interval_masked[i] = (end_j - start_j + 1) - keep.size();
    int n_sfs = keep.size();

    // Base case: we have 0 or 1 SFS, cluster is already done
    if (n_sfs == 0) {
      continue;
    } else if (n_sfs == 1) {
      const SFS &sfs = extended_SFSs[keep[0]];
      _interval_sfs_clusters[i][make_pair(sfs.rs, sfs.re)].push_back(sfs);
      _interval_hac[i].n_components = 1;
      _interval_hac[i].max_comp_m = _interval_hac[i].max_comp_n = 1;
      continue;
    }

    const double t0 = omp_get_wtime();
    vector<Hull> ih;
    ih.reserve(n_sfs);
    for (int j : keep)
      ih.push_back(hulls[j]);
    const vector<vector<int>> cls =
        hac_fast(ih, HacOptions(), &_interval_hac[i]);
    _interval_secs[i] = omp_get_wtime() - t0;
    if (config->hac_check && hac_legacy(ih) != cls)
      _interval_mismatch[i] = 1;

    for (const auto &cl_indices : cls) {
      int low = extended_SFSs[keep[cl_indices[0]]].rs;
      int high = extended_SFSs[keep[cl_indices[0]]].re;

      for (int idx : cl_indices) {
        low = min(low, extended_SFSs[keep[idx]].rs);
        high = max(high, extended_SFSs[keep[idx]].re);
      }
      if (_interval_sfs_clusters[i].count(make_pair(low, high)))
        ++_interval_span_merges[i];

      for (int idx : cl_indices) {
        _interval_sfs_clusters[i][make_pair(low, high)].push_back(
            extended_SFSs[keep[idx]]);
      }
    }
    size_t total_sfs = 0;
    for (const auto &cl : _interval_sfs_clusters[i])
      total_sfs += cl.second.size();
    spdlog::debug("[CLUSTERING][INTERVAL_DONE_HAC] interval_idx={} chrom={} "
                  "idx_range=[{}-{}] clusters={} sfs={}",
                  i, extended_SFSs[intervals[i].first].chrom,
                  intervals[i].first, intervals[i].second,
                  _interval_sfs_clusters[i].size(), total_sfs);
  }
  {
    const double hac_wall = omp_get_wtime() - hac_t0;
    size_t n_comp = 0, big_m = 0, big_n = 0, big_i = 0, slow_i = 0;
    size_t mismatches = 0;
    for (size_t i = 0; i < intervals.size(); i++) {
      n_comp += _interval_hac[i].n_components;
      if (_interval_hac[i].max_comp_m > big_m) {
        big_m = _interval_hac[i].max_comp_m;
        big_n = _interval_hac[i].max_comp_n;
        big_i = i;
      }
      if (_interval_secs[i] > _interval_secs[slow_i])
        slow_i = i;
      if (_interval_mismatch[i]) {
        ++mismatches;
        spdlog::error("[HAC_CHECK] interval {}:{}-{} ({} SFSs): hac_fast and "
                      "hac_legacy differ",
                      extended_SFSs[intervals[i].first].chrom,
                      extended_SFSs[intervals[i].first].rs,
                      extended_SFSs[intervals[i].second].re,
                      intervals[i].second - intervals[i].first + 1);
      }
    }
    if (!intervals.empty()) {
      spdlog::info("[CLUSTERING] HAC: {} intervals, {} overlap components. "
                   "Largest component: {} distinct hulls, {} SFSs ({}:{}-{}). "
                   "Wall time {:.1f} s{}, slowest interval {:.3f} s ({}:{}-{}).",
                   intervals.size(), n_comp, big_m, big_n,
                   extended_SFSs[intervals[big_i].first].chrom,
                   extended_SFSs[intervals[big_i].first].rs,
                   extended_SFSs[intervals[big_i].second].re, hac_wall,
                   config->hac_check ? " (including --hac-check)" : "",
                   _interval_secs[slow_i],
                   extended_SFSs[intervals[slow_i].first].chrom,
                   extended_SFSs[intervals[slow_i].first].rs,
                   extended_SFSs[intervals[slow_i].second].re);
    }
    if (config->hac_check)
      spdlog::info("[HAC_CHECK] {} of {} intervals differ between hac_fast and "
                   "hac_legacy.",
                   mismatches, intervals.size());
    if (!sink_mask.empty()) {
      size_t masked = 0, changed = 0;
      for (size_t i = 0; i < intervals.size(); i++) {
        if (!_interval_masked[i])
          continue;
        masked += _interval_masked[i];
        ++changed;
        spdlog::info("[SINK] interval {}:{}-{}: {} of {} SFSs masked.",
                     extended_SFSs[intervals[i].first].chrom,
                     extended_SFSs[intervals[i].first].rs,
                     extended_SFSs[intervals[i].second].re, _interval_masked[i],
                     intervals[i].second - intervals[i].first + 1);
      }
      spdlog::info("[SINK] {} of {} SFSs masked, in {} intervals; the other "
                   "intervals are clustered as without the mask.",
                   masked, extended_SFSs.size(), changed);
    }
  }
  // Flatten, in genome order, keeping every cluster. `old_lost_*` only counts
  // the clusters a chromosome-less (rs, re) key would have collapsed.
  _p_sfs_clusters.clear();
  map<pair<int, int>, size_t> old_last_size;
  size_t old_lost_clusters = 0, old_lost_sfs = 0, span_merges = 0;
  for (size_t i = 0; i < intervals.size(); i++) {
    span_merges += _interval_span_merges[i];
    for (auto &cluster : _interval_sfs_clusters[i]) {
      auto it = old_last_size.find(cluster.first);
      if (it != old_last_size.end()) {
        ++old_lost_clusters;
        old_lost_sfs += it->second;
        it->second = cluster.second.size();
      } else
        old_last_size.emplace(cluster.first, cluster.second.size());
      _p_sfs_clusters.push_back(std::move(cluster.second));
    }
  }

  size_t total_clusters = _p_sfs_clusters.size();
  size_t total_sfs = 0;
  for (const auto &cluster : _p_sfs_clusters)
    total_sfs += cluster.size();
  spdlog::info("[CLUSTERING] Final clusters={} total_assigned_sfs={}.",
                total_clusters, total_sfs);
  spdlog::info("[CLUSTERING] cross-chromosome span collisions (dropped by the "
               "old flatten, now kept): clusters={} sfs={}. Same-interval span "
               "merges (still merged): {}.",
               old_lost_clusters, old_lost_sfs, span_merges);
}

// /* Assign coverage and read (sub)sequence to each cluster  */
void Clusterer::fill_clusters() {
  // Allocate
  char *seq[config->threads];
  uint32_t len[config->threads];
  bam1_t *_p_aln[config->threads];
  samFile *_p_bam_file[config->threads];
  hts_idx_t *_p_bam_index[config->threads];
  bam_hdr_t *_p_bam_header[config->threads];
  for (int i = 0; i < config->threads; i++) {
    len[i] = 0;
    _p_aln[i] = bam_init1();
    _p_bam_file[i] = hts_open(config->bam.c_str(), "r");
    _p_bam_index[i] = sam_index_load(_p_bam_file[i], config->bam.c_str());
    _p_bam_header[i] = sam_hdr_read(_p_bam_file[i]);
    bgzf_mt(_p_bam_file[i]->fp.bgzf, 8, 1);
  }

  // Book-keeping counters via reduction: unsynchronised member increments are
  // racy, and an atomic would contend on a hot counter.
  size_t n_small = 0, n_unextended = 0, n_small_2 = 0;
#pragma omp parallel for num_threads(config->threads) schedule(static, 1)       \
    reduction(+ : n_small, n_unextended, n_small_2)
  for (size_t i = 0; i < clusters.size(); i++) {
    int t = omp_get_thread_num();
    Cluster &cluster = clusters[i];

    // Force all extended SFSs to start and end at the same position. Build a
    // "global" cluster
    set<string> reads;
    int min_s = numeric_limits<int>::max();
    int max_e = 0;
    for (const SFS &sfs : cluster.SFSs) {
      min_s = min(min_s, sfs.rs);
      max_e = max(max_e, sfs.re);
      reads.insert(sfs.qname);
    }

    size_t cluster_size = reads.size();
    if (cluster_size < config->min_cluster_weight) {
      spdlog::debug("[CLUSTER_FILTER][LOW_WEIGHT_PRE] chrom={} start={} end={} "
                    "uniq_reads={} min_required={}",
                    cluster.chrom, min_s, max_e, cluster_size,
                    config->min_cluster_weight);
      ++n_small;
      continue;
    }

    cluster.set_coordinates(min_s, max_e);

    // Iterate over alignments falling in the cluster region to: (i) get total
    // number of reads and (ii) get SFS sequence, one per read
    vector<int> coverages(3, 0);
    vector<tuple<int, int>> locus_reads;

    string region =
        cluster.chrom + ":" + to_string(min_s) + "-" + to_string(max_e);
    hts_itr_t *itr =
        sam_itr_querys(_p_bam_index[t], _p_bam_header[t], region.c_str());
    int read_rc = 0;
    while ((read_rc = sam_itr_next(_p_bam_file[t], itr, _p_aln[t])) > 0) {
      bam1_t *aln = _p_aln[t];
      if (aln->core.flag & BAM_FUNMAP || aln->core.flag & BAM_FSUPPLEMENTARY ||
          aln->core.flag & BAM_FSECONDARY)
        continue;
      if (aln->core.qual < config->min_mapq)
        continue;
      int hp_t = bam_aux_get(aln, "HP") != NULL
                     ? bam_aux2i(bam_aux_get(aln, "HP"))
                     : 0;
      ++coverages[hp_t]; // FIXME: this cov takes into account also reads
                         // starting or ending inside the cluster (maybe we
                         // should skip those?)
      locus_reads.push_back(make_tuple(0, hp_t == 0 ? 3 : hp_t));
      char *qname = bam_get_qname(aln);
      if (reads.find(qname) == reads.end())
        // we do not have a SFS on this read at this locus
        continue;
      get<0>(locus_reads.back()) = 1;

      // If we have a SFS on this read, load the read sequence
      uint32_t l = aln->core.l_qseq;
      if (l >= len[t]) {
        if (len[t] != 0)
          free(seq[t]);
        len[t] = l;
        seq[t] = (char *)malloc(l + 1);
      }
      uint8_t *q = bam_get_seq(aln);
      for (uint i = 0; i < l; i++)
        seq[t][i] = seq_nt16_str[bam_seqi(q, i)];
      seq[t][l] = '\0';

      // Extract "global" sequence by getting start/end position on read
      // sequence aligning to start/end of cluster
      vector<pair<int, int>> alpairs = get_aligned_pairs(aln);
      int qs = -1, qe = -1;
      for (int i = alpairs.size() - 1; i >= 0; --i) {
        // finding starting position
        int q = alpairs[i].first;
        int r = alpairs[i].second;
        if (q == -1 || r == -1)
          continue;
        if (r <= min_s) {
          qs = q;
          break;
        }
      }
      for (uint i = 0; i < alpairs.size(); ++i) {
        // finding ending position
        int q = alpairs[i].first;
        int r = alpairs[i].second;
        if (q == -1 || r == -1)
          continue;
        if (r >= max_e) {
          qe = q;
          break;
        }
      }
      if (qs == -1 || qe == -1) {
        // reads starts or ends inside the cluster
        // TODO: get only remaining prefix/suffix? but this may make POA and
        // realignment harder
        spdlog::debug("[SFS_FILTER][UNEXTENDED_IN_CLUSTER] cluster={}:{}-{} "
                      "read={} (cannot project full cluster interval on read)",
                      cluster.chrom, min_s, max_e, qname);
        ++n_unextended;
      } else {
        string _seq(seq[t], qs, qe - qs + 1);
        cluster.add_subread(qname, _seq, hp_t);
      }
    }
    if (itr != nullptr) // a null iterator also returns -2: no reads, as before
      check_sam_read(read_rc, _p_bam_file[t]);
    if (cluster.size() >= config->min_cluster_weight) {
      cluster.set_cov(coverages);
      cluster.set_reads(locus_reads);
    } else {
      spdlog::debug("[CLUSTER_FILTER][LOW_WEIGHT_POST] chrom={} start={} "
                    "end={} subreads={} min_required={}",
                    cluster.chrom, min_s, max_e, cluster.size(),
                    config->min_cluster_weight);
      ++n_small_2;
    }
  }
  small_clusters = n_small;
  unextended = n_unextended;
  small_clusters_2 = n_small_2;

  // clean
  for (int i = 0; i < config->threads; i++) {
    if (len[i] > 0)
      free(seq[i]);
    bam_destroy1(_p_aln[i]);
    sam_close(_p_bam_file[i]);
  }
}

/* Store clusters to file */
void Clusterer::store_clusters() {
  ofstream clofile;
  clofile.open(config->clusters);
  for (const auto &cluster : clusters) {
    // CHECKME: is ending position (cluster.first.second) inclusive? I'm
    // assuming yes
    clofile << cluster.chrom << ":" << cluster.s + 1 << "-" << cluster.e + 1
            << "\t" << cluster.size();
    for (size_t i = 0; i < cluster.size(); ++i)
      clofile << "\t" << cluster.get_name(i) << ":" << cluster.get_seq(i);
    clofile << endl;
  }
  check_output_stream(clofile, config->clusters + " (--clusters)");
  clofile.close();
}