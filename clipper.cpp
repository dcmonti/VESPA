#include "clipper.hpp"
#include "config.hpp"
#include "io_check.hpp"

#include <fstream>
#include <limits>
#include <unordered_set>

namespace {
// Tolerance (bp) for grouping SA positions into the same vote; split
// alignments of one breakpoint agree to within a few tens of bp.
constexpr uint SA_VOTE_POS_TOL = 200;
// Minimum own clip support of a sub-threshold BND cluster before the SA rescue
// (see ClipBndCand). Most such clusters are single reads; without a floor any
// repeat pile-up could be promoted by a few spurious partners.
constexpr uint CLIP_BND_RESCUE_MIN_W = 3;
// Rescue only clusters whose SA-carrying reads are >= 1/N of the clips around
// them (pile_w, whatever the partner): a mappability pile-up has many unrelated
// clips and few SA reads (e.g. 6/20 vs 6/6 for a true junction).
constexpr uint CLIP_BND_RESCUE_MIN_SA_FRAC_INV = 2; // nsa*2 >= pile_w
// Same-chromosome, opposite-strand split alignments whose ends are at least
// this far apart (bp) are emitted as a BND instead of one INV spanning the
// whole gap. Same-strand events are unaffected.
constexpr uint MIN_BND_DIST = 5000000;
// Largest spread (bp) of the clip positions, and of the partner junctions,
// within one clip cluster; two SA groups of one breakend may put their
// junctions this far apart and still count as the same breakend.
constexpr uint CLIP_CLUSTER_R = 1000;

// Median of a per-read statistic: robust to the occasional mismapped outlier.
static int median_int(vector<int> v) {
  if (v.empty())
    return 0;
  size_t mid = v.size() / 2;
  nth_element(v.begin(), v.begin() + mid, v.end());
  return v[mid];
}

// Attach junction detail to a split-read call, alongside SVLEN/END (never
// netted out of them):
//   dq > 0 : novel bases between the segments  -> SVINSLEN / SVINSSEQ
//   dq < 0 : segments overlap in query         -> HOMLEN / HOMSEQ (read off
//            the reference, where homologous bases are by definition)
//   dq = 0 : flush junction, nothing emitted
static void annotate_junction(SV &sv, int dq, const string &ins_seq,
                              const char *ref_at_junction) {
  // Cap the copy and stop at '\0' to stay in bounds near a contig end.
  constexpr int MAX_HOMSEQ = 1000;
  if (dq > 0) {
    sv.ins_len = dq;
    sv.ins_seq = ins_seq;
  } else if (dq < 0) {
    sv.hom_len = -dq;
    if (ref_at_junction != nullptr) {
      int n = min(-dq, MAX_HOMSEQ);
      int k = 0;
      while (k < n && ref_at_junction[k] != '\0')
        ++k;
      sv.hom_seq.assign(ref_at_junction, (size_t)k);
    }
  }
}

// True for an opposite-strand split alignment whose ends are at least
// MIN_BND_DIST apart: emitted as a BND, not as an INV. The chromosome test is
// left to the caller.
static bool far_opposite_strand(const Clip &c) {
  if (c.primary_reverse == c.sa_reverse)
    return false;
  // sa_pos is 1-based (SAM spec); c.p is 0-based (htslib)
  const uint sa_pos0 = c.sa_pos > 0 ? c.sa_pos - 1 : 0;
  const uint dist = (c.p > sa_pos0) ? (c.p - sa_pos0) : (sa_pos0 - c.p);
  return dist >= MIN_BND_DIST;
}

// Coordinate on the SA segment at the clip junction, stable across reads of
// one event (the far end scatters with each read's SA length and would split
// the votes). Same strand: left clip -> SA end, right clip -> SA start.
// Opposite strand (inversion) mirrors it. The same rule holds for every
// partner, same chromosome or not, and matches the mate base of bnd_alt.
static uint sa_junction(const Clip &c) {
  if (c.primary_reverse == c.sa_reverse)
    return c.starting ? (c.sa_pos + c.sa_ref_len) : c.sa_pos;
  return c.starting ? c.sa_pos : (c.sa_pos + c.sa_ref_len);
}

// Breakend ALT for a clip cluster, shared by emission and rescue so they
// cannot disagree. `mate` is the 1-based SA base adjacent to the junction: for
// a same-strand LEFT clip the mate precedes refbase, so it is the segment's
// LAST base (sa_pos + sa_ref_len - 1, not one past it); RIGHT is the mirror.
// ']' keeps the mate piece forward, '[' reverse-complements it.
static string bnd_alt(const Clip &c, bool is_left, const string &refbase) {
  const bool same_strand = (c.primary_reverse == c.sa_reverse);
  const uint sa_last = c.sa_pos + c.sa_ref_len - 1;
  const uint mate = is_left ? (same_strand ? sa_last : c.sa_pos)
                            : (same_strand ? c.sa_pos : sa_last);
  const string br =
      is_left ? (same_strand ? "]" : "[") : (same_strand ? "[" : "]");
  const string m = br + c.sa_chrom + ":" + to_string(mate) + br;
  return is_left ? m + refbase : refbase + m;
}

// --call-provenance: a clip cluster as its two points, the clip position p (1-based) with its
// side, and the partner boundary adjacent to the junction (same formula as bnd_alt, 1-based).
static string clip_src(const Clip &c, bool is_left) {
  string s = "C:" + c.chrom + ":" + to_string(c.p + 1) + ":" + (is_left ? "L" : "R");
  if (c.sa_has_info && c.sa_query_len > 0) {
    const bool same_strand = (c.primary_reverse == c.sa_reverse);
    const uint mate = is_left
                          ? (same_strand ? c.sa_pos + c.sa_ref_len - 1 : c.sa_pos)
                          : (same_strand ? c.sa_pos : c.sa_pos + c.sa_ref_len - 1);
    s += ">" + c.sa_chrom + ":" + to_string(mate);
  }
  return s;
}

// 1-based VCF POS of a clip's breakend (the aligned base next to the clip).
// c.p is the first aligned base for a LEFT clip and one past the last for a
// RIGHT clip (0-based), hence p + 1 vs p. REF is always ref[POS - 1].
static uint bnd_pos(const Clip &c, bool is_left) {
  return is_left ? c.p + 1 : c.p;
}

// One breakend partner seen from either strand of the read: same SA chromosome
// and RELATIVE orientation (primary_reverse XOR sa_reverse). The junction and
// the breakend ALT depend only on that (sa_junction, bnd_alt).
static bool sa_same_orientation(const SAGroup &a, const SAGroup &b) {
  return a.sa_chrom == b.sa_chrom &&
         (a.primary_reverse != a.sa_reverse) ==
             (b.primary_reverse != b.sa_reverse);
}

// Groups of the same breakend: same partner orientation and junctions within
// tol. Junctions further apart are different partner loci, even when every
// group has the same orientation (scattered single votes in a repeat).
static bool sa_same_breakend(const SAGroup &a, const SAGroup &b, uint tol) {
  const long long dj = (long long)a.junction - (long long)b.junction;
  return sa_same_orientation(a, b) && (dj < 0 ? -dj : dj) <= (long long)tol;
}

// Merge group g into the matching group (same partner orientation, junction
// within SA_VOTE_POS_TOL), or append it.
static void sa_group_add(vector<SAGroup> &groups, const SAGroup &g) {
  for (SAGroup &h : groups) {
    if (sa_same_orientation(h, g) &&
        (uint)abs((long long)h.junction - (long long)g.junction) <=
            SA_VOTE_POS_TOL) {
      h.count += g.count;
      h.dqs.insert(h.dqs.end(), g.dqs.begin(), g.dqs.end());
      h.ins_seqs.insert(h.ins_seqs.end(), g.ins_seqs.begin(), g.ins_seqs.end());
      h.ps.insert(h.ps.end(), g.ps.begin(), g.ps.end());
      h.names.insert(h.names.end(), g.names.begin(), g.names.end());
      return;
    }
  }
  groups.push_back(g);
}

static void sa_vote_add(vector<SAGroup> &groups, const Clip &c) {
  // A combined clip votes with the groups of its reads, each read for its own
  // partner; its own SA fields are only the winner of those groups.
  if (!c.sa_groups.empty()) {
    for (const SAGroup &g : c.sa_groups)
      sa_group_add(groups, g);
    return;
  }
  if (!c.sa_has_info)
    return;
  // Weight the vote by the SA-carrying reads, not c.w: in a mappability
  // pile-up one split read would otherwise inherit the whole pile-up's weight.
  uint w = c.sa_names.size() > 0 ? (uint)c.sa_names.size() : 1;
  vector<string> iseqs;
  if (!c.ins_seq.empty())
    iseqs.push_back(c.ins_seq);
  vector<string> gnames = c.sa_names;
  if (gnames.empty() && !c.name.empty())
    gnames.push_back(c.name);
  sa_group_add(groups,
               {c.sa_chrom, c.sa_pos, c.sa_ref_len, c.sa_query_start,
                c.sa_query_len, c.primary_reverse, c.sa_reverse, w,
                sa_junction(c), c.dqs, iseqs, vector<int>(w, (int)c.p),
                gnames});
}

// A group that can yield neither a deletion nor an insertion (reference and
// query gaps both within min_sv_length). A short event folds both breakpoints
// into one cluster, and the clips pointing back at the cluster's own position
// predict a zero-length event; such a group must not out-vote one predicting a
// real interval. Same predicate as the emission branches; shared with
// store_vote_groups.
static bool sa_group_degenerate(const SAGroup &g, const string &clip_chrom,
                                uint clip_pos) {
  if (g.sa_chrom != clip_chrom)
    return false; // cross-contig: the junction is elsewhere, never degenerate
  // Measure from the group's own (median) breakend, not the seed clip.
  const long long pos = g.ps.empty() ? (long long)clip_pos
                                     : (long long)median_int(g.ps);
  long long dR = (long long)g.junction - pos;
  if (dR < 0)
    dR = -dR;
  const long long m = (long long)Configuration::getInstance()->min_sv_length;
  const long long dQ = median_int(g.dqs);
  const bool viable_del = dR > dQ + m;
  const bool viable_ins = dQ > dR + m;
  return !(viable_del || viable_ins);
}

// Higher count wins; a tie goes to a key of the group itself (partner
// chromosome, junction, orientation), never to the order the clips came in.
static bool sa_group_beats(const SAGroup &a, const SAGroup &b) {
  if (a.count != b.count)
    return a.count > b.count;
  if (a.sa_chrom != b.sa_chrom)
    return a.sa_chrom < b.sa_chrom;
  if (a.junction != b.junction)
    return a.junction < b.junction;
  return (a.primary_reverse != a.sa_reverse) <
         (b.primary_reverse != b.sa_reverse);
}

static bool sa_vote_winner(const vector<SAGroup> &groups,
                           const string &clip_chrom, uint clip_pos,
                           SAGroup &winner, int *winner_idx = nullptr) {
  if (groups.empty())
    return false;
  int best = -1;
  for (uint i = 0; i < groups.size(); ++i) {
    if (sa_group_degenerate(groups[i], clip_chrom, clip_pos))
      continue;
    if (best < 0 || sa_group_beats(groups[i], groups[best]))
      best = (int)i;
  }
  if (best < 0) {
    // every group is degenerate: keep the prior behaviour (plain max vote)
    best = 0;
    for (uint i = 1; i < groups.size(); ++i)
      if (sa_group_beats(groups[i], groups[best]))
        best = (int)i;
  }
  winner = groups[best];
  if (winner_idx != nullptr)
    *winner_idx = best;
  return true;
}

static void apply_sa_winner(Clip &clip, const SAGroup &w,
                            const vector<SAGroup> &groups, uint tol) {
  clip.sa_has_info = true;
  clip.primary_reverse = w.primary_reverse;
  clip.sa_reverse = w.sa_reverse;
  clip.sa_chrom = w.sa_chrom;
  clip.sa_pos = w.sa_pos;
  clip.sa_ref_len = w.sa_ref_len;
  clip.sa_query_start = w.sa_query_start;
  clip.sa_query_len = w.sa_query_len;
  // dq is the winners' median; never recompute it from the cluster-level l.
  clip.dqs = w.dqs;
  clip.dq = median_int(w.dqs);
  // Inserted sequence whose length matches the median, else the first one.
  clip.ins_seq.clear();
  if (clip.dq > 0 && !w.ins_seqs.empty()) {
    clip.ins_seq = w.ins_seqs.front();
    for (const string &s : w.ins_seqs)
      if ((int)s.size() == clip.dq) {
        clip.ins_seq = s;
        break;
      }
  }
  clip.sa_w = w.count; // reads supporting the winning event
  // Rival groups of the same breakend count towards the weight gate: same SA
  // chromosome and same RELATIVE orientation (primary_reverse XOR sa_reverse;
  // (F,T) and (T,F) are one inversion read from the two strands), junction
  // within tol of the winner's (jitter beyond SA_VOTE_POS_TOL).
  uint total = 0;
  for (const SAGroup &g : groups) {
    if (sa_same_breakend(g, w, tol))
      total += g.count;
  }
  clip.sa_total = total;
}

static void append_names(vector<string> &out, const vector<string> &in) {
  for (const string &name : in) {
    if (!name.empty())
      out.push_back(name);
  }
}

static void append_name(vector<string> &out, const string &name) {
  if (!name.empty())
    out.push_back(name);
}

static string join_names(const vector<string> &v) {
  if (v.empty())
    return ".";
  string out;
  for (size_t i = 0; i < v.size(); ++i) {
    if (i)
      out.push_back(',');
    out += v[i];
  }
  return out;
}

static string strands_to_string(bool primary_reverse, bool sa_reverse) {
  string s = "?/?";
  s[0] = primary_reverse ? '-' : '+';
  s[2] = sa_reverse ? '-' : '+';
  return s;
}

// A clip predicting a definite reference interval, to pool reciprocal INV/DEL
// evidence split between the event's breakpoint clusters. A read is primary on
// one side only, so clusters are read-disjoint and weights simply add up.
struct IntervalCand {
  string chrom;
  uint s, e;    // predicted [start, end)
  uint w;       // split-read support to contribute (sa_w)
  bool is_left; // originating clip vector
  uint idx;     // index into that vector
};

struct IntervalGroup {
  string chrom;
  uint s, e;
  uint w;                           // summed support over the group
  vector<pair<bool, uint>> members; // (is_left, idx)
};

static inline bool within(uint a, uint b, uint tol) {
  return (uint)(a > b ? a - b : b - a) <= tol;
}

// Greedily group candidates whose intervals coincide (both endpoints within
// `tol`) and sum their weights, so an event split into 3+ clusters is summed.
static vector<IntervalGroup> group_by_interval(const vector<IntervalCand> &cand,
                                               uint tol) {
  vector<IntervalGroup> groups;
  vector<bool> used(cand.size(), false);
  for (uint a = 0; a < cand.size(); a++) {
    if (used[a])
      continue;
    IntervalGroup g{cand[a].chrom, cand[a].s, cand[a].e, cand[a].w,
                    {{cand[a].is_left, cand[a].idx}}};
    used[a] = true;
    for (uint b = a + 1; b < cand.size(); b++) {
      if (used[b] || cand[b].chrom != g.chrom)
        continue;
      if (!within(cand[a].s, cand[b].s, tol) ||
          !within(cand[a].e, cand[b].e, tol))
        continue;
      used[b] = true;
      g.w += cand[b].w;
      g.members.push_back({cand[b].is_left, cand[b].idx});
    }
    groups.push_back(g);
  }
  return groups;
}

// READS / SA_READS of a record whose weight was pooled with partner clusters:
// the union over self and every group member, each name once, so NSUP/VAF/HP
// cover every side like WEIGHT does. WEIGHT is left as is (members are
// read-disjoint). `members` may include self; it is skipped by identity.
static void add_group_support(SV &sv, const Clip &self,
                              const vector<pair<bool, uint>> &members,
                              const vector<Clip> &lclips,
                              const vector<Clip> &rclips) {
  vector<string> names, sa;
  unordered_set<string> hn, hs;
  auto take = [&](const Clip &c) {
    for (const string &n : c.names)
      if (!n.empty() && hn.insert(n).second)
        names.push_back(n);
    for (const string &n : c.sa_names)
      if (!n.empty() && hs.insert(n).second)
        sa.push_back(n);
  };
  take(self);
  const size_t n_self = names.size(), sa_self = sa.size();
  for (const auto &m : members) {
    const Clip &c = m.first ? lclips[m.second] : rclips[m.second];
    if (&c == &self)
      continue;
    take(c);
  }
  sv.add_reads(names);
  sv.add_sa_reads(sa);
  if (members.size() > 1)
    spdlog::debug("[CLIP_W4] {} {}:{} w={} members={} reads {}->{} "
                  "sa_reads {}->{}",
                  sv.type, sv.chrom, sv.s, sv.w, members.size(), n_self,
                  names.size(), sa_self, sa.size());
}

// Inverted junction of an opposite-strand clip cluster, stored on its INV
// record (see SV::inv_pos): the clip-side breakend and the breakend ALT naming
// the SA side, by the same rules as a BND (bnd_pos, bnd_alt). A left clip on an
// inverted SA gives a '--' junction ([p[t), a right clip a '++' one (t]p]),
// whichever strand the primary is on. inv_group is the pooling group, named
// after its first member that is emitted (donors are not), so every record of
// one group carries the same name; a cluster pooled with nothing names itself.
static void set_inv_junction(SV &sv, const Clip &c, bool is_left, uint idx,
                             const vector<pair<bool, uint>> &members,
                             const vector<Clip> &lclips,
                             const vector<Clip> &rclips) {
  const uint pos = bnd_pos(c, is_left);
  const string refbase(chromosome_seqs[c.chrom] + pos - 1, 1);
  sv.inv_pos = (int)pos;
  sv.inv_alt = bnd_alt(c, is_left, refbase);
  pair<bool, uint> key(is_left, idx);
  bool found = false;
  for (const auto &m : members) {
    const Clip &o = m.first ? lclips[m.second] : rclips[m.second];
    if (o.donor)
      continue;
    // Left clips first, then by index: any fixed order serves.
    const pair<int, uint> km(m.first ? 0 : 1, m.second);
    const pair<int, uint> kk(key.first ? 0 : 1, key.second);
    if (!found || km < kk)
      key = m;
    found = true;
  }
  sv.inv_group = c.chrom + ":" + (key.first ? "L" : "R") + to_string(key.second);
}
} // namespace

Clipper::Clipper(const vector<Clip> &_clips) { clips = _clips; }

vector<Clip> Clipper::remove_duplicates(const vector<Clip> &clips) {
  vector<Clip> unique_clips;
  unordered_map<string, int> qnames;
  for (const Clip &clip : clips) {
    if (qnames.find(clip.name) == qnames.end()) {
      qnames[clip.name] = 0;
      unique_clips.push_back(clip);
    }
  }
  return unique_clips;
}

vector<Clip> Clipper::combine(const vector<Clip> &clips) {
  int threads = 4;
  vector<vector<Clip>> _p_combined_clips;
  _p_combined_clips.resize(threads);
  // we first cluster by breakpoints
  unordered_map<string, unordered_map<uint, vector<Clip>>> clips_dict;
  for (const Clip &c : clips) {
    clips_dict[c.chrom][c.p].push_back(c);
  }
// we then merge
#pragma omp parallel for num_threads(threads) schedule(static, 1)
  for (uint i = 0; i < chromosomes.size(); i++) {
    int t = i % threads;
    const string &chrom = chromosomes[i];
    for (auto it = clips_dict[chrom].begin(); it != clips_dict[chrom].end();
         ++it) {
      uint max_l = 0;
      vector<SAGroup> sa_votes;
      vector<string> names;
      vector<string> sa_names;
      for (const Clip &c : it->second) {
        if (c.l > max_l) {
          max_l = c.l;
        }
        if (!c.names.empty())
          append_names(names, c.names);
        else
          append_name(names, c.name);
        if (c.sa_has_info) {
          if (!c.sa_names.empty())
            append_names(sa_names, c.sa_names);
          else
            append_name(sa_names, c.name);
        }
        sa_vote_add(sa_votes, c);
      }
      Clip clip = Clip("", chrom, it->first, max_l, it->second.front().starting,
                       it->second.size());
      clip.names = names;
      clip.sa_names = sa_names;
      SAGroup winner;
      if (sa_vote_winner(sa_votes, chrom, it->first, winner))
        apply_sa_winner(clip, winner, sa_votes, CLIP_CLUSTER_R);
      clip.sa_groups = sa_votes;
      _p_combined_clips[t].push_back(clip);
    }
  }
  vector<Clip> combined_clips;
  for (int i = 0; i < threads; i++) {
    combined_clips.insert(combined_clips.begin(), _p_combined_clips[i].begin(),
                          _p_combined_clips[i].end());
  }
  return combined_clips;
}

vector<Clip> Clipper::filter_lowcovered(const vector<Clip> &clips,
                                        const uint w) {
  vector<Clip> filtered_clips;
  for (const Clip &c : clips) {
    if (c.w >= w) {
      filtered_clips.push_back(c);
    }
  }
  return filtered_clips;
}

// Cluster clips by junction, independently for each chromosome. The unit is
// one SA vote group of a combined clip: the reads of that clip position whose
// supplementary segment joins the same partner (chromosome, relative
// orientation, junction). Two units share a cluster only if they have the same
// partner chromosome and orientation, and the cluster keeps both its clip
// positions and its partner junctions within r of each other (complete
// linkage on the two coordinates). Junctions to different partners are
// different clusters whatever their read counts, so a breakend close to a
// stronger one keeps its own reads. Reads without a usable SA have no partner:
// they join, as weight, the cluster with most split reads whose clip positions
// stay within r with them, or cluster on position alone when there is none.
vector<Clip> Clipper::cluster(const vector<Clip> &clips, uint r,
                              const char *side) {
  const bool dump = !Configuration::getInstance()->clip_clusters.empty();
  unordered_map<string, vector<const Clip *>> by_chrom;
  for (const Clip &c : clips)
    by_chrom[c.chrom].push_back(&c);
  // Chromosomes in a fixed order, so the output does not depend on hashing.
  vector<string> chroms;
  for (const auto &kv : by_chrom)
    chroms.push_back(kv.first);
  sort(chroms.begin(), chroms.end());

  struct Unit {
    uint p;
    const Clip *c;
    SAGroup g;            // partner (SA units only)
    vector<string> names; // reads of the unit
  };
  struct Group {
    uint pmin, pmax;
    uint jmin, jmax; // partner junctions (SA clusters only)
    uint sa_reads;   // split reads
    vector<int> units;     // SA units
    vector<int> nosa;      // attached units without SA
  };
  auto rel = [](const SAGroup &g) { return g.primary_reverse != g.sa_reverse; };

  vector<Clip> clusters;
  for (const string &chrom : chroms) {
    const vector<const Clip *> &cs = by_chrom[chrom];
    vector<Unit> sa_units, nosa_units;
    for (const Clip *c : cs) {
      vector<SAGroup> gs;
      sa_vote_add(gs, *c);
      unordered_set<string> sa_reads;
      for (const SAGroup &g : gs) {
        sa_units.push_back({c->p, c, g, g.names});
        for (const string &n : g.names)
          sa_reads.insert(n);
      }
      vector<string> rest;
      if (!c->names.empty()) {
        for (const string &n : c->names)
          if (!sa_reads.count(n))
            rest.push_back(n);
      } else if (!c->name.empty() && !sa_reads.count(c->name)) {
        rest.push_back(c->name);
      }
      if (!rest.empty())
        nosa_units.push_back({c->p, c, SAGroup(), rest});
    }
    // Deterministic order: clip position, then partner.
    sort(sa_units.begin(), sa_units.end(), [&](const Unit &a, const Unit &b) {
      if (a.p != b.p) return a.p < b.p;
      if (a.g.sa_chrom != b.g.sa_chrom) return a.g.sa_chrom < b.g.sa_chrom;
      if (rel(a.g) != rel(b.g)) return rel(a.g) < rel(b.g);
      if (a.g.junction != b.g.junction) return a.g.junction < b.g.junction;
      return a.g.names < b.g.names;
    });
    sort(nosa_units.begin(), nosa_units.end(), [](const Unit &a, const Unit &b) {
      if (a.p != b.p) return a.p < b.p;
      return a.names < b.names;
    });

    // Split reads: complete linkage on (clip position, partner junction) with
    // the same partner chromosome and orientation. Units come in position
    // order, so a cluster whose first position is more than r behind can take
    // no further unit.
    vector<Group> groups;
    vector<int> active;
    for (int ui = 0; ui < (int)sa_units.size(); ++ui) {
      const Unit &u = sa_units[ui];
      vector<int> still;
      for (int gi : active)
        if (u.p <= groups[gi].pmin + r)
          still.push_back(gi);
      active.swap(still);
      int best = -1;
      long long best_span = 0;
      for (int gi : active) {
        const Group &g = groups[gi];
        const SAGroup &first = sa_units[g.units.front()].g;
        if (first.sa_chrom != u.g.sa_chrom || rel(first) != rel(u.g))
          continue;
        const uint jlo = min(g.jmin, u.g.junction);
        const uint jhi = max(g.jmax, u.g.junction);
        if (jhi - jlo > r)
          continue;
        const long long span =
            max((long long)(u.p - g.pmin), (long long)(jhi - jlo));
        if (best < 0 || span < best_span) {
          best = gi;
          best_span = span;
        }
      }
      if (best < 0) {
        groups.push_back({u.p, u.p, u.g.junction, u.g.junction, 0, {}, {}});
        best = (int)groups.size() - 1;
        active.push_back(best);
      }
      Group &g = groups[best];
      g.pmax = max(g.pmax, u.p);
      g.jmin = min(g.jmin, u.g.junction);
      g.jmax = max(g.jmax, u.g.junction);
      g.sa_reads += u.g.count;
      g.units.push_back(ui);
    }
    const size_t n_sa_groups = groups.size();

    // Reads without SA: to the split-read cluster with most reads whose clip
    // positions stay within r (ties: the earliest), else by position alone.
    // Split-read clusters were created in position order, so their first
    // positions are sorted and only those within r of the unit are looked at.
    size_t lo = 0;
    size_t nosa_first = groups.size(); // oldest position-only cluster still open
    for (int ui = 0; ui < (int)nosa_units.size(); ++ui) {
      const Unit &u = nosa_units[ui];
      while (lo < n_sa_groups && groups[lo].pmin + r < u.p)
        ++lo;
      int best = -1;
      for (size_t gi = lo; gi < n_sa_groups && groups[gi].pmin <= u.p + r; ++gi) {
        const Group &g = groups[gi];
        if (max(g.pmax, u.p) - min(g.pmin, u.p) > r)
          continue;
        if (best < 0 || g.sa_reads > groups[best].sa_reads)
          best = (int)gi;
      }
      if (best < 0) {
        while (nosa_first < groups.size() && groups[nosa_first].pmin + r < u.p)
          ++nosa_first;
        if (nosa_first < groups.size())
          best = (int)nosa_first;
      }
      if (best < 0) {
        groups.push_back({u.p, u.p, 0, 0, 0, {}, {}});
        best = (int)groups.size() - 1;
      }
      if ((size_t)best >= n_sa_groups)
        groups[best].pmax = max(groups[best].pmax, u.p);
      groups[best].nosa.push_back(ui);
    }

    // Local pile-up of each cluster: reads of every unit, SA or not, whose
    // clip lies within r of the cluster's positions.
    vector<pair<uint, uint>> all_pos; // (position, reads)
    for (const Unit &u : sa_units)
      all_pos.push_back({u.p, (uint)u.names.size()});
    for (const Unit &u : nosa_units)
      all_pos.push_back({u.p, (uint)u.names.size()});
    sort(all_pos.begin(), all_pos.end());
    vector<uint> cum(all_pos.size() + 1, 0);
    for (size_t k = 0; k < all_pos.size(); ++k)
      cum[k + 1] = cum[k] + all_pos[k].second;
    auto pile = [&](uint lo_p, uint hi_p) -> uint {
      auto a = lower_bound(all_pos.begin(), all_pos.end(),
                           make_pair(lo_p, (uint)0));
      auto b = upper_bound(all_pos.begin(), all_pos.end(),
                           make_pair(hi_p, numeric_limits<uint>::max()));
      return cum[b - all_pos.begin()] - cum[a - all_pos.begin()];
    };

    for (const Group &g : groups) {
      const Unit &u0 =
          g.units.empty() ? nosa_units[g.nosa.front()] : sa_units[g.units.front()];
      Clip out = *u0.c;
      out.donor = false;
      out.name.clear();
      out.names.clear();
      out.sa_names.clear();
      out.sa_groups.clear();
      out.sa_has_info = false;
      out.sa_w = 0;
      out.sa_total = 0;
      out.pile_w = 0;
      out.dq = 0;
      out.dqs.clear();
      out.ins_seq.clear();
      out.p = g.pmin;
      out.l = 0;
      vector<SAGroup> gs;
      for (int ui : g.units) {
        const Unit &u = sa_units[ui];
        sa_group_add(gs, u.g);
        append_names(out.names, u.names);
        out.l = max(out.l, u.c->l);
      }
      for (int ui : g.nosa) {
        const Unit &u = nosa_units[ui];
        append_names(out.names, u.names);
        out.l = max(out.l, u.c->l);
      }
      out.w = (uint)out.names.size();
      out.pile_w = pile(g.pmin > r ? g.pmin - r : 0, g.pmax + r);
      SAGroup winner;
      int widx = -1;
      if (sa_vote_winner(gs, chrom, out.p, winner, &widx)) {
        apply_sa_winner(out, winner, gs, r);
        // Emit at the winning group's clips.
        if (!winner.ps.empty())
          out.p = (uint)median_int(winner.ps);
        for (const SAGroup &h : gs)
          if (sa_same_breakend(h, winner, r))
            append_names(out.sa_names, h.names);
      }
      if (dump && !gs.empty()) {
        string buf;
        for (uint gi = 0; gi < gs.size(); ++gi) {
          const SAGroup &h = gs[gi];
          buf += string(side) + "\t" + chrom + ":" + to_string(g.pmin + 1) +
                 "\t" + to_string(gs.size()) + "\t" + to_string(gi) + "\t" +
                 h.sa_chrom + ":" + to_string(h.sa_pos) + "\t" +
                 to_string(h.sa_ref_len) + "\t" + to_string(h.sa_query_start) +
                 "\t" + to_string(h.sa_query_len) + "\t" +
                 strands_to_string(h.primary_reverse, h.sa_reverse) + "\t" +
                 to_string(h.junction) + "\t" + to_string(h.count) + "\t" +
                 to_string(median_int(h.dqs)) + "\t" +
                 (sa_group_degenerate(h, chrom, g.pmin) ? "DEG" : ".") + "\t" +
                 ((int)gi == widx ? "WIN" : ".") + "\t" +
                 to_string(median_int(h.ps) + 1) + "\n";
        }
#pragma omp critical(vote_dump)
        vote_dump.push_back(buf);
      }
      clusters.push_back(out);
    }
  }
  return clusters;
}

// Dump the final left/right clip clusters to a TSV, regardless of weight, with
// the branch and predicted length computed as in Clipper::call (Path 1).
void Clipper::store_clip_clusters(const vector<Clip> &lclips,
                                  const vector<Clip> &rclips) {
  Configuration *config = Configuration::getInstance();
  if (config->clip_clusters.empty())
    return;
  ofstream f;
  f.open(config->clip_clusters);
  f << "#VESPA clip clusters\n";
  f << "#fields=chrom:p_1based\tside\tw\tl_max\tn_reads\tn_sa_reads"
       "\tstrands\tsa_chrom:sa_pos_1based\tsa_ref_len\tsa_query_start"
       "\tsa_query_len\tdiff\tdR\tdQ\tbranch\tpred_len\treads\tsa_reads\n";

  uint min_sv_len = config->min_sv_length;

  auto write_one = [&](const Clip &c, bool is_left) {
    f << c.chrom << ":" << (c.p + 1) << "\t" << (is_left ? "L" : "R") << "\t"
      << c.w << "\t" << c.l << "\t" << c.names.size() << "\t"
      << c.sa_names.size();

    if (!c.sa_has_info || c.sa_query_len == 0) {
      // No usable SA info: paired-clip fallback territory.
      for (int k = 0; k < 9; ++k)
        f << "\t.";
      f << "\t" << join_names(c.names) << "\t" << join_names(c.sa_names)
        << "\n";
      return;
    }

    f << "\t" << strands_to_string(c.primary_reverse, c.sa_reverse) << "\t"
      << c.sa_chrom << ":" << c.sa_pos << "\t" << c.sa_ref_len << "\t"
      << c.sa_query_start << "\t" << c.sa_query_len;

    string branch;
    string pred_len = ".";
    string diff_s = ".", dR_s = ".", dQ_s = ".";

    if (c.sa_chrom != c.chrom || far_opposite_strand(c)) {
      branch = "BND";
      // dQ tells a flush junction from one skipping a templated fragment.
      dQ_s = std::to_string(c.dq);
    } else if (c.primary_reverse != c.sa_reverse) {
      branch = "INV";
      uint sa_pos0 = c.sa_pos > 0 ? c.sa_pos - 1 : 0;
      uint inv_len = 0;
      if (is_left) {
        uint s = std::min(c.p, sa_pos0);
        inv_len = std::max(c.p, sa_pos0) - s;
      } else {
        uint target_pos = sa_pos0 + c.sa_ref_len;
        uint s = std::min(c.p, target_pos);
        inv_len = std::max(c.p, target_pos) - s;
      }
      pred_len = std::to_string(inv_len);
    } else {
      uint sa_pos0 = c.sa_pos > 0 ? c.sa_pos - 1 : 0;
      long long diff =
          is_left ? (long long)c.p - (long long)(sa_pos0 + c.sa_ref_len)
                  : (long long)sa_pos0 - (long long)c.p;
      diff_s = std::to_string(diff);
      if (diff < 0) {
        branch = "DUP";
        pred_len = std::to_string(-diff);
      } else {
        uint dR = (uint)diff;
        // Signed median dq, clamped only for routing.
        int dq = c.dq;
        uint dQ = dq > 0 ? (uint)dq : 0u;
        dR_s = std::to_string(dR);
        dQ_s = std::to_string(dq);
        if (dR > dQ + min_sv_len) {
          branch = "DEL";
          // As in emission: DEL length is the reference span dR.
          pred_len = std::to_string(dR);
        } else if (dQ > dR + min_sv_len) {
          branch = "INS";
          pred_len = std::to_string(dQ - dR);
        } else {
          // Same chrom/strand but neither threshold met → falls through to
          // paired-clip fallback if enabled.
          branch = "NONE";
        }
      }
    }

    f << "\t" << diff_s << "\t" << dR_s << "\t" << dQ_s << "\t" << branch
      << "\t" << pred_len << "\t" << join_names(c.names) << "\t"
      << join_names(c.sa_names) << "\n";
  };

  for (const Clip &c : lclips)
    write_one(c, true);
  for (const Clip &c : rclips)
    write_one(c, false);
  check_output_stream(f, config->clip_clusters + " (--clip-clusters)");
  f.close();
}

// The competing SA vote groups, one line each, to <clip_clusters>.votes
// (joinable with the cluster TSV on the cluster key).
void Clipper::store_vote_groups() {
  Configuration *config = Configuration::getInstance();
  if (config->clip_clusters.empty() || vote_dump.empty())
    return;
  ofstream f;
  f.open(config->clip_clusters + ".votes");
  f << "#VESPA SA vote groups per clip cluster\n";
  f << "#fields=side\tchrom:cluster_p_1based\tn_groups\tgroup_idx"
       "\tsa_chrom:sa_pos\tsa_ref_len\tsa_query_start\tsa_query_len"
       "\tstrands\tjunction\tcount\tdq_median\tdegenerate\twinner"
       "\tgroup_p_1based\n";
  for (const string &b : vote_dump)
    f << b;
  check_output_stream(f, config->clip_clusters + ".votes (--clip-clusters)");
  f.close();
}

vector<Clip> Clipper::filter_tooclose_clips(
    const vector<Clip> &clips,
    unordered_map<string, interval_tree_t<int>> &vartrees,
    unordered_map<string, interval_tree_t<int>> &calltrees,
    vector<Clip> *dropped) {
  vector<Clip> fclips;
  // Accounting only; the kept/dropped decision is unchanged.
  size_t drop_call = 0, drop_germline = 0;
  size_t reads_call = 0, reads_germline = 0;
  size_t w1_call = 0;
  for (const Clip &c : clips) {
    auto it = vartrees.find(c.chrom);
    if (it == vartrees.end() ||
        it->second.overlap_find({(int)c.p, (int)c.p + 1}) ==
            end(it->second)) {
      fclips.push_back(c);
      continue;
    }
    auto ct = calltrees.find(c.chrom);
    bool near_call = false;
    if (ct != calltrees.end()) {
      auto hit = ct->second.overlap_find({(int)c.p, (int)c.p + 1});
      if (hit != end(ct->second)) {
        near_call = true;
        // Only multi-read clips could change a call's weight.
        if (c.w > 1)
          spdlog::info("[CLIP_DROP][NEAR_CALL] {}:{} w={} reads={} "
                       "call_window={}-{}",
                       c.chrom, c.p + 1, c.w, c.names.size(),
                       hit->low(), hit->high());
      }
    }
    if (dropped != nullptr)
      dropped->push_back(c);
    if (near_call) {
      ++drop_call;
      reads_call += c.names.size();
      if (c.w <= 1)
        ++w1_call;
    } else {
      ++drop_germline;
      reads_germline += c.names.size();
    }
  }
  spdlog::info("[CLIP_FILTER][DROPPED] near a call: {} clips / {} reads "
               "(of which w<=1: {}) | near a germline region: {} clips / {} reads",
               drop_call, reads_call, w1_call, drop_germline, reads_germline);
  return fclips;
}

// find smallest right that is larger than query
int binary_search(const vector<Clip> &clips, uint begin, uint end,
                  const Clip &query) {
  if (begin > end || begin >= clips.size()) {
    return -1;
  }
  uint m = (begin + end) / 2;
  if (m >= clips.size()) {
    return -1;
  }
  if (clips[m].p == query.p) {
    if (m + 1 < clips.size()) {
      return m + 1;
    } else {
      return m;
    }
  } else if (clips[m].p > query.p) {
    if (m > 0 && clips[m - 1].p < query.p) {
      return m;
    }
    if (m == 0) {
      return 0; // query is before all clips, return first element
    }
    return binary_search(clips, begin, m - 1, query);
  } else {
    return binary_search(clips, m + 1, end, query);
  }
}

void Clipper::call(int threads,
                   unordered_map<string, interval_tree_t<int>> &vartrees,
                   unordered_map<string, interval_tree_t<int>> &calltrees) {
  vector<Clip> rclips;
  vector<Clip> lclips;
  for (const Clip &clip : clips) {
    if (clip.starting) {
      lclips.push_back(clip);
    } else {
      rclips.push_back(clip);
    }
  }
  spdlog::info("Clipped SFS: {} left clips, {} right clips.", lclips.size(),
               rclips.size());
  // Clips dropped by filter_tooclose_clips, and their clusters ("donors").
  vector<Clip> ldropped, rdropped, ldonors, rdonors;
#pragma omp parallel for num_threads(2) schedule(static, 1)
  for (int i = 0; i < 2; i++) {
    if (i == 0) {
      rclips = remove_duplicates(rclips);
      spdlog::info("[CLIP_FILTER][RIGHT] after remove_duplicates: {}", rclips.size());
      rclips = combine(rclips);
      spdlog::info("[CLIP_FILTER][RIGHT] after combine: {}", rclips.size());
      rclips = filter_lowcovered(rclips, 1);
      spdlog::info("[CLIP_FILTER][RIGHT] after filter_lowcovered(1): {}", rclips.size());
      rclips = filter_tooclose_clips(rclips, vartrees, calltrees, &rdropped);
      spdlog::info("[CLIP_FILTER][RIGHT] after filter_tooclose_clips: {}", rclips.size());
      rclips = cluster(rclips, CLIP_CLUSTER_R, "R");
      // Dropped clips are clustered apart so they do not alter kept clusters.
      rdonors = cluster(rdropped, CLIP_CLUSTER_R, "RD");
      sort(rdonors.begin(), rdonors.end());
      for (Clip &c : rdonors)
        c.donor = true;
      spdlog::info("[CLIP_FILTER][RIGHT] after cluster(1000): {}", rclips.size());
      sort(rclips.begin(), rclips.end());
    } else {
      lclips = remove_duplicates(lclips);
      spdlog::info("[CLIP_FILTER][LEFT] after remove_duplicates: {}", lclips.size());
      lclips = combine(lclips);
      spdlog::info("[CLIP_FILTER][LEFT] after combine: {}", lclips.size());
      lclips = filter_lowcovered(lclips, 1);
      spdlog::info("[CLIP_FILTER][LEFT] after filter_lowcovered(1): {}", lclips.size());
      lclips = filter_tooclose_clips(lclips, vartrees, calltrees, &ldropped);
      spdlog::info("[CLIP_FILTER][LEFT] after filter_tooclose_clips: {}", lclips.size());
      lclips = cluster(lclips, CLIP_CLUSTER_R, "L");
      ldonors = cluster(ldropped, CLIP_CLUSTER_R, "LD");
      sort(ldonors.begin(), ldonors.end());
      for (Clip &c : ldonors)
        c.donor = true;
      spdlog::info("[CLIP_FILTER][LEFT] after cluster(1000): {}", lclips.size());
      sort(lclips.begin(), lclips.end());
    }
  }
  // Per-chromosome sorted views, so Path 2's binary_search on `p` never
  // crosses chromosomes.
  unordered_map<string, vector<Clip>> lclips_by_chrom;
  unordered_map<string, vector<Clip>> rclips_by_chrom;
  for (const Clip &c : lclips)
    lclips_by_chrom[c.chrom].push_back(c);
  for (const Clip &c : rclips)
    rclips_by_chrom[c.chrom].push_back(c);
  spdlog::info("After filtering: {} left clips, {} right clips.", lclips.size(),
               rclips.size());
  {
    uint l_sa = 0, r_sa = 0;
    for (const Clip &c : lclips)
      if (c.sa_has_info && c.sa_query_len > 0)
        ++l_sa;
    for (const Clip &c : rclips)
      if (c.sa_has_info && c.sa_query_len > 0)
        ++r_sa;
    spdlog::info("[CLIP_SA] left: {}/{} clips with usable SA ({:.1f}%)",
                 l_sa, lclips.size(),
                 lclips.empty() ? 0.0 : 100.0 * l_sa / lclips.size());
    spdlog::info("[CLIP_SA] right: {}/{} clips with usable SA ({:.1f}%)",
                 r_sa, rclips.size(),
                 rclips.empty() ? 0.0 : 100.0 * r_sa / rclips.size());
  }
  if (!Configuration::getInstance()->clip_clusters.empty()) {
    spdlog::info("Storing clip clusters to {}",
                 Configuration::getInstance()->clip_clusters);
    store_clip_clusters(lclips, rclips);
    store_vote_groups();
  }
  _p_svs.resize(threads);
  _p_sub.resize(threads);
  _p_donor.resize(threads);
  _p_eval.assign(threads, {});
  // Aggregate clip-cluster statistics (info-level summary at the end).
  uint min_cw = Configuration::getInstance()->min_cluster_weight;
  size_t l_above_thr = 0, r_above_thr = 0; // clip clusters with w >= threshold
  size_t l_with_call = 0, r_with_call = 0; // clip clusters producing >=1 SV
  for (const Clip &c : lclips)
    if (c.w >= min_cw)
      ++l_above_thr;
  for (const Clip &c : rclips)
    if (c.w >= min_cw)
      ++r_above_thr;
  if (lclips.empty() || rclips.empty()) {
    spdlog::info(
        "[CLIP_STATS] left clusters: total={} above_weight(>={})={} produced_call=0 | "
        "right clusters: total={} above_weight(>={})={} produced_call=0",
        lclips.size(), min_cw, l_above_thr, rclips.size(), min_cw, r_above_thr);
    return;
  }
  // Donors join the clip vectors only now (after dump, per-chrom views and
  // stats) so pooling can index them; the emission loops skip them.
  spdlog::info("[CLIP_DONORS] donor clusters: {} left, {} right", ldonors.size(),
               rdonors.size());
  lclips.insert(lclips.end(), ldonors.begin(), ldonors.end());
  rclips.insert(rclips.end(), rdonors.begin(), rdonors.end());
  // At most one SV per clip, so SVs added == clusters that produced a call.
  auto total_svs = [&]() {
    size_t n = 0;
    for (int t = 0; t < threads; ++t)
      n += _p_svs[t].size();
    return n;
  };
  size_t svs_before_left = total_svs();

  // --- Reciprocal tandem-DUP pooling ---
  // A tandem DUP yields a left clip at its start and a right clip at its end,
  // each pointing at the other; the junction reads are split between them, so
  // neither may clear min_cluster_weight alone. Pool reciprocal pairs; the two
  // identical DUPs emitted are collapsed by the dedup in Caller::run().
  vector<uint> lclip_pool(lclips.size(), 0);
  vector<uint> rclip_pool(rclips.size(), 0);
  // The (self, partner) group that set each pool value; first best wins.
  vector<vector<pair<bool, uint>>> ldup_mem(lclips.size()),
      rdup_mem(rclips.size());
  {
    const uint RECIP_TOL = 2000; // breakpoint match tolerance (bp)
    // A same-chrom/same-strand clip whose geometry yields a DUP (diff<0). Sets
    // `nearp` (the clip-side breakend) and `partner` (the SA-side breakend).
    auto dup_anchors = [](const Clip &c, bool is_left, uint &nearp,
                          uint &partner) -> bool {
      if (!c.sa_has_info || c.sa_query_len == 0) return false;
      if (c.sa_chrom != c.chrom) return false;
      if (c.primary_reverse != c.sa_reverse) return false;
      uint sa_pos0 = c.sa_pos > 0 ? c.sa_pos - 1 : 0;
      long long diff = is_left
          ? (long long)c.p - (long long)(sa_pos0 + c.sa_ref_len)
          : (long long)sa_pos0 - (long long)c.p;
      if (diff >= 0) return false;
      nearp = c.p;
      partner = is_left ? (sa_pos0 + c.sa_ref_len) : sa_pos0;
      return true;
    };
    for (uint i = 0; i < lclips.size(); i++) {
      uint lnear, lpart;
      if (!dup_anchors(lclips[i], true, lnear, lpart)) continue;
      for (uint j = 0; j < rclips.size(); j++) {
        if (rclips[j].chrom != lclips[i].chrom) continue;
        uint rnear, rpart;
        if (!dup_anchors(rclips[j], false, rnear, rpart)) continue;
        // reciprocal: left clip-side == right partner (DUP start) AND
        //             left partner == right clip-side (DUP end).
        if ((uint)abs((long long)lnear - (long long)rpart) <= RECIP_TOL &&
            (uint)abs((long long)lpart - (long long)rnear) <= RECIP_TOL) {
          // Donors only pool with a kept cluster whose own SA support
          // is >= CLIP_BND_RESCUE_MIN_W, so no call rests mostly on donors.
          if (lclips[i].donor && rclips[j].donor) continue;
          if ((lclips[i].donor && rclips[j].sa_total < CLIP_BND_RESCUE_MIN_W) ||
              (rclips[j].donor && lclips[i].sa_total < CLIP_BND_RESCUE_MIN_W))
            continue;
          uint pooled = lclips[i].sa_w + rclips[j].sa_w;
          if (pooled > lclip_pool[i]) {
            lclip_pool[i] = pooled;
            ldup_mem[i] = {{true, i}, {false, j}};
          }
          if (pooled > rclip_pool[j]) {
            rclip_pool[j] = pooled;
            rdup_mem[j] = {{true, i}, {false, j}};
          }
        }
      }
    }
  }

  // Reciprocal INV + DEL pooling, same problem as DUP above. Both breakpoint
  // clusters predict the same reference interval (emission formulas), so pair
  // by predicted interval. DUP clip coordinates are too imprecise for this.
  vector<uint> linv_pool(lclips.size(), 0), rinv_pool(rclips.size(), 0);
  vector<uint> ldel_pool(lclips.size(), 0), rdel_pool(rclips.size(), 0);
  vector<uint> lbnd_pool(lclips.size(), 0), rbnd_pool(rclips.size(), 0);
  // Members of the group that set each pool value.
  vector<vector<pair<bool, uint>>> linv_mem(lclips.size()),
      rinv_mem(rclips.size()), ldel_mem(lclips.size()), rdel_mem(rclips.size()),
      lbnd_mem(lclips.size()), rbnd_mem(rclips.size());
  {
    const uint min_sv_len = Configuration::getInstance()->min_sv_length;

    // Predicted inversion interval (opposite strand): left clip -> sa_pos,
    // right clip -> sa_pos + sa_ref_len (mirrors the emission code).
    auto inv_pred = [](const Clip &c, bool is_left, uint &s, uint &e) -> bool {
      if (!c.sa_has_info || c.sa_query_len == 0) return false;
      if (c.sa_chrom != c.chrom) return false;
      if (c.primary_reverse == c.sa_reverse) return false; // opposite strand
      uint sa_pos0 = c.sa_pos > 0 ? c.sa_pos - 1 : 0;
      uint target = is_left ? sa_pos0 : (sa_pos0 + c.sa_ref_len);
      s = min(c.p, target);
      e = max(c.p, target);
      return e > s; // a degenerate (zero-length) prediction carries no interval
    };

    // Predicted deletion interval (same strand, diff > 0), starting where the
    // emission does: sa_pos0 + sa_ref_len for a left clip, c.p for a right one.
    auto del_pred = [&](const Clip &c, bool is_left, uint &s, uint &e) -> bool {
      if (!c.sa_has_info || c.sa_query_len == 0) return false;
      if (c.sa_chrom != c.chrom) return false;
      if (c.primary_reverse != c.sa_reverse) return false; // same strand
      uint sa_pos0 = c.sa_pos > 0 ? c.sa_pos - 1 : 0;
      long long diff =
          is_left ? (long long)c.p - (long long)(sa_pos0 + c.sa_ref_len)
                  : (long long)sa_pos0 - (long long)c.p;
      if (diff <= 0) return false; // DUP side (diff < 0) handled elsewhere
      uint dR = (uint)diff;
      uint dQ = c.dq > 0 ? (uint)c.dq : 0u; // clamped: routing gate only
      if (dR <= dQ + min_sv_len) return false; // INS side / too short for a DEL
      uint start = is_left ? (sa_pos0 + c.sa_ref_len) : c.p;
      s = start;
      // Span dR (as in emission), not dR - dQ, or the two sides never match.
      e = start + dR;
      return e > s;
    };

    // Both sides in one list, so L/L, R/R and L/R pairs are all covered.
    auto build = [&](auto pred) {
      vector<IntervalCand> cand;
      for (uint i = 0; i < lclips.size(); i++) {
        uint s, e;
        if (pred(lclips[i], true, s, e))
          cand.push_back({lclips[i].chrom, s, e, lclips[i].sa_w, true, i});
      }
      for (uint j = 0; j < rclips.size(); j++) {
        uint s, e;
        if (pred(rclips[j], false, s, e))
          cand.push_back({rclips[j].chrom, s, e, rclips[j].sa_w, false, j});
      }
      return cand;
    };
    auto apply_pool = [&](const vector<IntervalGroup> &gs, vector<uint> &lp,
                          vector<uint> &rp,
                          vector<vector<pair<bool, uint>>> &lm,
                          vector<vector<pair<bool, uint>>> &rm) {
      for (const IntervalGroup &g : gs) {
        // A kept member takes the donors' weight only if its own SA support
        // is >= CLIP_BND_RESCUE_MIN_W; otherwise it pools with kept members.
        uint w_kept = 0;
        bool has_donor = false;
        vector<pair<bool, uint>> kept;
        for (const auto &m : g.members) {
          const Clip &c = m.first ? lclips[m.second] : rclips[m.second];
          if (c.donor) {
            has_donor = true;
          } else {
            w_kept += c.sa_w;
            kept.push_back(m);
          }
        }
        for (const auto &m : g.members) {
          const Clip &c = m.first ? lclips[m.second] : rclips[m.second];
          if (c.donor)
            continue; // never emitted
          const bool full = !has_donor || c.sa_total >= CLIP_BND_RESCUE_MIN_W;
          const uint w = full ? g.w : w_kept;
          uint &slot = m.first ? lp[m.second] : rp[m.second];
          if (w > slot) {
            slot = w;
            (m.first ? lm[m.second] : rm[m.second]) = full ? g.members : kept;
          }
        }
      }
    };

    apply_pool(group_by_interval(build(inv_pred), 100), linv_pool, rinv_pool,
               linv_mem, rinv_mem);

    // Reciprocal BND pooling. Each breakend counts only reads whose PRIMARY
    // landed on its side (supplementaries yield no clip), an accident of
    // alignment, so an evenly split junction can lose both sides. Key on the
    // (chrom, pos) couple in canonical order: the same from either side.
    auto bnd_key = [](const Clip &c, bool is_left, string &key, uint &s,
                      uint &e) -> bool {
      if (!c.sa_has_info || c.sa_query_len == 0) return false;
      const bool same_strand = (c.primary_reverse == c.sa_reverse);
      // Same as_bnd test as emission: skip clips emitted as INV/DEL/DUP.
      const bool as_bnd = (c.sa_chrom != c.chrom) || far_opposite_strand(c);
      if (!as_bnd) return false;
      // Mate breakend, mirroring the two emission formulas (1-based -> 0-based).
      const uint mate = is_left
                            ? (same_strand ? c.sa_pos + c.sa_ref_len : c.sa_pos)
                            : (same_strand ? c.sa_pos : c.sa_pos + c.sa_ref_len);
      const uint mate0 = mate > 0 ? mate - 1 : 0;
      if (c.chrom < c.sa_chrom || (c.chrom == c.sa_chrom && c.p <= mate0)) {
        key = c.chrom + '\x1f' + c.sa_chrom;
        s = c.p;
        e = mate0;
      } else {
        key = c.sa_chrom + '\x1f' + c.chrom;
        s = mate0;
        e = c.p;
      }
      return true;
    };
    {
      // Tight: reciprocal breakends agree to a few bp; a loose window would
      // merge distinct junctions on the same chromosome pair.
      const uint BND_RECIP_TOL = 100;
      vector<IntervalCand> cand;
      string key;
      uint s, e;
      for (uint i = 0; i < lclips.size(); i++)
        if (bnd_key(lclips[i], true, key, s, e))
          cand.push_back({key, s, e, lclips[i].sa_w, true, i});
      for (uint j = 0; j < rclips.size(); j++)
        if (bnd_key(rclips[j], false, key, s, e))
          cand.push_back({key, s, e, rclips[j].sa_w, false, j});
      apply_pool(group_by_interval(cand, BND_RECIP_TOL), lbnd_pool, rbnd_pool,
                 lbnd_mem, rbnd_mem);
    }

    vector<IntervalGroup> del_groups = group_by_interval(build(del_pred), 500);
    apply_pool(del_groups, ldel_pool, rdel_pool, ldel_mem, rdel_mem);

    // Mode B candidates: sub-threshold DEL groups short enough (< 15 kbp) for
    // the aligner to also emit D ops in through-reads, which Caller adds.
    for (const IntervalGroup &g0 : del_groups) {
      // Donor-only groups are skipped; donors count only with a kept member
      // of SA support >= CLIP_BND_RESCUE_MIN_W (as in apply_pool).
      IntervalGroup g = g0;
      {
        IntervalGroup k = g0;
        k.w = 0;
        k.members.clear();
        bool strong = false;
        for (const auto &m : g0.members) {
          const Clip &c = m.first ? lclips[m.second] : rclips[m.second];
          if (c.donor)
            continue;
          k.w += c.sa_w;
          k.members.push_back(m);
          strong = strong || c.sa_total >= CLIP_BND_RESCUE_MIN_W;
        }
        if (k.members.empty())
          continue;
        if (!strong)
          g = k;
      }
      uint len = g.e - g.s;
      if (g.w >= min_cw) continue;                    // already clears on clips
      if (len < min_sv_len || len >= 15000) continue; // Mode B window
      ClipDelCand pc;
      pc.chrom = g.chrom;
      pc.s = g.s;
      pc.len = len;
      pc.clip_w = g.w;
      for (const auto &m : g.members) {
        const Clip &c = m.first ? lclips[m.second] : rclips[m.second];
        append_names(pc.names, c.names);
        pc.prov += "|" + clip_src(c, m.first);
      }
      prov_dels.push_back(std::move(pc));
    }
  }

  // Predicting insertions
#pragma omp parallel for num_threads(threads) schedule(static, 1)
  for (uint i = 0; i < lclips.size(); i++) {
    const Clip &lc = lclips[i];
    // A donor's records go to _p_donor only: no rescue, fallback or provenance.
    const bool donor = lc.donor;
    int t = omp_get_thread_num();
    string chrom = lc.chrom;

    bool sa_used = false;
    if (lc.sa_has_info && lc.sa_query_len > 0) {
       // Weight gate on the breakend's split-read support: sa_total (winner
       // plus same-breakend rivals, not sa_w alone), or the reciprocal
       // DUP/INV/DEL/BND pooled weight when a partner was found (0 otherwise).
       // An SA-carrying clip never falls through to the paired-clip fallback.
       uint eff_w = max(lc.sa_total,
                        max(lclip_pool[i],
                            max(linv_pool[i],
                                max(ldel_pool[i], lbnd_pool[i]))));
       if (!donor && !Configuration::getInstance()->call_provenance.empty())
         _p_eval[t].push_back("EVAL\tclip\t" + clip_src(lc, true) + "\t" +
                              to_string(lc.w) + "\t" + to_string(eff_w) + "\t" +
                              (eff_w >= Configuration::getInstance()->min_cluster_weight ? "1" : "0"));
       uint min_sv_len = Configuration::getInstance()->min_sv_length;
       // sa_pos is 1-based (SAM spec); lc.p is 0-based (htslib) → convert
       uint sa_pos0 = lc.sa_pos > 0 ? lc.sa_pos - 1 : 0;
       // Opposite-strand same-chrom junctions farther apart than MIN_BND_DIST
       // are translocations, emitted as BND. A huge same-strand event stays a
       // genuine DEL/DUP.
       bool as_bnd = (lc.sa_chrom != chrom) || far_opposite_strand(lc);
       // Below the gate: a BND goes to Caller's BAM rescue (see ClipBndCand),
       // and every candidate goes to _p_sub, for Caller to add chain-junction
       // reads of the same event. `pass` gates the clip evidence alone.
       bool sub = false;
       if (eff_w < Configuration::getInstance()->min_cluster_weight) {
         if (!donor && as_bnd && eff_w >= CLIP_BND_RESCUE_MIN_W &&
      lc.sa_names.size() * CLIP_BND_RESCUE_MIN_SA_FRAC_INV >=
          (lc.pile_w ? lc.pile_w : lc.w)) {
           ClipBndCand bc;
           bc.chrom = chrom;
           bc.p = lc.p;
           bc.pos = bnd_pos(lc, true);
           bc.refbase = string(chromosome_seqs[chrom] + bc.pos - 1, 1);
           bc.alt = bnd_alt(lc, true, bc.refbase);
           bc.sa_chrom = lc.sa_chrom;
           bc.sa_pos = lc.sa_pos;
           bc.sa_ref_len = lc.sa_ref_len;
           bc.clip_w = eff_w;
           bc.dq = lc.dq;
           bc.ins_seq = lc.ins_seq;
           bc.names = lc.names;
           bc.sa_names = lc.sa_names;
           bc.prov = "|" + clip_src(lc, true);
#pragma omp critical(prov_bnds)
           prov_bnds.push_back(bc);
         }
         sub = true;
       }
       if (as_bnd) {
           // BND: consume the clip regardless of weight; gate on the pooled
           // weight (the clip weight sees only reads primary on this side).
           sa_used = true;
           uint bnd_w = max(lc.w, lbnd_pool[i]);
           const uint bnd_gate = Configuration::getInstance()->min_cluster_weight;
           const uint pos = bnd_pos(lc, true);
           string refbase(chromosome_seqs[chrom] + pos - 1, 1);
           string alt = bnd_alt(lc, true, refbase);
           const bool pass = !sub && bnd_w >= bnd_gate;
           {
               SV sv = SV("BND", chrom, pos, refbase, alt, bnd_w, 0, 0, 0, true, 0);
               // Tells a composite junction (skipping a templated fragment,
               // recoverable from SVINSSEQ) from a flush one.
               annotate_junction(sv, lc.dq, lc.ins_seq,
                                 chromosome_seqs[chrom] + lc.p);
               add_group_support(sv, lc, lbnd_mem[i], lclips, rclips);
               sv.prov = "clip|" + clip_src(lc, true) + "|w=" + to_string(eff_w);
               if (donor)
                 _p_donor[t].push_back(sv);
               else if (pass)
                 _p_svs[t].push_back(sv);
               else // sub-threshold candidate, for Caller
                 _p_sub[t].push_back({sv, eff_w});
           }
       } else if (lc.primary_reverse != lc.sa_reverse) {
           // INV: different strand → consume clip regardless of weight
           sa_used = true;
           uint s = min(lc.p, sa_pos0);
           uint l = max(lc.p, sa_pos0) - s;
           // Gate on the pooled weight; the duplicate INV from the other loop
           // is collapsed by the dedup in Caller::run().
           uint inv_w = max(lc.w, linv_pool[i]);
           const bool pass =
               !sub && inv_w >= Configuration::getInstance()->min_cluster_weight;
           if (l >= min_sv_len) {
               string refbase(chromosome_seqs[chrom] + s, 1);
               SV sv = SV("INV", chrom, s, refbase, "<INV>", inv_w, 0, 0, 0, true, l);
               add_group_support(sv, lc, linv_mem[i], lclips, rclips);
               set_inv_junction(sv, lc, true, i, linv_mem[i], lclips, rclips);
               sv.prov = "clip|" + clip_src(lc, true) + "|w=" + to_string(eff_w);
               if (donor)
                 _p_donor[t].push_back(sv);
               else if (pass)
                 _p_svs[t].push_back(sv);
               else // sub-threshold candidate, for Caller
                 _p_sub[t].push_back({sv, eff_w});
           }
       } else {
           // Same chrom, same strand: DEL, INS, DUP. A left clip's SA maps left
           // of the primary, so the reference gap is primary_start - SA_end.
           long long diff = (long long)lc.p - (long long)(sa_pos0 + lc.sa_ref_len);

           if (diff < 0) {
               // DUP [lc.p, sa_pos0 + sa_ref_len): the read runs to the SA end,
               // then jumps back to lc.p. Start at lc.p, not the SA start, which
               // only reflects how much upstream flank the SA segment holds; this
               // is the breakend the right-clip copy and dup_anchors use.
               uint s = lc.p;
               string refbase(chromosome_seqs[chrom] + s, 1);
               long long jump = -diff;
               const bool pass = !sub; // == eff_w >= min_cluster_weight
               if (jump >= min_sv_len) {
                   if (pass)
                     sa_used = true;
                   SV sv = SV("DUP", chrom, s, refbase, "<DUP>", eff_w, 0, 0, 0, true, jump);
                   add_group_support(sv, lc, ldup_mem[i], lclips, rclips);
                   sv.prov = "clip|" + clip_src(lc, true) + "|w=" + to_string(eff_w);
                   if (donor)
                     _p_donor[t].push_back(sv);
                   else if (pass)
                     _p_svs[t].push_back(sv);
                   else // sub-threshold candidate, for Caller
                     _p_sub[t].push_back({sv, eff_w});
               }
           } else {
               // DEL or INS, at the SA segment END (the SA start scatters with
               // each read's clip length and would shift the event upstream).
               uint j = sa_pos0 + lc.sa_ref_len;
               string refbase(chromosome_seqs[chrom] + j, 1);
               // dR = reference gap between the two split alignments
               uint dR = (uint)diff;
               // Signed median dq (see Clip::dq).
               int dq = lc.dq;
               // Clamped for routing: microhomology must not make the gate more
               // permissive than a flush junction.
               uint dQ = dq > 0 ? (uint)dq : 0u;

               if (dR > dQ + min_sv_len) {
                   // DEL: length is the deleted reference span dR (VCF 4.4 SVLEN
                   // of <DEL>; END = j + dR = lc.p), not dR - dQ. Inserted
                   // junction bases go to SVINSLEN/SVINSSEQ.
                   uint l = dR;
                   // Gate on the pooled weight (see INV/DUP).
                   uint del_w = max(lc.w, ldel_pool[i]);
                   const bool pass =
                       !sub && del_w >= Configuration::getInstance()->min_cluster_weight;
                   if (l >= min_sv_len) {
                       if (pass)
                         sa_used = true;
                       SV sv = SV("DEL", chrom, j, refbase, "<DEL>", del_w, 0, 0, 0, true, l);
                       annotate_junction(sv, dq, lc.ins_seq,
                                         chromosome_seqs[chrom] + j);
                       add_group_support(sv, lc, ldel_mem[i], lclips, rclips);
                       sv.prov = "clip|" + clip_src(lc, true) + "|w=" + to_string(eff_w);
                       if (donor)
                         _p_donor[t].push_back(sv);
                       else if (pass)
                         _p_svs[t].push_back(sv);
                       else // sub-threshold candidate, for Caller
                         _p_sub[t].push_back({sv, eff_w});
                   }
               } else if (dQ > dR + min_sv_len) {
                   // INS: query gap exceeds reference gap
                   uint l = dQ - dR;
                   if (l >= min_sv_len && (donor || (!sub && lc.w >= Configuration::getInstance()->min_cluster_weight))) { // never below the gate, but for donors
                       sa_used = true;
                       SV sv = SV("INS", chrom, j, refbase, "<INS>", lc.w, 0, 0, 0, true, l);
                       // Replaced reference bases: j + dR is the partner breakpoint,
                       // which SVLEN (net of dR) cannot express.
                       sv.ref_gap = (int)dR;
                       sv.add_reads(lc.names);
                       sv.add_sa_reads(lc.sa_names);
                       sv.prov = "clip|" + clip_src(lc, true) + "|w=" + to_string(eff_w);
                       if (donor)
                         _p_donor[t].push_back(sv);
                       else
                         _p_svs[t].push_back(sv);
                   }
               }
               // If neither threshold met, sa_used stays false → paired-clip fallback
           }
       }
    }
    if (donor || sa_used) continue;

    // If SA evidence exists for this clip, skip paired-clip fallback to avoid
    // emitting conflicting calls on the same cluster.
    if (lc.sa_has_info && lc.sa_query_len > 0)
      continue;

    if (!Configuration::getInstance()->clipped_fallback)
      continue;

    // we get the closest right clip on the same chromosome
    auto rit = rclips_by_chrom.find(lc.chrom);
    if (rit == rclips_by_chrom.end() || rit->second.empty())
      continue;
    int r = binary_search(rit->second, 0, rit->second.size() - 1, lc);
    if (r == -1) {
      continue;
    }
    auto rc = rit->second[r];
    if (rc.w == 0) {
      continue;
    }

    if (abs((int)rc.p - (int)lc.p) < 1000) {
      uint s = lc.w > rc.w ? lc.p : rc.p;
      uint l = max(lc.l, rc.l);
      string refbase(chromosome_seqs[chrom] + s, 1);
      uint w = max(lc.w, rc.w);
      if (w >= Configuration::getInstance()->min_cluster_weight) {
        vector<string> pair_names;
        append_names(pair_names, lc.names);
        append_names(pair_names, rc.names);
        SV sv = SV("INS", chrom, s, refbase, "<INS>", w, 0, 0, 0, true, l);
        sv.add_reads(pair_names);
        sv.prov = "fallback";
        _p_svs[t].push_back(sv);
      }
    }
  }
  l_with_call = total_svs() - svs_before_left;
  size_t svs_before_right = total_svs();
  // Predicting deletions
#pragma omp parallel for num_threads(threads) schedule(static, 1)
  for (uint i = 0; i < rclips.size(); i++) {
    const Clip &rc = rclips[i];
    // A donor's records go to _p_donor only: no rescue, fallback or provenance.
    const bool donor = rc.donor;
    int t = omp_get_thread_num();
    string chrom = rc.chrom;
    
    // For right clips, SA logic is symmetrical.
    bool sa_used = false;
    if (rc.sa_has_info && rc.sa_query_len > 0) {
       // Weight gate as in the left-clip loop.
       uint eff_w = max(rc.sa_total,
                        max(rclip_pool[i],
                            max(rinv_pool[i],
                                max(rdel_pool[i], rbnd_pool[i]))));
       if (!donor && !Configuration::getInstance()->call_provenance.empty())
         _p_eval[t].push_back("EVAL\tclip\t" + clip_src(rc, false) + "\t" +
                              to_string(rc.w) + "\t" + to_string(eff_w) + "\t" +
                              (eff_w >= Configuration::getInstance()->min_cluster_weight ? "1" : "0"));
       uint min_sv_len = Configuration::getInstance()->min_sv_length;
       // sa_pos is 1-based (SAM spec); rc.p is 0-based (htslib) → convert
       uint sa_pos0 = rc.sa_pos > 0 ? rc.sa_pos - 1 : 0;
       // BND classification and sub-threshold handling as in the left loop.
       bool as_bnd = (rc.sa_chrom != chrom) || far_opposite_strand(rc);
       bool sub = false;
       if (eff_w < Configuration::getInstance()->min_cluster_weight) {
         if (!donor && as_bnd && eff_w >= CLIP_BND_RESCUE_MIN_W &&
      rc.sa_names.size() * CLIP_BND_RESCUE_MIN_SA_FRAC_INV >=
          (rc.pile_w ? rc.pile_w : rc.w)) {
           ClipBndCand bc;
           bc.chrom = chrom;
           bc.p = rc.p;
           bc.pos = bnd_pos(rc, false);
           bc.refbase = string(chromosome_seqs[chrom] + bc.pos - 1, 1);
           bc.alt = bnd_alt(rc, false, bc.refbase);
           bc.sa_chrom = rc.sa_chrom;
           bc.sa_pos = rc.sa_pos;
           bc.sa_ref_len = rc.sa_ref_len;
           bc.clip_w = eff_w;
           bc.dq = rc.dq;
           bc.ins_seq = rc.ins_seq;
           bc.names = rc.names;
           bc.sa_names = rc.sa_names;
           bc.prov = "|" + clip_src(rc, false);
#pragma omp critical(prov_bnds)
           prov_bnds.push_back(bc);
         }
         sub = true;
       }
       if (as_bnd) {
           // BND: consume the clip; gate on the pooled weight (see left loop).
           sa_used = true;
           uint bnd_w = max(rc.w, rbnd_pool[i]);
           const uint bnd_gate = Configuration::getInstance()->min_cluster_weight;
           const uint pos = bnd_pos(rc, false);
           string refbase(chromosome_seqs[chrom] + pos - 1, 1);
           string alt = bnd_alt(rc, false, refbase);
           const bool pass = !sub && bnd_w >= bnd_gate;
           {
               SV sv = SV("BND", chrom, pos, refbase, alt, bnd_w, 0, 0, 0, true, 0);
               annotate_junction(sv, rc.dq, rc.ins_seq,
                                 chromosome_seqs[chrom] + rc.p);
               add_group_support(sv, rc, rbnd_mem[i], lclips, rclips);
               sv.prov = "clip|" + clip_src(rc, false) + "|w=" + to_string(eff_w);
               if (donor)
                 _p_donor[t].push_back(sv);
               else if (pass)
                 _p_svs[t].push_back(sv);
               else // sub-threshold candidate, for Caller
                 _p_sub[t].push_back({sv, eff_w});
           }
       } else if (rc.primary_reverse != rc.sa_reverse) {
           // INV: different strand → consume clip regardless of weight
           sa_used = true;
           uint target_pos = sa_pos0 + rc.sa_ref_len;
           uint s = min(rc.p, target_pos);
           uint l = max(rc.p, target_pos) - s;
           // Gate on the pooled weight (see left-clip loop).
           uint inv_w = max(rc.w, rinv_pool[i]);
           const bool pass =
               !sub && inv_w >= Configuration::getInstance()->min_cluster_weight;
           if (l >= min_sv_len) {
               string refbase(chromosome_seqs[chrom] + s, 1);
               SV sv = SV("INV", chrom, s, refbase, "<INV>", inv_w, 0, 0, 0, true, l);
               add_group_support(sv, rc, rinv_mem[i], lclips, rclips);
               set_inv_junction(sv, rc, false, i, rinv_mem[i], lclips, rclips);
               sv.prov = "clip|" + clip_src(rc, false) + "|w=" + to_string(eff_w);
               if (donor)
                 _p_donor[t].push_back(sv);
               else if (pass)
                 _p_svs[t].push_back(sv);
               else // sub-threshold candidate, for Caller
                 _p_sub[t].push_back({sv, eff_w});
           }
       } else {
           // Same chrom, same strand: DEL, INS, DUP. A right clip's SA maps
           // right of the primary, so the reference gap is SA_start - primary_end.
           long long diff = (long long)sa_pos0 - (long long)rc.p;

           uint s = min(rc.p, sa_pos0);
           string refbase(chromosome_seqs[chrom] + s, 1);

           if (diff < 0) {
               // DUP
               long long jump = -diff;
               const bool pass = !sub; // == eff_w >= min_cluster_weight
               if (jump >= min_sv_len) {
                   if (pass)
                     sa_used = true;
                   SV sv = SV("DUP", chrom, s, refbase, "<DUP>", eff_w, 0, 0, 0, true, jump);
                   add_group_support(sv, rc, rdup_mem[i], lclips, rclips);
                   sv.prov = "clip|" + clip_src(rc, false) + "|w=" + to_string(eff_w);
                   if (donor)
                     _p_donor[t].push_back(sv);
                   else if (pass)
                     _p_svs[t].push_back(sv);
                   else // sub-threshold candidate, for Caller
                     _p_sub[t].push_back({sv, eff_w});
               }
           } else {
               // DEL or INS
               // dR = reference gap between the two split alignments
               uint dR = (uint)diff;
               // dq = per-read median inner unaligned query bases (see Clip::dq).
               int dq = rc.dq;
               // Clamped for routing only (see the left-clip loop).
               uint dQ = dq > 0 ? (uint)dq : 0u;

               if (dR > dQ + min_sv_len) {
                   // DEL: l is the deleted reference span dR (s + dR == sa_pos0).
                   uint l = dR;
                   // Gate on the pooled weight (see left-clip loop).
                   uint del_w = max(rc.w, rdel_pool[i]);
                   const bool pass =
                       !sub && del_w >= Configuration::getInstance()->min_cluster_weight;
                   if (l >= min_sv_len) {
                       if (pass)
                         sa_used = true;
                       SV sv = SV("DEL", chrom, s, refbase, "<DEL>", del_w, 0, 0, 0, true, l);
                       annotate_junction(sv, dq, rc.ins_seq,
                                         chromosome_seqs[chrom] + s);
                       add_group_support(sv, rc, rdel_mem[i], lclips, rclips);
                       sv.prov = "clip|" + clip_src(rc, false) + "|w=" + to_string(eff_w);
                       if (donor)
                         _p_donor[t].push_back(sv);
                       else if (pass)
                         _p_svs[t].push_back(sv);
                       else // sub-threshold candidate, for Caller
                         _p_sub[t].push_back({sv, eff_w});
                   }
               } else if (dQ > dR + min_sv_len) {
                   // INS: query gap exceeds reference gap
                   uint l = dQ - dR;
                   if (l >= min_sv_len && (donor || (!sub && rc.w >= Configuration::getInstance()->min_cluster_weight))) { // never below the gate, but for donors
                       sa_used = true;
                       SV sv = SV("INS", chrom, s, refbase, "<INS>", rc.w, 0, 0, 0, true, l);
                       // See the left-clip branch: s + dR is the partner breakpoint.
                       sv.ref_gap = (int)dR;
                       sv.add_reads(rc.names);
                       sv.add_sa_reads(rc.sa_names);
                       sv.prov = "clip|" + clip_src(rc, false) + "|w=" + to_string(eff_w);
                       if (donor)
                         _p_donor[t].push_back(sv);
                       else
                         _p_svs[t].push_back(sv);
                   }
               }
               // If neither threshold met, sa_used stays false → paired-clip fallback
           }
       }
    }
    if (donor || sa_used) continue;

    // If SA evidence exists for this clip, skip paired-clip fallback to avoid
    // emitting conflicting calls on the same cluster.
    if (rc.sa_has_info && rc.sa_query_len > 0)
      continue;

    if (!Configuration::getInstance()->clipped_fallback)
      continue;

    // we get the closest left clip on the same chromosome
    auto lit = lclips_by_chrom.find(rc.chrom);
    if (lit == lclips_by_chrom.end() || lit->second.empty())
      continue;
    int l = binary_search(lit->second, 0, lit->second.size() - 1, rc);
    if (l == -1) {
      continue;
    }
    auto lc = lit->second[l];
    if (lc.w == 0) {
      continue;
    }

    if (lc.p - rc.p >= 2000 && lc.p - rc.p <= 50000) {
      uint s = rc.p;
      uint l = lc.p - rc.p + 1;
      string refbase(chromosome_seqs[chrom] + s, 1);
      uint w = max(lc.w, rc.w);
      if (w >= Configuration::getInstance()->min_cluster_weight) {
        vector<string> pair_names;
        append_names(pair_names, lc.names);
        append_names(pair_names, rc.names);
        SV sv = SV("DEL", chrom, s, refbase, "<DEL>", w, 0, 0, 0, true, l);
        sv.add_reads(pair_names);
        sv.prov = "fallback";
        _p_svs[t].push_back(sv);
      }
    }
  }
  r_with_call = total_svs() - svs_before_right;
  spdlog::info(
      "[CLIP_STATS] left clusters: total={} above_weight(>={})={} produced_call={} | "
      "right clusters: total={} above_weight(>={})={} produced_call={}",
      lclips.size(), min_cw, l_above_thr, l_with_call, rclips.size(), min_cw,
      r_above_thr, r_with_call);
}
