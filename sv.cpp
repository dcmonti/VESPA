#include "sv.hpp"

using namespace std;

SV::SV() { l = 0; }

SV::SV(const string type_, const string &chrom_, uint s_, const string &refall_,
       const string &altall_, const uint w_, const uint cov_, const int ngaps_,
       const int score_, bool imprecise_, uint l_, string cigar_) {
  type = type_;
  chrom = chrom_;
  s = s_;
  refall = refall_;
  altall = altall_;
  // For symbolic alleles (<DEL>, <DUP>, <INV>) refall is just the anchor base;
  // END must be derived from l (SV length) so that END spans the affected region.
  // For sequence alleles (precise calls) refall contains the actual sequence.
  if (!altall_.empty() && altall_[0] == '<' &&
      (type_ == "DEL" || type_ == "DUP" || type_ == "INV") && l_ > 0) {
    e = s + (int)l_;
  } else {
    e = s + (int)refall.size() - 1;
  }
  w = w_;
  l = l_;
  cov = cov_;
  cov0 = 0;
  cov1 = 0;
  cov2 = 0;
  ngaps = ngaps_;
  score = score_;
  imprecise = imprecise_;
  cigar = cigar_;
  idx = type + "_" + chrom + ":" + to_string(s) + "-" + to_string(e);
  idx += "_" + to_string(abs(l));
  gt = "0/1"; // somatic calls: heterozygous by default (as upstream 40181be)
  rvec = "";
}

void SV::add_reads(const vector<string> &names) {
  for (const string &name : names) {
    if (name.empty())
      continue;
    if (!reads.empty())
      reads += ",";
    reads += name;
  }
}

void SV::add_sa_reads(const vector<string> &names) {
  for (const string &name : names) {
    if (name.empty())
      continue;
    if (!sa_reads.empty())
      sa_reads += ",";
    sa_reads += name;
  }
}

void SV::set_cov(int _cov, int _cov0, int _cov1, int _cov2) {
  cov = _cov;
  cov0 = _cov0;
  cov1 = _cov1;
  cov2 = _cov2;
}

void SV::set_rvec(const vector<tuple<int, int>> &reads) {
  for (const auto &r : reads)
    rvec += to_string(get<0>(r)) + ":" + to_string(get<1>(r)) + "-";
  rvec.pop_back();
}

void SV::set_gt(const string &_gt, int _gtq) {
  gt = _gt;
  gtq = _gtq;
}

ostream &operator<<(ostream &os, const SV &sv) {
  os << sv.chrom << "\t" << sv.s << "\t" << sv.idx << "\t" << sv.refall << "\t"
     << sv.altall << "\t"
     << "."
     << "\t"
     << sv.filter
     << "\t"
     // INFO
     << "VARTYPE=SV;"
     << "SVTYPE=" << sv.type << ";"
     << "SVLEN=" << (sv.type == "DEL" ? -sv.l : sv.l) << ";"
     << "END=" << sv.e << ";"
     << "WEIGHT=" << sv.w << ";"
     << "COV=" << sv.cov << ";"
     << "COV0=" << sv.cov0 << ";"
     << "COV1=" << sv.cov1 << ";"
     << "COV2=" << sv.cov2 << ";"
     << "AS=" << sv.score << ";"
     << "NV=" << sv.ngaps << ";"
     << "CIGAR=" << sv.cigar << ";";
  // BND breakends come in pairs; MATEID names the record holding the other end
  // so a consumer can collapse the two into one event without re-deriving the
  // junction from the ALT string. Always names a record that is written.
  if (!sv.mate_id.empty())
    os << "MATEID=" << sv.mate_id << ";";
  if (sv.mate_inferred)
    os << "MATEINFERRED;";
  // Junction detail, Manta/DRAGEN style. Emitted only when present, so a flush
  // junction produces exactly the record it did before these fields existed.
  if (sv.ins_len > 0) {
    os << "SVINSLEN=" << sv.ins_len << ";";
    if (!sv.ins_seq.empty())
      os << "SVINSSEQ=" << sv.ins_seq << ";";
  }
  // Reference bases replaced by a clipped insertion. Additive: SVLEN and END
  // keep the meaning they have always had, so no downstream comparison shifts.
  if (sv.ref_gap > 0)
    os << "REFGAP=" << sv.ref_gap << ";";
  if (sv.hom_len > 0) {
    os << "HOMLEN=" << sv.hom_len << ";";
    if (!sv.hom_seq.empty())
      os << "HOMSEQ=" << sv.hom_seq << ";";
  }
  // Emitted only for records the D-op merge actually joined, so a deletion that
  // came out of a single D operation prints exactly what it printed before.
  if (sv.del_parts > 1)
    os << "DELPARTS=" << sv.del_parts << ";DELKEPT=" << sv.del_kept << ";";
  // Germline/somatic evidence, filled by Caller::collect_call_stats() for every
  // record that is written, on both the POA and the clipped path. The normal
  // block appears only when a normal BAM was given, so a record with no NEXAM is
  // one where the normal was never looked at rather than one found empty.
  os << "HP1=" << sv.stats.hp1 << ";HP2=" << sv.stats.hp2 << ";HP0="
     << sv.stats.hp0 << ";"
     << "NSUP=" << sv.stats.n_sup << ";";
  if (sv.stats.vaf >= 0) {
    // snprintf, not setprecision: the stream is cout, and its precision would
    // stay changed for everything printed after this record.
    char vaf[16];
    snprintf(vaf, sizeof(vaf), "%.3f", sv.stats.vaf);
    os << "TDR=" << sv.stats.t_ref << ";VAF=" << vaf << ";";
  }
  os << "ALEN=" << sv.stats.alen_med << ";ALENMIN=" << sv.stats.alen_min
     << ";ALENMAX=" << sv.stats.alen_max << ";";
  if (sv.stats.n_exam >= 0) {
    os << "NEXAM=" << sv.stats.n_exam << ";NLOWQ=" << sv.stats.n_lowq
       << ";NCONC=" << sv.stats.n_conc << ";NPOLY=" << sv.stats.n_poly
       << ";NPCLIP=" << sv.stats.n_pclip << ";"
       << "NHP1=" << sv.stats.nhp1 << ";NHP2=" << sv.stats.nhp2 << ";NHP0="
       << sv.stats.nhp0 << ";";
    // Raw lengths, not a summary: the whole point is to be able to re-test
    // concordance against a length other than SVLEN.
    os << "NLENS=";
    if (sv.stats.n_lens.empty())
      os << ".";
    else
      for (size_t i = 0; i < sv.stats.n_lens.size(); ++i)
        os << (i ? "," : "") << sv.stats.n_lens[i];
    os << ";";
  }
  os << "RVEC=" << sv.rvec << ";"
    << "READS=" << sv.reads << ";"
    << "SA_READS=" << sv.sa_reads
     << (sv.imprecise ? ";IMPRECISE\t" : "\t")
     // -
     << "GT:GQ"
     << "\t" << sv.gt << ":" << sv.gtq;
  return os;
}
