#include "sfs.hpp"
#include "io_check.hpp"

// TODO: if we split the .sfs into more files, we can load it using more threads
// (but for SVs having a single file shouldn't be the bottleneck)
SFSData parse_sfsfile(const string &sfs_path) {
  spdlog::info("Loading SFSs from {}..", sfs_path);
  SFSData result;
  result.source = SFSSource::UNKNOWN;
  unordered_map<string, vector<SFS>> &SFSs = result.sfss;
  int total = 0;
  string line;
  ifstream inf(sfs_path);
  if (!inf.is_open())
    fatal_error("cannot read " + sfs_path + " (--sfs)");
  // Strict integer field: a truncated or corrupted line must stop the run,
  // not be read as a partial number.
  auto to_int = [&](const string &v, long line_no, const char *field) {
    size_t used = 0;
    int x = 0;
    try {
      x = stoi(v, &used);
    } catch (const std::exception &) {
      used = 0;
    }
    if (v.empty() || used != v.size())
      fatal_error(sfs_path + ":" + to_string(line_no) + ": " + field +
                  " is not an integer ('" + v + "'): truncated or corrupted file?");
    return x;
  };
  string read_name;
  long line_no = 0;
  while (getline(inf, line)) {
    ++line_no;
    // Parse header lines (starting with #)
    if (!line.empty() && line[0] == '#') {
      if (line.find("#source=bam") != string::npos)
        result.source = SFSSource::BAM;
      else if (line.find("#source=fasta") != string::npos)
        result.source = SFSSource::FASTA;
      continue;
    }
    // read name ("*": same as the line before), start, length, haplotype
    stringstream ssin(line);
    string info[4];
    int n = 0;
    while (n < 4 && ssin >> info[n])
      ++n;
    if (n < 4)
      fatal_error(sfs_path + ":" + to_string(line_no) + ": expected 4 fields, found " +
                  to_string(n) + ": truncated or corrupted file?");
    if (info[0].compare("*") != 0) {
      read_name = info[0];
      SFSs[read_name] = vector<SFS>();
    } else if (read_name.empty()) {
      fatal_error(sfs_path + ":" + to_string(line_no) +
                  ": '*' (same read as the line before) on the first SFS line");
    }
    SFSs[read_name].push_back(SFS(read_name, to_int(info[1], line_no, "start"),
                                  to_int(info[2], line_no, "length"),
                                  to_int(info[3], line_no, "haplotype")));
    ++total;
  }
  if (inf.bad())
    fatal_error("error reading " + sfs_path + " (--sfs)");
  if (result.source == SFSSource::UNKNOWN)
    spdlog::warn("SFS file {} has no #source header. Assuming FASTA (legacy behavior). "
                 "Regenerate with latest vespa search to add the header.", sfs_path);
  spdlog::info("Loaded {} SFSs from {} reads (source: {}).", total, SFSs.size(),
               result.source == SFSSource::BAM ? "bam" :
               result.source == SFSSource::FASTA ? "fasta" : "unknown (assuming fasta)");
  return result;
}
