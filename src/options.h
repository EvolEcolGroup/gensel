// Command-line options of gensel.
#ifndef GENSEL_OPTIONS_H
#define GENSEL_OPTIONS_H

#include <string>
#include <vector>

#include "ehh_results.h"

namespace gensel {

// the statistics, as tidygensel's (their names are the commands of gensel)
using Stat = ehh::Statistic;

struct Options {
  Stat stat = Stat::IHS;
  std::string command;       // ihs, nsl, ihh12, xpehh, xpnsl
                             // (ehh::statistic_name())
  std::string command_line;  // as typed, for the log
  // input
  std::string vcf, vcf_ref, pops_file, map_file;
  bool pmap = false;
  std::vector<std::string> pops; // --pop (single-population statistics)
  std::string pop_a, pop_b;      // --pop-a, --pop-b (XP statistics)
  // parameters (defaults as tidygensel and selscan)
  double maf = 0.05;
  double cutoff = 0.05;
  double max_extend = 1e6;   // 100 for nSL and XP-nSL
  double gap_scale = 20000;
  double max_gap = 200000;
  bool keep_low_freq = false;
  bool trunc_ok = false;
  bool alt = false;
  bool unphased = false;
  int threads = 1;
  int bins = 100;
  int min_bin_size = 20;
  int min_chunk = 2000;
  // input filters
  bool skip_missing_sites = false;
  bool skip_duplicates = false;
  // output
  std::string out = "gensel";
  bool all_loci = false;
  bool quiet = false;

  bool is_xp() const { return ehh::is_xp(stat); }
  // statistics that integrate over distances (and need --map or --pmap)
  bool uses_map() const {
    return stat == Stat::IHS || stat == Stat::IHH12 || stat == Stat::XPEHH;
  }
  // the options that reach the kernel; ehh::scan_params() adds the fixed
  // settings of each statistic (e.g. no cutoff for nSL, no maf for XP)
  ehh::ScanOptions scan_options() const;
};

// Parse the command line. Returns false if the program should stop without
// running (after --help or --version, which print to stdout). Throws an
// Error for invalid options.
bool parse_options(int argc, char** argv, Options& opt);

// the version of gensel (and of the tidygensel core it was built with)
std::string version_string();

} // namespace gensel

#endif
