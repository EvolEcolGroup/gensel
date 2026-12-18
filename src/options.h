// Command-line options of gensel.
#ifndef GENSEL_OPTIONS_H
#define GENSEL_OPTIONS_H

#include <string>
#include <vector>

#include "ehh_results.h"

namespace gensel {

// the statistics, as tidygensel's (their names are the commands of gensel)
using Stat = ehh::Statistic;

// One statistic of the run with its parameters. A statistic may be given
// several times with different parameters, on the command line
// (ihs,ihs:maf=0.01) or in a --multi-param file (selscan's format: every
// statistic of the list for each set of parameters); each such run has its
// own outputs, <prefix>[.<pop>].<name>.tsv, and log, <prefix>.<name>.log.
struct StatRun {
  Stat stat = Stat::IHS;
  std::string command;   // ihs, nsl, ihh12, xpehh or xpnsl
  std::string name;      // in the names of its files: the command, or as
                         // given (name=), or the command and its options
  std::string prefix;    // --out, or <--out>.pconfig<i> with --multi-param
  double maf = 0.05;
  double cutoff = 0.05;
  double max_extend = 1e6; // in bp (iHS, iHH12, XP-EHH) or loci (nSL,
                           // XP-nSL)
  double gap_scale = 20000;
  double max_gap = 200000;
  bool keep_low_freq = false;
  bool trunc_ok = false;
  bool alt = false;
  // single-population statistics: the set of loci (index in the result of
  // loci_sets()), which maf and keep_low_freq decide; -1 for XP
  int loci_set = -1;
};

// the loci used by single-population statistics: those with the same maf
// and keep_low_freq share a pass over each chromosome
struct LociSet {
  double maf;
  bool keep_low_freq;
};

struct Options {
  // the statistics of the run (several, given as a comma-separated list,
  // e.g. ihs,nsl,ihh12: they share the reading of the input and, as they
  // use the same loci, the pass over each chromosome); single-population
  // and cross-population statistics may be mixed (ihs,xpehh: one reading,
  // one pass for each kind)
  std::vector<Stat> stats{Stat::IHS};
  std::vector<std::string> commands; // their names (ehh::statistic_name()),
                                     // one per item of the list
  Stat stat = Stat::IHS;     // the first statistic
  std::string command;       // ihs, nsl, ihh12, xpehh, xpnsl, or the list
                             // of the statistics as given
  std::string command_line;  // as typed, for the log
  // input
  std::string vcf, vcf_ref, pops_file, map_file;
  bool pmap = false;
  std::vector<std::string> pops; // --pop (single-population statistics)
  std::string pop_a, pop_b;      // --pop-a, --pop-b (XP statistics)
  // parameters (defaults as tidygensel and selscan)
  double maf = 0.05;
  double cutoff = 0.05;
  double max_extend = 1e6;   // in bp (iHS, iHH12, XP-EHH)
  double max_extend_nsl = 100; // in loci (nSL, XP-nSL): --max-extend-nsl,
                               // or --max-extend in a run of only nSL and
                               // XP-nSL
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

  // the kinds of statistics of the run
  bool has_xp() const {
    for (Stat s : stats) if (ehh::is_xp(s)) return true;
    return false;
  }
  bool has_single() const {
    for (Stat s : stats) if (!ehh::is_xp(s)) return true;
    return false;
  }
  bool is_xp() const { return !has_single(); }      // only XP statistics
  bool mixed() const { return has_xp() && has_single(); }
  bool has(Stat s) const {
    for (Stat t : stats) if (t == s) return true;
    return false;
  }
  // statistics that integrate over distances (and need --map or --pmap)
  static bool uses_map(Stat s) {
    return s == Stat::IHS || s == Stat::IHH12 || s == Stat::XPEHH;
  }
  bool uses_map() const {
    for (Stat s : stats) if (uses_map(s)) return true;
    return false;
  }
  // the runs of the statistics, as parsed (empty: one run of each
  // statistic of stats, with the options above; see resolved_runs())
  std::vector<StatRun> runs;
  std::string multi_param;   // --multi-param file

  // the runs of the statistics, with their loci sets (runs, or one run of
  // each statistic of stats with the options above)
  std::vector<StatRun> resolved_runs() const;
  // the loci sets of the single-population runs, in order of first use
  std::vector<LociSet> loci_sets() const;
  // the options of run r that reach the kernel; ehh::scan_params() adds
  // the fixed settings of each statistic (e.g. no cutoff for nSL, no maf
  // for XP)
  static ehh::ScanOptions scan_options(const StatRun& r, int min_chunk);
  // those of the first run of statistic s
  ehh::ScanOptions scan_options(Stat s) const;
};

// Parse the command line. Returns false if the program should stop without
// running (after --help or --version, which print to stdout). Throws an
// Error for invalid options.
bool parse_options(int argc, char** argv, Options& opt);

// the version of gensel (and of the tidygensel core it was built with)
std::string version_string();

} // namespace gensel

#endif
