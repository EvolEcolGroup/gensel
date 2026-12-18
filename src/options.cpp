#include "options.h"

#include <cmath>
#include <cstdio>
#include <iostream>
#include <map>
#include <set>

#include "util.h"

#ifdef GENSEL_HAVE_LIBDEFLATE
#include <libdeflate.h> // LIBDEFLATE_VERSION_STRING
#endif

#ifndef GENSEL_VERSION
#define GENSEL_VERSION "unknown"
#endif
#ifndef GENSEL_CORE_VERSION
#define GENSEL_CORE_VERSION "unknown"
#endif

namespace gensel {

ehh::ScanOptions Options::scan_options(Stat s) const {
  ehh::ScanOptions o;
  o.maf = maf;
  o.cutoff = cutoff;
  o.max_extend = uses_map(s) ? max_extend : max_extend_nsl;
  o.gap_scale = gap_scale;
  o.max_gap = max_gap;
  o.trunc_ok = trunc_ok;
  o.alt = alt;
  o.min_chunk = min_chunk;
  return o;
}

std::string version_string() {
  return std::string("gensel ") + GENSEL_VERSION +
         " (tidygensel core " + GENSEL_CORE_VERSION +
#ifdef GENSEL_HAVE_LIBDEFLATE
         "; BGZF blocks decompressed with libdeflate " +
         LIBDEFLATE_VERSION_STRING + ")";
#else
         "; BGZF blocks decompressed with zlib)";
#endif
}

namespace {

// statistics to which an option applies (bit mask)
enum : unsigned {
  S_IHS = 1, S_NSL = 2, S_IHH12 = 4, S_XPEHH = 8, S_XPNSL = 16,
  S_SINGLE = S_IHS | S_NSL | S_IHH12,
  S_XP = S_XPEHH | S_XPNSL,
  S_ALL = S_SINGLE | S_XP,
  S_MAP = S_IHS | S_IHH12 | S_XPEHH
};

struct OptionSpec {
  const char* name;
  bool takes_value;
  unsigned stats;
};

const OptionSpec option_specs[] = {
  {"--vcf", true, S_ALL},
  {"--vcf-ref", true, S_XP},
  {"--pops", true, S_ALL},
  {"--pop", true, S_SINGLE},
  {"--pop-a", true, S_XP},
  {"--pop-b", true, S_XP},
  {"--map", true, S_MAP},
  {"--pmap", false, S_MAP},
  {"--maf", true, S_SINGLE},
  {"--cutoff", true, S_IHS | S_IHH12 | S_XP},
  {"--max-extend", true, S_ALL},
  {"--max-extend-nsl", true, S_NSL | S_XPNSL},
  {"--gap-scale", true, S_ALL},
  {"--max-gap", true, S_ALL},
  {"--keep-low-freq", false, S_SINGLE},
  {"--trunc-ok", false, S_ALL},
  {"--alt", false, S_IHS | S_NSL | S_XP},
  {"--unphased", false, S_IHS | S_NSL | S_XP},
  {"--threads", true, S_ALL},
  {"--bins", true, S_IHS | S_NSL},
  {"--min-bin-size", true, S_ALL},
  {"--min-chunk", true, S_ALL},
  {"--skip-missing-sites", false, S_ALL},
  {"--skip-duplicates", false, S_ALL},
  {"--out", true, S_ALL},
  {"--all-loci", false, S_ALL},
  {"--quiet", false, S_ALL},
};

unsigned stat_bit(Stat s) {
  switch (s) {
  case Stat::IHS: return S_IHS;
  case Stat::NSL: return S_NSL;
  case Stat::IHH12: return S_IHH12;
  case Stat::XPEHH: return S_XPEHH;
  case Stat::XPNSL: return S_XPNSL;
  }
  return 0;
}

const char* main_usage =
  "gensel: EHH-based selection statistics from VCF files\n"
  "\n"
  "Usage: gensel <statistic> [options]\n"
  "\n"
  "Statistics:\n"
  "  ihs     integrated haplotype score (iHS)\n"
  "  nsl     number of segregating sites by length (nSL)\n"
  "  ihh12   integrated haplotype homozygosity pooled (iHH12; phased data)\n"
  "  xpehh   cross-population EHH (XP-EHH)\n"
  "  xpnsl   cross-population nSL (XP-nSL)\n"
  "\n"
  "Several statistics can be computed in one run, which reads the input\n"
  "once: give them as a comma-separated list, e.g. 'gensel ihs,nsl,ihh12'\n"
  "or 'gensel ihs,nsl,xpehh' (single-population and cross-population\n"
  "statistics together need --pops, with --pop-a and --pop-b).\n"
  "\n"
  "Run 'gensel <statistic> --help' for the options of each statistic.\n"
  "Other options: --help, --version.\n";

std::string command_usage(Stat s, const std::string& cmd) {
  bool xp = ehh::is_xp(s);
  bool snp_based = (s == Stat::NSL || s == Stat::XPNSL);
  bool uses_map = (s == Stat::IHS || s == Stat::IHH12 || s == Stat::XPEHH);
  std::string u = "Usage: gensel " + cmd + " --vcf <file> ";
  if (xp) {
    u += "(--vcf-ref <file> | --pops <file> [--pop-a <name> --pop-b "
         "<name>])";
  } else {
    u += "[--pops <file> [--pop <name>]...]";
  }
  if (uses_map) u += " (--map <file> | --pmap)";
  u += " [options]\n\nInput:\n";
  u += "  --vcf <file>          VCF file (.vcf or .vcf.gz) with diploid "
       "genotypes.\n"
       "                        The data are phased only if every genotype "
       "uses '|':\n"
       "                        any genotype written with '/', even a "
       "homozygous one\n"
       "                        (0/0, 1/1), means unphased data (missing "
       "genotypes are\n"
       "                        ignored; the phasing is decided on the first "
       "chromosome)\n";
  if (xp) {
    u += "  --vcf-ref <file>      VCF file of the reference population (pop "
         "B), with\n"
         "                        the same sites as --vcf (pop A); all "
         "samples of each\n"
         "                        file are used\n"
         "  --pops <file>         alternatively, one VCF with a file of "
         "sample<TAB>population\n"
         "  --pop-a <name>        population of interest (default: the "
         "first in --pops)\n"
         "  --pop-b <name>        reference population (default: the second "
         "in --pops)\n";
  } else {
    u += "  --pops <file>         file of sample<TAB>population: the "
         "statistic is\n"
         "                        computed separately for each population "
         "(default:\n"
         "                        all samples of the VCF form one "
         "population)\n"
         "  --pop <name>          population(s) to analyse (repeat or "
         "separate with\n"
         "                        commas; default: all populations in "
         "--pops)\n";
  }
  if (uses_map) {
    u += "  --map <file>          genetic map in selscan's format (chr, id, "
         "genetic\n"
         "                        position, physical position), with a row "
         "for each\n"
         "                        site, matched by chromosome and position\n"
         "  --pmap                use physical distances (positions in Mb, "
         "as selscan)\n"
         "                        instead of a genetic map\n";
  }
  u += "  --skip-missing-sites  skip sites with missing genotypes (default: "
       "error)\n"
       "  --skip-duplicates     skip sites with duplicated positions "
       "(default: error)\n";
  if (s != Stat::IHH12) {
    u += "  --unphased            compute the unphased statistics on phased "
         "data\n";
  }
  u += "\nParameters:\n";
  if (!xp) {
    u += "  --maf <x>             minimum minor allele frequency of the "
         "cores; loci\n"
         "                        with a lower MAF are not used [0.05]\n"
         "  --keep-low-freq       also use loci with MAF < maf to build "
         "haplotypes\n";
  }
  if (s != Stat::NSL) {
    u += std::string("  --cutoff <x>          EHH cutoff") +
         (xp ? " (EHH of the pooled populations)" : "") + " [0.05]\n";
  }
  if (snp_based) {
    u += "  --max-extend <n>      maximum extension, in loci (<= 0: no "
         "limit) [100]\n"
         "  --max-extend-nsl <n>  the same, in a run with statistics whose "
         "extension\n"
         "                        is in bp (e.g. ihs,nsl), where --max-extend "
         "is in bp\n";
  } else {
    u += "  --max-extend <bp>     maximum extension, in bp (<= 0: no limit) "
         "[1000000]\n";
  }
  u += "  --gap-scale <bp>      gaps longer than this are scaled down "
       "[20000]\n"
       "  --max-gap <bp>        cores whose extension reaches a longer gap "
       "are skipped\n"
       "                        [200000]\n"
       "  --trunc-ok            integrate up to the end of the chromosome "
       "instead of\n"
       "                        skipping the core\n";
  if (s != Stat::IHH12) {
    u += "  --alt                 homozygosity as the sum of squared "
         "haplotype\n"
         "                        frequencies (selscan --alt)\n";
  }
  if (s == Stat::IHS || s == Stat::NSL) {
    u += "  --bins <n>            allele frequency bins for the "
         "standardisation [100]\n";
  }
  u += "  --min-bin-size <n>    minimum number of scores to standardise a "
       "bin [20]\n"
       "  --threads <n>         number of threads [1]\n"
       "\nOutput:\n"
       "  --out <prefix>        prefix of the output files [gensel]\n"
       "  --all-loci            write all loci, with the reason why they "
       "have no score\n"
       "                        (default: only loci with a score)\n"
       "  --quiet               do not report progress on the standard "
       "error\n"
       "\nAdvanced:\n"
       "  --min-chunk <n>       minimum number of loci of a parallel chunk "
       "[2000]\n";
  return u;
}

double to_number(const std::string& name, const std::string& v) {
  double x;
  if (!parse_double(v, x)) {
    throw Error("invalid value for " + name + ": '" + v + "'");
  }
  return x;
}

int to_whole(const std::string& name, const std::string& v, int lower,
             int upper) {
  double x = to_number(name, v);
  if (x != std::floor(x) || x < lower || x > upper) {
    throw Error(name + " should be a whole number between " +
                std::to_string(lower) + " and " + std::to_string(upper));
  }
  return static_cast<int>(x);
}

} // namespace

bool parse_options(int argc, char** argv, Options& opt) {
  for (int i = 0; i < argc; i++) {
    if (i > 0) opt.command_line += ' ';
    opt.command_line += argv[i];
  }
  if (argc < 2) {
    std::cerr << main_usage;
    throw Error("no statistic given");
  }
  std::string cmd = argv[1];
  if (cmd == "--help" || cmd == "-h" || cmd == "help") {
    std::cout << main_usage;
    return false;
  }
  if (cmd == "--version") {
    std::cout << version_string() << "\n";
    return false;
  }
  // one statistic, or several separated by commas
  opt.stats.clear();
  unsigned bit = 0;
  for (const std::string& c : split_char(cmd, ',')) {
    Stat s;
    if (!ehh::statistic_from_name(c, &s)) {
      std::cerr << main_usage;
      throw Error("unknown statistic '" + c + "'");
    }
    if (bit & stat_bit(s)) throw Error("statistic " + c + " given twice");
    opt.stats.push_back(s);
    opt.commands.push_back(c);
    bit |= stat_bit(s);
  }
  opt.stat = opt.stats[0];
  opt.command = cmd;
  // (an option applies if it applies to any of the statistics)

  // collect the options (--name value or --name=value)
  std::map<std::string, std::vector<std::string>> given;
  for (int i = 2; i < argc; i++) {
    std::string a = argv[i];
    if (a == "--help" || a == "-h") {
      for (size_t k = 0; k < opt.stats.size(); k++) {
        if (k > 0) std::cout << "\n";
        std::cout << command_usage(opt.stats[k], opt.commands[k]);
      }
      return false;
    }
    if (a == "--version") {
      std::cout << version_string() << "\n";
      return false;
    }
    std::string value;
    bool has_value = false;
    size_t eq = a.find('=');
    if (a.compare(0, 2, "--") == 0 && eq != std::string::npos) {
      value = a.substr(eq + 1);
      a = a.substr(0, eq);
      has_value = true;
    }
    const OptionSpec* spec = nullptr;
    for (const OptionSpec& s : option_specs) {
      if (a == s.name) spec = &s;
    }
    if (spec == nullptr) {
      throw Error("unknown option '" + a + "' (see 'gensel " + cmd +
                  " --help')");
    }
    if (!(spec->stats & bit)) {
      throw Error("option " + a + " does not apply to " + cmd);
    }
    if (spec->takes_value) {
      if (!has_value) {
        if (i + 1 >= argc) throw Error("option " + a + " needs a value");
        value = argv[++i];
      }
    } else if (has_value) {
      throw Error("option " + a + " does not take a value");
    }
    if (a != "--pop" && given.count(a)) {
      throw Error("option " + a + " given more than once");
    }
    given[a].push_back(value);
  }
  auto has = [&](const char* n) { return given.count(n) > 0; };
  auto get = [&](const char* n) { return given[n].front(); };

  if (!has("--vcf")) throw Error("--vcf is required");
  opt.vcf = get("--vcf");
  if (has("--vcf-ref")) opt.vcf_ref = get("--vcf-ref");
  if (has("--pops")) opt.pops_file = get("--pops");
  if (has("--pop")) {
    for (const std::string& v : given["--pop"]) {
      for (const std::string& p : split_char(v, ',')) {
        if (p.empty()) throw Error("empty population name in --pop");
        opt.pops.push_back(p);
      }
    }
  }
  if (has("--pop-a")) opt.pop_a = get("--pop-a");
  if (has("--pop-b")) opt.pop_b = get("--pop-b");
  if (has("--map")) opt.map_file = get("--map");
  opt.pmap = has("--pmap");
  if (has("--maf")) opt.maf = to_number("--maf", get("--maf"));
  if (has("--cutoff")) opt.cutoff = to_number("--cutoff", get("--cutoff"));
  // --max-extend is in bp, except in a run of only nSL and XP-nSL, where
  // it is in loci (as in a run of one of them); --max-extend-nsl is in loci
  const bool bp_stats = opt.uses_map();
  if (has("--max-extend")) {
    double v = to_number("--max-extend", get("--max-extend"));
    if (bp_stats) {
      opt.max_extend = v;
    } else {
      opt.max_extend_nsl = v;
    }
  }
  if (has("--max-extend-nsl")) {
    if (!bp_stats && has("--max-extend")) {
      throw Error("--max-extend and --max-extend-nsl can not be used together "
                  "here (both are in loci)");
    }
    opt.max_extend_nsl = to_number("--max-extend-nsl",
                                   get("--max-extend-nsl"));
  }
  if (has("--gap-scale")) {
    opt.gap_scale = to_number("--gap-scale", get("--gap-scale"));
  }
  if (has("--max-gap")) opt.max_gap = to_number("--max-gap", get("--max-gap"));
  opt.keep_low_freq = has("--keep-low-freq");
  opt.trunc_ok = has("--trunc-ok");
  opt.alt = has("--alt");
  opt.unphased = has("--unphased");
  if (opt.unphased && opt.has(Stat::IHH12)) {
    throw Error("--unphased does not apply to ihh12, which needs phased "
                "data");
  }
  if (has("--threads")) {
    opt.threads = to_whole("--threads", get("--threads"), 1, 1024);
  }
  if (has("--bins")) opt.bins = to_whole("--bins", get("--bins"), 1, 1000000);
  if (has("--min-bin-size")) {
    opt.min_bin_size = to_whole("--min-bin-size", get("--min-bin-size"), 2,
                                1000000000);
  }
  if (has("--min-chunk")) {
    opt.min_chunk = to_whole("--min-chunk", get("--min-chunk"), 1,
                             1000000000);
  }
  opt.skip_missing_sites = has("--skip-missing-sites");
  opt.skip_duplicates = has("--skip-duplicates");
  if (has("--out")) opt.out = get("--out");
  opt.all_loci = has("--all-loci");
  opt.quiet = has("--quiet");

  // checks (as in tidygensel)
  if (!(opt.maf >= 0 && opt.maf < 0.5)) {
    throw Error("--maf should be >= 0 and < 0.5");
  }
  if (!(opt.cutoff >= 0 && opt.cutoff <= 1)) {
    throw Error("--cutoff should be between 0 and 1");
  }
  if (!(opt.gap_scale >= 1)) throw Error("--gap-scale should be >= 1");
  if (!(opt.max_gap >= 1)) throw Error("--max-gap should be >= 1");
  if (opt.out.empty()) throw Error("--out should not be empty");
  if (opt.uses_map()) {
    if (opt.pmap && !opt.map_file.empty()) {
      throw Error("--map and --pmap can not be used together");
    }
    if (!opt.pmap && opt.map_file.empty()) {
      throw Error(cmd + " needs a genetic map (--map), or --pmap to use "
                  "physical distances");
    }
  }
  if (opt.mixed() && !opt.vcf_ref.empty()) {
    throw Error("--vcf-ref can not be used with single-population "
                "statistics: with both kinds of statistics, give the "
                "populations with --pops (and --pop-a and --pop-b)");
  }
  if (opt.has_xp()) {
    if (!opt.vcf_ref.empty()) {
      if (!opt.pops_file.empty()) {
        throw Error("--vcf-ref and --pops can not be used together (with "
                    "--vcf-ref, all the samples of --vcf are population A "
                    "and all those of --vcf-ref population B)");
      }
      if (!opt.pop_a.empty() || !opt.pop_b.empty()) {
        throw Error("--pop-a and --pop-b need --pops");
      }
    } else if (opt.pops_file.empty()) {
      throw Error(cmd + " needs two populations: " +
                  (opt.mixed() ? "" : "--vcf-ref, or ") + "--pops "
                  "(with --pop-a and --pop-b)");
    }
    if (opt.pop_a.empty() != opt.pop_b.empty()) {
      throw Error("set both --pop-a and --pop-b (or neither, if --pops has "
                  "exactly two populations)");
    }
  }
  if (opt.has_single() && !opt.pops.empty() && opt.pops_file.empty()) {
    throw Error("--pop needs --pops");
  }
  return true;
}

} // namespace gensel
