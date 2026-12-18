#include "options.h"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>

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

ehh::ScanOptions Options::scan_options(const StatRun& r, int min_chunk) {
  ehh::ScanOptions o;
  o.maf = r.maf;
  o.cutoff = r.cutoff;
  o.max_extend = r.max_extend;
  o.gap_scale = r.gap_scale;
  o.max_gap = r.max_gap;
  o.trunc_ok = r.trunc_ok;
  o.alt = r.alt;
  o.min_chunk = min_chunk;
  return o;
}

namespace {

// the loci set of each single-population run (in order of first use)
std::vector<LociSet> assign_loci_sets(std::vector<StatRun>& runs) {
  std::vector<LociSet> sets;
  for (StatRun& r : runs) {
    r.loci_set = -1;
    if (ehh::is_xp(r.stat)) continue;
    for (size_t k = 0; k < sets.size(); k++) {
      if (sets[k].maf == r.maf && sets[k].keep_low_freq == r.keep_low_freq) {
        r.loci_set = static_cast<int>(k);
      }
    }
    if (r.loci_set < 0) {
      r.loci_set = static_cast<int>(sets.size());
      sets.push_back(LociSet{r.maf, r.keep_low_freq});
    }
  }
  return sets;
}

} // namespace

std::vector<StatRun> Options::resolved_runs() const {
  std::vector<StatRun> rs = runs;
  if (rs.empty()) {
    // one run of each statistic, with the options of the run
    for (size_t k = 0; k < stats.size(); k++) {
      StatRun r;
      r.stat = stats[k];
      r.command = k < commands.size() ? commands[k]
                                      : ehh::statistic_name(stats[k]);
      r.name = r.command;
      r.prefix = out;
      r.maf = maf;
      r.cutoff = cutoff;
      r.max_extend = uses_map(r.stat) ? max_extend : max_extend_nsl;
      r.gap_scale = gap_scale;
      r.max_gap = max_gap;
      r.keep_low_freq = keep_low_freq;
      r.trunc_ok = trunc_ok;
      r.alt = alt;
      rs.push_back(r);
    }
  }
  assign_loci_sets(rs);
  return rs;
}

ehh::ScanOptions Options::scan_options(Stat s) const {
  for (const StatRun& r : resolved_runs()) {
    if (r.stat == s) return scan_options(r, min_chunk);
  }
  throw Error(std::string("internal error: no run of ") +
              ehh::statistic_name(s));
}

std::vector<LociSet> Options::loci_sets() const {
  std::vector<StatRun> rs = resolved_runs();
  return assign_loci_sets(rs);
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
  {"--multi-param", true, S_ALL},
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
  "A statistic of the list can have options of its own, after ':', which\n"
  "override those of the command line: maf, keep-low-freq, cutoff,\n"
  "max-extend (in bp, or in loci for nsl and xpnsl), gap-scale, max-gap,\n"
  "trunc-ok, alt (yes or no; alone: yes) and name (in the names of its\n"
  "files; default: the statistic and its options), e.g.\n"
  "  gensel ihs,ihs:maf=0.01,nsl:max-extend=200 ...\n"
  "writes <out>.<pop>.ihs.tsv, <out>.<pop>.ihs_maf0.01.tsv and\n"
  "<out>.<pop>.nsl_max-extend200.tsv. --multi-param <file> runs the whole\n"
  "list for each set of parameters of a JSON file, in selscan's format\n"
  "(outputs <out>.pconfig0.*, <out>.pconfig1.*, ...).\n"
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
       "  --multi-param <file>  run the statistics for each set of "
       "parameters of a JSON\n"
       "                        file (selscan's format: {\"params\": "
       "[{\"maf\": 0.01}, ...]},\n"
       "                        keys maf, cutoff, max-extend, "
       "max-extend-nsl); outputs\n"
       "                        <out>.pconfig<i>.*, one for each set\n"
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

// --- a --multi-param file (selscan's format) ---------------------------
//
// {"params": [{"maf": 0.01, "cutoff": 0.05, "max-extend": 1000000,
//              "max-extend-nsl": 100}, ...]}: an object with a non-empty
// array "params" of objects whose keys are maf, cutoff (numbers),
// max-extend and max-extend-nsl (integers), all optional; any other key is
// an error (as in selscan 3.1.0). A small reader of JSON: objects, arrays,
// numbers, strings, true, false and null.

struct JsonValue {
  enum Kind { NUL, BOOL, NUMBER, STRING, ARRAY, OBJECT } kind = NUL;
  double number = 0;
  bool integer = false; // a number written without fraction or exponent
  bool boolean = false;
  std::string string;
  std::vector<JsonValue> items;                              // ARRAY
  std::vector<std::pair<std::string, JsonValue>> members;    // OBJECT
};

class JsonReader {
 public:
  JsonReader(const std::string& text, const std::string& file)
    : t_(text), file_(file) {}
  JsonValue document() {
    JsonValue v = value();
    space();
    if (i_ != t_.size()) fail("unexpected text after the JSON value");
    return v;
  }

 private:
  [[noreturn]] void fail(const std::string& what) {
    // the line of the error
    size_t line = 1;
    for (size_t k = 0; k < i_ && k < t_.size(); k++) line += t_[k] == '\n';
    throw Error("could not read --multi-param file " + file_ + ": " + what +
                " (line " + std::to_string(line) + ")");
  }
  void space() {
    while (i_ < t_.size() && std::isspace(static_cast<unsigned char>(t_[i_]))) {
      i_++;
    }
  }
  bool word(const char* w) {
    size_t n = std::char_traits<char>::length(w);
    if (t_.compare(i_, n, w) == 0) {
      i_ += n;
      return true;
    }
    return false;
  }
  std::string string_value() {
    // (at the opening quote)
    i_++;
    std::string out;
    while (i_ < t_.size() && t_[i_] != '"') {
      char c = t_[i_++];
      if (c == '\\') {
        if (i_ >= t_.size()) break;
        char e = t_[i_++];
        switch (e) {
        case '"': case '\\': case '/': out += e; break;
        case 'b': out += '\b'; break;
        case 'f': out += '\f'; break;
        case 'n': out += '\n'; break;
        case 'r': out += '\r'; break;
        case 't': out += '\t'; break;
        default: fail("unsupported escape in a string");
        }
      } else {
        out += c;
      }
    }
    if (i_ >= t_.size()) fail("unterminated string");
    i_++;
    return out;
  }
  JsonValue value() {
    space();
    if (i_ >= t_.size()) fail("unexpected end of the file");
    JsonValue v;
    char c = t_[i_];
    if (c == '{') {
      v.kind = JsonValue::OBJECT;
      i_++;
      space();
      if (i_ < t_.size() && t_[i_] == '}') {
        i_++;
        return v;
      }
      while (true) {
        space();
        if (i_ >= t_.size() || t_[i_] != '"') fail("expected a key");
        std::string key = string_value();
        space();
        if (i_ >= t_.size() || t_[i_] != ':') fail("expected ':'");
        i_++;
        v.members.emplace_back(key, value());
        space();
        if (i_ < t_.size() && t_[i_] == ',') {
          i_++;
          continue;
        }
        if (i_ < t_.size() && t_[i_] == '}') {
          i_++;
          return v;
        }
        fail("expected ',' or '}'");
      }
    }
    if (c == '[') {
      v.kind = JsonValue::ARRAY;
      i_++;
      space();
      if (i_ < t_.size() && t_[i_] == ']') {
        i_++;
        return v;
      }
      while (true) {
        v.items.push_back(value());
        space();
        if (i_ < t_.size() && t_[i_] == ',') {
          i_++;
          continue;
        }
        if (i_ < t_.size() && t_[i_] == ']') {
          i_++;
          return v;
        }
        fail("expected ',' or ']'");
      }
    }
    if (c == '"') {
      v.kind = JsonValue::STRING;
      v.string = string_value();
      return v;
    }
    if (word("true")) {
      v.kind = JsonValue::BOOL;
      v.boolean = true;
      return v;
    }
    if (word("false")) {
      v.kind = JsonValue::BOOL;
      return v;
    }
    if (word("null")) return v;
    // a number
    size_t b = i_;
    if (i_ < t_.size() && t_[i_] == '-') i_++;
    bool integer = true;
    while (i_ < t_.size()) {
      char d = t_[i_];
      if (std::isdigit(static_cast<unsigned char>(d))) {
        i_++;
      } else if (d == '.' || d == 'e' || d == 'E' || d == '+' ||
                 (d == '-' && i_ > b)) {
        integer = false;
        i_++;
      } else {
        break;
      }
    }
    if (i_ == b || !parse_double(std::string_view(t_).substr(b, i_ - b),
                                 v.number)) {
      fail("invalid value");
    }
    v.kind = JsonValue::NUMBER;
    v.integer = integer;
    return v;
  }

  const std::string& t_;
  const std::string& file_;
  size_t i_ = 0;
};

// a set of parameters of a --multi-param file (the keys given)
struct ParamSet {
  bool has_maf = false, has_cutoff = false, has_ext = false,
       has_ext_nsl = false;
  double maf = 0, cutoff = 0, ext = 0, ext_nsl = 0;
};

std::vector<ParamSet> read_multi_param(const std::string& file) {
  std::ifstream in(file, std::ios::binary);
  if (!in) throw Error("could not open --multi-param file " + file);
  std::stringstream ss;
  ss << in.rdbuf();
  const std::string text = ss.str();
  JsonValue doc = JsonReader(text, file).document();
  const JsonValue* params = nullptr;
  if (doc.kind == JsonValue::OBJECT) {
    for (const auto& m : doc.members) {
      if (m.first == "params") params = &m.second;
    }
  }
  if (params == nullptr || params->kind != JsonValue::ARRAY ||
      params->items.empty()) {
    throw Error("--multi-param file " + file + " must be an object with a "
                "non-empty \"params\" array");
  }
  std::vector<ParamSet> sets;
  for (size_t i = 0; i < params->items.size(); i++) {
    const JsonValue& p = params->items[i];
    const std::string where = file + " params[" + std::to_string(i) + "]";
    if (p.kind != JsonValue::OBJECT) throw Error(where + " is not an object");
    ParamSet ps;
    for (const auto& m : p.members) {
      const std::string& key = m.first;
      const JsonValue& v = m.second;
      if (key == "maf" || key == "cutoff") {
        if (v.kind != JsonValue::NUMBER) {
          throw Error(where + ": \"" + key + "\" must be a number");
        }
        if (key == "maf") {
          ps.has_maf = true;
          ps.maf = v.number;
        } else {
          ps.has_cutoff = true;
          ps.cutoff = v.number;
        }
      } else if (key == "max-extend" || key == "max-extend-nsl") {
        if (v.kind != JsonValue::NUMBER || !v.integer) {
          throw Error(where + ": \"" + key + "\" must be an integer");
        }
        if (key == "max-extend") {
          ps.has_ext = true;
          ps.ext = v.number;
        } else {
          ps.has_ext_nsl = true;
          ps.ext_nsl = v.number;
        }
      } else {
        throw Error(where + ": unknown key \"" + key + "\" (allowed: maf, "
                    "cutoff, max-extend, max-extend-nsl)");
      }
    }
    sets.push_back(ps);
  }
  return sets;
}

// --- options of one statistic of the list (ihs:maf=0.01:cutoff=0.1) ------

struct ItemOption {
  const char* key;
  bool is_flag;    // yes/no (given alone: yes)
  unsigned stats;  // the statistics it applies to
};

const ItemOption item_options[] = {
  {"maf", false, S_SINGLE},
  {"keep-low-freq", true, S_SINGLE},
  {"cutoff", false, S_IHS | S_IHH12 | S_XP},
  {"max-extend", false, S_ALL},
  {"gap-scale", false, S_ALL},
  {"max-gap", false, S_ALL},
  {"trunc-ok", true, S_ALL},
  {"alt", true, S_IHS | S_NSL | S_XP},
  {"name", false, S_ALL},
};

// an item of the list: a statistic and its own options
struct ListItem {
  Stat stat;
  std::string text;     // as given
  std::string command;
  std::string name;
  std::vector<std::pair<std::string, std::string>> options; // key, value
};

bool flag_value(const std::string& item, const std::string& key,
                const std::string& v) {
  if (v.empty() || v == "yes" || v == "true" || v == "1") return true;
  if (v == "no" || v == "false" || v == "0") return false;
  throw Error("in '" + item + "': " + key + " should be yes or no");
}

bool valid_name(const std::string& n) {
  if (n.empty() || n == "." || n == "..") return false;
  for (char c : n) {
    if (!(std::isalnum(static_cast<unsigned char>(c)) || c == '_' ||
          c == '-' || c == '.')) {
      return false;
    }
  }
  return true;
}

// apply the options of an item to a run
void apply_item(const ListItem& it, StatRun& r) {
  for (const auto& kv : it.options) {
    const std::string& k = kv.first;
    const std::string& v = kv.second;
    const std::string label = "in '" + it.text + "': " + k;
    if (k == "maf") {
      r.maf = to_number(label, v);
    } else if (k == "cutoff") {
      r.cutoff = to_number(label, v);
    } else if (k == "max-extend") {
      r.max_extend = to_number(label, v);
    } else if (k == "gap-scale") {
      r.gap_scale = to_number(label, v);
    } else if (k == "max-gap") {
      r.max_gap = to_number(label, v);
    } else if (k == "keep-low-freq") {
      r.keep_low_freq = flag_value(it.text, k, v);
    } else if (k == "trunc-ok") {
      r.trunc_ok = flag_value(it.text, k, v);
    } else if (k == "alt") {
      r.alt = flag_value(it.text, k, v);
    }
  }
}

// the checks of tidygensel on the parameters of a run
void check_run(const StatRun& r, const std::string& where) {
  if (!(r.maf >= 0 && r.maf < 0.5)) {
    throw Error(where + "maf should be >= 0 and < 0.5");
  }
  if (!(r.cutoff >= 0 && r.cutoff <= 1)) {
    throw Error(where + "cutoff should be between 0 and 1");
  }
  if (!(r.gap_scale >= 1)) throw Error(where + "gap-scale should be >= 1");
  if (!(r.max_gap >= 1)) throw Error(where + "max-gap should be >= 1");
  if (std::isnan(r.max_extend)) {
    throw Error(where + "max-extend should be a number");
  }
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
  // one statistic, or several separated by commas, each possibly with
  // options of its own (ihs:maf=0.01:name=ihs_rare)
  opt.stats.clear();
  unsigned bit = 0;
  std::vector<ListItem> items;
  for (const std::string& text : split_char(cmd, ',')) {
    std::vector<std::string> parts = split_char(text, ':');
    ListItem it;
    it.text = text;
    it.command = parts[0];
    if (!ehh::statistic_from_name(it.command, &it.stat)) {
      std::cerr << main_usage;
      throw Error("unknown statistic '" + it.command + "'");
    }
    std::string auto_name = it.command;
    for (size_t k = 1; k < parts.size(); k++) {
      const std::string& kv = parts[k];
      const size_t eq = kv.find('=');
      const std::string key = kv.substr(0, eq);
      const std::string v = eq == std::string::npos ? "" : kv.substr(eq + 1);
      const ItemOption* io = nullptr;
      for (const ItemOption& o : item_options) {
        if (key == o.key) io = &o;
      }
      if (io == nullptr) {
        throw Error("unknown option '" + key + "' in '" + text +
                    "' (options of a statistic in the list: maf, "
                    "keep-low-freq, cutoff, max-extend, gap-scale, max-gap, "
                    "trunc-ok, alt, name)");
      }
      if (!(io->stats & stat_bit(it.stat))) {
        throw Error("option " + key + " does not apply to " + it.command +
                    " (in '" + text + "')");
      }
      if (!io->is_flag && v.empty()) {
        throw Error("option " + key + " needs a value (in '" + text +
                    "', e.g. " + key + "=...)");
      }
      for (const auto& prev : it.options) {
        if (prev.first == key) {
          throw Error("option " + key + " given twice in '" + text + "'");
        }
      }
      if (key == "name") {
        if (!valid_name(v)) {
          throw Error("invalid name '" + v + "' in '" + text + "' (use "
                      "letters, digits, '_', '-' and '.')");
        }
        it.name = v;
      } else {
        if (io->is_flag) {
          auto_name += flag_value(text, key, v) ? "_" + key : "_no-" + key;
        } else {
          auto_name += "_" + key + v;
        }
      }
      it.options.emplace_back(key, v);
    }
    if (it.name.empty()) it.name = auto_name;
    if (!valid_name(it.name)) {
      throw Error("the outputs of '" + text + "' would be named '" +
                  it.name + "': give a name (" + it.command +
                  ":...:name=<name>)");
    }
    for (const ListItem& prev : items) {
      if (prev.name == it.name) {
        throw Error("two statistics of the list are named '" + it.name +
                    "' (the names of their output files): give another "
                    "name to one of them, e.g. " + it.command +
                    ":maf=0.01 or " + it.command + ":name=" + it.name + "2");
      }
    }
    opt.stats.push_back(it.stat);
    opt.commands.push_back(it.command);
    bit |= stat_bit(it.stat);
    items.push_back(it);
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
  if (has("--multi-param")) opt.multi_param = get("--multi-param");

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

  // the runs: each item of the list, for each set of parameters of
  // --multi-param (or once); the options of the item override those of the
  // set, which override those of the command line
  std::vector<ParamSet> sets(1);
  if (!opt.multi_param.empty()) sets = read_multi_param(opt.multi_param);
  opt.runs.clear();
  for (size_t i = 0; i < sets.size(); i++) {
    const ParamSet& ps = sets[i];
    for (const ListItem& it : items) {
      StatRun r;
      r.stat = it.stat;
      r.command = it.command;
      r.name = it.name;
      r.prefix = opt.out;
      if (!opt.multi_param.empty()) {
        r.prefix += ".pconfig" + std::to_string(i);
      }
      const bool bp = Options::uses_map(it.stat);
      r.maf = ps.has_maf ? ps.maf : opt.maf;
      r.cutoff = ps.has_cutoff ? ps.cutoff : opt.cutoff;
      // max-extend of the set: in bp, or in loci in a run of only nSL and
      // XP-nSL (as --max-extend); max-extend-nsl: in loci
      double ext_bp = opt.max_extend, ext_loci = opt.max_extend_nsl;
      if (ps.has_ext) (bp_stats ? ext_bp : ext_loci) = ps.ext;
      if (ps.has_ext_nsl) ext_loci = ps.ext_nsl;
      r.max_extend = bp ? ext_bp : ext_loci;
      r.gap_scale = opt.gap_scale;
      r.max_gap = opt.max_gap;
      r.keep_low_freq = opt.keep_low_freq;
      r.trunc_ok = opt.trunc_ok;
      r.alt = opt.alt;
      apply_item(it, r);
      std::string where = "in '" + it.text + "'";
      if (!opt.multi_param.empty()) {
        where += " with " + opt.multi_param + " params[" +
                 std::to_string(i) + "]";
      }
      check_run(r, where + ": ");
      opt.runs.push_back(r);
    }
  }
  // (Options::stats: the statistic of each run)
  opt.stats.clear();
  for (const StatRun& r : opt.runs) opt.stats.push_back(r.stat);
  opt.stat = opt.stats[0];
  return true;
}

} // namespace gensel
