#include "scan.h"

#include <array>
#include <chrono>
#include <cmath>
#include <ctime>
#include <exception>
#include <iostream>
#include <limits>
#include <memory>

#include "ehh_core.h"
#include "ehh_results.h"
#include "genetic_map.h"
#include "output.h"
#include "reader.h"
#include "samples.h"
#include "util.h"
#include "vcf.h"

namespace gensel {

namespace {

const double NA = std::numeric_limits<double>::quiet_NaN();

// decoding of tidygensel's bytes: 0|0 = 0, 0|1 = 1, 1|1 = 2, missing = 3,
// 1|0 = 4 (unphased dosages 0, 1, 2 and missing 3)
ehh::ByteCode make_byte_code() {
  ehh::ByteCode code;
  for (int b = 0; b < 256; b++) {
    code.hap1[b] = code.hap2[b] = code.dosage[b] = -1;
  }
  code.hap1[G_00] = 0; code.hap2[G_00] = 0; code.dosage[G_00] = 0;
  code.hap1[G_01] = 0; code.hap2[G_01] = 1; code.dosage[G_01] = 1;
  code.hap1[G_11] = 1; code.hap2[G_11] = 1; code.dosage[G_11] = 2;
  code.hap1[G_10] = 1; code.hap2[G_10] = 0; code.dosage[G_10] = 1;
  return code;
}

std::string now_string() {
  std::time_t t = std::time(nullptr);
  char buf[64];
  std::strftime(buf, sizeof(buf), "%Y-%m-%d %H:%M:%S", std::localtime(&t));
  return buf;
}

std::string stat_name(Stat s) {
  switch (s) {
  case Stat::IHS: return "iHS";
  case Stat::NSL: return "nSL";
  case Stat::IHH12: return "iHH12";
  case Stat::XPEHH: return "XP-EHH";
  case Stat::XPNSL: return "XP-nSL";
  }
  return "";
}

std::string yes_no(bool x) { return x ? "yes" : "no"; }

struct OutputSummary {
  size_t used = 0;   // loci used to build haplotypes
  size_t cores = 0;  // core loci
  std::array<size_t, ehh::n_locus_status> status{}; // loci by status
};

// One run of gensel: one or several statistics, each possibly several
// times with different parameters (Options::resolved_runs()), each with its
// own outputs (one per population, or one for XP) and its own log. The
// runs share the reading of the input, and those that use the same loci
// the pass over each chromosome (ehh::run_scan() with one ScanParams per
// run): one pass for each loci set of the single-population runs (maf and
// keep-low-freq), and one for the XP runs.
class Analysis {
 public:
  Analysis(const Options& opt, const std::vector<StatRun>& runs,
           std::vector<Log>& logs)
    : opt_(opt), runs_(runs), logs_(logs) {}
  void run();

 private:
  void set_params();
  void open_outputs();
  void scan_chromosome(ChromData& cd);
  void progress(const std::string& s) {
    if (!opt_.quiet) std::cerr << "[gensel] " << s << std::endl;
  }
  // a line in the log of every statistic
  void line(const std::string& s) {
    for (Log& l : logs_) l.line(s);
  }

  // what is scanned: a population for the single-population statistics
  // (with the loci of a set), or the pair of populations for XP
  struct Unit {
    bool xp;
    int group;   // the population (single-population statistics)
    int slot;    // its role slot in ChromData
    size_t pass; // its pass (index in passes_)
  };
  // an output: run stat (index in runs_) for unit unit
  struct Output {
    size_t stat;
    size_t unit;
  };
  // a pass over each chromosome: the runs with the same loci (a loci set,
  // or XP), and their kernel parameters
  struct Pass {
    bool xp;
    int set; // the loci set (single-population), or -1
    std::vector<size_t> runs;
    std::vector<ehh::ScanParams> params;
  };

  const Options& opt_;
  const std::vector<StatRun>& runs_;
  std::vector<Log>& logs_;     // one per run
  SampleLayout L_;
  bool phased_ = true;
  ehh::ByteCode code_ = make_byte_code();
  std::vector<Unit> units_;
  std::vector<Pass> passes_;
  std::vector<size_t> pass_of_; // the pass of each run
  std::vector<size_t> local_;   // position of each run in its pass
  std::vector<Output> outs_;
  std::vector<std::unique_ptr<ResultWriter>> writers_; // one per output
  std::vector<OutputSummary> summary_;
};

void Analysis::set_params() {
  passes_.clear();
  pass_of_.assign(runs_.size(), 0);
  local_.assign(runs_.size(), 0);
  for (size_t s = 0; s < runs_.size(); s++) {
    const StatRun& r = runs_[s];
    const bool xp = ehh::is_xp(r.stat);
    size_t p = 0;
    while (p < passes_.size() &&
           !(passes_[p].xp == xp && passes_[p].set == r.loci_set)) {
      p++;
    }
    if (p == passes_.size()) passes_.push_back(Pass{xp, r.loci_set, {}, {}});
    pass_of_[s] = p;
    local_[s] = passes_[p].runs.size();
    passes_[p].runs.push_back(s);
    passes_[p].params.push_back(ehh::scan_params(
      r.stat, phased_, Options::scan_options(r, opt_.min_chunk)));
  }
}

void Analysis::open_outputs() {
  // the units of each pass: each population (single-population runs, with
  // the role slots of the pass's loci set), or the pair (XP)
  for (size_t p = 0; p < passes_.size(); p++) {
    if (passes_[p].xp) {
      units_.push_back(Unit{true, -1, L_.xp_slot, p});
    } else {
      for (int g = 0; g < L_.n_single; g++) {
        units_.push_back(Unit{false, g, L_.single_slot(passes_[p].set, g), p});
      }
    }
  }
  for (size_t s = 0; s < runs_.size(); s++) {
    const Stat st = runs_[s].stat;
    // the columns of tidygensel's tibbles, in the same order
    std::vector<std::string> columns = {"name", "chromosome", "position"};
    for (const std::string& c : ehh::freq_columns(st)) {
      columns.push_back(c);
    }
    for (const std::string& c : ehh::value_columns(st, phased_)) {
      columns.push_back(c);
    }
    columns.push_back(ehh::std_column(st));
    columns.push_back("status");
    for (size_t u = 0; u < units_.size(); u++) {
      if (units_[u].pass != pass_of_[s]) continue;
      const std::string pop = units_[u].xp ? "" : L_.pops[units_[u].group].name;
      std::string path = runs_[s].prefix + (pop.empty() ? "" : "." + pop) +
                         "." + runs_[s].name + ".tsv";
      writers_.emplace_back(new ResultWriter(path, columns));
      outs_.push_back(Output{s, u});
    }
  }
  summary_.resize(writers_.size());
}

void Analysis::scan_chromosome(ChromData& cd) {
  const int R = cd.n_roles;
  const size_t n_sites = cd.n_sites();
  const size_t n_units = units_.size();

  // for each unit: the row of each site in its task (-1 if not used), the
  // cores, and the outputs of the kernel for each run of its pass
  std::vector<std::vector<int>> site_row(n_units);
  std::vector<std::vector<unsigned char>> core(n_units);
  std::vector<size_t> n_loci(n_units, 0);
  std::vector<std::vector<std::vector<double>>> out(n_units);
  std::vector<std::vector<std::vector<int>>> status(n_units);
  // TEMPORARY, until the kernel reads packed genotypes
  // (dev_notes/packed_genotypes.md): the packed columns expanded back into
  // the genotype bytes of the byte kernel
  std::vector<unsigned char> bytes(cd.nrow * cd.ncol);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(opt_.threads) if (opt_.threads > 1)
#endif
  for (long c = 0; c < static_cast<long>(cd.ncol); c++) {
    unpack_column(cd.geno_col(c), cd.missing_mask_col(c), cd.nrow,
                  bytes.data() + cd.nrow * static_cast<size_t>(c));
  }
  ehh::GenotypeMatrix gm{bytes.data(), cd.nrow, cd.ncol};
  for (size_t p = 0; p < passes_.size(); p++) {
    const std::vector<ehh::ScanParams>& ps = passes_[p].params;
    const size_t n_stat = ps.size();
    // one task per population (single-population runs), or one task for the
    // pair of populations (XP), with the outputs of every run of the pass
    std::vector<ehh::MultiScanTask> tasks;
    for (size_t u = 0; u < n_units; u++) {
      const Unit& un = units_[u];
      if (un.pass != p) continue;
      ehh::MultiScanTask t{};
      if (un.xp) {
        const int pair[2] = {L_.xp_a, L_.xp_b};
        for (int p = 0; p < 2; p++) {
          for (int r : L_.pops[pair[p]].rows) {
            t.rows.push_back(static_cast<size_t>(r));
            t.pop.push_back(p);
          }
        }
      } else {
        for (int r : L_.pops[un.group].rows) {
          t.rows.push_back(static_cast<size_t>(r));
        }
      }
      site_row[u].assign(n_sites, -1);
      core[u].assign(n_sites, 0);
      for (size_t k = 0; k < n_sites; k++) {
        // the role of the locus, from the reader (XP: that of the pair)
        const size_t i = k * R + un.slot;
        if (!cd.retained[i]) continue;
        const bool is_core = cd.core[i] != 0;
        int c = cd.col[k];
        site_row[u][k] = static_cast<int>(t.cols.size());
        core[u][k] = is_core ? 1 : 0;
        t.cols.push_back(static_cast<size_t>(c));
        t.pos.push_back(static_cast<double>(cd.pos[k]));
        t.gpos.push_back(cd.gpos[c]);
        t.is_core.push_back(is_core ? 1 : 0);
      }
      const size_t n = t.cols.size();
      n_loci[u] = n;
      if (n == 0) continue;
      // preallocated outputs of the kernel
      out[u].resize(n_stat);
      status[u].resize(n_stat);
      t.outputs.resize(n_stat);
      for (size_t j = 0; j < n_stat; j++) {
        const int vpd = ehh::values_per_direction(ps[j]);
        out[u][j].assign(n * 2 * vpd, NA);
        status[u][j].assign(n * 2, 0);
        t.outputs[j].out = out[u][j].data();
        t.outputs[j].status = status[u][j].data();
      }
      t.error = 0;
      tasks.push_back(std::move(t));
    }
    if (!tasks.empty()) {
      int bad = ehh::run_scan(gm, tasks, ps, code_, opt_.threads);
      if (bad != 0) {
        // the reader checks for missing genotypes first
        throw Error("internal error: missing genotype found by the core on "
                    "chromosome " + cd.name);
      }
    }
  }

  // results: the value columns and the status of each locus. Each output
  // (a statistic and a population) has its own writer and summary, so the
  // outputs are formatted in parallel: in serial code this took as long as
  // the scan with many populations (the 26 populations of a human
  // chromosome 19).
  const size_t n_w = writers_.size();
  std::exception_ptr failure;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(opt_.threads) if (n_w > 1)
#endif
  for (size_t w = 0; w < n_w; w++) {
   try {
    const size_t s = outs_[w].stat;
    const size_t u = outs_[w].unit;
    const Unit& un = units_[u];
    const Stat stat = runs_[s].stat;
    const size_t j = local_[s];
    const int vpd = ehh::values_per_direction(passes_[un.pass].params[j]);
    const size_t n_values = ehh::n_value_columns(stat, phased_);
    std::vector<double> values_(n_values), down(vpd), up(vpd);
    std::string row_;
    const size_t n = n_loci[u];
    OutputSummary& sm = summary_[w];
    for (size_t k = 0; k < n_sites; k++) {
      int r = site_row[u][k];
      int ls;
      if (r >= 0) {
        const double* v = out[u][j].data();
        const int* st = status[u][j].data();
        for (int q = 0; q < vpd; q++) {
          down[q] = v[q * n + r];
          up[q] = v[(vpd + q) * n + r];
        }
        ls = ehh::locus_result(stat, phased_, down.data(), up.data(),
                               st[r], st[n + r], NA, values_.data());
        sm.used++;
        sm.cores += core[u][k];
      } else {
        // not used in this population: not a core
        ls = ehh::locus_result(stat, phased_, nullptr, nullptr,
                               ehh::ST_NOT_CORE, ehh::ST_NOT_CORE, NA,
                               values_.data());
      }
      const char* label = ehh::locus_status_label(ls);
      if (label == nullptr) {
        // (a kernel status that ehh_results does not know)
        throw Error("internal error: unknown locus status " +
                    std::to_string(ls) + " on chromosome " + cd.name);
      }
      sm.status[ls]++;
      if (ls != ehh::LS_OK && !opt_.all_loci) continue;
      row_.clear();
      row_ += cd.id(k);
      row_ += '\t';
      row_ += cd.name;
      row_ += '\t';
      append_int(row_, cd.pos[k]);
      double f_std;
      if (un.xp) {
        row_ += '\t';
        append_double(row_, cd.freq(k, L_.xp_a));
        row_ += '\t';
        append_double(row_, cd.freq(k, L_.xp_b));
        f_std = 0;
      } else {
        f_std = cd.freq(k, un.group);
        row_ += '\t';
        append_double(row_, f_std);
      }
      for (double x : values_) {
        row_ += '\t';
        append_double(row_, x);
      }
      // the score is the last value column
      writers_[w]->add(row_, label, values_.back(), f_std);
    }
   } catch (...) {
#ifdef _OPENMP
#pragma omp critical(gensel_output_failure)
#endif
    if (!failure) failure = std::current_exception();
   }
  }
  if (failure) std::rethrow_exception(failure);
}

void Analysis::run() {
  auto t0 = std::chrono::steady_clock::now();
  line(version_string());
  line("command: " + opt_.command_line);
  line("started: " + now_string());
  line("");

  VcfFile vcf(opt_.vcf, 1 << 23, opt_.threads);
  std::unique_ptr<VcfFile> ref;
  if (!opt_.vcf_ref.empty()) {
    ref.reset(new VcfFile(opt_.vcf_ref, 1 << 23, opt_.threads));
  }
  L_ = make_layout(opt_, vcf.samples(), ref ? &ref->samples() : nullptr);

  // (the name of a run, if it is not that of its statistic)
  auto run_label = [&](size_t t) {
    std::string l = stat_name(runs_[t].stat);
    if (runs_[t].prefix != opt_.out) {
      l += " " + runs_[t].prefix.substr(opt_.out.size() + 1);
    }
    if (runs_[t].name != runs_[t].command) l += " " + runs_[t].name;
    return l;
  };
  for (size_t s = 0; s < runs_.size(); s++) {
    std::string st = "statistic: " + run_label(s);
    if (runs_.size() > 1) {
      // (the others of the run)
      std::string others;
      for (size_t t = 0; t < runs_.size(); t++) {
        if (t != s) others += (others.empty() ? "" : ", ") + run_label(t);
      }
      st += " (computed with " + others + ")";
    }
    logs_[s].line(st);
  }
  line("input:");
  line("  vcf: " + opt_.vcf + " (" + std::to_string(L_.n_vcf_samples) +
            " samples)");
  if (ref) {
    line("  vcf-ref: " + opt_.vcf_ref + " (" +
              std::to_string(L_.n_vcf_ref_samples) + " samples)");
  }
  if (!opt_.pops_file.empty()) {
    line("  pops: " + opt_.pops_file);
    line("  samples of the VCF not in --pops (not analysed): " +
              std::to_string(L_.n_not_in_pops));
    if (L_.n_pops_absent > 0) {
      std::string ex;
      for (const std::string& s : L_.absent_examples) ex += " " + s;
      line("  samples of --pops absent from the VCF: " +
                std::to_string(L_.n_pops_absent) + " (e.g." + ex + ")");
    }
  }
  // the populations of each run, in its log
  for (size_t s = 0; s < runs_.size(); s++) {
    Log& lg = logs_[s];
    if (ehh::is_xp(runs_[s].stat)) {
      const Population& a = L_.pops[L_.xp_a];
      const Population& b = L_.pops[L_.xp_b];
      lg.line("  population A: " + a.name + " (" +
              std::to_string(a.rows.size()) + " samples)");
      lg.line("  population B: " + b.name + " (" +
              std::to_string(b.rows.size()) + " samples)");
    } else {
      for (int g = 0; g < L_.n_single; g++) {
        const Population& p = L_.pops[g];
        lg.line("  population " + (p.name.empty() ? "(all samples)" : p.name) +
                ": " + std::to_string(p.rows.size()) + " samples");
      }
    }
  }

  GeneticMap map;
  if (opt_.uses_map()) {
    if (opt_.pmap) {
      line("  distances: physical positions in Mb (--pmap)");
    } else {
      map.load(opt_.map_file, opt_.threads);
      line("  genetic map: " + opt_.map_file + " (" +
                std::to_string(map.size()) + " sites)");
    }
  }
  for (size_t s = 0; s < runs_.size(); s++) {
    if (!Options::uses_map(runs_[s].stat)) {
      logs_[s].line("  distances: one unit per locus (" +
                    stat_name(runs_[s].stat) + ")");
    }
  }

  InputReader reader(opt_, L_, vcf, ref.get(), opt_.pmap ? nullptr : &map);
  ChromData cd;
  bool first = true;
  while (reader.next_chromosome(cd)) {
    auto tc = std::chrono::steady_clock::now();
    if (first) {
      // the phasing is decided on the first chromosome
      if (opt_.has(Stat::IHH12)) {
        phased_ = true;
      } else if (opt_.unphased) {
        phased_ = false;
      } else {
        phased_ = !reader.unphased_seen();
      }
      reader.set_phased(phased_);
      set_params();
      open_outputs();
      first = false;
      std::string how;
      if (opt_.unphased) {
        how = "unphased statistics (--unphased)";
      } else if (phased_) {
        how = "phased statistics (all genotypes of the first chromosome are "
              "phased)";
      } else {
        how = "unphased statistics (unphased genotypes found, first: " +
              reader.unphased_where() + ")";
      }
      line("  phasing: " + how);
      std::string names;
      for (Stat st : opt_.stats) {
        names += (names.empty() ? "" : ", ") + stat_name(st);
      }
      progress(names + ": " + how);
    }
    // (the progress reports the scores of the first statistic)
    std::vector<size_t> before(writers_.size());
    for (size_t w = 0; w < writers_.size(); w++) {
      before[w] = summary_[w].status[ehh::LS_OK];
    }
    scan_chromosome(cd);
    double secs = std::chrono::duration<double>(
                    std::chrono::steady_clock::now() - tc).count();
    std::string msg = "chromosome " + cd.name + ": " +
                      std::to_string(cd.n_sites()) + " biallelic SNPs, " +
                      std::to_string(cd.ncol) + " used; scored:";
    if (opt_.stats.size() > 1) msg += " (" + stat_name(opt_.stat) + ")";
    for (size_t w = 0; w < writers_.size(); w++) {
      if (outs_[w].stat != 0) continue;
      const Unit& un = units_[outs_[w].unit];
      if (!un.xp && !L_.pops[un.group].name.empty()) {
        msg += " " + L_.pops[un.group].name;
      }
      msg += " " + std::to_string(summary_[w].status[ehh::LS_OK] - before[w]);
    }
    char tbuf[32];
    std::snprintf(tbuf, sizeof(tbuf), " (%.2f s)", secs);
    progress(msg + tbuf);
  }
  if (first) {
    throw Error("no biallelic SNPs found in " + opt_.vcf);
  }
  cd.geno.release();

  line("");
  line("parameters:");
  for (size_t s = 0; s < runs_.size(); s++) {
    const StatRun& r = runs_[s];
    const Stat st = r.stat;
    Log& lg = logs_[s];
    if (!ehh::is_xp(st)) {
      lg.line("  maf: " + format_double(r.maf));
      lg.line("  keep-low-freq: " + yes_no(r.keep_low_freq));
    }
    if (st != Stat::NSL) {
      lg.line("  cutoff: " + format_double(r.cutoff));
    }
    // (in loci for the statistics without distances, nSL and XP-nSL)
    const bool bp = Options::uses_map(st);
    lg.line("  max-extend: " + format_double(r.max_extend) +
            (bp ? " bp" : " loci"));
    lg.line("  gap-scale: " + format_double(r.gap_scale));
    lg.line("  max-gap: " + format_double(r.max_gap));
    lg.line("  trunc-ok: " + yes_no(r.trunc_ok));
    if (st != Stat::IHH12) lg.line("  alt: " + yes_no(r.alt));
    if (ehh::standardised_in_bins(st)) {
      lg.line("  bins: " + std::to_string(opt_.bins));
    } else {
      lg.line("  standardisation: genome-wide");
    }
  }
  line("  min-bin-size: " + std::to_string(opt_.min_bin_size));
  line("  threads: " + std::to_string(opt_.threads));

  const ReadStats& rs = reader.stats();
  line("");
  line("sites:");
  line("  records read: " + std::to_string(rs.records));
  line("  skipped, not biallelic SNPs: " + std::to_string(rs.not_snp));
  if (opt_.skip_missing_sites) {
    line("  skipped, missing genotypes: " + std::to_string(rs.missing));
  }
  if (opt_.skip_duplicates) {
    line("  skipped, duplicated positions: " +
              std::to_string(rs.duplicates));
  }
  line("  biallelic SNPs retained: " + std::to_string(rs.sites) +
            " on " + std::to_string(rs.chromosomes) + " chromosome(s)");
  line("  stored (used by at least one population): " +
            std::to_string(rs.stored));

  // standardise and write the outputs
  line("");
  line("results:");
  {
    // (each output has its own files: standardised and written in parallel)
    std::exception_ptr failure;
    const size_t n_w = writers_.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(opt_.threads) if (n_w > 1)
#endif
    for (size_t o = 0; o < n_w; o++) {
      try {
        const bool by_freq =
          ehh::standardised_in_bins(runs_[outs_[o].stat].stat);
        writers_[o]->finish(by_freq, opt_.bins, opt_.min_bin_size);
      } catch (...) {
#ifdef _OPENMP
#pragma omp critical(gensel_output_failure)
#endif
        if (!failure) failure = std::current_exception();
      }
    }
    if (failure) std::rethrow_exception(failure);
  }
  for (size_t w = 0; w < writers_.size(); w++) {
    const Unit& un = units_[outs_[w].unit];
    Log& lg = logs_[outs_[w].stat];
    const OutputSummary& sm = summary_[w];
    const std::string name = un.xp ? "" : L_.pops[un.group].name;
    std::string pop = name.empty() ? "" : name + ": ";
    lg.line("  " + pop + "loci used " + std::to_string(sm.used) +
              ", cores " + std::to_string(sm.cores) + ", scored " +
              std::to_string(sm.status[ehh::LS_OK]) + ", standardised " +
              std::to_string(writers_[w]->n_standardised()));
    // the cores without a score, by status (all the statuses but not_core
    // and ok, in code order)
    std::string skipped = "    cores without a score:";
    for (int s = 0; s < ehh::n_locus_status; s++) {
      if (s == ehh::LS_NOT_CORE || s == ehh::LS_OK) continue;
      skipped += " " + std::string(ehh::locus_status_label(s)) + " " +
                 std::to_string(sm.status[s]);
    }
    lg.line(skipped);
    lg.line("    output: " + writers_[w]->path() + " (" +
              std::to_string(writers_[w]->n_rows()) + " rows)");
  }
  // the outputs get their final names only once all of them are written
  for (auto& w : writers_) w->commit();
  double secs = std::chrono::duration<double>(
                  std::chrono::steady_clock::now() - t0).count();
  char tbuf[64];
  std::snprintf(tbuf, sizeof(tbuf), "%.1f", secs);
  line("");
  line("finished: " + now_string() + " (" + tbuf + " s)");
}

} // namespace

void run_analysis(const Options& opt) {
  // one log per run, <prefix>.<name>.log
  const std::vector<StatRun> runs = opt.resolved_runs();
  std::vector<Log> logs(runs.size());
  std::vector<std::string> log_paths;
  for (const StatRun& r : runs) {
    log_paths.push_back(r.prefix + "." + r.name + ".log");
  }
  try {
    Analysis a(opt, runs, logs);
    a.run();
  } catch (const std::exception& e) {
    for (size_t s = 0; s < logs.size(); s++) {
      logs[s].line("");
      logs[s].line(std::string("ERROR: ") + e.what());
      try {
        logs[s].write(log_paths[s]);
      } catch (...) {
      }
    }
    throw;
  }
  for (size_t s = 0; s < logs.size(); s++) {
    logs[s].write(log_paths[s]);
    if (!opt.quiet) {
      std::cerr << "[gensel] log written to " << log_paths[s] << "\n";
    }
  }
}

} // namespace gensel
