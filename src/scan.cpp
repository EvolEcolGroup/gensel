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

// One run: one or several statistics (Options::stats), each with its own
// outputs (one per population, or one for XP) and its own log; the
// statistics share the reading of the input and the pass over each
// chromosome (ehh::run_scan() with one ScanParams per statistic).
class Analysis {
 public:
  Analysis(const Options& opt, std::vector<Log>& logs)
    : opt_(opt), logs_(logs) {}
  void run();

 private:
  void open_outputs();
  void scan_chromosome(ChromData& cd);
  void progress(const std::string& s) {
    if (!opt_.quiet) std::cerr << "[gensel] " << s << std::endl;
  }
  // a line in the log of every statistic
  void line(const std::string& s) {
    for (Log& l : logs_) l.line(s);
  }

  const Options& opt_;
  std::vector<Log>& logs_;     // one per statistic
  SampleLayout L_;
  bool phased_ = true;
  std::vector<ehh::ScanParams> params_; // one per statistic
  ehh::ByteCode code_ = make_byte_code();
  // the outputs: statistic s, population o at s * n_pop_ + o
  size_t n_pop_ = 0;
  std::vector<std::unique_ptr<ResultWriter>> writers_;
  std::vector<OutputSummary> summary_;
  std::vector<std::string> out_names_; // population of each output (o)
};

void Analysis::open_outputs() {
  n_pop_ = opt_.is_xp() ? 1 : L_.pops.size();
  for (size_t o = 0; o < n_pop_; o++) {
    out_names_.push_back(opt_.is_xp() ? "" : L_.pops[o].name);
  }
  for (size_t s = 0; s < opt_.stats.size(); s++) {
    const Stat st = opt_.stats[s];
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
    for (size_t o = 0; o < n_pop_; o++) {
      const std::string& pop = out_names_[o];
      std::string path = opt_.out + (pop.empty() ? "" : "." + pop) + "." +
                         opt_.commands[s] + ".tsv";
      writers_.emplace_back(new ResultWriter(path, columns));
    }
  }
  summary_.resize(writers_.size());
}

void Analysis::scan_chromosome(ChromData& cd) {
  const bool xp = opt_.is_xp();
  const int G = cd.n_groups;
  const size_t n_sites = cd.n_sites();
  const size_t n_out = n_pop_;
  const size_t n_stat = params_.size();

  // one task per population (single-population statistics), or one task
  // for the pair of populations (XP), with the outputs of every statistic
  std::vector<ehh::MultiScanTask> tasks;
  std::vector<int> task_of_out(n_out, -1);
  std::vector<std::vector<int>> site_row(n_out);
  std::vector<std::vector<unsigned char>> core(n_out);
  for (size_t o = 0; o < n_out; o++) {
    ehh::MultiScanTask t{};
    if (xp) {
      for (int g = 0; g < 2; g++) {
        for (int r : L_.pops[g].rows) {
          t.rows.push_back(static_cast<size_t>(r));
          t.pop.push_back(g);
        }
      }
    } else {
      for (int r : L_.pops[o].rows) t.rows.push_back(static_cast<size_t>(r));
    }
    site_row[o].assign(n_sites, -1);
    core[o].assign(n_sites, 0);
    for (size_t k = 0; k < n_sites; k++) {
      // the role of the locus, from the reader (XP: that of the pair)
      const size_t i = k * G + (xp ? 0 : o);
      if (!cd.retained[i]) continue;
      const bool is_core = cd.core[i] != 0;
      int c = cd.col[k];
      site_row[o][k] = static_cast<int>(t.cols.size());
      core[o][k] = is_core ? 1 : 0;
      t.cols.push_back(static_cast<size_t>(c));
      t.pos.push_back(static_cast<double>(cd.pos[k]));
      t.gpos.push_back(cd.gpos[c]);
      t.is_core.push_back(is_core ? 1 : 0);
    }
    if (t.cols.empty()) continue;
    task_of_out[o] = static_cast<int>(tasks.size());
    tasks.push_back(std::move(t));
  }

  // preallocated outputs of the core: statistic s of task i at
  // i * n_stat + s
  std::vector<std::vector<double>> out(tasks.size() * n_stat);
  std::vector<std::vector<int>> status(tasks.size() * n_stat);
  for (size_t i = 0; i < tasks.size(); i++) {
    size_t n = tasks[i].cols.size();
    tasks[i].outputs.resize(n_stat);
    for (size_t s = 0; s < n_stat; s++) {
      const int vpd = ehh::values_per_direction(params_[s]);
      const size_t j = i * n_stat + s;
      out[j].assign(n * 2 * vpd, NA);
      status[j].assign(n * 2, 0);
      tasks[i].outputs[s].out = out[j].data();
      tasks[i].outputs[s].status = status[j].data();
    }
    tasks[i].error = 0;
  }
  if (!tasks.empty()) {
    ehh::GenotypeMatrix gm{cd.geno.data(), cd.nrow, cd.ncol};
    int bad = ehh::run_scan(gm, tasks, params_, code_, opt_.threads);
    if (bad != 0) {
      // the reader checks for missing genotypes first
      throw Error("internal error: missing genotype found by the core on "
                  "chromosome " + cd.name);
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
    const size_t s = w / n_out;   // the statistic
    const size_t o = w % n_out;   // the population
    const Stat stat = opt_.stats[s];
    const int vpd = ehh::values_per_direction(params_[s]);
    const size_t n_values = ehh::n_value_columns(stat, phased_);
    std::vector<double> values_(n_values), down(vpd), up(vpd);
    std::string row_;
    int ti = task_of_out[o];
    size_t n = (ti >= 0) ? tasks[ti].cols.size() : 0;
    const size_t j = (ti >= 0) ? static_cast<size_t>(ti) * n_stat + s : 0;
    OutputSummary& sm = summary_[w];
    for (size_t k = 0; k < n_sites; k++) {
      int r = site_row[o][k];
      int ls;
      if (r >= 0) {
        const double* v = out[j].data();
        const int* st = status[j].data();
        for (int j = 0; j < vpd; j++) {
          down[j] = v[j * n + r];
          up[j] = v[(vpd + j) * n + r];
        }
        ls = ehh::locus_result(stat, phased_, down.data(), up.data(),
                               st[r], st[n + r], NA, values_.data());
        sm.used++;
        sm.cores += core[o][k];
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
      if (xp) {
        row_ += '\t';
        append_double(row_, cd.freq(k, 0));
        row_ += '\t';
        append_double(row_, cd.freq(k, 1));
        f_std = 0;
      } else {
        f_std = cd.freq(k, static_cast<int>(o));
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

  for (size_t s = 0; s < opt_.stats.size(); s++) {
    std::string st = "statistic: " + stat_name(opt_.stats[s]);
    if (opt_.stats.size() > 1) {
      // (the others of the run)
      std::string others;
      for (size_t t = 0; t < opt_.stats.size(); t++) {
        if (t != s) others += (others.empty() ? "" : ", ") +
                              stat_name(opt_.stats[t]);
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
  if (opt_.is_xp()) {
    line("  population A: " + L_.pops[0].name + " (" +
              std::to_string(L_.pops[0].rows.size()) + " samples)");
    line("  population B: " + L_.pops[1].name + " (" +
              std::to_string(L_.pops[1].rows.size()) + " samples)");
  } else {
    for (const Population& p : L_.pops) {
      line("  population " + (p.name.empty() ? "(all samples)" : p.name) +
                ": " + std::to_string(p.rows.size()) + " samples");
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
  for (size_t s = 0; s < opt_.stats.size(); s++) {
    if (!Options::uses_map(opt_.stats[s])) {
      logs_[s].line("  distances: one unit per locus (" +
                    stat_name(opt_.stats[s]) + ")");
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
      params_.clear();
      for (Stat st : opt_.stats) {
        params_.push_back(ehh::scan_params(st, phased_, opt_.scan_options(st)));
      }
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
    std::vector<size_t> before(n_pop_);
    for (size_t o = 0; o < n_pop_; o++) {
      before[o] = summary_[o].status[ehh::LS_OK];
    }
    scan_chromosome(cd);
    double secs = std::chrono::duration<double>(
                    std::chrono::steady_clock::now() - tc).count();
    std::string msg = "chromosome " + cd.name + ": " +
                      std::to_string(cd.n_sites()) + " biallelic SNPs, " +
                      std::to_string(cd.ncol) + " used; scored:";
    if (opt_.stats.size() > 1) msg += " (" + stat_name(opt_.stat) + ")";
    for (size_t o = 0; o < n_pop_; o++) {
      if (!out_names_[o].empty()) msg += " " + out_names_[o];
      msg += " " + std::to_string(summary_[o].status[ehh::LS_OK] - before[o]);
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
  for (size_t s = 0; s < opt_.stats.size(); s++) {
    const Stat st = opt_.stats[s];
    Log& lg = logs_[s];
    if (!opt_.is_xp()) {
      lg.line("  maf: " + format_double(opt_.maf));
      lg.line("  keep-low-freq: " + yes_no(opt_.keep_low_freq));
    }
    if (st != Stat::NSL) {
      lg.line("  cutoff: " + format_double(opt_.cutoff));
    }
    // (in loci for the statistics without distances, nSL and XP-nSL)
    const bool bp = Options::uses_map(st);
    lg.line("  max-extend: " +
            format_double(bp ? opt_.max_extend : opt_.max_extend_nsl) +
            (bp ? " bp" : " loci"));
    lg.line("  gap-scale: " + format_double(opt_.gap_scale));
    lg.line("  max-gap: " + format_double(opt_.max_gap));
    lg.line("  trunc-ok: " + yes_no(opt_.trunc_ok));
    if (st != Stat::IHH12) lg.line("  alt: " + yes_no(opt_.alt));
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
          ehh::standardised_in_bins(opt_.stats[o / n_pop_]);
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
    const size_t o = w % n_pop_;
    Log& lg = logs_[w / n_pop_];
    const OutputSummary& sm = summary_[w];
    std::string pop = out_names_[o].empty() ? "" : out_names_[o] + ": ";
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
  // one log per statistic, <out>.<statistic>.log
  std::vector<Log> logs(opt.stats.size());
  std::vector<std::string> log_paths;
  for (const std::string& c : opt.commands) {
    log_paths.push_back(opt.out + "." + c + ".log");
  }
  try {
    Analysis a(opt, logs);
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
