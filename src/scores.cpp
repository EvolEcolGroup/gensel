#include "scores.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace gensel {

static const double NA = std::numeric_limits<double>::quiet_NaN();

const char* status_label(int status) {
  static const char* labels[n_status_labels] = {
    "not_core", "ok", "edge", "gap", "hets", "zero_ihh"};
  if (status < 0 || status >= n_status_labels) return "unknown";
  return labels[status];
}

// as .combine_status() in tidygensel's R/utils.R
int combine_status(int down, int up, bool ok_values) {
  if (down == 0 && up == 0) return LS_NOT_CORE;
  int reason = (down > 1) ? down : ((up > 1) ? up : 1);
  if (reason == LS_OK && !ok_values) return LS_ZERO_IHH;
  return reason;
}

std::vector<std::string> freq_columns(Stat stat) {
  if (stat == Stat::XPEHH || stat == Stat::XPNSL) return {"freq_a", "freq_b"};
  return {"freq"};
}

static const char* score_name(Stat stat) {
  switch (stat) {
  case Stat::IHS: return "ihs";
  case Stat::NSL: return "nsl";
  case Stat::IHH12: return "ihh12";
  case Stat::XPEHH: return "xpehh";
  case Stat::XPNSL: return "xpnsl";
  }
  return "";
}

std::vector<std::string> value_columns(Stat stat, bool phased) {
  std::string s = score_name(stat);
  switch (stat) {
  case Stat::IHS:
  case Stat::NSL: {
    std::string p = (stat == Stat::IHS) ? "ihh" : "sl";
    if (phased) return {p + "1", p + "0", s};
    return {p + "2", p + "0", p + "_not2", p + "_not0", "lr2", "lr0", s};
  }
  case Stat::XPEHH: return {"ihh_a", "ihh_b", s};
  case Stat::XPNSL: return {"sl_a", "sl_b", s};
  case Stat::IHH12: return {s};
  }
  return {};
}

std::string std_column(Stat stat) { return std::string(score_name(stat)) + "_std"; }

void not_core_result(Stat stat, bool phased, LocusResult& res) {
  res.values.assign(value_columns(stat, phased).size(), NA);
  res.score = NA;
  res.status = LS_NOT_CORE;
}

void locus_result(Stat stat, bool phased, const double* down, const double* up,
                  int st_down, int st_up, LocusResult& res) {
  bool ok = (st_down == 1 && st_up == 1);
  res.values.clear();
  bool ok_values = true;
  if (stat == Stat::IHH12) {
    // R/scan_ihh12.R: the sum of the two directions, no zero check
    double v = ok ? down[0] + up[0] : NA;
    res.values.push_back(v);
    res.score = v;
  } else if (stat == Stat::XPEHH || stat == Stat::XPNSL) {
    // R/scan_xp.R: values per direction are (pop A, pop B)
    double a = ok ? down[0] + up[0] : NA;
    double b = ok ? down[1] + up[1] : NA;
    bool nonzero = ok && a > 0 && b > 0;
    res.score = nonzero ? std::log10(a / b) : NA;
    res.values = {a, b, res.score};
    ok_values = nonzero || !ok;
  } else if (phased) {
    // R/scan_single.R: values per direction are (allele 1, allele 0)
    double t1 = ok ? down[0] + up[0] : NA;
    double t0 = ok ? down[1] + up[1] : NA;
    bool nonzero = ok && t1 > 0 && t0 > 0;
    res.score = nonzero ? std::log10(t1 / t0) : NA;
    res.values = {t1, t0, res.score};
    ok_values = nonzero || !ok;
  } else {
    // unphased: hom. alt (2), hom. ref (0), not hom. alt, not hom. ref
    double t[4];
    for (int k = 0; k < 4; k++) t[k] = ok ? down[k] + up[k] : NA;
    bool nonzero = ok && t[0] > 0 && t[1] > 0 && t[2] > 0 && t[3] > 0;
    double lr2 = nonzero ? std::log10(t[0] / t[2]) : NA;
    double lr0 = nonzero ? std::log10(t[1] / t[3]) : NA;
    res.score = nonzero ? ((lr2 > lr0) ? lr2 : -lr0) : NA;
    res.values = {t[0], t[1], t[2], t[3], lr2, lr0, res.score};
    ok_values = nonzero || !ok;
  }
  res.status = combine_status(st_down, st_up, ok_values);
}

// as standardise_by_freq() in tidygensel's R/standardise.R
std::vector<double> standardise_by_freq(const std::vector<double>& score,
                                        const std::vector<double>* freq,
                                        int n_bins, int min_n) {
  size_t n = score.size();
  std::vector<double> out(n, NA);
  if (freq == nullptr) n_bins = 1;
  // bin b (0-based) is the number of thresholds (k + 1) * (1 / n_bins) at or
  // below the frequency (findInterval() in R); bin n_bins (frequency 1) is
  // not used
  std::vector<double> thresholds(n_bins);
  for (int k = 0; k < n_bins; k++) {
    thresholds[k] = static_cast<double>(k + 1) * (1.0 / n_bins);
  }
  std::vector<int> bin(n, -1);
  std::vector<long long> count(n_bins, 0);
  for (size_t i = 0; i < n; i++) {
    double f = (freq == nullptr) ? 0.0 : (*freq)[i];
    if (std::isnan(f) || !std::isfinite(score[i])) continue;
    int b = static_cast<int>(
      std::upper_bound(thresholds.begin(), thresholds.end(), f) -
      thresholds.begin());
    if (b >= n_bins) continue;
    bin[i] = b;
    count[b]++;
  }
  // only bins with at least min_n scores are standardised
  for (size_t i = 0; i < n; i++) {
    if (bin[i] >= 0 && count[bin[i]] < min_n) bin[i] = -1;
  }
  // two-pass mean and sample variance (sums in the order of the loci, as
  // rowsum() in R)
  std::vector<double> sum(n_bins, 0.0), ss(n_bins, 0.0);
  std::vector<double> mn(n_bins, std::numeric_limits<double>::infinity());
  std::vector<double> mx(n_bins, -std::numeric_limits<double>::infinity());
  for (size_t i = 0; i < n; i++) {
    int b = bin[i];
    if (b < 0) continue;
    sum[b] += score[i];
    mn[b] = std::min(mn[b], score[i]);
    mx[b] = std::max(mx[b], score[i]);
  }
  std::vector<double> mean(n_bins, NA);
  for (int b = 0; b < n_bins; b++) {
    if (count[b] >= min_n) mean[b] = sum[b] / static_cast<double>(count[b]);
  }
  for (size_t i = 0; i < n; i++) {
    int b = bin[i];
    if (b < 0) continue;
    double dev = score[i] - mean[b];
    ss[b] += dev * dev;
  }
  std::vector<double> sd(n_bins, NA);
  for (int b = 0; b < n_bins; b++) {
    if (count[b] >= min_n && mn[b] != mx[b]) {
      sd[b] = std::sqrt(ss[b] / static_cast<double>(count[b] - 1));
    }
  }
  for (size_t i = 0; i < n; i++) {
    int b = bin[i];
    if (b < 0) continue;
    out[i] = (score[i] - mean[b]) / sd[b];
  }
  return out;
}

} // namespace gensel
