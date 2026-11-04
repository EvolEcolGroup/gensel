#include "scores.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace gensel {

static const double NA = std::numeric_limits<double>::quiet_NaN();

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
