// From the integrals computed by the tidygensel core to scores, statuses and
// standardised scores, as in tidygensel's R code (R/scan_single.R,
// R/scan_xp.R, R/scan_ihh12.R, R/standardise.R and R/utils.R).
#ifndef GENSEL_SCORES_H
#define GENSEL_SCORES_H

#include <string>
#include <vector>

#include "options.h"

namespace gensel {

// status of a locus (as tidygensel's `status` column)
enum LocusStatus {
  LS_NOT_CORE = 0,
  LS_OK = 1,
  LS_EDGE = 2,
  LS_GAP = 3,
  LS_HETS = 4,
  LS_ZERO_IHH = 5
};
const char* status_label(int status);
constexpr int n_status_labels = 6;

// combine the status of the two directions (kernel codes) into the status of
// the locus: the first reason to skip (downstream first, as in selscan), or
// "zero_ihh" if the locus was scanned but its values give no score
int combine_status(int down, int up, bool ok_values);

// The result of a locus: the values of the output columns between the
// frequencies and the standardised score (integrals, log ratios and
// unstandardised score), the score to standardise, and the status.
struct LocusResult {
  std::vector<double> values;
  double score;
  int status;
};

// Names of the output columns of a statistic. The columns are: chromosome,
// name, position, the frequency column(s), value_columns(), the
// standardised score, status.
std::vector<std::string> freq_columns(Stat stat);
std::vector<std::string> value_columns(Stat stat, bool phased);
std::string std_column(Stat stat);

// Compute the result of a locus from the values of the core in each
// direction (down[k], up[k], k < values per direction) and the kernel status
// of each direction.
void locus_result(Stat stat, bool phased, const double* down, const double* up,
                  int st_down, int st_up, LocusResult& res);
// the result of a locus that is not scanned (status "not_core")
void not_core_result(Stat stat, bool phased, LocusResult& res);

// Standardise scores within allele frequency bins, as tidygensel's
// standardise_by_freq(): [0, 1) is split into n_bins bins of equal width
// (bin b holds frequencies below b / n_bins, computed as in selscan), and
// scores are centred and scaled (sample standard deviation) within each
// bin. Scores that are NaN or infinite, frequencies that are NaN or 1, bins
// with fewer than min_n scores and bins whose scores are all equal give
// NaN. With freq == nullptr (or n_bins == 1) the standardisation is
// genome-wide.
std::vector<double> standardise_by_freq(const std::vector<double>& score,
                                        const std::vector<double>* freq,
                                        int n_bins, int min_n);

} // namespace gensel

#endif
