// Standardised scores, as in tidygensel's R code (R/standardise.R).
#ifndef GENSEL_SCORES_H
#define GENSEL_SCORES_H

#include <string>
#include <vector>

#include "options.h"

namespace gensel {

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
