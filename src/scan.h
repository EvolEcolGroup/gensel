// The analysis: read the input one chromosome at a time, scan it with the
// tidygensel core, and write the results and the log.
#ifndef GENSEL_SCAN_H
#define GENSEL_SCAN_H

#include "options.h"

namespace gensel {

// run the analysis described by the options (throws an Error on failure)
void run_analysis(const Options& opt);

} // namespace gensel

#endif
