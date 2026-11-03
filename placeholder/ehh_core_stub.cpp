// PLACEHOLDER implementation of the tidygensel core, used only with
// -DGENSEL_PLACEHOLDER_CORE=ON: it lets gensel be built and unit-tested
// before external/tidygensel/src/ehh_core.cpp exists. Scans fail at run time.
#include "ehh_core.h"

#include <stdexcept>

namespace ehh {

int values_per_direction(const ScanParams& p) {
  if (p.xp) return 2;
  if (p.stat == 2) return 1;
  return p.phased ? 2 : 4;
}

int validate_tasks(const GenotypeMatrix&, const std::vector<ScanTask>&,
                   const ScanParams&, std::string*, int*) {
  return VAL_OK;
}

int run_scan(const GenotypeMatrix&, std::vector<ScanTask>&, const ScanParams&,
             const ByteCode&, int) {
  throw std::runtime_error(
    "gensel was built with the placeholder core (GENSEL_PLACEHOLDER_CORE=ON): "
    "rebuild it with the tidygensel core to run scans");
}

} // namespace ehh
