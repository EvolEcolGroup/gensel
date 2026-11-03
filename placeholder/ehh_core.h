// PLACEHOLDER for src/ehh_core.h of tidygensel (branch `standalone`).
//
// This is a copy of the interface that the pure C++ core of tidygensel will
// provide. It is only used when gensel is configured with
// -DGENSEL_PLACEHOLDER_CORE=ON (together with ehh_core_stub.cpp, whose scans
// fail at run time), so that the rest of gensel can be built and unit-tested
// before the core is available. The real header is
// external/tidygensel/src/ehh_core.h.
#ifndef EHH_CORE_H
#define EHH_CORE_H

#include <cstddef>
#include <vector>

namespace ehh {

enum ScanStatus { ST_NOT_CORE = 0, ST_OK = 1, ST_EDGE = 2, ST_GAP = 3, ST_HETS = 4 };

struct ScanParams {
  int stat;          // 0 = iHS / XP-EHH, 1 = nSL / XP-nSL, 2 = iHH12
  bool phased;       // phased haplotypes, or unphased multilocus genotypes
  double cutoff, max_extend, gap_scale, max_gap;
  bool trunc_ok, alt;
  double maf;        // used for the "too many hets" rule of unphased data
  bool xp;           // cross-population statistic
  int min_chunk = 2000; // minimum loci per parallel chunk of a sweep
};

struct ScanTask {
  std::vector<size_t> rows;   // 0-based rows (individuals) of the genotype matrix
  std::vector<int> pop;       // XP only: population (0 or 1) of each row
  std::vector<size_t> cols;   // 0-based columns (loci) of one chromosome, in order
  std::vector<double> pos;    // physical position of each locus
  std::vector<double> gpos;   // genetic position (or physical, or index for nSL)
  std::vector<int> is_core;   // whether each locus is a core
  double* out;                // n_loci x (2 * values_per_direction) column-major,
                              // preallocated by the caller (filled with NaN)
  int* status;                // n_loci x 2 column-major (downstream, upstream),
                              // preallocated by the caller (filled with 0)
  int error = 0;              // set to 1 if a missing genotype is met
};

struct GenotypeMatrix {       // column-major bytes, one column per locus
  const unsigned char* base; size_t nrow; size_t ncol;
};

struct ByteCode {             // decoding of each byte value
  int hap1[256], hap2[256];   // phased: allele (0/1) of haplotypes 1 and 2, -1 if missing/invalid
  int dosage[256];            // unphased: dosage (0/1/2), -1 if missing/invalid
};

int values_per_direction(const ScanParams& p); // 2 (XP), 1 (iHH12), 2 (phased), 4 (unphased)

// runs all tasks (two sweeps each, in parallel); returns 0 if fine, or the
// 1-based index of the first task where a missing genotype was found
int run_scan(const GenotypeMatrix& g, std::vector<ScanTask>& tasks,
             const ScanParams& p, const ByteCode& code, int n_cores);

} // namespace ehh

#endif
