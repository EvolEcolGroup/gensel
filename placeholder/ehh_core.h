/******************************************************************************/
// PLACEHOLDER COPY of src/ehh_core.h of tidygensel (branch `standalone`),
// used only when gensel is configured with -DGENSEL_PLACEHOLDER_CORE=ON,
// together with ehh_core_stub.cpp (whose scans fail at run time), so that
// the rest of gensel can be built and unit-tested without the core. The
// real header, which is the one normally compiled, is
// external/tidygensel/src/ehh_core.h; keep this copy in step with it.
/******************************************************************************/

/******************************************************************************/
// EHH-based scans (iHS, nSL, XP-EHH, XP-nSL, iHH12) with a positional
// Burrows-Wheeler transform (PBWT): public interface of the computational
// kernel.
//
// THIS HEADER AND ehh_core.cpp MUST STAY FREE OF R DEPENDENCIES.
// They use only the C++17 standard library and (optionally) OpenMP: no
// Rcpp, no R headers, no bigstatsr, no R NA constants. They are shared,
// unchanged, with the standalone command line program gensel, which reads
// VCF files and calls the same functions. All R specific code (conversion
// of R objects, allocation of the outputs, R errors) lives in the thin
// wrapper src/ehh_scan.cpp, which is compiled only as part of the R
// package. See src/README.md and dev/implementation.md.
//
// The algorithms are described in dev/implementation.md; the definitions of
// the statistics follow selscan v2.0 (see DECISIONS.md).
/******************************************************************************/

#ifndef EHH_CORE_H
#define EHH_CORE_H

#include <cstddef>
#include <string>
#include <vector>

namespace ehh {

// status of a core locus in one direction
enum ScanStatus {
  ST_NOT_CORE = 0,
  ST_OK = 1,
  ST_EDGE = 2, // reached the end of the chromosome before EHH decayed
  ST_GAP = 3,  // reached a gap larger than max_gap before EHH decayed
  ST_HETS = 4  // unphased only: too many heterozygotes at the core
};

// Parameters shared by all tasks of a scan
struct ScanParams {
  int stat;          // 0 = iHS / XP-EHH, 1 = nSL / XP-nSL, 2 = iHH12
  bool phased;       // phased haplotypes, or unphased multilocus genotypes
  double cutoff;     // EHH cutoff (selscan uses 0 for nSL)
  double max_extend; // in bp (stat 0, 2) or in loci (stat 1); <= 0 for none
  double gap_scale;  // in bp
  double max_gap;    // in bp
  bool trunc_ok;     // integrate up to the end of the chromosome
  bool alt;          // homozygosity as the sum of squared frequencies
  double maf;        // used for the "too many hets" rule of unphased data
  bool xp;           // cross-population statistic
  int min_chunk = 2000; // minimum loci per parallel chunk of a sweep
};

// One task: one chromosome for one population (or, for XP statistics, for a
// pair of populations)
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

// The genotypes: column-major bytes, one column per locus, one row per
// individual; the byte of individual i at locus j is base[nrow * j + i].
// The matrix is only read, and only at the rows and columns of the tasks.
struct GenotypeMatrix {
  const unsigned char* base;
  size_t nrow;
  size_t ncol;
};

// Decoding of each byte value. Bytes whose entry is -1 are missing (or
// invalid) and stop the scan with an error.
//
// hap1/hap2 are used for phased data (ScanParams::phased), dosage for
// unphased data; only the table that is used has to be filled. The encoding
// used by tidypopgen and tidygensel (see R/phased.R) is
//   byte 0 = 0|0, 1 = 0|1, 2 = 1|1, 3 = missing, 4 = 1|0,
// i.e. hap1 = {0, 0, 1, -1, 1, -1 ...}, hap2 = {0, 1, 1, -1, 0, -1 ...} and
// dosage = {0, 1, 2, -1, 1, -1 ...}, but any other byte encoding works, as
// long as the tables agree with the bytes of the matrix. Values outside
// 0..1 (haplotypes) or 0..2 (dosages) are treated as missing.
struct ByteCode {
  int hap1[256], hap2[256]; // phased: allele (0/1) of each haplotype
  int dosage[256];          // unphased: dosage (0/1/2)
};

// Number of values written per locus and per direction: 2 for XP (one per
// population), 1 for iHH12, 2 for phased and 4 for unphased iHS/nSL. The
// values of a task are out[(dir * values_per_direction + k) * n_loci + s]
// for locus s, direction dir (0 = downstream, 1 = upstream).
// Single population, phased: ihh of the derived and of the ancestral allele;
// unphased: ihh of the homozygous derived, homozygous ancestral,
// non derived and non ancestral genotypes; XP: ihh of population 0 and of
// population 1; iHH12: ihh12.
int values_per_direction(const ScanParams& p);

// Result of validate_tasks()
enum ValidationStatus {
  VAL_OK = 0,
  VAL_LENGTHS = 1,   // pos, gpos or is_core do not have one value per locus
  VAL_ROW_RANGE = 2, // a row index is outside the matrix
  VAL_COL_RANGE = 3, // a column index is outside the matrix
  VAL_POP = 4,       // XP: pop is not one value of 0 or 1 per row
  VAL_OUTPUT = 5     // out or status is null for a task with loci
};

// Check the tasks against the matrix and the parameters, without touching
// the genotypes. Returns VAL_OK, or one of the codes above for the first
// problem found; message (if not null) gets a description of it, and
// task_index (if not null) the 0-based index of the offending task.
int validate_tasks(const GenotypeMatrix& g, const std::vector<ScanTask>& tasks,
                   const ScanParams& p, std::string* message = nullptr,
                   int* task_index = nullptr);

// Run all the tasks (two sweeps each, in parallel with n_cores threads).
// Each task writes only into its own out and status arrays, which the
// caller allocates (values: NaN, status: 0, i.e. ST_NOT_CORE).
//
// Returns 0 if all went well, or the 1-based index of the first task where a
// missing genotype was found (the error of each task is also left in
// ScanTask::error). Throws std::invalid_argument if validate_tasks() fails
// (before any work is started); any other exception raised inside the
// parallel region (e.g. std::bad_alloc) is caught there and rethrown from
// here, once the region has finished.
int run_scan(const GenotypeMatrix& g, std::vector<ScanTask>& tasks,
             const ScanParams& p, const ByteCode& code, int n_cores);

} // namespace ehh

#endif // EHH_CORE_H
