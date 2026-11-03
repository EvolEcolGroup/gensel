// Samples and populations: which samples of the VCF file(s) are analysed,
// their rows in the in-memory genotype matrix, and their population.
#ifndef GENSEL_SAMPLES_H
#define GENSEL_SAMPLES_H

#include <string>
#include <vector>

#include "options.h"

namespace gensel {

struct Population {
  std::string name;      // empty without --pops (all samples of the VCF)
  std::vector<int> rows; // rows of its samples in the genotype matrix
};

struct SampleLayout {
  // for each VCF file (--vcf, then --vcf-ref), the matrix row of each of
  // its samples, or -1 if it is not analysed
  std::vector<int> row_of_sample;
  std::vector<int> row_of_sample_ref;
  int nrow = 0;                // number of rows (analysed samples)
  std::vector<int> row_group;  // population (index in pops) of each row
  // the populations analysed: for XP statistics, exactly two (A, then B)
  std::vector<Population> pops;
  // for the log
  size_t n_vcf_samples = 0, n_vcf_ref_samples = 0;
  size_t n_not_in_pops = 0;    // samples of the VCF not listed in --pops
  size_t n_pops_absent = 0;    // samples of --pops absent from the VCF
  std::vector<std::string> absent_examples;
};

// build the layout from the options and the sample names of the VCF file(s)
// (ref_samples is null without --vcf-ref)
SampleLayout make_layout(const Options& opt,
                         const std::vector<std::string>& samples,
                         const std::vector<std::string>* ref_samples);

} // namespace gensel

#endif
