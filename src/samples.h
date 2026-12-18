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
  // the populations analysed (the groups of rows): those of the
  // single-population statistics first (n_single), then those of the XP
  // pair that are not among them; only XP statistics: exactly two (A, then
  // B)
  std::vector<Population> pops;
  int n_single = 0;            // groups of the single-population statistics
  int xp_a = -1, xp_b = -1;    // groups of the XP pair (A, B), or -1
  // the roles of a site (ChromData::retained, core): one slot per group
  // (the single-population role, or, with only XP statistics, the role of
  // the pair in both), plus, with both kinds of statistics, a slot for the
  // role of the pair (xp_slot = pops.size())
  // With several loci sets (Options::loci_sets(): single-population runs
  // with different maf or keep-low-freq), the slots above are those of
  // the first set, and the slots of the other sets follow, one per
  // single-population group (single_slot()).
  int n_roles = 0;
  int xp_slot = -1;            // slot of the pair's role, or -1
  int n_sets = 0;              // loci sets of the single-population runs
  int set_base = 0;            // first slot of the second loci set
  // the group of each slot (-1: the XP pair, in its own slot)
  std::vector<int> slot_group;
  // the slot of group g (< n_single) for loci set k
  int single_slot(int k, int g) const {
    return k == 0 ? g : set_base + (k - 1) * n_single + g;
  }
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
