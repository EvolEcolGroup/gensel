// Reads the VCF file(s) one chromosome at a time into an in-memory genotype
// matrix (column-major bytes, one column per locus, one row per analysed
// sample, with tidygensel's encoding), applying the filters on sites and
// keeping only the loci that will be used.
#ifndef GENSEL_READER_H
#define GENSEL_READER_H

#include <set>
#include <string>
#include <string_view>
#include <vector>

#include "genetic_map.h"
#include "options.h"
#include "samples.h"
#include "util.h"
#include "vcf.h"

namespace gensel {

// The sites of one chromosome: all the biallelic SNPs kept by the filters,
// with the allele counts of each population; the genotypes are stored only
// for the sites used by at least one population.
struct ChromData {
  std::string name;
  int n_groups = 0;
  size_t nrow = 0;
  // sites, in order
  std::vector<long long> pos;
  std::vector<size_t> id_end; // site k's id is ids[id_end[k-1], id_end[k])
  std::string ids;
  std::vector<double> n_alt, n_valid;   // [k * n_groups + g]
  std::vector<unsigned char> retained;  // [k * n_groups + g]: used by group g
  std::vector<int> col;                 // column in geno, or -1
  // stored loci
  ByteBuffer geno;                      // nrow x ncol, column-major
  size_t ncol = 0;
  std::vector<double> gpos;             // genetic position of each column

  size_t n_sites() const { return pos.size(); }
  std::string_view id(size_t k) const {
    size_t b = (k == 0) ? 0 : id_end[k - 1];
    return std::string_view(ids).substr(b, id_end[k] - b);
  }
  double freq(size_t k, int g) const {
    size_t i = k * n_groups + g;
    return n_alt[i] / n_valid[i]; // NaN if no valid genotype
  }
  // minor allele frequency, from the allele counts (so that frequencies
  // equal to maf are compared exactly, as in tidygensel)
  double maf(size_t k, int g) const {
    size_t i = k * n_groups + g;
    return minor_allele_freq(n_alt[i], n_valid[i]);
  }
  static double minor_allele_freq(double n_alt, double n_valid) {
    double m = (n_alt < n_valid - n_alt) ? n_alt : n_valid - n_alt;
    return m / n_valid; // NaN if no valid genotype
  }
  void clear();
};

struct ReadStats {
  size_t records = 0;     // VCF records read
  size_t not_snp = 0;     // skipped: not biallelic SNPs
  size_t missing = 0;     // skipped: missing genotypes (--skip-missing-sites)
  size_t duplicates = 0;  // skipped: duplicated positions (--skip-duplicates)
  size_t sites = 0;       // biallelic SNPs kept
  size_t stored = 0;      // sites whose genotypes are used
  size_t chromosomes = 0;
};

class InputReader {
 public:
  // ref and map may be null
  InputReader(const Options& opt, const SampleLayout& layout, VcfFile& vcf,
              VcfFile* ref, const GeneticMap* map);
  // read the next chromosome into cd; false at the end of the input
  bool next_chromosome(ChromData& cd);
  // once the phasing of the data is decided (after the first chromosome):
  // with phased statistics, an unphased genotype is an error
  void set_phased(bool phased) { mode_ = phased ? 1 : 2; }
  bool unphased_seen() const { return unphased_seen_; }
  const std::string& unphased_where() const { return unphased_where_; }
  const ReadStats& stats() const { return stats_; }

 private:
  bool advance();
  bool current_is_snp();
  void decode_current();
  void commit(ChromData& cd);
  void finish_chromosome(ChromData& cd);
  void on_unphased(const VcfFile& f, size_t sample);

  const Options& opt_;
  const SampleLayout& L_;
  VcfFile& vcf_;
  VcfFile* ref_;
  const GeneticMap* map_;
  ReadStats stats_;
  bool have_record_ = false; // the current record is not processed yet
  bool done_ = false;
  std::set<std::string> finished_;
  // the last site read, committed when the next site has another position
  struct Pending {
    bool valid = false;
    bool dropped = false;
    long long pos = 0;
    std::string id;
    std::vector<unsigned char> col;
  } pending_;
  AlleleCounts counts_;
  // phasing: 0 undecided, 1 phased (unphased genotypes are an error),
  // 2 unphased
  int mode_ = 0;
  bool unphased_seen_ = false;
  std::string unphased_where_;
};

} // namespace gensel

#endif
