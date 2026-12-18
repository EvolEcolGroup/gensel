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
// with the allele counts of each population and the roles of the site
// (ehh::locus_role(), in the slots of SampleLayout::n_roles: the role in
// each population, or, for XP statistics, the role of the site for the two
// populations together, stored for both, or, with both kinds of
// statistics, in a slot of its own); the genotypes are stored only for the
// sites used by at least one population.
struct ChromData {
  std::string name;
  int n_groups = 0;
  int n_roles = 0;
  size_t nrow = 0;
  // sites, in order
  std::vector<long long> pos;
  std::vector<size_t> id_end; // site k's id is ids[id_end[k-1], id_end[k])
  std::string ids;
  std::vector<double> n_alt, n_valid;   // [k * n_groups + g]
  std::vector<unsigned char> retained;  // [k * n_roles + r]: used by slot r
  std::vector<unsigned char> core;      // [k * n_roles + r]: a core of r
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
  struct BatchItem {
    VcfRecord rec_a;
    VcfRecord rec_b;
    bool dropped = false;
  };

  void process_batch_item(size_t k, int n_groups, AlleleCounts& tl_counts,
                          std::string& tl_err);
  void commit_site(ChromData& cd, long long pos, std::string_view id,
                   bool dropped, bool stored, const double* n_alt,
                   const double* n_valid, const double* n_missing,
                   const unsigned char* retained, const unsigned char* core,
                   const unsigned char* col);
  void commit_pending(ChromData& cd);
  void save_pending(size_t k, int n_groups);
  // the genotypes of the sites a batch stores are copied into the chromosome
  // after the batch is committed, in parallel (while defer_copies_): where
  // each column goes in cd.geno, and where it is in batch_cols_
  bool defer_copies_ = false;
  std::vector<std::pair<size_t, const unsigned char*>> copies_;
  void copy_columns(ChromData& cd);
  void finish_chromosome(ChromData& cd);
  void on_unphased(const VcfFile& f, const VcfRecord& rec, size_t sample);

  const Options& opt_;
  const SampleLayout& L_;
  VcfFile& vcf_;
  VcfFile* ref_;
  const GeneticMap* map_;
  ReadStats stats_;
  bool done_ = false;
  std::set<std::string> finished_;

  // the last distinct-position site of the previous batch, committed once the
  // next site has a strictly greater position (or the chromosome ends)
  struct Pending {
    bool valid = false;
    bool dropped = false;
    bool stored = false;
    long long pos = 0;
    std::string id;
    std::vector<double> n_alt, n_valid, n_missing;
    std::vector<unsigned char> retained, core;
    std::vector<unsigned char> col;
  } pending_;

  // reusable scratch buffers for parallel batch decoding
  std::vector<BatchItem> batch_;
  std::vector<DecodeInfo> batch_info_a_, batch_info_b_;
  std::vector<unsigned char> batch_err_src_; // 0 = ok, 1 = vcf, 2 = ref
  std::vector<std::string> batch_err_;
  std::vector<double> batch_n_alt_, batch_n_valid_, batch_n_missing_;
  std::vector<unsigned char> batch_retained_, batch_core_, batch_stored_;
  std::vector<unsigned char> batch_cols_;

  // the statistic whose roles are computed (ehh::locus_role(): the same for
  // all statistics of a kind), for each kind
  Stat single_stat_ = Stat::IHS, xp_stat_ = Stat::XPEHH;
  // the loci sets of the single-population runs (Options::loci_sets())
  std::vector<LociSet> sets_;
  // consecutive_rows() of the samples of each file, and the runs of rows of
  // each group (computed once)
  int first_row_a_ = -1, first_row_b_ = -1;
  std::vector<GroupRun> group_runs_;

  // phasing: 0 undecided, 1 phased (unphased genotypes are an error),
  // 2 unphased
  int mode_ = 0;
  bool unphased_seen_ = false;
  std::string unphased_where_;
};

} // namespace gensel

#endif
