// Reads the VCF file(s) one chromosome at a time into an in-memory genotype
// matrix (one column per locus, one row per analysed sample, two bits per
// genotype: see pack_column() in vcf.h), applying the filters on sites and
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
  // stored loci: the genotypes of column c are the packed column (vcf.h,
  // pack_column()) of words_per_col 64-bit words at geno_col(c); if any is
  // missing, missing_index[c] is the index k of its missing mask, the
  // mask_words(nrow) words at missing.data() + k * mask_words(nrow), and
  // -1 otherwise (dev_notes/packed_genotypes.md)
  ByteBuffer geno;                      // ncol packed columns
  size_t words_per_col = 0;             // packed_words(nrow)
  std::vector<long long> missing_index; // one per column
  std::vector<uint64_t> missing;        // the missing masks
  size_t ncol = 0;
  std::vector<double> gpos;             // genetic position of each column

  const uint64_t* geno_col(size_t c) const {
    return reinterpret_cast<const uint64_t*>(geno.data()) + c * words_per_col;
  }
  // the missing mask of column c, or null if none of its genotypes is missing
  const uint64_t* missing_mask_col(size_t c) const {
    const long long k = missing_index[c];
    return k < 0 ? nullptr
                 : missing.data() + static_cast<size_t>(k) * mask_words(nrow);
  }
  // the genotype byte (GenotypeByte) of row r at column c
  unsigned char genotype(size_t c, size_t r) const {
    // the byte of each pair of bits (first allele in the lower bit)
    static constexpr unsigned char byte_of[4] = {G_00, G_10, G_01, G_11};
    const uint64_t* m = missing_mask_col(c);
    if (m != nullptr && ((m[r / 64] >> (r % 64)) & 1)) return G_MISSING;
    return byte_of[(geno_col(c)[r / 32] >> (2 * (r % 32))) & 3];
  }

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
                   const uint64_t* packed, const uint64_t* mask);
  void commit_pending(ChromData& cd);
  void save_pending(size_t k, int n_groups);
  // the genotypes of the sites a batch stores are copied into the chromosome
  // after the batch is committed, in parallel (while defer_copies_): where
  // each packed column goes in cd.geno (in bytes), and where it is in
  // batch_packed_
  bool defer_copies_ = false;
  std::vector<std::pair<size_t, const uint64_t*>> copies_;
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
    std::vector<uint64_t> packed; // its packed column (if stored)
    bool has_mask = false;        // whether it has a missing genotype
    std::vector<uint64_t> mask;   // and then its missing mask
  } pending_;

  // reusable scratch buffers for parallel batch decoding
  std::vector<BatchItem> batch_;
  std::vector<DecodeInfo> batch_info_a_, batch_info_b_;
  std::vector<unsigned char> batch_err_src_; // 0 = ok, 1 = vcf, 2 = ref
  std::vector<std::string> batch_err_;
  std::vector<double> batch_n_alt_, batch_n_valid_, batch_n_missing_;
  std::vector<unsigned char> batch_retained_, batch_core_, batch_stored_;
  // the genotype bytes of each item (nrow each), and, for the items stored,
  // their packed column (packed_words(nrow) each) and, if they have a
  // missing genotype (batch_has_mask_), their missing mask (mask_words(nrow)
  // each)
  std::vector<unsigned char> batch_cols_;
  std::vector<uint64_t> batch_packed_, batch_mask_;
  std::vector<unsigned char> batch_has_mask_;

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
