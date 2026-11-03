// Streaming reader of VCF files (plain or gzipped/bgzipped).
//
// The parsing of records and genotypes is adapted from the fast VCF parser of
// tidypopgen (src/vcf_parser_fast.cpp, https://github.com/EvolEcolGroup/
// tidypopgen, GPL-3, by the same research group). Unlike tidypopgen, it does
// not write a backing file: each record is decoded straight into a column of
// bytes in memory, for the selected samples only.
#ifndef GENSEL_VCF_H
#define GENSEL_VCF_H

#include <cstddef>
#include <string>
#include <string_view>
#include <vector>

#include <zlib.h>

namespace gensel {

// Byte encoding of a diploid genotype (as in tidygensel): bytes 0 to 3 are
// also the dosages of unphased data (with 3 = missing).
enum GenotypeByte : unsigned char {
  G_00 = 0,      // 0|0 or 0/0
  G_01 = 1,      // 0|1, or the unphased heterozygote 0/1 (= 1/0)
  G_11 = 2,      // 1|1 or 1/1
  G_MISSING = 3, // any missing allele
  G_10 = 4       // 1|0
};

// Reads lines from a plain or gzipped file (zlib reads both).
class LineReader {
 public:
  // buffer_size: size of the blocks read from the file (small values are
  // only useful to test lines that span several blocks)
  explicit LineReader(const std::string& path, size_t buffer_size = 1 << 22);
  ~LineReader();
  LineReader(const LineReader&) = delete;
  LineReader& operator=(const LineReader&) = delete;
  // the next line, without its end of line ("\n" or "\r\n"), NUL-terminated
  // and valid until the next call; false at the end of the file
  bool next(const char*& line, size_t& len);
  size_t line_number() const { return lineno_; }
  const std::string& path() const { return path_; }

 private:
  bool fill();
  std::string path_;
  gzFile f_ = nullptr;
  std::vector<char> buf_;
  size_t start_ = 0, end_ = 0;
  bool eof_ = false;
  std::string carry_;
  size_t lineno_ = 0;
};

// The result of decoding the genotypes of a record.
struct DecodeInfo {
  size_t n_unphased = 0;      // non-missing genotypes with a '/' separator
  size_t first_unphased = 0;  // sample index of the first of them
};

// A VCF file: its header (sample names), then one record at a time.
class VcfFile {
 public:
  explicit VcfFile(const std::string& path, size_t buffer_size = 1 << 22);
  const std::vector<std::string>& samples() const { return samples_; }
  const std::string& path() const { return reader_.path(); }

  // read the next record; false at the end of the file
  bool next_record();

  // fields of the current record
  std::string_view chrom() const { return chrom_; }
  long long pos() const { return pos_; }
  std::string_view id() const { return id_; }
  std::string_view ref() const { return ref_; }
  std::string_view alt() const { return alt_; }
  // a biallelic SNP: REF a single base, ALT a single base or "."
  // (monomorphic site)
  bool is_biallelic_snp() const;
  // "file, line n (chr:pos)", for messages
  std::string where() const;

  // decode the genotypes of the current record into col: the genotype of
  // sample i is written to col[row_of_sample[i]] if row_of_sample[i] >= 0
  // (other samples are skipped). Throws an Error if a genotype is not
  // diploid, or has an allele other than 0, 1 (or 0 only when ALT is ".")
  // or ".".
  DecodeInfo decode(const std::vector<int>& row_of_sample,
                    unsigned char* col) const;

 private:
  [[noreturn]] void fail(const std::string& msg) const;
  LineReader reader_;
  std::vector<std::string> samples_;
  // current record
  const char* line_ = nullptr;
  size_t len_ = 0;
  std::string_view chrom_, id_, ref_, alt_, format_;
  long long pos_ = 0;
  const char* genotypes_ = nullptr; // start of the first sample field
};

// counts of the alleles in a column of genotype bytes, for each group of
// rows (row_group[r] in 0..n_groups-1, or -1 to ignore the row)
struct AlleleCounts {
  std::vector<double> n_alt, n_valid, n_missing; // one per group
};
void count_alleles(const unsigned char* col, const std::vector<int>& row_group,
                   int n_groups, AlleleCounts& out);

} // namespace gensel

#endif
