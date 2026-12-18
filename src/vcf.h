// Streaming reader of VCF files (plain, gzipped, or bgzipped with parallel
// BGZF block decompression).
//
// The line reader (including parallel BGZF decompression) and the parsing of
// records and genotypes are adapted from tidypopgen (src/line_reader.h and
// src/vcf_parser_fast.cpp, https://github.com/EvolEcolGroup/tidypopgen,
// GPL-3, by the same research group). Unlike tidypopgen, it does not write a
// backing file: each record is decoded straight into a column of bytes in
// memory, for the selected samples only.
#ifndef GENSEL_VCF_H
#define GENSEL_VCF_H

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <string>
#include <string_view>
#include <vector>

#include <zlib.h>

// (libdeflate's decompressor, when gensel is built with libdeflate)
struct libdeflate_decompressor;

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

// Reads lines from a plain, gzipped, or bgzipped file. BGZF files are read a
// batch of independent 64 KB blocks at a time and decompressed in parallel
// with OpenMP, straight from a memory map of the file where possible (else
// read with fread()); plain files use fread(); other gzipped files use
// gzread().
class LineReader {
 public:
  // buffer_size: target chunk size in bytes (small values are useful to test
  // lines that span several blocks); n_threads: threads for parallel BGZF
  // decompression; use_map: map a BGZF file into memory, if it can be (false
  // reads it with fread(), as when it can not: for the tests)
  explicit LineReader(const std::string& path, size_t buffer_size = 1 << 23,
                      int n_threads = 1, bool use_map = true);
  ~LineReader();
  LineReader(const LineReader&) = delete;
  LineReader& operator=(const LineReader&) = delete;

  // the next line, without its end of line ("\n" or "\r\n"), NUL-terminated
  // and valid until the next chunk is read; false at the end of the file
  bool next(const char*& line, size_t& len);

  // chunk-level access: lines popped via next_buffered() remain valid until
  // ensure_buffered() triggers a refill (when buffered() == 0).
  size_t buffered() const { return chunk_starts_.size() - chunk_idx_; }
  bool ensure_buffered();
  bool next_buffered(const char*& line, size_t& len, size_t& lineno);
  // put back the last line returned from the current chunk
  void unget();
  // the current chunk: a number that changes at each refill, its lines (the
  // i-th line, with its line number), and the index of the next line
  size_t chunk_id() const { return chunk_id_; }
  size_t chunk_size() const { return chunk_starts_.size(); }
  size_t chunk_index() const { return chunk_idx_; }
  void chunk_line(size_t i, const char*& line, size_t& len,
                  size_t& lineno) const {
    line = chunk_starts_[i];
    len = chunk_lens_[i];
    lineno = chunk_first_lineno_ + i;
  }

  size_t line_number() const { return lineno_; }
  const std::string& path() const { return path_; }
  bool is_bgzf() const { return is_bgzf_; }
  // read chunks of at least n bytes from now on (e.g. enough for several
  // records, whatever their length)
  void set_min_chunk_bytes(size_t n);

 private:
  bool refill_chunk();
  // the next BGZF block, as block i of the batch (false at the end of the
  // file)
  bool read_bgzf_block(size_t i);
  size_t read_bgzf(size_t n_data, size_t min_bytes);
  size_t read_bytes(char* dest, size_t n);

  std::string path_;
  std::FILE* fp_ = nullptr;
  gzFile gz_ = nullptr;
  bool is_bgzf_ = false;
  int n_threads_ = 1;
  size_t chunk_bytes_ = 0;
  std::vector<char> buffer_;
  size_t carry_start_ = 0;
  size_t n_carry_ = 0;
  bool at_eof_ = false;
  // current chunk of NUL-terminated lines inside buffer_
  std::vector<const char*> chunk_starts_;
  std::vector<size_t> chunk_lens_;
  size_t chunk_idx_ = 0;
  size_t chunk_id_ = 0;
  size_t chunk_first_lineno_ = 1;
  size_t lineno_ = 0;
  // a BGZF file mapped into memory (nullptr if it is read with fread()),
  // its size, and the offset of the next block
  const unsigned char* map_ = nullptr;
  size_t map_size_ = 0;
  size_t map_pos_ = 0;
  // the bytes of the map whose pages were released (MADV_DONTNEED)
  size_t map_released_ = 0;
  // BGZF blocks of the current batch (compressed): where each is (in the
  // map, or in blocks_ if it was read with fread() or copied, followed by
  // kBlockPad more bytes in both cases), its size, and the offsets of the
  // uncompressed blocks
  std::vector<std::vector<unsigned char>> blocks_;
  std::vector<const unsigned char*> block_ptr_;
  std::vector<size_t> block_len_;
  std::vector<size_t> block_offset_;
  // one libdeflate decompressor per thread (allocated when first needed;
  // unused without libdeflate)
  std::vector<libdeflate_decompressor*> decompressors_;
  // the offsets of the newlines in each block of the current batch, found by
  // the threads that decompress the blocks (while the data are in their
  // cache), and the positions in buffer_ of the newlines of the BGZF data
  // read since the start of the current chunk (so that refill_chunk() need
  // not search the whole chunk again, on a single thread)
  std::vector<std::vector<uint16_t>> block_nl_;
  std::vector<size_t> nl_pos_;
};

// The result of decoding the genotypes of a record.
struct DecodeInfo {
  size_t n_unphased = 0;      // non-missing genotypes with a '/' separator
  size_t first_unphased = 0;  // sample index of the first of them
};

// A parsed VCF record (non-owning views into LineReader's current chunk).
struct VcfRecord {
  const char* line = nullptr;
  size_t len = 0;
  size_t lineno = 0;
  std::string_view chrom, id, ref, alt, format;
  long long pos = 0;
  const char* genotypes = nullptr; // start of the first sample field
  // a biallelic SNP: REF a single base, ALT a single base or "."
  // (monomorphic site)
  bool is_biallelic_snp() const;
};

// A VCF file: its header (sample names), then records one at a time or in
// buffered chunks for parallel decoding.
class VcfFile {
 public:
  explicit VcfFile(const std::string& path, size_t buffer_size = 1 << 23,
                   int n_threads = 1);
  const std::vector<std::string>& samples() const { return samples_; }
  const std::string& path() const { return reader_.path(); }
  bool is_bgzf() const { return reader_.is_bgzf(); }

  // read the next record; false at the end of the file
  bool next_record();

  // Chunk-buffered record access (for batch parallel decoding):
  // Ensure at least one non-empty, non-comment line is buffered (may refill
  // the internal buffer, invalidating previous VcfRecord pointers). Returns
  // false at end of file.
  bool ensure_record();
  // Read the next record from the already-buffered chunk without refilling.
  // Returns false if no non-empty, non-comment lines remain in the current
  // buffer (or if err_msg is non-empty on a malformed record).
  bool next_buffered_record(VcfRecord& rec, std::string& err_msg);
  // Put back the last line popped by next_buffered_record() into the current
  // buffer (e.g. at a chromosome boundary).
  void unget_buffered() { reader_.unget(); }

  // fields of the current record (populated by next_record())
  std::string_view chrom() const { return cur_.chrom; }
  long long pos() const { return cur_.pos; }
  std::string_view id() const { return cur_.id; }
  std::string_view ref() const { return cur_.ref; }
  std::string_view alt() const { return cur_.alt; }
  bool is_biallelic_snp() const { return cur_.is_biallelic_snp(); }
  // "file, line n (chr:pos)", for messages
  std::string where() const { return where(cur_); }
  std::string where(const VcfRecord& rec) const;

  // decode the genotypes of the current record into col: the genotype of
  // sample i is written to col[row_of_sample[i]] if row_of_sample[i] >= 0
  // (other samples are skipped). Throws an Error if a genotype is not
  // diploid, or has an allele other than 0, 1 (or 0 only when ALT is ".")
  // or ".".
  DecodeInfo decode(const std::vector<int>& row_of_sample,
                    unsigned char* col) const;

  // Thread-safe genotype decoder for a parsed VcfRecord (does not throw;
  // returns false and fills err_msg on error). first_row is
  // consecutive_rows(row_of_sample), computed once by the caller.
  bool decode_record(const VcfRecord& rec,
                     const std::vector<int>& row_of_sample, int first_row,
                     unsigned char* col,
                     DecodeInfo& info,
                     std::string& err_msg) const;

 private:
  bool parse_record(const char* line, size_t len, size_t lineno,
                    VcfRecord& rec, std::string& err_msg) const;
  // parse the records of the current chunk in parallel (with more than one
  // thread), for next_buffered_record()
  void parse_chunk();
  LineReader reader_;
  int n_threads_ = 1;
  // the records of the chunk parse_chunk() parsed (chunk_id() of the
  // reader), one per line, and whether each line is a record parsed
  // without error (1), or not (0: an error, an empty or a header line)
  size_t parsed_chunk_ = static_cast<size_t>(-1);
  std::vector<VcfRecord> parsed_;
  std::vector<unsigned char> parsed_ok_;
  std::vector<std::string> samples_;
  VcfRecord cur_;
};

// the row of sample 0 if the samples go to consecutive rows
// (row_of_sample[i] == row_of_sample[0] + i >= 0 for all i), or -1
int consecutive_rows(const std::vector<int>& row_of_sample);

// counts of the alleles in a column of genotype bytes, for each group of
// rows (row_group[r] in 0..n_groups-1, or -1 to ignore the row)
struct AlleleCounts {
  std::vector<double> n_alt, n_valid, n_missing; // one per group
};
// the runs of consecutive rows of the same group (group_runs(), computed
// once), for count_alleles()
struct GroupRun {
  size_t begin, end;
  int group;
};
std::vector<GroupRun> group_runs(const std::vector<int>& row_group);
void count_alleles(const unsigned char* col, const std::vector<GroupRun>& runs,
                   int n_groups, AlleleCounts& out);
void count_alleles(const unsigned char* col, const std::vector<int>& row_group,
                   int n_groups, AlleleCounts& out);

// Packed genotypes (dev_notes/packed_genotypes.md): a column of nrow
// genotypes in packed_words(nrow) 64-bit words, two bits per row: bits 2r
// and 2r + 1 (bit b is bit b % 64 of word b / 64) are the first and the
// second allele of row r (0|1 and the unphased heterozygote: 0 then 1;
// 1|0: 1 then 0). A missing genotype has both bits 0, and bit r set in the
// missing mask of its column, mask_words(nrow) words. The bits beyond the
// last row are 0.
inline size_t packed_words(size_t nrow) { return (2 * nrow + 63) / 64; }
inline size_t mask_words(size_t nrow) { return (nrow + 63) / 64; }
// pack the column of genotype bytes col (GenotypeByte) into out
// (packed_words(nrow) words)
void pack_column(const unsigned char* col, size_t nrow, uint64_t* out);
// the missing mask of col into mask (mask_words(nrow) words); returns whether
// any genotype is missing
bool missing_mask(const unsigned char* col, size_t nrow, uint64_t* mask);
// the genotype bytes of a packed column (mask: its missing mask, or null if
// none is missing), the inverse of pack_column() and missing_mask()
void unpack_column(const uint64_t* packed, const uint64_t* mask, size_t nrow,
                   unsigned char* col);

} // namespace gensel

#endif
