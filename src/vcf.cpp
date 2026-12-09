// Streaming VCF reader with parallel BGZF block decompression.
//
// The line reader (parallel BGZF block decompression + chunked line reading)
// and record/genotype parsing are adapted from tidypopgen (src/line_reader.h
// and src/vcf_parser_fast.cpp, https://github.com/EvolEcolGroup/tidypopgen,
// GPL-3, by the same research group). Here the genotypes are decoded into
// tidygensel's byte encoding (keeping the phase), for the selected samples
// only, and nothing is written to disk.
#include "vcf.h"

#include <algorithm>
#include <cstdint>
#include <cstring>

#include "util.h"

namespace gensel {

namespace {

// Check whether the first 18 bytes of a file/block are a BGZF header (as
// checked by htslib and tidypopgen): gzip member with FEXTRA and a 6-byte
// subfield "BC" holding the compressed block size.
inline bool is_bgzf_header(const unsigned char* h) {
  return (h[0] == 31) && (h[1] == 139) && (h[2] == 8) && ((h[3] & 4) != 0) &&
         (h[10] == 6) && (h[11] == 0) && (h[12] == 'B') && (h[13] == 'C') &&
         (h[14] == 2) && (h[15] == 0);
}

inline size_t read_le(const unsigned char* p, int n) {
  size_t x = 0;
  for (int i = n - 1; i >= 0; i--) {
    x = (x << 8) | static_cast<size_t>(p[i]);
  }
  return x;
}

inline bool is_base(char c) {
  switch (c) {
  case 'A': case 'C': case 'G': case 'T': case 'N':
  case 'a': case 'c': case 'g': case 't': case 'n':
    return true;
  default:
    return false;
  }
}

} // namespace

/******************************************************************************/
// LineReader

LineReader::LineReader(const std::string& path, size_t buffer_size,
                       int n_threads)
    : path_(path),
      n_threads_(n_threads > 0 ? n_threads : 1),
      chunk_bytes_(buffer_size > 0 ? buffer_size : 1),
      buffer_(chunk_bytes_) {
  fp_ = std::fopen(path.c_str(), "rb");
  if (fp_ == nullptr) {
    throw Error("cannot open file " + path);
  }
  unsigned char header[18];
  size_t n = std::fread(header, 1, sizeof(header), fp_);
  if (n == sizeof(header) && is_bgzf_header(header)) {
    is_bgzf_ = true;
    std::rewind(fp_);
  } else if (n >= 2 && header[0] == 31 && header[1] == 139) {
    std::fclose(fp_);
    fp_ = nullptr;
    gz_ = gzopen(path.c_str(), "rb");
    if (gz_ == nullptr) {
      throw Error("cannot open file " + path);
    }
    gzbuffer(gz_, 1 << 20);
  } else {
    std::rewind(fp_);
  }
}

LineReader::~LineReader() {
  if (gz_ != nullptr) gzclose(gz_);
  if (fp_ != nullptr) std::fclose(fp_);
}

bool LineReader::read_bgzf_block(std::vector<unsigned char>& block) {
  unsigned char header[18];
  size_t n_read = std::fread(header, 1, sizeof(header), fp_);
  if (n_read == 0) {
    if (std::ferror(fp_)) {
      throw Error("error reading " + path_);
    }
    return false;
  }
  if (n_read < sizeof(header) || !is_bgzf_header(header)) {
    throw Error("error reading " + path_ +
                ": not a valid BGZF file (as made by bgzip)");
  }
  size_t block_size = read_le(header + 16, 2) + 1;
  if (block_size < 26) {
    throw Error("error reading " + path_ +
                ": not a valid BGZF file (as made by bgzip)");
  }
  block.resize(block_size);
  std::memcpy(block.data(), header, sizeof(header));
  if (std::fread(block.data() + sizeof(header), 1,
                 block_size - sizeof(header), fp_) !=
      block_size - sizeof(header)) {
    throw Error("error reading " + path_ +
                ": unexpected end of file (truncated BGZF block?)");
  }
  return true;
}

size_t LineReader::read_bgzf(size_t n_data, size_t min_bytes) {
  size_t n_blocks = 0;
  size_t total = 0;
  block_offset_.assign(1, 0);
  while (total < min_bytes) {
    if (n_blocks == blocks_.size()) {
      blocks_.resize(n_blocks + 64);
    }
    if (!read_bgzf_block(blocks_[n_blocks])) {
      at_eof_ = true;
      break;
    }
    const std::vector<unsigned char>& block = blocks_[n_blocks];
    size_t block_output_size = read_le(&block[block.size() - 4], 4);
    if (block_output_size > 65536) {
      throw Error("error decompressing BGZF file " + path_ +
                  " (corrupted block?)");
    }
    total += block_output_size;
    block_offset_.push_back(total);
    n_blocks++;
  }
  if (n_blocks == 0) return 0;
  if (buffer_.size() < n_data + total) {
    buffer_.resize(n_data + total);
  }
  std::vector<char> block_ok(n_blocks, 1);
  char* out = (total > 0) ? (&buffer_[n_data]) : nullptr;

  auto inflate_one = [&](z_stream& zs, bool zs_ok, size_t i) {
    const std::vector<unsigned char>& block = blocks_[i];
    size_t out_size = block_offset_[i + 1] - block_offset_[i];
    Bytef* this_out =
      (out_size > 0) ? reinterpret_cast<Bytef*>(out + block_offset_[i]) : nullptr;
    if (out_size > 0) {
      if (!zs_ok || inflateReset(&zs) != Z_OK) {
        block_ok[i] = 0;
        return;
      }
      zs.next_in = const_cast<Bytef*>(block.data() + 18);
      zs.avail_in = static_cast<uInt>(block.size() - 26);
      zs.next_out = this_out;
      zs.avail_out = static_cast<uInt>(out_size);
      if (inflate(&zs, Z_FINISH) != Z_STREAM_END || zs.avail_out != 0) {
        block_ok[i] = 0;
        return;
      }
    }
    uLong crc =
      (out_size > 0) ? crc32(0L, this_out, static_cast<uInt>(out_size)) : 0;
    if (crc != read_le(&block[block.size() - 8], 4)) {
      block_ok[i] = 0;
    }
  };

#ifdef _OPENMP
  if (n_threads_ > 1 && n_blocks > 1) {
#pragma omp parallel num_threads(n_threads_)
    {
      z_stream zs;
      std::memset(&zs, 0, sizeof(zs));
      bool zs_ok = (inflateInit2(&zs, -15) == Z_OK);
#pragma omp for schedule(dynamic, 4)
      for (long i = 0; i < static_cast<long>(n_blocks); i++) {
        inflate_one(zs, zs_ok, static_cast<size_t>(i));
      }
      if (zs_ok) inflateEnd(&zs);
    }
  } else
#endif
  {
    z_stream zs;
    std::memset(&zs, 0, sizeof(zs));
    bool zs_ok = (inflateInit2(&zs, -15) == Z_OK);
    for (size_t i = 0; i < n_blocks; i++) {
      inflate_one(zs, zs_ok, i);
    }
    if (zs_ok) inflateEnd(&zs);
  }

  for (size_t i = 0; i < n_blocks; i++) {
    if (!block_ok[i]) {
      throw Error("error decompressing BGZF file " + path_ +
                  " (corrupted block?)");
    }
  }
  return total;
}

size_t LineReader::read_bytes(char* dest, size_t n) {
  if (gz_ != nullptr) {
    const size_t max_gz_read = static_cast<size_t>(1) << 30;
    size_t n_total = 0;
    while (n_total < n) {
      unsigned int n_request =
        static_cast<unsigned int>(std::min(n - n_total, max_gz_read));
      int n_read = gzread(gz_, dest + n_total, n_request);
      if (n_read < 0) {
        int err = Z_OK;
        const char* msg = gzerror(gz_, &err);
        throw Error("error reading " + path_ + ": " +
                    (err == Z_BUF_ERROR
                       ? "unexpected end of file (truncated?)"
                       : std::string(msg)));
      }
      n_total += static_cast<size_t>(n_read);
      if (static_cast<unsigned int>(n_read) < n_request) {
        int err = Z_OK;
        const char* msg = gzerror(gz_, &err);
        if (err != Z_OK && err != Z_STREAM_END) {
          throw Error("error reading " + path_ + ": " +
                      (err == Z_BUF_ERROR
                         ? "unexpected end of file (truncated?)"
                         : std::string(msg)));
        }
        break;
      }
    }
    return n_total;
  }
  size_t n_read = std::fread(dest, 1, n, fp_);
  if (n_read < n && std::ferror(fp_)) {
    throw Error("error reading " + path_);
  }
  return n_read;
}

bool LineReader::refill_chunk() {
  chunk_first_lineno_ += chunk_starts_.size();
  chunk_starts_.clear();
  chunk_lens_.clear();
  chunk_idx_ = 0;

  if (n_carry_ > 0) {
    std::memmove(buffer_.data(), buffer_.data() + carry_start_, n_carry_);
  }
  size_t n_data = n_carry_;
  n_carry_ = 0;
  carry_start_ = 0;

  size_t last_newline = 0;
  bool found_newline = false;
  while (true) {
    if (!at_eof_ && is_bgzf_) {
      size_t min_bytes = (n_data < chunk_bytes_) ? (chunk_bytes_ - n_data)
                                                 : (static_cast<size_t>(1) << 20);
      n_data += read_bgzf(n_data, min_bytes);
    } else if (!at_eof_ && n_data < buffer_.size()) {
      size_t n_read = read_bytes(buffer_.data() + n_data, buffer_.size() - n_data);
      if (n_read == 0) {
        at_eof_ = true;
      }
      n_data += n_read;
    }
    for (size_t i = n_data; i > 0; i--) {
      if (buffer_[i - 1] == '\n') {
        last_newline = i - 1;
        found_newline = true;
        break;
      }
    }
    if (found_newline || at_eof_) break;
    if (!is_bgzf_ && n_data == buffer_.size()) {
      buffer_.resize(buffer_.size() * 2);
    }
  }
  if (n_data == 0) return false;

  size_t chunk_end;
  if (at_eof_ && (!found_newline || last_newline + 1 < n_data)) {
    if (n_data == buffer_.size()) {
      buffer_.resize(buffer_.size() + 1);
    }
    buffer_[n_data] = '\n';
    chunk_end = n_data + 1;
  } else {
    chunk_end = last_newline + 1;
    carry_start_ = chunk_end;
    n_carry_ = n_data - chunk_end;
  }

  char* p = buffer_.data();
  char* end = p + chunk_end;
  while (p < end) {
    char* nl = static_cast<char*>(std::memchr(p, '\n', static_cast<size_t>(end - p)));
    *nl = '\0';
    size_t len = static_cast<size_t>(nl - p);
    if (len > 0 && p[len - 1] == '\r') {
      p[--len] = '\0';
    }
    chunk_starts_.push_back(p);
    chunk_lens_.push_back(len);
    p = nl + 1;
  }
  return !chunk_starts_.empty();
}

bool LineReader::ensure_buffered() {
  if (chunk_idx_ < chunk_starts_.size()) return true;
  return refill_chunk();
}

bool LineReader::next_buffered(const char*& line, size_t& len, size_t& lineno) {
  if (chunk_idx_ >= chunk_starts_.size()) return false;
  line = chunk_starts_[chunk_idx_];
  len = chunk_lens_[chunk_idx_];
  lineno = chunk_first_lineno_ + chunk_idx_;
  lineno_ = lineno;
  chunk_idx_++;
  return true;
}

void LineReader::unget() {
  if (chunk_idx_ > 0) {
    chunk_idx_--;
    lineno_ = (chunk_idx_ > 0) ? (chunk_first_lineno_ + chunk_idx_ - 1)
                               : (chunk_first_lineno_ - 1);
  }
}

bool LineReader::next(const char*& line, size_t& len) {
  if (chunk_idx_ == chunk_starts_.size()) {
    if (!refill_chunk()) return false;
  }
  line = chunk_starts_[chunk_idx_];
  len = chunk_lens_[chunk_idx_];
  lineno_ = chunk_first_lineno_ + chunk_idx_;
  chunk_idx_++;
  return true;
}

/******************************************************************************/
// VcfRecord & VcfFile

bool VcfRecord::is_biallelic_snp() const {
  return ref.size() == 1 && alt.size() == 1 && is_base(ref[0]) &&
         (is_base(alt[0]) || alt[0] == '.');
}

VcfFile::VcfFile(const std::string& path, size_t buffer_size, int n_threads)
    : reader_(path, buffer_size, n_threads) {
  const char* line;
  size_t len;
  bool found = false;
  while (reader_.next(line, len)) {
    if (len == 0) continue;
    if (line[0] != '#') break;
    if (len >= 6 && std::strncmp(line, "#CHROM", 6) == 0) {
      std::vector<std::string> f =
        split_char(std::string_view(line, len), '\t');
      if (f.size() < 8) {
        throw Error(path + ": the #CHROM header line has fewer than 8 "
                    "tab-separated fields");
      }
      // (trailing tabs would give empty sample names)
      while (f.size() > 9 && f.back().empty()) f.pop_back();
      for (size_t i = 9; i < f.size(); i++) {
        if (f[i].empty()) {
          throw Error(path + ": empty sample name in the #CHROM header line");
        }
        samples_.push_back(f[i]);
      }
      found = true;
      break;
    }
  }
  if (!found) {
    throw Error(path + ": no #CHROM header line found (is it a VCF file?)");
  }
}

std::string VcfFile::where(const VcfRecord& rec) const {
  std::string s = reader_.path() + ", line " + std::to_string(rec.lineno);
  if (!rec.chrom.empty()) s += " (" + site_label(rec.chrom, rec.pos, rec.id) + ")";
  return s;
}

bool VcfFile::parse_record(const char* line, size_t len, size_t lineno,
                           VcfRecord& rec, std::string& err_msg) const {
  rec.line = line;
  rec.len = len;
  rec.lineno = lineno;
  rec.chrom = std::string_view();
  rec.pos = 0;
  rec.id = std::string_view();
  rec.ref = std::string_view();
  rec.alt = std::string_view();
  rec.format = std::string_view();
  rec.genotypes = nullptr;

  const char* end = line + len;
  // the first 9 fields: CHROM POS ID REF ALT QUAL FILTER INFO FORMAT
  const char* f[10];
  f[0] = line;
  int nf = 1;
  for (const char* p = line; nf < 10;) {
    const char* t =
      static_cast<const char*>(std::memchr(p, '\t', static_cast<size_t>(end - p)));
    if (t == nullptr) break;
    f[nf++] = t + 1;
    p = t + 1;
  }
  if (nf < 8) {
    err_msg = where(rec) + ": a record has fewer than 8 tab-separated fields";
    return false;
  }
  auto field = [&](int k) {
    const char* b = f[k];
    const char* e = (k + 1 < nf) ? f[k + 1] - 1 : end;
    return std::string_view(b, static_cast<size_t>(e - b));
  };
  if (field(0).empty()) {
    err_msg = where(rec) + ": a record has an empty CHROM field";
    return false;
  }
  rec.chrom = field(0);
  rec.id = field(2);
  rec.ref = field(3);
  rec.alt = field(4);
  if (!parse_int64(field(1), rec.pos) || rec.pos < 0) {
    std::string bad(field(1));
    // do not label the record with a position that could not be read
    rec.chrom = std::string_view();
    rec.pos = 0;
    err_msg = where(rec) + ": invalid position '" + bad + "'";
    return false;
  }
  rec.format = (nf >= 9) ? field(8) : std::string_view();
  rec.genotypes = (nf >= 10) ? f[9] : nullptr;
  return true;
}

bool VcfFile::next_record() {
  const char* line;
  size_t len;
  // skip empty lines and any header line left
  do {
    if (!reader_.next(line, len)) {
      cur_.line = nullptr;
      return false;
    }
  } while (len == 0 || line[0] == '#');
  std::string err_msg;
  if (!parse_record(line, len, reader_.line_number(), cur_, err_msg)) {
    throw Error(err_msg);
  }
  return true;
}

bool VcfFile::ensure_record() {
  const char* line;
  size_t len;
  size_t lineno;
  while (true) {
    if (!reader_.ensure_buffered()) return false;
    while (reader_.next_buffered(line, len, lineno)) {
      if (len > 0 && line[0] != '#') {
        reader_.unget();
        return true;
      }
    }
  }
}

bool VcfFile::next_buffered_record(VcfRecord& rec, std::string& err_msg) {
  err_msg.clear();
  const char* line;
  size_t len;
  size_t lineno;
  while (reader_.next_buffered(line, len, lineno)) {
    if (len == 0 || line[0] == '#') continue;
    return parse_record(line, len, lineno, rec, err_msg);
  }
  return false;
}

bool VcfFile::decode_record(const VcfRecord& rec,
                            const std::vector<int>& row_of_sample,
                            unsigned char* col,
                            DecodeInfo& info,
                            std::string& err_msg) const {
  info = DecodeInfo{};
  err_msg.clear();
  const size_t n = samples_.size();
  if (n == 0) return true;
  auto fail = [&](const std::string& msg) {
    err_msg = where(rec) + ": " + msg;
    return false;
  };
  // FORMAT must start with GT (as required by the VCF specification when
  // genotypes are present)
  if (rec.genotypes == nullptr) return fail("the record has no genotypes");
  if (rec.format.size() < 2 || rec.format[0] != 'G' || rec.format[1] != 'T' ||
      (rec.format.size() > 2 && rec.format[2] != ':')) {
    return fail("the FORMAT field does not start with GT");
  }
  const char* end = rec.line + rec.len;
  const bool no_alt = (rec.alt.size() == 1 && rec.alt[0] == '.');
  const char max_allele = no_alt ? '0' : '1';
  const unsigned char max_u = no_alt ? 0u : 1u;
  const int* rows = row_of_sample.data();
  const char* p = rec.genotypes;

  for (size_t i = 0; i < n; i++) {
    if (p == nullptr) {
      return fail("the record has " + std::to_string(i) + " genotypes, but the "
                  "header lists " + std::to_string(n) + " samples");
    }
    const int r = rows[i];
    const char* q = p;
    if (r >= 0) {
      // Fast path for standard 3-byte diploid genotypes ("0|0", "0|1", "1|0",
      // "1|1", "0/0", "0/1", "1/0", "1/1") followed by '\t', ':' or end.
      if (q + 3 <= end) {
        const unsigned char d1 = static_cast<unsigned char>(q[0] - '0');
        const unsigned char d2 = static_cast<unsigned char>(q[2] - '0');
        const char sep = q[1];
        if (d1 <= max_u && d2 <= max_u && (sep == '|' || sep == '/') &&
            (q + 3 == end || q[3] == '\t' || q[3] == ':')) {
          if (sep == '|') {
            // (0,0)->0, (0,1)->1, (1,0)->4, (1,1)->2
            static constexpr unsigned char phased_lut[4] = {
              G_00, G_01, G_10, G_11
            };
            col[r] = phased_lut[(d1 << 1) | d2];
          } else {
            col[r] = static_cast<unsigned char>(d1 + d2);
            if (info.n_unphased++ == 0) info.first_unphased = i;
          }
          if (q + 3 == end) {
            p = nullptr;
            continue;
          }
          if (q[3] == '\t') {
            p = q + 4;
            continue;
          }
          const char* t = static_cast<const char*>(
            std::memchr(q + 4, '\t', static_cast<size_t>(end - (q + 4))));
          p = (t != nullptr) ? t + 1 : nullptr;
          continue;
        }
      }
      auto at_end = [&](const char* x) {
        return x >= end || *x == ':' || *x == '\t';
      };
      unsigned char g;
      if (at_end(q)) {
        return fail("empty genotype for sample " + samples_[i]);
      }
      char a1 = *q++;
      if (at_end(q)) {
        // a single allele: only "." (missing) is accepted
        if (a1 != '.') {
          return fail("the genotype of sample " + samples_[i] +
                      " is not diploid (gensel requires diploid genotypes)");
        }
        g = G_MISSING;
      } else {
        char sep = *q++;
        if ((sep != '/' && sep != '|') || at_end(q)) {
          return fail("invalid genotype for sample " + samples_[i]);
        }
        char a2 = *q++;
        if (!at_end(q)) {
          if (*q == '/' || *q == '|') {
            return fail("the genotype of sample " + samples_[i] +
                        " is not diploid (gensel requires diploid genotypes)");
          }
          return fail("invalid genotype for sample " + samples_[i] +
                      " (a biallelic site can only have alleles 0, 1 or .)");
        }
        bool ok1 = (a1 == '.') || (a1 >= '0' && a1 <= max_allele);
        bool ok2 = (a2 == '.') || (a2 >= '0' && a2 <= max_allele);
        if (!ok1 || !ok2) {
          return fail("invalid allele in the genotype of sample " +
                      samples_[i] +
                      (no_alt ? " (the site has no ALT allele)"
                              : " (a biallelic site can only have alleles 0, 1 "
                                "or .)"));
        }
        if (a1 == '.' || a2 == '.') {
          g = G_MISSING;
        } else if (sep == '|') {
          g = (a1 == '0') ? (a2 == '0' ? G_00 : G_01)
                          : (a2 == '0' ? G_10 : G_11);
        } else {
          g = static_cast<unsigned char>((a1 - '0') + (a2 - '0'));
          if (info.n_unphased++ == 0) info.first_unphased = i;
        }
      }
      col[r] = g;
    } else if (q + 3 < end && q[3] == '\t' &&
               q[0] != '\t' && q[1] != '\t' && q[2] != '\t') {
      // Fast skip for standard 3-byte GT-only skipped sample
      p = q + 4;
      continue;
    }
    // move to the next field
    if (q < end && *q == '\t') {
      p = q + 1;
    } else {
      const char* t =
        (q < end) ? static_cast<const char*>(
                      std::memchr(q, '\t', static_cast<size_t>(end - q)))
                  : nullptr;
      p = (t != nullptr) ? t + 1 : nullptr;
    }
  }
  // more fields than samples (an empty trailing field is tolerated)
  if (p != nullptr && p < end) {
    return fail("the record has more genotypes than the samples in the header");
  }
  return true;
}

DecodeInfo VcfFile::decode(const std::vector<int>& row_of_sample,
                           unsigned char* col) const {
  DecodeInfo info;
  std::string err_msg;
  if (!decode_record(cur_, row_of_sample, col, info, err_msg)) {
    throw Error(err_msg);
  }
  return info;
}

/******************************************************************************/

void count_alleles(const unsigned char* col, const std::vector<int>& row_group,
                   int n_groups, AlleleCounts& out) {
  // Low 32 bits: alt allele count (0, 1, or 2); high 32 bits: valid allele
  // count (2 for valid diploid genotypes G_00/G_01/G_11/G_10, 0 otherwise).
  static constexpr uint64_t packed_lut[256] = {
    (2ULL << 32) | 0ULL, // G_00
    (2ULL << 32) | 1ULL, // G_01
    (2ULL << 32) | 2ULL, // G_11
    0ULL,                // G_MISSING
    (2ULL << 32) | 1ULL  // G_10
  };
  long long n_alt[64] = {0}, n_valid[64] = {0}, n_miss[64] = {0};
  std::vector<long long> big_alt, big_valid, big_miss;
  long long* a = n_alt;
  long long* v = n_valid;
  long long* m = n_miss;
  if (n_groups > 64) {
    big_alt.assign(n_groups, 0);
    big_valid.assign(n_groups, 0);
    big_miss.assign(n_groups, 0);
    a = big_alt.data();
    v = big_valid.data();
    m = big_miss.data();
  }
  const size_t nrow = row_group.size();
  const int* rg = row_group.data();
  size_t r = 0;
  while (r < nrow) {
    const int g = rg[r];
    size_t r_end = r + 1;
    while (r_end < nrow && rg[r_end] == g) r_end++;
    if (g >= 0) {
      uint64_t acc0 = 0, acc1 = 0, acc2 = 0, acc3 = 0;
      size_t i = r;
      for (; i + 4 <= r_end; i += 4) {
        acc0 += packed_lut[col[i]];
        acc1 += packed_lut[col[i + 1]];
        acc2 += packed_lut[col[i + 2]];
        acc3 += packed_lut[col[i + 3]];
      }
      uint64_t acc = acc0 + acc1 + acc2 + acc3;
      for (; i < r_end; i++) acc += packed_lut[col[i]];
      const long long ag = static_cast<long long>(acc & 0xffffffffULL);
      const long long vg = static_cast<long long>(acc >> 32);
      a[g] += ag;
      v[g] += vg;
      m[g] += static_cast<long long>(r_end - r) - (vg >> 1);
    }
    r = r_end;
  }
  out.n_alt.resize(n_groups);
  out.n_valid.resize(n_groups);
  out.n_missing.resize(n_groups);
  for (int g = 0; g < n_groups; g++) {
    out.n_alt[g] = static_cast<double>(a[g]);
    out.n_valid[g] = static_cast<double>(v[g]);
    out.n_missing[g] = static_cast<double>(m[g]);
  }
}

} // namespace gensel
