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

#if defined(__unix__) || defined(__APPLE__)
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#define GENSEL_HAVE_MMAP 1
#endif

#ifdef GENSEL_HAVE_LIBDEFLATE
#include <libdeflate.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif
#if defined(__SSE2__)
#include <emmintrin.h>
#endif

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

// The genotypes of a record whose genotypes all have 3 characters ("0|1",
// "1/1", ...), the layout of most VCFs that hold only GT: genotype i then
// starts at g + 4 i, and the n genotypes fill exactly 4 n - 1 characters.
// Decodes them in one pass, without looking for the end of each field, if
// all are diploid genotypes of alleles 0 to max_u with the separator of the
// first ('|' or '/'); otherwise (a missing or haploid genotype, mixed
// phasing, an invalid allele) returns false, having written some of col,
// and the caller decodes the record sample by sample, which also reports
// the errors. The genotype of sample i goes to col[rows[i]], if rows[i] >= 0.
template <bool Phased>
bool decode_fixed_width(const unsigned char* g, size_t n, const int* rows,
                        int first_row, unsigned max_u, unsigned char* col) {
  // (0,0) -> 0|0, (0,1) -> 0|1, (1,0) -> 1|0, (1,1) -> 1|1
  static constexpr unsigned char phased_lut[4] = {G_00, G_01, G_10, G_11};
  const unsigned char sep = Phased ? '|' : '/';
  size_t i = 0;
#if defined(__SSE2__)
  // 16 genotypes (64 characters) at a time, all but the last genotype of
  // the record (not followed by a tab). Each genotype "a|b\t" is a 32-bit
  // lane holding the bytes a, |, b, \t (x86 is little-endian): it is valid
  // if, with the lowest bit of each allele cleared when the alleles may be 1,
  // it equals '0', sep, '0', '\t'.
  if (n > 16) {
    // with the samples in consecutive rows, the bytes are stored as they are
    // decoded (otherwise through a buffer)
    const bool consecutive = first_row >= 0;
    const int r0 = first_row;
    const __m128i mask = _mm_set1_epi32(
      static_cast<int>(max_u ? 0xFFFEFFFEu : 0xFFFFFFFFu));
    const __m128i pattern = _mm_set1_epi32(
      static_cast<int>(0x09300030u | (static_cast<unsigned>(sep) << 8)));
    const __m128i one = _mm_set1_epi32(1);
    __m128i ok = _mm_set1_epi32(-1);
    alignas(16) unsigned char buf[16];
    for (; i + 16 < n; i += 16) {
      __m128i c[4];
      for (int k = 0; k < 4; k++) {
        const __m128i v = _mm_loadu_si128(
          reinterpret_cast<const __m128i*>(g + 4 * (i + 4 * k)));
        ok = _mm_and_si128(
          ok, _mm_cmpeq_epi32(_mm_and_si128(v, mask), pattern));
        const __m128i a = _mm_and_si128(v, one);
        const __m128i b = _mm_and_si128(_mm_srli_epi32(v, 16), one);
        // phased: b + 4 a - 3 a b (0|0 -> 0, 0|1 -> 1, 1|0 -> 4, 1|1 -> 2);
        // unphased: a + b
        if (Phased) {
          const __m128i ab = _mm_and_si128(a, b);
          c[k] = _mm_sub_epi32(
            _mm_add_epi32(b, _mm_slli_epi32(a, 2)),
            _mm_add_epi32(ab, _mm_slli_epi32(ab, 1)));
        } else {
          c[k] = _mm_add_epi32(a, b);
        }
      }
      const __m128i bytes = _mm_packus_epi16(_mm_packs_epi32(c[0], c[1]),
                                             _mm_packs_epi32(c[2], c[3]));
      if (consecutive) {
        _mm_storeu_si128(reinterpret_cast<__m128i*>(col + r0 + i), bytes);
      } else {
        _mm_store_si128(reinterpret_cast<__m128i*>(buf), bytes);
        for (size_t k = 0; k < 16; k++) {
          const int r = rows[i + k];
          if (r >= 0) col[r] = buf[k];
        }
      }
    }
    if (_mm_movemask_epi8(ok) != 0xFFFF) return false;
  }
#endif
  unsigned bad = 0;
  for (g += 4 * i; i < n; i++, g += 4) {
    // (characters below '0' wrap around to large values)
    const unsigned a = static_cast<unsigned>(g[0]) - '0';
    const unsigned b = static_cast<unsigned>(g[2]) - '0';
    bad |= static_cast<unsigned>(a > max_u) | static_cast<unsigned>(b > max_u) |
           static_cast<unsigned>(g[1] != sep);
    // (the last genotype ends the line: g[3] is then not read)
    if (i + 1 < n) bad |= static_cast<unsigned>(g[3] != '\t');
    const int r = rows[i];
    if (r >= 0) {
      col[r] = Phased ? phased_lut[((a & 1u) << 1) | (b & 1u)]
                      : static_cast<unsigned char>((a & 1u) + (b & 1u));
    }
  }
  return bad == 0;
}

} // namespace

/******************************************************************************/
// LineReader

LineReader::LineReader(const std::string& path, size_t buffer_size,
                       int n_threads, bool use_map)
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
#ifdef GENSEL_HAVE_MMAP
    // the blocks are decompressed straight from the page cache, without
    // copying them (500 MB of blocks for chr19 took 0.11 s to read with
    // fread() on the laptop, on the main thread); fread() if the file can
    // not be mapped (e.g. a pipe)
    struct stat st;
    if (use_map && fstat(fileno(fp_), &st) == 0 && S_ISREG(st.st_mode) &&
        st.st_size > 0) {
      void* m = mmap(nullptr, static_cast<size_t>(st.st_size), PROT_READ,
                     MAP_PRIVATE, fileno(fp_), 0);
      if (m != MAP_FAILED) {
        map_ = static_cast<const unsigned char*>(m);
        map_size_ = static_cast<size_t>(st.st_size);
      }
    }
#endif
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
#ifdef GENSEL_HAVE_MMAP
  if (map_ != nullptr) {
    munmap(const_cast<unsigned char*>(map_), map_size_);
  }
#endif
  if (gz_ != nullptr) gzclose(gz_);
  if (fp_ != nullptr) std::fclose(fp_);
#ifdef GENSEL_HAVE_LIBDEFLATE
  for (libdeflate_decompressor* d : decompressors_) {
    if (d != nullptr) libdeflate_free_decompressor(d);
  }
#endif
}

// bytes after each BGZF block given to libdeflate (the next blocks of the
// map, or the padding of a block read with fread() or copied): libdeflate decodes the last ~24 bytes of its input on a slow
// path, and in VCF files these can hold a quarter of the block (long repeats
// of "0|0<tab>"), so it is given the CRC, the size and these bytes as well
// (it stops at the end of the deflate stream, and the CRC and size are
// checked)
static constexpr size_t kBlockPad = 64;

bool LineReader::read_bgzf_block(size_t i) {
  if (map_ != nullptr) {
    const size_t left = map_size_ - map_pos_;
    if (left == 0) return false;
    const unsigned char* p = map_ + map_pos_;
    if (left < 18 || !is_bgzf_header(p)) {
      throw Error("error reading " + path_ +
                  ": not a valid BGZF file (as made by bgzip)");
    }
    size_t block_size = read_le(p + 16, 2) + 1;
    if (block_size < 26) {
      throw Error("error reading " + path_ +
                  ": not a valid BGZF file (as made by bgzip)");
    }
    if (block_size > left) {
      throw Error("error reading " + path_ +
                  ": unexpected end of file (truncated BGZF block?)");
    }
    if (block_size + kBlockPad <= left) {
      block_ptr_[i] = p;
    } else {
      // (the last blocks of the file, which are not followed by kBlockPad
      // bytes of the map: copied)
      std::vector<unsigned char>& block = blocks_[i];
      block.resize(block_size + kBlockPad);
      std::memcpy(block.data(), p, block_size);
      block_ptr_[i] = block.data();
    }
    block_len_[i] = block_size;
    map_pos_ += block_size;
    return true;
  }
  std::vector<unsigned char>& block = blocks_[i];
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
  block.resize(block_size + kBlockPad);
  std::memcpy(block.data(), header, sizeof(header));
  if (std::fread(block.data() + sizeof(header), 1,
                 block_size - sizeof(header), fp_) !=
      block_size - sizeof(header)) {
    throw Error("error reading " + path_ +
                ": unexpected end of file (truncated BGZF block?)");
  }
  block_ptr_[i] = block.data();
  block_len_[i] = block_size;
  return true;
}

size_t LineReader::read_bgzf(size_t n_data, size_t min_bytes) {
  size_t n_blocks = 0;
  size_t total = 0;
  block_offset_.assign(1, 0);
  while (total < min_bytes) {
    if (n_blocks == blocks_.size()) {
      blocks_.resize(n_blocks + 64);
      block_ptr_.resize(n_blocks + 64);
      block_len_.resize(n_blocks + 64);
    }
    if (!read_bgzf_block(n_blocks)) {
      at_eof_ = true;
      break;
    }
    const unsigned char* block = block_ptr_[n_blocks];
    const size_t block_size = block_len_[n_blocks];
    size_t block_output_size = read_le(block + block_size - 4, 4);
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
  if (block_nl_.size() < n_blocks) block_nl_.resize(n_blocks);
  // the newlines of block i (once decompressed), as offsets in the block
  // (< 65536)
  auto index_newlines = [&](size_t i) {
    std::vector<uint16_t>& nl = block_nl_[i];
    nl.clear();
    const size_t out_size = block_offset_[i + 1] - block_offset_[i];
    if (out_size == 0) return;
    const char* b = out + block_offset_[i];
    const char* e = b + out_size;
    for (const char* q = b;
         (q = static_cast<const char*>(
            std::memchr(q, '\n', static_cast<size_t>(e - q)))) != nullptr;
         q++) {
      nl.push_back(static_cast<uint16_t>(q - b));
    }
  };

#ifdef GENSEL_HAVE_LIBDEFLATE
  // the raw deflate data of block i is between its 18-byte header and its
  // 8-byte footer (CRC32 and uncompressed size)
  int n_dec = 1;
#ifdef _OPENMP
  if (n_threads_ > 1 && n_blocks > 1) n_dec = n_threads_;
#endif
  if (decompressors_.size() < static_cast<size_t>(n_dec)) {
    decompressors_.resize(n_dec, nullptr);
  }
  for (int t = 0; t < n_dec; t++) {
    if (decompressors_[t] == nullptr) {
      decompressors_[t] = libdeflate_alloc_decompressor();
      if (decompressors_[t] == nullptr) {
        throw Error("cannot allocate a decompressor to read " + path_);
      }
    }
  }
  auto inflate_one = [&](libdeflate_decompressor* d, size_t i) {
    const unsigned char* block = block_ptr_[i];
    const size_t block_size = block_len_[i];
    const size_t out_size = block_offset_[i + 1] - block_offset_[i];
    unsigned char* this_out =
      (out_size > 0) ? reinterpret_cast<unsigned char*>(out + block_offset_[i])
                     : nullptr;
    // (as with zlib, below, an empty block, e.g. the end-of-file marker, is
    // only checked by its CRC)
    size_t n_out = 0;
    if (out_size > 0 &&
        (libdeflate_deflate_decompress(d, block + 18,
                                       block_size + kBlockPad - 18,
                                       this_out, out_size,
                                       &n_out) != LIBDEFLATE_SUCCESS ||
         n_out != out_size)) {
      block_ok[i] = 0;
      return;
    }
    const uint32_t crc =
      (out_size > 0) ? libdeflate_crc32(0, this_out, out_size) : 0;
    if (crc != read_le(block + block_size - 8, 4)) {
      block_ok[i] = 0;
      return;
    }
    index_newlines(i);
  };
#ifdef _OPENMP
  if (n_dec > 1) {
#pragma omp parallel num_threads(n_dec)
    {
      libdeflate_decompressor* d = decompressors_[omp_get_thread_num()];
#pragma omp for schedule(dynamic, 4)
      for (long i = 0; i < static_cast<long>(n_blocks); i++) {
        inflate_one(d, static_cast<size_t>(i));
      }
    }
  } else
#endif
  {
    for (size_t i = 0; i < n_blocks; i++) {
      inflate_one(decompressors_[0], i);
    }
  }
#else
  auto inflate_one = [&](z_stream& zs, bool zs_ok, size_t i) {
    const unsigned char* block = block_ptr_[i];
    const size_t block_size = block_len_[i];
    size_t out_size = block_offset_[i + 1] - block_offset_[i];
    Bytef* this_out =
      (out_size > 0) ? reinterpret_cast<Bytef*>(out + block_offset_[i]) : nullptr;
    if (out_size > 0) {
      if (!zs_ok || inflateReset(&zs) != Z_OK) {
        block_ok[i] = 0;
        return;
      }
      zs.next_in = const_cast<Bytef*>(block + 18);
      zs.avail_in = static_cast<uInt>(block_size - 26);
      zs.next_out = this_out;
      zs.avail_out = static_cast<uInt>(out_size);
      if (inflate(&zs, Z_FINISH) != Z_STREAM_END || zs.avail_out != 0) {
        block_ok[i] = 0;
        return;
      }
    }
    uLong crc =
      (out_size > 0) ? crc32(0L, this_out, static_cast<uInt>(out_size)) : 0;
    if (crc != read_le(block + block_size - 8, 4)) {
      block_ok[i] = 0;
      return;
    }
    index_newlines(i);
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
#endif

  for (size_t i = 0; i < n_blocks; i++) {
    if (!block_ok[i]) {
      throw Error("error decompressing BGZF file " + path_ +
                  " (corrupted block?)");
    }
  }
  for (size_t i = 0; i < n_blocks; i++) {
    const size_t b = n_data + block_offset_[i];
    for (uint16_t k : block_nl_[i]) nl_pos_.push_back(b + k);
  }
#ifdef GENSEL_HAVE_MMAP
  if (map_ != nullptr) {
    // the pages of the blocks decompressed so far leave the process's
    // memory (they stay in the page cache): otherwise its resident size
    // would grow by the size of the file
    static const size_t page =
      static_cast<size_t>(std::max(4096L, sysconf(_SC_PAGESIZE)));
    const size_t end = map_pos_ & ~(page - 1);
    if (end > map_released_) {
      madvise(const_cast<unsigned char*>(map_) + map_released_,
              end - map_released_, MADV_DONTNEED);
      map_released_ = end;
    }
  }
#endif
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
  chunk_id_++;
  chunk_lens_.clear();
  chunk_idx_ = 0;

  if (n_carry_ > 0) {
    std::memmove(buffer_.data(), buffer_.data() + carry_start_, n_carry_);
  }
  if (buffer_.size() < chunk_bytes_) buffer_.resize(chunk_bytes_);
  size_t n_data = n_carry_;
  n_carry_ = 0;
  carry_start_ = 0;
  // (the data carried over, an incomplete line, have no newline: the
  // newlines of the chunk are those of the BGZF blocks read below)
  nl_pos_.clear();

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
    if (is_bgzf_) {
      if (!nl_pos_.empty()) {
        last_newline = nl_pos_.back();
        found_newline = true;
      }
    } else {
      for (size_t i = n_data; i > 0; i--) {
        if (buffer_[i - 1] == '\n') {
          last_newline = i - 1;
          found_newline = true;
          break;
        }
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
    if (is_bgzf_) nl_pos_.push_back(n_data);
    chunk_end = n_data + 1;
  } else {
    chunk_end = last_newline + 1;
    carry_start_ = chunk_end;
    n_carry_ = n_data - chunk_end;
  }

  // the lines of the chunk, NUL-terminated (without "\n" or "\r\n")
  char* p = buffer_.data();
  auto add_line = [&](char* nl) {
    *nl = '\0';
    size_t len = static_cast<size_t>(nl - p);
    if (len > 0 && p[len - 1] == '\r') {
      p[--len] = '\0';
    }
    chunk_starts_.push_back(p);
    chunk_lens_.push_back(len);
    p = nl + 1;
  };
  if (is_bgzf_) {
    // (all the newlines read are in the chunk: those after its end would
    // have made it longer)
    char* b = buffer_.data();
    for (size_t k : nl_pos_) add_line(b + k);
  } else {
    char* end = p + chunk_end;
    while (p < end) {
      add_line(static_cast<char*>(
        std::memchr(p, '\n', static_cast<size_t>(end - p))));
    }
  }
  return !chunk_starts_.empty();
}

void LineReader::set_min_chunk_bytes(size_t n) {
  // (the buffer grows at the next refill: the lines of the current chunk
  // point into it)
  if (n > chunk_bytes_) chunk_bytes_ = n;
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
    : reader_(path, buffer_size, n_threads),
      n_threads_(n_threads > 0 ? n_threads : 1) {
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
  // chunks of 2 to 16 records per thread (about 4 characters per
  // genotype), so that the records of a chunk can be decoded in parallel
  // even with many samples, and of about 16 MB at most beyond 2 records per
  // thread: the text of a chunk, written by the decompression and read by
  // the decoding, then stays in the last-level cache. (With 16 records per
  // thread at 250,000 samples, 1 MB per record, chunks of 128 MB made the
  // reading 3.5x slower on 8 threads: scale_500k, manica01, 2026-12-19.)
  const size_t record_bytes = 4 * samples_.size() + 256;
  const size_t n_thr = static_cast<size_t>(n_threads > 0 ? n_threads : 1);
  const size_t target = static_cast<size_t>(16) << 20;
  const size_t per_thread = std::max<size_t>(
    2, std::min<size_t>(16, target / (record_bytes * n_thr)));
  reader_.set_min_chunk_bytes(std::min<size_t>(
    record_bytes * per_thread * n_thr, static_cast<size_t>(1) << 30));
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

void VcfFile::parse_chunk() {
  const size_t n = reader_.chunk_size();
  parsed_chunk_ = reader_.chunk_id();
  if (parsed_.size() < n) parsed_.resize(n);
  if (parsed_ok_.size() < n) parsed_ok_.resize(n);
  // (the errors are found again, with their messages, by
  // next_buffered_record(), on a single thread)
  auto parse_one = [&](size_t i, std::string& err) {
    const char* line;
    size_t len, lineno;
    reader_.chunk_line(i, line, len, lineno);
    parsed_ok_[i] = len > 0 && line[0] != '#' &&
                    parse_record(line, len, lineno, parsed_[i], err);
  };
#ifdef _OPENMP
#pragma omp parallel num_threads(n_threads_)
  {
    std::string err;
#pragma omp for schedule(static, 256)
    for (long i = 0; i < static_cast<long>(n); i++) {
      parse_one(static_cast<size_t>(i), err);
    }
  }
#else
  std::string err;
  for (size_t i = 0; i < n; i++) parse_one(i, err);
#endif
}

bool VcfFile::next_buffered_record(VcfRecord& rec, std::string& err_msg) {
  err_msg.clear();
  const char* line;
  size_t len;
  size_t lineno;
  // with several threads, the records of the chunk are parsed in parallel
  // the first time
  const bool parallel = n_threads_ > 1;
  if (parallel && parsed_chunk_ != reader_.chunk_id()) parse_chunk();
  while (reader_.next_buffered(line, len, lineno)) {
    if (len == 0 || line[0] == '#') continue;
    if (parallel) {
      const size_t i = reader_.chunk_index() - 1;
      if (parsed_ok_[i]) {
        rec = parsed_[i];
        return true;
      }
    }
    return parse_record(line, len, lineno, rec, err_msg);
  }
  return false;
}

bool VcfFile::decode_record(const VcfRecord& rec,
                            const std::vector<int>& row_of_sample,
                            int first_row, unsigned char* col,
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

  // all genotypes with 3 characters (e.g. only GT, no missing genotypes):
  // decoded in one pass
  if (static_cast<size_t>(end - p) == 4 * n - 1) {
    const unsigned char* g = reinterpret_cast<const unsigned char*>(p);
    if (g[1] == '|') {
      if (decode_fixed_width<true>(g, n, rows, first_row, max_u, col)) {
        return true;
      }
    } else if (g[1] == '/') {
      if (decode_fixed_width<false>(g, n, rows, first_row, max_u, col)) {
        // all the genotypes of the samples kept are unphased
        for (size_t i = 0; i < n; i++) {
          if (rows[i] >= 0) {
            if (info.n_unphased++ == 0) info.first_unphased = i;
          }
        }
        return true;
      }
    }
  }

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
  if (!decode_record(cur_, row_of_sample, consecutive_rows(row_of_sample),
                     col, info, err_msg)) {
    throw Error(err_msg);
  }
  return info;
}

/******************************************************************************/

int consecutive_rows(const std::vector<int>& row_of_sample) {
  if (row_of_sample.empty() || row_of_sample[0] < 0) return -1;
  const int r0 = row_of_sample[0];
  for (size_t i = 1; i < row_of_sample.size(); i++) {
    if (row_of_sample[i] != r0 + static_cast<int>(i)) return -1;
  }
  return r0;
}

std::vector<GroupRun> group_runs(const std::vector<int>& row_group) {
  std::vector<GroupRun> runs;
  const size_t nrow = row_group.size();
  size_t r = 0;
  while (r < nrow) {
    const int g = row_group[r];
    size_t r_end = r + 1;
    while (r_end < nrow && row_group[r_end] == g) r_end++;
    if (g >= 0) runs.push_back(GroupRun{r, r_end, g});
    r = r_end;
  }
  return runs;
}

void count_alleles(const unsigned char* col, const std::vector<int>& row_group,
                   int n_groups, AlleleCounts& out) {
  count_alleles(col, group_runs(row_group), n_groups, out);
}

void count_alleles(const unsigned char* col, const std::vector<GroupRun>& runs,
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
  for (const GroupRun& run : runs) {
    const int g = run.group;
    const size_t r = run.begin;
    const size_t r_end = run.end;
    {
      uint64_t acc0 = 0, acc1 = 0, acc2 = 0, acc3 = 0;
      size_t i = r;
#if defined(__SSE2__)
      // 16 bytes at a time: the genotypes 0|0, 0|1, 1|1 and 1|0 (bytes 0, 1,
      // 2 and 4) are valid, with (b & 3) + (b >> 2) ALT alleles; any other
      // byte (3, missing) has no valid allele, as in packed_lut
      {
        const __m128i zero = _mm_setzero_si128();
        const __m128i three = _mm_set1_epi8(3);
        const __m128i four = _mm_set1_epi8(4);
        const __m128i ones = _mm_set1_epi8(1);
        __m128i sum_alt = zero, sum_valid = zero;
        for (; i + 16 <= r_end; i += 16) {
          const __m128i b =
            _mm_loadu_si128(reinterpret_cast<const __m128i*>(col + i));
          // valid: b <= 4 and b != 3
          const __m128i valid = _mm_andnot_si128(
            _mm_cmpeq_epi8(b, three),
            _mm_cmpeq_epi8(_mm_min_epu8(b, four), b));
          const __m128i alt = _mm_and_si128(
            valid, _mm_add_epi8(_mm_and_si128(b, three),
                                _mm_and_si128(_mm_srli_epi16(b, 2), ones)));
          sum_alt = _mm_add_epi64(sum_alt, _mm_sad_epu8(alt, zero));
          sum_valid = _mm_add_epi64(
            sum_valid, _mm_sad_epu8(_mm_and_si128(valid, ones), zero));
        }
        alignas(16) uint64_t s_alt[2], s_valid[2];
        _mm_store_si128(reinterpret_cast<__m128i*>(s_alt), sum_alt);
        _mm_store_si128(reinterpret_cast<__m128i*>(s_valid), sum_valid);
        acc0 = (s_alt[0] + s_alt[1]) | ((2 * (s_valid[0] + s_valid[1])) << 32);
      }
#endif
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

#if defined(__SSE2__)
// the 32 bits of x moved to the even bits of a word (bit j to bit 2 j)
static inline uint64_t spread_even(uint32_t x32) {
  uint64_t x = x32;
  x = (x | (x << 16)) & 0x0000FFFF0000FFFFULL;
  x = (x | (x << 8)) & 0x00FF00FF00FF00FFULL;
  x = (x | (x << 4)) & 0x0F0F0F0F0F0F0F0FULL;
  x = (x | (x << 2)) & 0x3333333333333333ULL;
  x = (x | (x << 1)) & 0x5555555555555555ULL;
  return x;
}
#endif

void pack_column(const unsigned char* col, size_t nrow, uint64_t* out) {
  // the two bits of each genotype byte, the first allele in the lower bit:
  // G_00 -> 00, G_01 -> 0 then 1, G_11 -> 11, G_MISSING -> 00 (marked in the
  // missing mask), G_10 -> 1 then 0 (the decoder writes no other byte; the
  // index is masked so that no byte can read outside the table)
  static constexpr uint64_t pair[8] = {0, 2, 3, 0, 1, 0, 0, 0};
  const size_t n_words = packed_words(nrow);
  size_t w = 0;
#if defined(__SSE2__)
  // the words of 32 rows, 16 rows at a time: the first allele is 1 in
  // G_11 and G_10, the second in G_01 and G_11; their bits (movemask), moved
  // to the even and the odd bits of the word
  {
    const __m128i g01 = _mm_set1_epi8(G_01), g11 = _mm_set1_epi8(G_11),
                  g10 = _mm_set1_epi8(G_10);
    for (; 32 * w + 32 <= nrow; w++) {
      uint32_t first = 0, second = 0;
      for (int half = 0; half < 2; half++) {
        const __m128i v = _mm_loadu_si128(
          reinterpret_cast<const __m128i*>(col + 32 * w + 16 * half));
        const __m128i is11 = _mm_cmpeq_epi8(v, g11);
        first |= static_cast<uint32_t>(_mm_movemask_epi8(
          _mm_or_si128(is11, _mm_cmpeq_epi8(v, g10)))) << (16 * half);
        second |= static_cast<uint32_t>(_mm_movemask_epi8(
          _mm_or_si128(is11, _mm_cmpeq_epi8(v, g01)))) << (16 * half);
      }
      out[w] = spread_even(first) | (spread_even(second) << 1);
    }
  }
#endif
  for (; w < n_words; w++) {
    // the 32 rows of word w
    const size_t r0 = 32 * w;
    const size_t n = std::min<size_t>(32, nrow - r0);
    const unsigned char* c = col + r0;
    uint64_t bits = 0;
    for (size_t j = 0; j < n; j++) bits |= pair[c[j] & 7] << (2 * j);
    out[w] = bits;
  }
}

bool missing_mask(const unsigned char* col, size_t nrow, uint64_t* mask) {
  const size_t n_words = mask_words(nrow);
  uint64_t any = 0;
  for (size_t w = 0; w < n_words; w++) {
    // the 64 rows of word w
    const size_t r0 = 64 * w;
    const size_t n = std::min<size_t>(64, nrow - r0);
    const unsigned char* c = col + r0;
    uint64_t m = 0;
    for (size_t j = 0; j < n; j++) {
      m |= static_cast<uint64_t>(c[j] == G_MISSING) << j;
    }
    mask[w] = m;
    any |= m;
  }
  return any != 0;
}

} // namespace gensel
