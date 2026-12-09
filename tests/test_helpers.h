// Helpers to write small input files for the unit tests.
#ifndef GENSEL_TEST_HELPERS_H
#define GENSEL_TEST_HELPERS_H

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

#include <zlib.h>

namespace testing {

// a path in the directory of the test files (created if needed)
inline std::string tmp_path(const std::string& name) {
  std::filesystem::path dir = std::filesystem::current_path() / "unit_test_files";
  std::filesystem::create_directories(dir);
  return (dir / name).string();
}

inline void write_bgzf_block(FILE* f, const char* data, size_t len) {
  unsigned char out[65536];
  size_t comp_len = 0;
  if (len > 0) {
    z_stream zs;
    std::memset(&zs, 0, sizeof(zs));
    if (deflateInit2(&zs, Z_DEFAULT_COMPRESSION, Z_DEFLATED, -15, 8,
                     Z_DEFAULT_STRATEGY) != Z_OK) {
      throw std::runtime_error("deflateInit2 failed");
    }
    zs.next_in = reinterpret_cast<Bytef*>(const_cast<char*>(data));
    zs.avail_in = static_cast<uInt>(len);
    zs.next_out = out;
    zs.avail_out = sizeof(out);
    int rc = deflate(&zs, Z_FINISH);
    comp_len = sizeof(out) - zs.avail_out;
    deflateEnd(&zs);
    if (rc != Z_STREAM_END) throw std::runtime_error("deflate failed");
  } else {
    // standard 2-byte empty raw deflate stream (matches bgzip EOF block)
    out[0] = 0x03;
    out[1] = 0x00;
    comp_len = 2;
  }
  size_t bsize = 18 + comp_len + 8 - 1;
  unsigned char hdr[18] = {
    31, 139, 8, 4, 0, 0, 0, 0, 0, 255,
    6, 0, 'B', 'C', 2, 0,
    static_cast<unsigned char>(bsize & 0xff),
    static_cast<unsigned char>((bsize >> 8) & 0xff)
  };
  uLong crc = (len > 0)
    ? crc32(0L, reinterpret_cast<const Bytef*>(data), static_cast<uInt>(len))
    : 0;
  unsigned char ftr[8] = {
    static_cast<unsigned char>(crc & 0xff),
    static_cast<unsigned char>((crc >> 8) & 0xff),
    static_cast<unsigned char>((crc >> 16) & 0xff),
    static_cast<unsigned char>((crc >> 24) & 0xff),
    static_cast<unsigned char>(len & 0xff),
    static_cast<unsigned char>((len >> 8) & 0xff),
    static_cast<unsigned char>((len >> 16) & 0xff),
    static_cast<unsigned char>((len >> 24) & 0xff)
  };
  std::fwrite(hdr, 1, sizeof(hdr), f);
  std::fwrite(out, 1, comp_len, f);
  std::fwrite(ftr, 1, sizeof(ftr), f);
}

// Write a valid BGZF file split into blocks of at most block_bytes uncompressed
// bytes (small block_bytes exercises multi-block parallel BGZF inflation).
inline std::string write_bgzf_file(const std::string& name,
                                   const std::string& text,
                                   size_t block_bytes = 65280) {
  std::string path = tmp_path(name);
  FILE* f = std::fopen(path.c_str(), "wb");
  size_t off = 0;
  while (off < text.size()) {
    size_t n = std::min(block_bytes, text.size() - off);
    write_bgzf_block(f, text.data() + off, n);
    off += n;
  }
  // BGZF EOF marker block
  write_bgzf_block(f, nullptr, 0);
  std::fclose(f);
  return path;
}

inline std::string write_file(const std::string& name, const std::string& text,
                              bool gz = false) {
  std::string path = tmp_path(name);
  if (gz) {
    gzFile f = gzopen(path.c_str(), "wb");
    gzwrite(f, text.data(), static_cast<unsigned>(text.size()));
    gzclose(f);
  } else {
    FILE* f = std::fopen(path.c_str(), "wb");
    std::fwrite(text.data(), 1, text.size(), f);
    std::fclose(f);
  }
  return path;
}

inline std::string vcf_header(const std::vector<std::string>& samples) {
  std::string s = "##fileformat=VCFv4.2\n"
                  "##contig=<ID=1>\n"
                  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
  for (const std::string& x : samples) s += "\t" + x;
  return s + "\n";
}

inline std::string vcf_row(const std::string& chrom, long pos,
                           const std::string& id, const std::string& ref,
                           const std::string& alt,
                           const std::vector<std::string>& gt,
                           const std::string& format = "GT") {
  std::string s = chrom + "\t" + std::to_string(pos) + "\t" + id + "\t" + ref +
                  "\t" + alt + "\t.\tPASS\t.\t" + format;
  for (const std::string& x : gt) s += "\t" + x;
  return s + "\n";
}

} // namespace testing

#endif
