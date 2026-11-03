// Helpers to write small input files for the unit tests.
#ifndef GENSEL_TEST_HELPERS_H
#define GENSEL_TEST_HELPERS_H

#include <cstdio>
#include <filesystem>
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
