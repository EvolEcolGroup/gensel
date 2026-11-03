// Compare two tab-separated tables: the same header and rows, the same text
// in non-numeric fields, and numbers equal within a relative tolerance.
// Usage: compare_tsv <expected.tsv[.gz]> <actual.tsv[.gz]> [tolerance]
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "util.h"
#include "vcf.h"

static std::vector<std::string> split(const std::string& s) {
  std::vector<std::string> out;
  size_t start = 0;
  while (true) {
    size_t k = s.find('\t', start);
    out.push_back(s.substr(start, k == std::string::npos ? k : k - start));
    if (k == std::string::npos) break;
    start = k + 1;
  }
  return out;
}

static bool number(const std::string& s, double& x) {
  if (s.empty()) return false;
  char* end = nullptr;
  x = std::strtod(s.c_str(), &end);
  return *end == '\0';
}

int main(int argc, char** argv) {
  if (argc < 3) {
    std::cerr << "usage: compare_tsv <expected> <actual> [tolerance]\n";
    return 2;
  }
  double tol = (argc > 3) ? std::atof(argv[3]) : 1e-8;
  try {
  gensel::LineReader a(argv[1]), b(argv[2]);
  std::string la, lb;
  size_t line = 0, n_diff = 0;
  while (true) {
    const char* pa;
    const char* pb;
    size_t na, nb;
    bool ga = a.next(pa, na);
    if (ga) la.assign(pa, na);
    bool gb = b.next(pb, nb);
    if (gb) lb.assign(pb, nb);
    if (!ga && !gb) break;
    line++;
    if (ga != gb) {
      std::cerr << "different numbers of lines (line " << line << ")\n";
      return 1;
    }
    std::vector<std::string> fa = split(la), fb = split(lb);
    if (fa.size() != fb.size()) {
      std::cerr << "line " << line << ": " << fa.size() << " vs " << fb.size()
                << " fields\n";
      return 1;
    }
    for (size_t j = 0; j < fa.size(); j++) {
      double xa, xb;
      bool same;
      if (line > 1 && number(fa[j], xa) && number(fb[j], xb)) {
        same = std::fabs(xa - xb) <= tol * std::fmax(1.0, std::fabs(xa));
      } else {
        same = fa[j] == fb[j];
      }
      if (!same && n_diff++ < 10) {
        std::cerr << "line " << line << ", field " << j + 1 << ": expected '"
                  << fa[j] << "', found '" << fb[j] << "'\n";
      }
    }
  }
  if (n_diff > 0) {
    std::cerr << n_diff << " differences\n";
    return 1;
  }
  std::cout << line << " lines identical (tolerance " << tol << ")\n";
  return 0;
  } catch (const std::exception& e) {
    std::cerr << e.what() << "\n";
    return 2;
  }
}
