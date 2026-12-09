#include "genetic_map.h"

#include <algorithm>

#include "util.h"
#include "vcf.h"

namespace gensel {

void GeneticMap::load(const std::string& path) {
  path_ = path;
  n_ = 0;
  by_chrom_.clear();
  LineReader in(path);
  const char* line;
  size_t len;
  auto where = [&]() {
    return path + ", line " + std::to_string(in.line_number());
  };
  // the rows of the current chromosome (the map is usually sorted by
  // chromosome)
  std::string chrom;
  std::vector<std::pair<long long, double>>* rows = nullptr;
  while (in.next(line, len)) {
    // the fields, separated by spaces or tabs (the first 4, and their number)
    std::string_view f[4];
    size_t nf = 0;
    size_t i = 0;
    while (i < len) {
      while (i < len && (line[i] == ' ' || line[i] == '\t')) i++;
      size_t j = i;
      while (j < len && line[j] != ' ' && line[j] != '\t') j++;
      if (j > i) {
        if (nf < 4) f[nf] = std::string_view(line + i, j - i);
        nf++;
      }
      i = j;
    }
    if (nf == 0 || f[0][0] == '#') continue;
    if (nf != 4) {
      throw Error(where() + ": expected 4 columns (chromosome, id, genetic "
                  "position, physical position), found " +
                  std::to_string(nf));
    }
    double gpos;
    long long pos;
    if (!parse_double(f[2], gpos)) {
      throw Error(where() + ": invalid genetic position '" +
                  std::string(f[2]) + "'");
    }
    if (!parse_int64(f[3], pos)) {
      throw Error(where() + ": invalid physical position '" +
                  std::string(f[3]) + "'");
    }
    if (rows == nullptr || f[0] != chrom) {
      chrom.assign(f[0]);
      rows = &by_chrom_[chrom];
    }
    rows->emplace_back(pos, gpos);
    n_++;
  }
  if (n_ == 0) throw Error(path + ": the genetic map is empty");
  // sort each chromosome by physical position, and check that positions
  // are unique and that genetic positions do not decrease (as tidygensel)
  for (auto& kv : by_chrom_) {
    auto& v = kv.second;
    std::stable_sort(v.begin(), v.end(),
                     [](const std::pair<long long, double>& a,
                        const std::pair<long long, double>& b) {
                       return a.first < b.first;
                     });
    for (size_t i = 1; i < v.size(); i++) {
      if (v[i].first == v[i - 1].first) {
        throw Error(path + ": position " + kv.first + ":" +
                    std::to_string(v[i].first) + " is listed more than once");
      }
      if (v[i].second < v[i - 1].second) {
        throw Error(path + ": genetic positions decrease along chromosome " +
                    kv.first + " (" + format_double(v[i - 1].second) +
                    " at " + std::to_string(v[i - 1].first) + ", " +
                    format_double(v[i].second) + " at " +
                    std::to_string(v[i].first) + ")");
      }
    }
  }
}

bool GeneticMap::lookup(const std::string& chrom, long long pos,
                        double& gpos) const {
  auto it = by_chrom_.find(chrom);
  if (it == by_chrom_.end()) return false;
  const auto& v = it->second;
  auto p = std::lower_bound(v.begin(), v.end(), pos,
                            [](const std::pair<long long, double>& a,
                               long long x) { return a.first < x; });
  if (p == v.end() || p->first != pos) return false;
  gpos = p->second;
  return true;
}

} // namespace gensel
