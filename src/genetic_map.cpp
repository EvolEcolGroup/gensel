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
  while (in.next(line, len)) {
    std::vector<std::string> f = split_ws(std::string_view(line, len));
    if (f.empty() || f[0][0] == '#') continue;
    std::string where = path + ", line " + std::to_string(in.line_number());
    if (f.size() != 4) {
      throw Error(where + ": expected 4 columns (chromosome, id, genetic "
                  "position, physical position), found " +
                  std::to_string(f.size()));
    }
    double gpos;
    long long pos;
    if (!parse_double(f[2], gpos)) {
      throw Error(where + ": invalid genetic position '" + f[2] + "'");
    }
    if (!parse_int64(f[3], pos)) {
      throw Error(where + ": invalid physical position '" + f[3] + "'");
    }
    by_chrom_[f[0]].emplace_back(pos, gpos);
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
