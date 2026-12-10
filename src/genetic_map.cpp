#include "genetic_map.h"

#include <algorithm>
#include <string_view>

#include "util.h"
#include "vcf.h"

namespace gensel {

namespace {

// What a line of the map holds
enum MapLine { ML_SKIP, ML_ROW, ML_COLUMNS, ML_GPOS, ML_POS };

// Parse a line of the map: its fields, separated by spaces or tabs (the
// first 4 in f, and their number in nf), and, for a row, its genetic and
// physical positions. ML_SKIP for a blank line or a comment (#), ML_ROW for
// a valid row, otherwise the first error (in the order of the checks).
MapLine parse_map_line(const char* line, size_t len, std::string_view f[4],
                       size_t& nf, double& gpos, long long& pos) {
  nf = 0;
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
  if (nf == 0 || f[0][0] == '#') return ML_SKIP;
  if (nf != 4) return ML_COLUMNS;
  if (!parse_double(f[2], gpos)) return ML_GPOS;
  if (!parse_int64(f[3], pos)) return ML_POS;
  return ML_ROW;
}

// A parsed line of a chunk
struct ParsedLine {
  std::string_view chrom;
  long long pos = 0;
  double gpos = 0;
  MapLine what = ML_SKIP;
};

} // namespace

void GeneticMap::load(const std::string& path, int n_threads,
                      size_t buffer_size) {
  path_ = path;
  n_ = 0;
  by_chrom_.clear();
  if (n_threads < 1) n_threads = 1;
  LineReader in(path, buffer_size, n_threads);
  // the rows of the current chromosome (the map is usually sorted by
  // chromosome)
  std::string chrom;
  std::vector<std::pair<long long, double>>* rows = nullptr;
  std::vector<ParsedLine> parsed;
  while (in.ensure_buffered()) {
    // the lines of the chunk, parsed in parallel (with 1.4 million rows, a
    // map took 0.2 s to parse on one thread)
    const size_t first = in.chunk_index();
    const size_t n = in.chunk_size() - first;
    if (parsed.size() < n) parsed.resize(n);
    auto parse_one = [&](size_t k) {
      const char* line;
      size_t len, lineno;
      in.chunk_line(first + k, line, len, lineno);
      std::string_view f[4];
      size_t nf;
      ParsedLine& p = parsed[k];
      p.what = parse_map_line(line, len, f, nf, p.gpos, p.pos);
      if (p.what == ML_ROW) p.chrom = f[0];
    };
#ifdef _OPENMP
#pragma omp parallel for num_threads(n_threads) schedule(static, 4096) \
  if (n_threads > 1 && n > 4096)
#endif
    for (long k = 0; k < static_cast<long>(n); k++) {
      parse_one(static_cast<size_t>(k));
    }
    // then, in order, the rows, or the first error (with its message)
    for (size_t k = 0; k < n; k++) {
      const char* line;
      size_t len, lineno;
      in.next_buffered(line, len, lineno);
      const ParsedLine& p = parsed[k];
      if (p.what == ML_SKIP) continue;
      if (p.what != ML_ROW) {
        std::string_view f[4];
        size_t nf;
        double gpos;
        long long pos;
        parse_map_line(line, len, f, nf, gpos, pos);
        const std::string where = path + ", line " + std::to_string(lineno);
        if (p.what == ML_COLUMNS) {
          throw Error(where + ": expected 4 columns (chromosome, id, genetic "
                      "position, physical position), found " +
                      std::to_string(nf));
        }
        if (p.what == ML_GPOS) {
          throw Error(where + ": invalid genetic position '" +
                      std::string(f[2]) + "'");
        }
        throw Error(where + ": invalid physical position '" +
                    std::string(f[3]) + "'");
      }
      if (rows == nullptr || p.chrom != chrom) {
        chrom.assign(p.chrom);
        rows = &by_chrom_[chrom];
      }
      rows->emplace_back(p.pos, p.gpos);
      n_++;
    }
  }
  if (n_ == 0) throw Error(path + ": the genetic map is empty");
  // sort each chromosome by physical position, and check that positions
  // are unique and that genetic positions do not decrease (as tidygensel)
  for (auto& kv : by_chrom_) {
    auto& v = kv.second;
    auto by_pos = [](const std::pair<long long, double>& a,
                     const std::pair<long long, double>& b) {
      return a.first < b.first;
    };
    // (maps are usually sorted already: the sort then leaves them as they
    // are, but took a third of the time to load the map)
    if (!std::is_sorted(v.begin(), v.end(), by_pos)) {
      std::stable_sort(v.begin(), v.end(), by_pos);
    }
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
