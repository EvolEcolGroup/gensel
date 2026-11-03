// Genetic map in selscan's format: one row per site, with chromosome, id,
// genetic position and physical position (whitespace-separated); sites are
// matched by chromosome and physical position.
#ifndef GENSEL_GENETIC_MAP_H
#define GENSEL_GENETIC_MAP_H

#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace gensel {

class GeneticMap {
 public:
  // read the map; throws an Error if a row is invalid, if a position is
  // listed twice, or if genetic positions decrease along a chromosome
  void load(const std::string& path);
  // genetic position of a site (false if the site is not in the map)
  bool lookup(const std::string& chrom, long long pos, double& gpos) const;
  size_t size() const { return n_; }
  const std::string& path() const { return path_; }

 private:
  std::string path_;
  size_t n_ = 0;
  // (physical position, genetic position), sorted by physical position
  std::unordered_map<std::string, std::vector<std::pair<long long, double>>>
    by_chrom_;
};

} // namespace gensel

#endif
