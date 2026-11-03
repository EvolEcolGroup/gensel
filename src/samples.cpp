#include "samples.h"

#include <unordered_map>
#include <unordered_set>

#include "vcf.h"
#include "util.h"

namespace gensel {

namespace {

void check_unique(const std::vector<std::string>& samples,
                  const std::string& file) {
  std::unordered_set<std::string> seen;
  for (const std::string& s : samples) {
    if (!seen.insert(s).second) {
      throw Error(file + ": sample '" + s + "' appears more than once");
    }
  }
}

// a population name is used in output file names
void check_pop_name(const std::string& name, const std::string& file) {
  if (name.empty() || name == "." || name == ".." ||
      name.find_first_of("/\\") != std::string::npos) {
    throw Error(file + ": invalid population name '" + name +
                "' (it is used in the names of the output files)");
  }
}

struct PopsFile {
  std::vector<std::string> pop_names; // in order of first appearance
  std::unordered_map<std::string, int> pop_of_sample;
};

PopsFile read_pops(const std::string& path) {
  PopsFile pf;
  std::unordered_map<std::string, int> pop_index;
  LineReader in(path);
  const char* line;
  size_t len;
  while (in.next(line, len)) {
    std::string_view sv(line, len);
    // tab separated (so that names may contain spaces), or whitespace
    // separated if the line has no tab
    std::vector<std::string> f = (sv.find('\t') != std::string_view::npos)
                                   ? split_char(sv, '\t')
                                   : split_ws(sv);
    if (f.empty() || (f.size() == 1 && f[0].empty())) continue;
    if (!f[0].empty() && f[0][0] == '#') continue;
    if (f.size() != 2 || f[0].empty() || f[1].empty()) {
      throw Error(path + ", line " + std::to_string(in.line_number()) +
                  ": expected two columns (sample and population, separated "
                  "by a tab), found " + std::to_string(f.size()));
    }
    check_pop_name(f[1], path);
    auto it = pop_index.find(f[1]);
    int k;
    if (it == pop_index.end()) {
      k = static_cast<int>(pf.pop_names.size());
      pop_index[f[1]] = k;
      pf.pop_names.push_back(f[1]);
    } else {
      k = it->second;
    }
    if (!pf.pop_of_sample.emplace(f[0], k).second) {
      throw Error(path + ": sample '" + f[0] + "' is listed more than once");
    }
  }
  if (pf.pop_names.empty()) throw Error(path + ": no samples listed");
  return pf;
}

} // namespace

SampleLayout make_layout(const Options& opt,
                         const std::vector<std::string>& samples,
                         const std::vector<std::string>* ref_samples) {
  SampleLayout L;
  L.n_vcf_samples = samples.size();
  check_unique(samples, opt.vcf);
  if (samples.empty()) throw Error(opt.vcf + ": the VCF has no samples");
  L.row_of_sample.assign(samples.size(), -1);

  if (opt.is_xp() && ref_samples != nullptr) {
    // two files: all samples of --vcf are population A, those of --vcf-ref
    // population B
    check_unique(*ref_samples, opt.vcf_ref);
    if (ref_samples->empty()) {
      throw Error(opt.vcf_ref + ": the VCF has no samples");
    }
    L.n_vcf_ref_samples = ref_samples->size();
    L.row_of_sample_ref.assign(ref_samples->size(), -1);
    L.pops.resize(2);
    L.pops[0].name = "A";
    L.pops[1].name = "B";
    for (size_t i = 0; i < samples.size(); i++) {
      L.row_of_sample[i] = L.nrow;
      L.pops[0].rows.push_back(L.nrow);
      L.row_group.push_back(0);
      L.nrow++;
    }
    for (size_t i = 0; i < ref_samples->size(); i++) {
      L.row_of_sample_ref[i] = L.nrow;
      L.pops[1].rows.push_back(L.nrow);
      L.row_group.push_back(1);
      L.nrow++;
    }
    return L;
  }

  if (opt.pops_file.empty()) {
    // single-population statistics on all the samples
    L.pops.resize(1);
    for (size_t i = 0; i < samples.size(); i++) {
      L.row_of_sample[i] = L.nrow;
      L.pops[0].rows.push_back(L.nrow);
      L.row_group.push_back(0);
      L.nrow++;
    }
    return L;
  }

  PopsFile pf = read_pops(opt.pops_file);
  // populations to analyse, in order
  std::vector<std::string> wanted;
  if (opt.is_xp()) {
    if (!opt.pop_a.empty()) {
      wanted = {opt.pop_a, opt.pop_b};
    } else if (pf.pop_names.size() == 2) {
      wanted = pf.pop_names;
    } else {
      throw Error(opt.pops_file + " lists " +
                  std::to_string(pf.pop_names.size()) +
                  " populations: set --pop-a and --pop-b");
    }
    if (wanted[0] == wanted[1]) {
      throw Error("--pop-a and --pop-b should be different populations");
    }
  } else {
    wanted = opt.pops.empty() ? pf.pop_names : opt.pops;
  }
  // index in wanted of each population of the file (-1 if not analysed)
  std::vector<int> group_of_pop(pf.pop_names.size(), -1);
  for (size_t k = 0; k < wanted.size(); k++) {
    int found = -1;
    for (size_t j = 0; j < pf.pop_names.size(); j++) {
      if (pf.pop_names[j] == wanted[k]) found = static_cast<int>(j);
    }
    if (found < 0) {
      throw Error("population '" + wanted[k] + "' is not in " +
                  opt.pops_file);
    }
    if (group_of_pop[found] >= 0) {
      throw Error("population '" + wanted[k] + "' is requested twice");
    }
    group_of_pop[found] = static_cast<int>(k);
  }
  L.pops.resize(wanted.size());
  for (size_t k = 0; k < wanted.size(); k++) L.pops[k].name = wanted[k];

  std::unordered_set<std::string> in_vcf(samples.begin(), samples.end());
  for (const auto& kv : pf.pop_of_sample) {
    if (!in_vcf.count(kv.first)) {
      L.n_pops_absent++;
      if (L.absent_examples.size() < 5) L.absent_examples.push_back(kv.first);
    }
  }
  for (size_t i = 0; i < samples.size(); i++) {
    auto it = pf.pop_of_sample.find(samples[i]);
    if (it == pf.pop_of_sample.end()) {
      L.n_not_in_pops++;
      continue;
    }
    int g = group_of_pop[it->second];
    if (g < 0) continue;
    L.row_of_sample[i] = L.nrow;
    L.pops[g].rows.push_back(L.nrow);
    L.row_group.push_back(g);
    L.nrow++;
  }
  for (const Population& p : L.pops) {
    if (p.rows.empty()) {
      throw Error("population '" + p.name + "' has no samples in " + opt.vcf);
    }
  }
  return L;
}

} // namespace gensel
