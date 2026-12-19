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

// the role slots of the layout (SampleLayout::n_roles), once the groups are
// set
void set_roles(const Options& opt, SampleLayout& L) {
  const int G = static_cast<int>(L.pops.size());
  L.n_roles = G;
  if (opt.mixed()) {
    L.n_roles = G + 1;
    L.xp_slot = G;
  } else if (opt.has_xp()) {
    L.xp_slot = 0;
  }
  L.slot_group.clear();
  for (int g = 0; g < G; g++) L.slot_group.push_back(g);
  if (opt.mixed()) L.slot_group.push_back(-1);
  // the slots of the other loci sets
  L.n_sets = static_cast<int>(opt.loci_sets().size());
  L.set_base = L.n_roles;
  for (int k = 1; k < L.n_sets; k++) {
    for (int g = 0; g < L.n_single; g++) L.slot_group.push_back(g);
  }
  if (L.n_sets > 1) L.n_roles += (L.n_sets - 1) * L.n_single;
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
    L.xp_a = 0;
    L.xp_b = 1;
    set_roles(opt, L);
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
    L.n_single = 1;
    set_roles(opt, L);
    return L;
  }

  PopsFile pf = read_pops(opt.pops_file);
  // populations to analyse, in order
  // (those of the single-population statistics, then those of the XP pair
  // not among them)
  std::vector<std::string> wanted;
  if (opt.has_single()) {
    wanted = opt.pops.empty() ? pf.pop_names : opt.pops;
  }
  const size_t n_single = wanted.size();
  std::string pop_a, pop_b;
  if (opt.has_xp()) {
    if (!opt.pop_a.empty()) {
      pop_a = opt.pop_a;
      pop_b = opt.pop_b;
    } else if (pf.pop_names.size() == 2) {
      pop_a = pf.pop_names[0];
      pop_b = pf.pop_names[1];
    } else {
      throw Error(opt.pops_file + " lists " +
                  std::to_string(pf.pop_names.size()) +
                  " populations: set --pop-a and --pop-b");
    }
    if (pop_a == pop_b) {
      throw Error("--pop-a and --pop-b should be different populations");
    }
    for (const std::string& p : {pop_a, pop_b}) {
      bool there = false;
      for (size_t k = 0; k < n_single; k++) there |= wanted[k] == p;
      if (!there) wanted.push_back(p);
    }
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
  for (size_t k = 0; k < wanted.size(); k++) {
    L.pops[k].name = wanted[k];
    if (opt.has_xp() && wanted[k] == pop_a) L.xp_a = static_cast<int>(k);
    if (opt.has_xp() && wanted[k] == pop_b) L.xp_b = static_cast<int>(k);
  }
  L.n_single = static_cast<int>(n_single);
  set_roles(opt, L);
  std::unordered_set<std::string> in_vcf(samples.begin(), samples.end());
  for (const auto& kv : pf.pop_of_sample) {
    if (!in_vcf.count(kv.first)) {
      L.n_pops_absent++;
      if (L.absent_examples.size() < 5) L.absent_examples.push_back(kv.first);
    }
  }
  // the population of each sample of the VCF (-1 if not analysed)
  std::vector<int> group_of_sample(samples.size(), -1);
  for (size_t i = 0; i < samples.size(); i++) {
    auto it = pf.pop_of_sample.find(samples[i]);
    if (it == pf.pop_of_sample.end()) {
      L.n_not_in_pops++;
      continue;
    }
    group_of_sample[i] = group_of_pop[it->second];
  }
  // The rows are numbered population by population (in VCF order within
  // each), not in VCF order: the XP pair first (A, then B), then the other
  // populations in order. The samples of a population then occupy
  // consecutive rows, and the two of the XP pair one run of rows, so that
  // each task of the kernel reads one contiguous range of every column
  // (VCF files often list the samples by name, which interleaves the
  // populations). The results do not depend on the order of the rows.
  std::vector<int> row_order;
  if (L.xp_a >= 0) {
    row_order.push_back(L.xp_a);
    row_order.push_back(L.xp_b);
  }
  for (int g = 0; g < static_cast<int>(L.pops.size()); g++) {
    if (g != L.xp_a && g != L.xp_b) row_order.push_back(g);
  }
  for (int g : row_order) {
    for (size_t i = 0; i < samples.size(); i++) {
      if (group_of_sample[i] != g) continue;
      L.row_of_sample[i] = L.nrow;
      L.pops[g].rows.push_back(L.nrow);
      L.row_group.push_back(g);
      L.nrow++;
    }
  }
  for (const Population& p : L.pops) {
    if (p.rows.empty()) {
      throw Error("population '" + p.name + "' has no samples in " + opt.vcf);
    }
  }
  return L;
}

} // namespace gensel
