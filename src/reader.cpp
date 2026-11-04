#include "reader.h"

#include <cctype>
#include <cmath>
#include <cstring>

namespace gensel {

void ChromData::clear() {
  name.clear();
  pos.clear();
  id_end.clear();
  ids.clear();
  n_alt.clear();
  n_valid.clear();
  retained.clear();
  core.clear();
  col.clear();
  geno.clear();
  ncol = 0;
  gpos.clear();
}

InputReader::InputReader(const Options& opt, const SampleLayout& layout,
                         VcfFile& vcf, VcfFile* ref, const GeneticMap* map)
    : opt_(opt), L_(layout), vcf_(vcf), ref_(ref), map_(map) {
  pending_.col.assign(L_.nrow, G_MISSING);
  // iHH12 needs phased data; --unphased accepts any
  if (opt_.stat == Stat::IHH12) {
    mode_ = 1;
  } else if (opt_.unphased) {
    mode_ = 2;
  }
}

// read the next record of each file (they must describe the same sites)
bool InputReader::advance() {
  bool a = vcf_.next_record();
  if (ref_ != nullptr) {
    bool b = ref_->next_record();
    if (a != b) {
      throw Error(std::string(a ? opt_.vcf_ref : opt_.vcf) +
                  " has fewer records than " + (a ? opt_.vcf : opt_.vcf_ref) +
                  " (the two files must have the same sites, in the same "
                  "order)");
    }
    if (a && (vcf_.chrom() != ref_->chrom() || vcf_.pos() != ref_->pos())) {
      throw Error("--vcf and --vcf-ref have different sites (" +
                  vcf_.where() + "; " + ref_->where() +
                  "): the two files must have the same sites, in the same "
                  "order");
    }
  }
  if (a) stats_.records++;
  return a;
}

static bool same_base(char a, char b) {
  return std::toupper(static_cast<unsigned char>(a)) ==
         std::toupper(static_cast<unsigned char>(b));
}

bool InputReader::current_is_snp() {
  if (!vcf_.is_biallelic_snp()) return false;
  if (ref_ == nullptr) return true;
  if (!ref_->is_biallelic_snp()) return false;
  // the same alleles in both files (ALT "." means no alternate allele)
  char a1 = vcf_.alt()[0], a2 = ref_->alt()[0];
  if (!same_base(vcf_.ref()[0], ref_->ref()[0]) ||
      (a1 != '.' && a2 != '.' && !same_base(a1, a2))) {
    throw Error("--vcf and --vcf-ref have different alleles at " +
                site_label(vcf_.chrom(), vcf_.pos(), vcf_.id()));
  }
  return true;
}

void InputReader::on_unphased(const VcfFile& f, size_t sample) {
  if (!unphased_seen_) {
    unphased_seen_ = true;
    unphased_where_ = "sample " + f.samples()[sample] + " at " +
                      site_label(f.chrom(), f.pos(), f.id());
  }
  if (mode_ == 1) {
    if (opt_.stat == Stat::IHH12) {
      throw Error("iHH12 needs phased genotypes, but " + f.where() +
                  " has an unphased genotype ('/') for sample " +
                  f.samples()[sample]);
    }
    throw Error("the genotypes of the first chromosome are all phased "
                "('|'), and phased statistics are being computed, but " +
                f.where() + " has an unphased genotype ('/') for sample " +
                f.samples()[sample] +
                "; use --unphased to compute the unphased statistics");
  }
}

void InputReader::decode_current() {
  pending_.valid = true;
  pending_.dropped = false;
  pending_.pos = vcf_.pos();
  pending_.id.assign(vcf_.id().data(), vcf_.id().size());
  DecodeInfo info = vcf_.decode(L_.row_of_sample, pending_.col.data());
  if (info.n_unphased > 0) on_unphased(vcf_, info.first_unphased);
  if (ref_ != nullptr) {
    info = ref_->decode(L_.row_of_sample_ref, pending_.col.data());
    if (info.n_unphased > 0) on_unphased(*ref_, info.first_unphased);
  }
}

// add the pending site to the chromosome (unless it was dropped)
void InputReader::commit(ChromData& cd) {
  Pending& p = pending_;
  p.valid = false;
  if (p.dropped) return;
  const int G = cd.n_groups;
  count_alleles(p.col.data(), L_.row_group, G, counts_);
  bool any_missing = false;
  for (int g = 0; g < G; g++) any_missing |= counts_.n_missing[g] > 0;
  if (any_missing && opt_.skip_missing_sites) {
    stats_.missing++;
    return;
  }
  bool stored = false;
  for (int g = 0; g < G; g++) {
    // tidygensel's rules: whether the site is used to build the haplotypes
    // of population g, and whether it is a core (XP statistics: one role
    // for the two populations, from the counts of both)
    const int first = opt_.is_xp() ? 0 : g;
    const ehh::LocusRole role =
      ehh::locus_role(opt_.stat, &counts_.n_alt[first],
                      &counts_.n_valid[first], opt_.maf, opt_.keep_low_freq);
    const bool ret = role.retained;
    if (ret && counts_.n_missing[g] > 0) {
      std::string pop = L_.pops[g].name;
      throw Error(
        "site " + site_label(cd.name, p.pos, p.id) + " has " +
        std::to_string(static_cast<long long>(counts_.n_missing[g])) +
        " missing genotype(s)" + (pop.empty() ? "" : " in population " + pop) +
        "; EHH-based statistics need complete data: remove or impute the "
        "sites with missing genotypes, or use --skip-missing-sites to skip "
        "them");
    }
    cd.retained.push_back(ret ? 1 : 0);
    cd.core.push_back(role.core ? 1 : 0);
    cd.n_alt.push_back(counts_.n_alt[g]);
    cd.n_valid.push_back(counts_.n_valid[g]);
    stored |= ret;
  }
  cd.pos.push_back(p.pos);
  cd.ids += p.id;
  cd.id_end.push_back(cd.ids.size());
  if (stored) {
    std::memcpy(cd.geno.append(cd.nrow), p.col.data(), cd.nrow);
    cd.col.push_back(static_cast<int>(cd.ncol++));
    stats_.stored++;
  } else {
    cd.col.push_back(-1);
  }
  stats_.sites++;
}

void InputReader::finish_chromosome(ChromData& cd) {
  cd.gpos.assign(cd.ncol, 0.0);
  bool genetic = opt_.uses_map() && !opt_.pmap;
  for (size_t k = 0; k < cd.n_sites(); k++) {
    int c = cd.col[k];
    if (c < 0) continue;
    if (genetic) {
      double g;
      if (!map_->lookup(cd.name, cd.pos[k], g)) {
        throw Error("site " + site_label(cd.name, cd.pos[k], cd.id(k)) +
                    " is not in the genetic map " + map_->path() +
                    " (each site used needs a row with the same chromosome "
                    "and position)");
      }
      cd.gpos[c] = g;
    } else {
      // as selscan's --pmap (and tidygensel's map = "physical"), physical
      // positions in Mb, so that the integrals are on selscan's scale
      // (gaps and --max-extend still use bp, from pos)
      cd.gpos[c] = static_cast<double>(cd.pos[k]) / 1e6;
    }
  }
  if (genetic && cd.ncol > 1) {
    // a chromosome without a map would silently give zero integrals
    bool flat = true;
    for (size_t c = 1; c < cd.ncol && flat; c++) {
      flat = cd.gpos[c] == cd.gpos[0];
    }
    if (flat) {
      throw Error("chromosome " + cd.name + " has no genetic map (all the "
                  "genetic positions of its sites are equal); use --pmap, "
                  "or remove it");
    }
  }
  finished_.insert(cd.name);
  stats_.chromosomes++;
}

bool InputReader::next_chromosome(ChromData& cd) {
  cd.clear();
  cd.n_groups = static_cast<int>(L_.pops.size());
  cd.nrow = static_cast<size_t>(L_.nrow);
  if (done_) return false;
  bool started = false;
  while (true) {
    if (!have_record_) {
      if (!advance()) {
        done_ = true;
        break;
      }
      have_record_ = true;
    }
    if (!current_is_snp()) {
      stats_.not_snp++;
      have_record_ = false;
      continue;
    }
    std::string_view chrom = vcf_.chrom();
    if (!started) {
      cd.name.assign(chrom.data(), chrom.size());
      if (finished_.count(cd.name)) {
        throw Error(vcf_.where() + ": chromosome " + cd.name +
                    " appears again after other chromosomes (the VCF must "
                    "be sorted, e.g. with bcftools sort)");
      }
      started = true;
    } else if (chrom != cd.name) {
      break; // the record starts the next chromosome
    }
    long long pos = vcf_.pos();
    if (pending_.valid) {
      if (pos < pending_.pos) {
        throw Error(vcf_.where() + ": the positions are not sorted (" +
                    std::to_string(pos) + " after " +
                    std::to_string(pending_.pos) +
                    "); sort the VCF, e.g. with bcftools sort");
      }
      if (pos == pending_.pos) {
        if (!opt_.skip_duplicates) {
          throw Error(vcf_.where() + ": duplicated position (two biallelic "
                      "SNPs at " + site_label(cd.name, pos, "") +
                      "); remove the duplicates, or use --skip-duplicates "
                      "to skip all the sites at duplicated positions");
        }
        if (!pending_.dropped) {
          pending_.dropped = true;
          stats_.duplicates++;
        }
        stats_.duplicates++;
        have_record_ = false;
        continue;
      }
      commit(cd);
    }
    decode_current();
    have_record_ = false;
  }
  if (!started) return false;
  if (pending_.valid) commit(cd);
  finish_chromosome(cd);
  return true;
}

} // namespace gensel
