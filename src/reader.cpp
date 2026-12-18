#include "reader.h"

#include <algorithm>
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
  missing_index.clear();
  missing.clear();
  ncol = 0;
  gpos.clear();
}

InputReader::InputReader(const Options& opt, const SampleLayout& layout,
                         VcfFile& vcf, VcfFile* ref, const GeneticMap* map)
    : opt_(opt), L_(layout), vcf_(vcf), ref_(ref), map_(map) {
  first_row_a_ = consecutive_rows(L_.row_of_sample);
  if (ref_ != nullptr) first_row_b_ = consecutive_rows(L_.row_of_sample_ref);
  group_runs_ = group_runs(L_.row_group);
  for (Stat s : opt_.stats) {
    if (ehh::is_xp(s)) {
      xp_stat_ = s;
    } else {
      single_stat_ = s;
    }
  }
  sets_ = opt_.loci_sets();
  if (sets_.empty()) sets_.push_back(LociSet{opt_.maf, opt_.keep_low_freq});
  // iHH12 needs phased data; --unphased accepts any
  if (opt_.has(Stat::IHH12)) {
    mode_ = 1;
  } else if (opt_.unphased) {
    mode_ = 2;
  }
}

static bool same_base(char a, char b) {
  return std::toupper(static_cast<unsigned char>(a)) ==
         std::toupper(static_cast<unsigned char>(b));
}

void InputReader::on_unphased(const VcfFile& f, const VcfRecord& rec,
                              size_t sample) {
  if (!unphased_seen_) {
    unphased_seen_ = true;
    unphased_where_ = "sample " + f.samples()[sample] + " at " +
                      site_label(rec.chrom, rec.pos, rec.id);
  }
  if (mode_ == 1) {
    if (opt_.has(Stat::IHH12)) {
      throw Error("iHH12 needs phased genotypes, but " + f.where(rec) +
                  " has an unphased genotype ('/') for sample " +
                  f.samples()[sample]);
    }
    throw Error("the genotypes of the first chromosome are all phased "
                "('|'), and phased statistics are being computed, but " +
                f.where(rec) + " has an unphased genotype ('/') for sample " +
                f.samples()[sample] +
                "; use --unphased to compute the unphased statistics");
  }
}

void InputReader::process_batch_item(size_t k, int n_groups,
                                     AlleleCounts& tl_counts,
                                     std::string& tl_err) {
  const BatchItem& item = batch_[k];
  const size_t nrow = static_cast<size_t>(L_.nrow);
  batch_err_src_[k] = 0;
  batch_stored_[k] = 0;
  batch_has_mask_[k] = 0;
  // the genotypes are decoded straight into the column of the item in the
  // batch (kept only if the site is stored)
  unsigned char* col = (nrow > 0) ? &batch_cols_[k * nrow] : nullptr;

  if (!vcf_.decode_record(item.rec_a, L_.row_of_sample, first_row_a_, col,
                          batch_info_a_[k], tl_err)) {
    batch_err_src_[k] = 1;
    batch_err_[k] = tl_err;
    return;
  }
  if (ref_ != nullptr) {
    if (!ref_->decode_record(item.rec_b, L_.row_of_sample_ref, first_row_b_,
                             col,
                             batch_info_b_[k], tl_err)) {
      batch_err_src_[k] = 2;
      batch_err_[k] = tl_err;
      return;
    }
  }
  if (item.dropped) return;

  count_alleles(col, group_runs_, n_groups, tl_counts);
  const size_t base = k * static_cast<size_t>(n_groups);
  bool any_missing = false;
  for (int g = 0; g < n_groups; g++) {
    batch_n_alt_[base + g] = tl_counts.n_alt[g];
    batch_n_valid_[base + g] = tl_counts.n_valid[g];
    batch_n_missing_[base + g] = tl_counts.n_missing[g];
    any_missing |= tl_counts.n_missing[g] > 0;
  }
  if (any_missing && opt_.skip_missing_sites) return;

  bool stored = false;
  const size_t rbase = k * static_cast<size_t>(L_.n_roles);
  const bool only_xp = opt_.is_xp();
  for (int g = 0; g < n_groups; g++) {
    // tidygensel's rules: whether the site is used to build the haplotypes
    // of population g, and whether it is a core (only XP statistics: one
    // role for the two populations, from the counts of both; the
    // populations only of the XP pair have no role of their own)
    ehh::LocusRole role{false, false};
    if (only_xp) {
      role = ehh::locus_role(xp_stat_, &tl_counts.n_alt[0],
                             &tl_counts.n_valid[0], opt_.maf,
                             opt_.keep_low_freq);
    } else if (g < L_.n_single) {
      role = ehh::locus_role(single_stat_, &tl_counts.n_alt[g],
                             &tl_counts.n_valid[g], sets_[0].maf,
                             sets_[0].keep_low_freq);
    }
    batch_retained_[rbase + g] = role.retained ? 1 : 0;
    batch_core_[rbase + g] = role.core ? 1 : 0;
    stored |= role.retained;
  }
  // the roles in the other loci sets (single-population runs with another
  // maf or keep-low-freq)
  for (int s = 1; s < L_.n_sets; s++) {
    for (int g = 0; g < L_.n_single; g++) {
      const ehh::LocusRole role = ehh::locus_role(
        single_stat_, &tl_counts.n_alt[g], &tl_counts.n_valid[g],
        sets_[s].maf, sets_[s].keep_low_freq);
      const size_t i = rbase + L_.single_slot(s, g);
      batch_retained_[i] = role.retained ? 1 : 0;
      batch_core_[i] = role.core ? 1 : 0;
      stored |= role.retained;
    }
  }
  if (opt_.mixed()) {
    // both kinds of statistics: the role of the site for the XP pair
    const double n_alt[2] = {tl_counts.n_alt[L_.xp_a],
                             tl_counts.n_alt[L_.xp_b]};
    const double n_valid[2] = {tl_counts.n_valid[L_.xp_a],
                               tl_counts.n_valid[L_.xp_b]};
    const ehh::LocusRole role =
      ehh::locus_role(xp_stat_, n_alt, n_valid, opt_.maf, opt_.keep_low_freq);
    batch_retained_[rbase + L_.xp_slot] = role.retained ? 1 : 0;
    batch_core_[rbase + L_.xp_slot] = role.core ? 1 : 0;
    stored |= role.retained;
  }
  batch_stored_[k] = stored ? 1 : 0;
  if (stored && nrow > 0) {
    // the packed column, and the missing mask if a genotype is missing
    // (commit_site() refuses the site if one is missing in a population
    // that uses it, but the others may have some)
    pack_column(col, nrow, &batch_packed_[k * packed_words(nrow)]);
    if (any_missing) {
      batch_has_mask_[k] = missing_mask(col, nrow,
                                        &batch_mask_[k * mask_words(nrow)]);
    }
  }
}

void InputReader::commit_site(ChromData& cd, long long pos,
                              std::string_view id, bool dropped, bool stored,
                              const double* n_alt, const double* n_valid,
                              const double* n_missing,
                              const unsigned char* retained,
                              const unsigned char* core,
                              const uint64_t* packed, const uint64_t* mask) {
  if (dropped) return;
  const int G = cd.n_groups;
  const int R = cd.n_roles;
  bool any_missing = false;
  for (int g = 0; g < G; g++) any_missing |= n_missing[g] > 0;
  if (any_missing && opt_.skip_missing_sites) {
    stats_.missing++;
    return;
  }
  for (int r = 0; r < R; r++) {
    if (!retained[r]) continue;
    // the population(s) of slot r (the slot of the XP pair: both)
    int g = L_.slot_group[r];
    if (g < 0) g = (n_missing[L_.xp_a] > 0) ? L_.xp_a : L_.xp_b;
    if (n_missing[g] > 0) {
      std::string pop = L_.pops[g].name;
      throw Error(
        "site " + site_label(cd.name, pos, id) + " has " +
        std::to_string(static_cast<long long>(n_missing[g])) +
        " missing genotype(s)" + (pop.empty() ? "" : " in population " + pop) +
        "; EHH-based statistics need complete data: remove or impute the "
        "sites with missing genotypes, or use --skip-missing-sites to skip "
        "them");
    }
  }
  for (int r = 0; r < R; r++) {
    cd.retained.push_back(retained[r]);
    cd.core.push_back(core[r]);
  }
  for (int g = 0; g < G; g++) {
    cd.n_alt.push_back(n_alt[g]);
    cd.n_valid.push_back(n_valid[g]);
  }
  cd.pos.push_back(pos);
  cd.ids.append(id.data(), id.size());
  cd.id_end.push_back(cd.ids.size());
  if (stored) {
    if (cd.nrow > 0) {
      const size_t n_bytes = cd.words_per_col * sizeof(uint64_t);
      if (defer_copies_) {
        // (cd.geno may move before the copy: its offset)
        copies_.emplace_back(cd.geno.size(), packed);
        cd.geno.append(n_bytes);
      } else {
        std::memcpy(cd.geno.append(n_bytes), packed, n_bytes);
      }
    }
    // the missing mask, if any (rare: serially)
    if (mask != nullptr) {
      const size_t mw = mask_words(cd.nrow);
      cd.missing_index.push_back(
        static_cast<long long>(cd.missing.size() / mw));
      cd.missing.insert(cd.missing.end(), mask, mask + mw);
    } else {
      cd.missing_index.push_back(-1);
    }
    cd.col.push_back(static_cast<int>(cd.ncol++));
    stats_.stored++;
  } else {
    cd.col.push_back(-1);
  }
  stats_.sites++;
}

void InputReader::copy_columns(ChromData& cd) {
  const size_t n = copies_.size();
  // (the bytes of a packed column)
  const size_t nrow = cd.words_per_col * sizeof(uint64_t);
  unsigned char* geno = cd.geno.data();
#ifdef _OPENMP
  // (the new pages of cd.geno are first written here, also in parallel)
  if (opt_.threads > 1 && n * nrow >= (static_cast<size_t>(1) << 20)) {
#pragma omp parallel for num_threads(opt_.threads) schedule(static)
    for (long i = 0; i < static_cast<long>(n); i++) {
      std::memcpy(geno + copies_[i].first, copies_[i].second, nrow);
    }
    copies_.clear();
    return;
  }
#endif
  for (size_t i = 0; i < n; i++) {
    std::memcpy(geno + copies_[i].first, copies_[i].second, nrow);
  }
  copies_.clear();
}

void InputReader::commit_pending(ChromData& cd) {
  Pending& p = pending_;
  p.valid = false;
  commit_site(cd, p.pos, p.id, p.dropped, p.stored, p.n_alt.data(),
              p.n_valid.data(), p.n_missing.data(), p.retained.data(),
              p.core.data(), p.packed.data(),
              p.has_mask ? p.mask.data() : nullptr);
}

void InputReader::save_pending(size_t k, int n_groups) {
  Pending& p = pending_;
  const BatchItem& item = batch_[k];
  const size_t G = static_cast<size_t>(n_groups);
  const size_t base = k * G;
  const size_t R = static_cast<size_t>(L_.n_roles);
  const size_t rbase = k * R;
  const size_t nrow = static_cast<size_t>(L_.nrow);
  p.valid = true;
  p.dropped = item.dropped;
  p.stored = batch_stored_[k] != 0;
  p.pos = item.rec_a.pos;
  p.id.assign(item.rec_a.id.data(), item.rec_a.id.size());
  if (!p.dropped) {
    p.n_alt.assign(batch_n_alt_.data() + base,
                   batch_n_alt_.data() + base + G);
    p.n_valid.assign(batch_n_valid_.data() + base,
                     batch_n_valid_.data() + base + G);
    p.n_missing.assign(batch_n_missing_.data() + base,
                       batch_n_missing_.data() + base + G);
    p.retained.assign(batch_retained_.data() + rbase,
                      batch_retained_.data() + rbase + R);
    p.core.assign(batch_core_.data() + rbase,
                  batch_core_.data() + rbase + R);
    p.has_mask = false;
    if (p.stored && nrow > 0) {
      const size_t pw = packed_words(nrow);
      p.packed.assign(&batch_packed_[k * pw], &batch_packed_[k * pw] + pw);
      if (batch_has_mask_[k]) {
        const size_t mw = mask_words(nrow);
        p.has_mask = true;
        p.mask.assign(&batch_mask_[k * mw], &batch_mask_[k * mw] + mw);
      }
    }
  }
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
  // (after an error in the previous call)
  defer_copies_ = false;
  copies_.clear();
  cd.n_groups = static_cast<int>(L_.pops.size());
  cd.n_roles = L_.n_roles;
  cd.nrow = static_cast<size_t>(L_.nrow);
  cd.words_per_col = packed_words(cd.nrow);
  // (the pages of the genotype matrix are made ready ahead of the copies
  // by all the threads)
  cd.geno.set_threads(opt_.threads);
  if (done_) return false;

  const int G = cd.n_groups;
  const size_t nrow = cd.nrow;
  // Cap temporary batch genotype storage to ~16 MB while keeping enough
  // sites per batch for parallel decoding (at least 16 per thread).
  const size_t max_batch = std::max<size_t>(
    std::max<size_t>(64, 16 * static_cast<size_t>(std::max(1, opt_.threads))),
    std::min<size_t>(4096, (static_cast<size_t>(16) << 20) /
                             std::max<size_t>(1, nrow)));

  bool started = false;
  while (true) {
    // Ensure both input files have buffered lines (safe: batch_ is empty).
    bool has_a = vcf_.ensure_record();
    if (ref_ != nullptr) {
      bool has_b = ref_->ensure_record();
      if (has_a != has_b) {
        throw Error(std::string(has_a ? opt_.vcf_ref : opt_.vcf) +
                    " has fewer records than " +
                    (has_a ? opt_.vcf : opt_.vcf_ref) +
                    " (the two files must have the same sites, in the same "
                    "order)");
      }
    }
    if (!has_a) {
      done_ = true;
      break;
    }

    // Phase 1 (serial): parse record headers from the current buffer(s)
    // without refilling, enforcing chromosome boundaries, SNP filters,
    // sortedness, and duplicate-position rules.
    batch_.clear();
    bool chrom_ended = false;
    std::string phase1_error;
    bool have_last_pos = pending_.valid;
    long long last_pos = pending_.pos;
    VcfRecord rec_a, rec_b;
    std::string err_a, err_b;

    while (batch_.size() < max_batch) {
      bool ok_a = vcf_.next_buffered_record(rec_a, err_a);
      if (!err_a.empty()) {
        phase1_error = err_a;
        break;
      }
      if (!ok_a) break;

      if (ref_ != nullptr) {
        bool ok_b = ref_->next_buffered_record(rec_b, err_b);
        if (!err_b.empty()) {
          phase1_error = err_b;
          break;
        }
        if (!ok_b) {
          // ref_'s buffer ran out before vcf_'s: put rec_a back and refill
          // ref_ on the next outer iteration after decoding this batch.
          vcf_.unget_buffered();
          break;
        }
        if (rec_a.chrom != rec_b.chrom || rec_a.pos != rec_b.pos) {
          phase1_error =
            "--vcf and --vcf-ref have different sites (" + vcf_.where(rec_a) +
            "; " + ref_->where(rec_b) +
            "): the two files must have the same sites, in the same order";
          break;
        }
      }

      stats_.records++;
      if (!rec_a.is_biallelic_snp() ||
          (ref_ != nullptr && !rec_b.is_biallelic_snp())) {
        stats_.not_snp++;
        continue;
      }
      if (ref_ != nullptr) {
        char a1 = rec_a.alt[0], a2 = rec_b.alt[0];
        if (!same_base(rec_a.ref[0], rec_b.ref[0]) ||
            (a1 != '.' && a2 != '.' && !same_base(a1, a2))) {
          phase1_error = "--vcf and --vcf-ref have different alleles at " +
                         site_label(rec_a.chrom, rec_a.pos, rec_a.id);
          break;
        }
      }

      if (!started) {
        cd.name.assign(rec_a.chrom.data(), rec_a.chrom.size());
        if (finished_.count(cd.name)) {
          throw Error(vcf_.where(rec_a) + ": chromosome " + cd.name +
                      " appears again after other chromosomes (the VCF must "
                      "be sorted, e.g. with bcftools sort)");
        }
        started = true;
      } else if (rec_a.chrom != cd.name) {
        vcf_.unget_buffered();
        if (ref_ != nullptr) ref_->unget_buffered();
        stats_.records--;
        chrom_ended = true;
        break;
      }

      long long pos = rec_a.pos;
      if (have_last_pos) {
        if (pos < last_pos) {
          phase1_error = vcf_.where(rec_a) + ": the positions are not sorted (" +
                         std::to_string(pos) + " after " +
                         std::to_string(last_pos) +
                         "); sort the VCF, e.g. with bcftools sort";
          break;
        }
        if (pos == last_pos) {
          if (!opt_.skip_duplicates) {
            phase1_error =
              vcf_.where(rec_a) + ": duplicated position (two biallelic SNPs at " +
              site_label(cd.name, pos, "") +
              "); remove the duplicates, or use --skip-duplicates to skip all "
              "the sites at duplicated positions";
            break;
          }
          if (batch_.empty()) {
            if (!pending_.dropped) {
              pending_.dropped = true;
              stats_.duplicates++;
            }
          } else {
            if (!batch_.back().dropped) {
              batch_.back().dropped = true;
              stats_.duplicates++;
            }
          }
          stats_.duplicates++;
          continue;
        }
      }

      batch_.push_back(BatchItem{rec_a, rec_b, false});
      have_last_pos = true;
      last_pos = pos;
    }

    // Commit the pending site from the previous batch once a strictly greater
    // position (or the end of the chromosome) has been seen.
    if (pending_.valid && (!batch_.empty() || chrom_ended)) {
      commit_pending(cd);
    }

    // Phase 2 (parallel): decode genotypes, count alleles, and determine
    // locus roles for all items in the batch.
    const size_t K = batch_.size();
    if (K > 0) {
      const size_t KG = K * static_cast<size_t>(G);
      const size_t KR = K * static_cast<size_t>(cd.n_roles);
      const size_t Knrow = K * nrow;
      if (batch_info_a_.size() < K) batch_info_a_.resize(K);
      if (ref_ != nullptr && batch_info_b_.size() < K) batch_info_b_.resize(K);
      if (batch_err_src_.size() < K) batch_err_src_.resize(K);
      if (batch_err_.size() < K) batch_err_.resize(K);
      if (batch_n_alt_.size() < KG) batch_n_alt_.resize(KG);
      if (batch_n_valid_.size() < KG) batch_n_valid_.resize(KG);
      if (batch_n_missing_.size() < KG) batch_n_missing_.resize(KG);
      if (batch_retained_.size() < KR) batch_retained_.resize(KR);
      if (batch_core_.size() < KR) batch_core_.resize(KR);
      if (batch_stored_.size() < K) batch_stored_.resize(K);
      if (batch_cols_.size() < Knrow) batch_cols_.resize(Knrow);
      if (batch_packed_.size() < K * packed_words(nrow)) {
        batch_packed_.resize(K * packed_words(nrow));
      }
      if (batch_mask_.size() < K * mask_words(nrow)) {
        batch_mask_.resize(K * mask_words(nrow));
      }
      if (batch_has_mask_.size() < K) batch_has_mask_.resize(K);

#ifdef _OPENMP
      if (opt_.threads > 1 && K >= 2) {
        // (records of many samples come a few per batch: smaller pieces)
        const int piece = static_cast<int>(std::max<size_t>(
          1, std::min<size_t>(16, K / (4 * static_cast<size_t>(opt_.threads)))));
#pragma omp parallel num_threads(opt_.threads)
        {
          AlleleCounts tl_counts;
          std::string tl_err;
#pragma omp for schedule(dynamic, piece)
          for (long idx = 0; idx < static_cast<long>(K); idx++) {
            process_batch_item(static_cast<size_t>(idx), G, tl_counts, tl_err);
          }
        }
      } else
#endif
      {
        AlleleCounts tl_counts;
        std::string tl_err;
        for (size_t k = 0; k < K; k++) {
          process_batch_item(k, G, tl_counts, tl_err);
        }
      }

      // Phase 3 (serial): check errors and unphased genotypes in exact file
      // order, and commit sites to ChromData (their genotypes are copied
      // after the loop, in parallel).
      defer_copies_ = true;
      for (size_t k = 0; k < K; k++) {
        const BatchItem& item = batch_[k];
        if (batch_err_src_[k] == 1) {
          throw Error(batch_err_[k]);
        }
        if (batch_info_a_[k].n_unphased > 0) {
          on_unphased(vcf_, item.rec_a, batch_info_a_[k].first_unphased);
        }
        if (batch_err_src_[k] == 2) {
          throw Error(batch_err_[k]);
        }
        if (ref_ != nullptr && batch_info_b_[k].n_unphased > 0) {
          on_unphased(*ref_, item.rec_b, batch_info_b_[k].first_unphased);
        }

        const size_t base = k * static_cast<size_t>(G);
        const size_t rbase = k * static_cast<size_t>(cd.n_roles);
        if (k + 1 < K || chrom_ended) {
          commit_site(cd, item.rec_a.pos, item.rec_a.id, item.dropped,
                      batch_stored_[k] != 0, &batch_n_alt_[base],
                      &batch_n_valid_[base], &batch_n_missing_[base],
                      &batch_retained_[rbase], &batch_core_[rbase],
                      nrow > 0 ? &batch_packed_[k * packed_words(nrow)]
                               : nullptr,
                      batch_has_mask_[k] ? &batch_mask_[k * mask_words(nrow)]
                                         : nullptr);
        } else if (!phase1_error.empty()) {
          // A Phase-1 error occurred immediately after this last item (e.g.
          // unsorted or duplicated position): throw before committing it,
          // matching single-record semantics.
          throw Error(phase1_error);
        } else {
          save_pending(k, G);
        }
      }
      defer_copies_ = false;
      copy_columns(cd);
    }

    if (!phase1_error.empty()) {
      throw Error(phase1_error);
    }
    if (chrom_ended) break;
  }

  if (!started) return false;
  if (pending_.valid) commit_pending(cd);
  finish_chromosome(cd);
  return true;
}

} // namespace gensel
