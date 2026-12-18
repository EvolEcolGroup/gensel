// Unit tests of the statuses, scores and standardisation of the loci, which
// gensel takes from tidygensel's shared code (ehh_results.h), compared with
// the values of tidygensel's R functions.
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "ehh_core.h"
#include "ehh_results.h"
#include "options.h"
#include "test_main.h"
#include "vcf.h"

using namespace gensel;

static const double NA = std::numeric_limits<double>::quiet_NaN();

namespace {

// the result of a locus as gensel computes it: its value columns (the score
// last) and its status
struct Result {
  std::vector<double> values;
  int status;
  double score() const { return values.back(); }
};

Result result(Stat s, bool phased, const double* down, const double* up,
              int st_down, int st_up) {
  Result r;
  r.values.assign(ehh::n_value_columns(s, phased), -1.0);
  r.status = ehh::locus_result(s, phased, down, up, st_down, st_up, NA,
                               r.values.data());
  return r;
}

} // namespace

TEST(combine_status) {
  CHECK_EQ(ehh::combine_status(ehh::ST_NOT_CORE, ehh::ST_NOT_CORE, true),
           int(ehh::LS_NOT_CORE));
  CHECK_EQ(ehh::combine_status(ehh::ST_OK, ehh::ST_OK, true), int(ehh::LS_OK));
  CHECK_EQ(ehh::combine_status(ehh::ST_OK, ehh::ST_OK, false),
           int(ehh::LS_ZERO_IHH));
  // the first reason to skip, downstream first
  CHECK_EQ(ehh::combine_status(ehh::ST_EDGE, ehh::ST_GAP, true),
           int(ehh::LS_EDGE));
  CHECK_EQ(ehh::combine_status(ehh::ST_OK, ehh::ST_GAP, true),
           int(ehh::LS_GAP));
  CHECK_EQ(ehh::combine_status(ehh::ST_GAP, ehh::ST_EDGE, true),
           int(ehh::LS_GAP));
  CHECK_EQ(ehh::combine_status(ehh::ST_HETS, ehh::ST_HETS, true),
           int(ehh::LS_HETS));
}

// the labels of the status column; gensel counts the loci by status code,
// and lists the counts in the log with their labels, so every code from 0 to
// n_locus_status - 1 must have one
TEST(status_labels) {
  CHECK_EQ(std::string(ehh::locus_status_label(ehh::LS_NOT_CORE)), "not_core");
  CHECK_EQ(std::string(ehh::locus_status_label(ehh::LS_OK)), "ok");
  CHECK_EQ(std::string(ehh::locus_status_label(ehh::LS_EDGE)), "edge");
  CHECK_EQ(std::string(ehh::locus_status_label(ehh::LS_GAP)), "gap");
  CHECK_EQ(std::string(ehh::locus_status_label(ehh::LS_HETS)), "hets");
  CHECK_EQ(std::string(ehh::locus_status_label(ehh::LS_TOO_FEW)), "too_few");
  CHECK_EQ(std::string(ehh::locus_status_label(ehh::LS_ZERO_IHH)), "zero_ihh");
  for (int s = 0; s < ehh::n_locus_status; s++) {
    CHECK(ehh::locus_status_label(s) != nullptr);
  }
  CHECK(ehh::locus_status_label(-1) == nullptr);
  CHECK(ehh::locus_status_label(ehh::n_locus_status) == nullptr);
}

TEST(locus_result_phased) {
  double down[2] = {1.0, 0.5}, up[2] = {2.0, 1.0};
  Result r = result(Stat::IHS, true, down, up, ehh::ST_OK, ehh::ST_OK);
  CHECK_EQ(r.status, int(ehh::LS_OK));
  CHECK_EQ(r.values.size(), 3u);
  CHECK_NEAR(r.values[0], 3.0, 1e-15);
  CHECK_NEAR(r.values[1], 1.5, 1e-15);
  CHECK_NEAR(r.score(), std::log10(2.0), 1e-15);
  // a zero integral: no score
  double down0[2] = {0.0, 0.5}, up0[2] = {0.0, 1.0};
  r = result(Stat::NSL, true, down0, up0, ehh::ST_OK, ehh::ST_OK);
  CHECK_EQ(r.status, int(ehh::LS_ZERO_IHH));
  CHECK(std::isnan(r.score()));
  CHECK_NEAR(r.values[0], 0.0, 0);
  // edge: values are NA
  r = result(Stat::IHS, true, down, up, ehh::ST_OK, ehh::ST_EDGE);
  CHECK_EQ(r.status, int(ehh::LS_EDGE));
  CHECK(std::isnan(r.values[0]) && std::isnan(r.score()));
  // a locus that is not used in the population: not_core, all values NA,
  // and no values per direction are needed
  r = result(Stat::IHS, true, nullptr, nullptr, ehh::ST_NOT_CORE,
             ehh::ST_NOT_CORE);
  CHECK_EQ(r.status, int(ehh::LS_NOT_CORE));
  for (double x : r.values) CHECK(std::isnan(x));
}

TEST(locus_result_unphased) {
  // ihh2, ihh0, ihh_not2, ihh_not0 per direction
  double down[4] = {2, 1, 1, 1}, up[4] = {2, 1, 1, 1};
  Result r = result(Stat::IHS, false, down, up, ehh::ST_OK, ehh::ST_OK);
  CHECK_EQ(r.values.size(), 7u);
  double lr2 = std::log10(4.0 / 2.0), lr0 = std::log10(2.0 / 2.0);
  CHECK_NEAR(r.values[4], lr2, 1e-15);
  CHECK_NEAR(r.values[5], lr0, 1e-15);
  CHECK_NEAR(r.score(), lr2, 1e-15); // lr2 > lr0
  double down2[4] = {1, 3, 1, 1}, up2[4] = {1, 3, 1, 1};
  r = result(Stat::IHS, false, down2, up2, ehh::ST_OK, ehh::ST_OK);
  CHECK_NEAR(r.score(), -std::log10(3.0), 1e-15); // -lr0
  r = result(Stat::IHS, false, down2, up2, ehh::ST_HETS, ehh::ST_HETS);
  CHECK_EQ(r.status, int(ehh::LS_HETS));
  r = result(Stat::NSL, false, nullptr, nullptr, ehh::ST_NOT_CORE,
             ehh::ST_NOT_CORE);
  CHECK_EQ(r.values.size(), 7u);
  CHECK_EQ(r.status, int(ehh::LS_NOT_CORE));
  for (double x : r.values) CHECK(std::isnan(x));
}

TEST(locus_result_xp_ihh12) {
  double down[2] = {1, 2}, up[2] = {3, 2};
  Result r = result(Stat::XPEHH, true, down, up, ehh::ST_OK, ehh::ST_OK);
  CHECK_NEAR(r.values[0], 4, 0);
  CHECK_NEAR(r.values[1], 4, 0);
  CHECK_NEAR(r.score(), 0, 1e-15);
  double d1[1] = {0}, u1[1] = {0};
  r = result(Stat::IHH12, true, d1, u1, ehh::ST_OK, ehh::ST_OK);
  CHECK_EQ(r.status, int(ehh::LS_OK)); // no zero check for iHH12
  CHECK_NEAR(r.score(), 0, 0);
  CHECK_EQ(ehh::value_columns(Stat::IHH12, true).size(), 1u);
  CHECK_EQ(ehh::value_columns(Stat::NSL, false)[2], std::string("sl_not2"));
  CHECK_EQ(ehh::std_column(Stat::XPNSL), std::string("xpnsl_std"));
}

// reference values from tidygensel's standardise_by_freq() (R)
TEST(standardise_by_freq_matches_R) {
  const int n = 60;
  std::vector<double> score(n), freq(n);
  for (int i = 0; i < n; i++) {
    score[i] = std::sin(i * 1.7) * 2 + (i % 7) / 3.0;
    freq[i] = ((i * 37) % 101) / 100.0;
  }
  score[4] = NA;
  score[16] = NA;
  score[22] = std::numeric_limits<double>::infinity();
  freq[30] = 1;
  freq[40] = 0.3;
  const double s1[n] = {
    -0.10602206959436963, 0.39256888728049927, 0.058664106110714397,
    -0.7426836159609923, NA, 1.0611294049393472, 0.34271362090818519,
    -1.023801057067919, 0.19557646813225199, -0.12887124687386356,
    -0.78000449883844258, 0.66797444674799034, 1.2141890812751308,
    0.0035167559899543987, -1.5590172970998757, 0.75538949130993061, NA,
    -0.23406368853694309, -0.15829627505538249, 1.0251938799107996,
    0.84399011928242174, -1.4772531139867844, NA, 0.58811571467943791,
    -0.49735387199890702, -0.59855779272507359, 1.5698025907703799,
    1.5019223921106748, -1.5758488712452507, -1.0821601919985311, NA,
    0.38195322905866269, -0.32825198864053057, 0.49139614804455445,
    1.3557670140111184, -0.99952211783941791, -1.3492035887550011,
    0.56205419522696576, 0.84512258602040713, -0.59665358669668533,
    -1.0964476524610891, 2.2147182160463821, -0.097742071661756885,
    -2.0983825715212343, -0.44967317729179979, 0.67709447677693024,
    0.15865732506704985, -0.32217703268259212, 1.3666024725330073,
    0.15705395279439993, -1.029254726378537, -1.0269350149824918,
    1.2721849572267636, 0.82253829257442934, -0.99274419309046857,
    0.37241087367277143, 1.2048759684036026, -0.36017001051485431,
    -1.751398659621447, 0.35931331621548096};
  const double s2[n] = {
    -0.58393620884048658, 0.86265622497674954, -0.48678469786054956,
    -1.115718612954705, NA, 1.4539770803160523, -0.20912207773873601,
    -1.355902167883279, 0.69717869572582103, 0.32782299832946205,
    -1.1601565170334653, 0.06255756887473142, 1.7053795802577105,
    0.52925080395488733, -1.7975752289116256, 0.072620098416507337, NA,
    -0.69088515264986883, -0.66098342867284776, 1.4225567637363077,
    1.3256721270423346, -1.7199814176289732, NA, 1.0632256361288535,
    0.09131331217193786, -0.9953350634648126, 0.72651703351780572,
    1.8393855359334936, -1.156319976173301, -1.4027590510689403,
    0.66937164069518917, 0.85176790555542758, -0.79744184306955712,
    -0.084932463678355372, 1.8505939157634337, -0.3477587550392533,
    -1.6223247541868555, -0.082609916473119716, 1.2651109755791661,
    -0.15197424355678454, -0.66460542658883626, 1.3545016557766456,
    0.35975172059507721, -1.3085501530838406, -0.87097665171123939,
    1.1544898011184923, 0.66489835024485178, -0.76448332463265412,
    0.56336649650450465, 0.66349643767054478, -0.59568666274476734,
    -1.3584184406156719, 0.56723469235920088, 1.3036693141704017,
    -0.3418324595086748, -0.184316941381961, 0.43351536144181158,
    0.21126036607017856, -1.3363787280888086, -0.24539172768561382};
  std::vector<double> r1 = ehh::standardise_by_freq(score, &freq, 4, 5, NA);
  std::vector<double> r2 = ehh::standardise_by_freq(score, nullptr, 1, 20, NA);
  for (int i = 0; i < n; i++) {
    CHECK_EQ(std::isnan(r1[i]), std::isnan(s1[i]));
    if (!std::isnan(s1[i])) CHECK_NEAR(r1[i], s1[i], 1e-12);
    CHECK_EQ(std::isnan(r2[i]), std::isnan(s2[i]));
    if (!std::isnan(s2[i])) CHECK_NEAR(r2[i], s2[i], 1e-12);
  }
  // the form that gensel's outputs use (ResultWriter::finish()): the same
  // values, and the number of loci standardised (for the log)
  std::vector<double> out(n);
  size_t n_std = ehh::standardise_by_freq(score.data(), freq.data(), n, 4, 5,
                                          NA, out.data());
  size_t n_expected = 0;
  for (int i = 0; i < n; i++) {
    n_expected += std::isnan(s1[i]) ? 0 : 1;
    CHECK_EQ(std::isnan(out[i]), std::isnan(r1[i]));
    if (!std::isnan(r1[i])) CHECK_EQ(out[i], r1[i]);
  }
  CHECK_EQ(n_std, n_expected);
  // a bin with equal scores, and too few scores
  std::vector<double> sc = {1.5, 1.5, 1.5, 1.5, 1.5, 1, 2, 3, 4, 5};
  std::vector<double> fr = {0.1, 0.1, 0.1, 0.1, 0.1, 0.6, 0.6, 0.6, 0.6, 0.6};
  std::vector<double> r3 = ehh::standardise_by_freq(sc, &fr, 2, 5, NA);
  for (int i = 0; i < 5; i++) CHECK(std::isnan(r3[i]));
  CHECK_NEAR(r3[5], -1.2649110640673518, 1e-12);
  CHECK_NEAR(r3[7], 0, 1e-15);
  std::vector<double> r4 = ehh::standardise_by_freq(sc, &fr, 2, 6, NA);
  for (int i = 0; i < 10; i++) CHECK(std::isnan(r4[i]));
}

// The packed input of the kernel, as gensel calls it (the comparison of the
// two inputs on every kind of sweep is in tidygensel's tests): the same
// results as the bytes, missing genotypes outside the task ignored and
// inside it an error, and the checks of the matrix itself (VAL_MATRIX)
TEST(kernel_packed_input) {
  const size_t nrow = 40, ncol = 50;
  const unsigned char some[4] = {G_00, G_01, G_11, G_10};
  std::vector<unsigned char> bytes(nrow * ncol);
  unsigned state = 12345;
  for (size_t k = 0; k < bytes.size(); k++) {
    state = state * 1103515245u + 12345u;
    bytes[k] = some[(state >> 16) & 3];
  }
  // missing genotypes in rows 30-39, which the task does not use
  for (size_t j = 0; j < ncol; j += 7) bytes[nrow * j + 30 + j % 10] = G_MISSING;
  // the packed copy, with the masks of the columns that have any
  const size_t wpc = packed_words(nrow), mw = mask_words(nrow);
  std::vector<uint64_t> words(wpc * ncol), masks;
  std::vector<int64_t> index(ncol, -1);
  std::vector<uint64_t> m(mw);
  for (size_t j = 0; j < ncol; j++) {
    pack_column(&bytes[nrow * j], nrow, &words[wpc * j]);
    if (missing_mask(&bytes[nrow * j], nrow, m.data())) {
      index[j] = static_cast<int64_t>(masks.size() / mw);
      masks.insert(masks.end(), m.begin(), m.end());
    }
  }
  ehh::PackedGenotypeMatrix pg;
  pg.base = words.data();
  pg.nrow = nrow;
  pg.ncol = ncol;
  pg.words_per_col = wpc;
  pg.missing_index = index.data();
  pg.missing = masks.data();
  pg.n_masks = masks.size() / mw;
  CHECK_EQ(pg.n_masks, 8u);
  // the bytes, with tidygensel's decoding
  ehh::GenotypeMatrix bg{bytes.data(), nrow, ncol};
  ehh::ByteCode code;
  for (int b = 0; b < 256; b++) code.hap1[b] = code.hap2[b] = code.dosage[b] = -1;
  code.hap1[G_00] = 0; code.hap2[G_00] = 0; code.dosage[G_00] = 0;
  code.hap1[G_01] = 0; code.hap2[G_01] = 1; code.dosage[G_01] = 1;
  code.hap1[G_11] = 1; code.hap2[G_11] = 1; code.dosage[G_11] = 2;
  code.hap1[G_10] = 1; code.hap2[G_10] = 0; code.dosage[G_10] = 1;
  for (bool phased : {true, false}) {
    ehh::ScanParams p{};
    p.stat = 0;
    p.phased = phased;
    p.cutoff = 0.05;
    p.max_extend = 1e6;
    p.gap_scale = 20000;
    p.max_gap = 2e5;
    p.trunc_ok = true;
    p.alt = false;
    p.maf = 0.05;
    p.xp = false;
    p.min_chunk = 10;
    const int vpd = ehh::values_per_direction(p);
    // one task on rows 2-29 and every locus, run with each input
    auto run = [&](bool packed, std::vector<double>& out,
                   std::vector<int>& status) {
      std::vector<ehh::ScanTask> tasks(1);
      ehh::ScanTask& t = tasks[0];
      for (size_t r = 2; r < 30; r++) t.rows.push_back(r);
      for (size_t j = 0; j < ncol; j++) {
        t.cols.push_back(j);
        t.pos.push_back(1000.0 * (j + 1));
        t.gpos.push_back(0.001 * (j + 1));
        t.is_core.push_back(1);
      }
      out.assign(ncol * 2 * vpd, NA);
      status.assign(ncol * 2, 0);
      t.out = out.data();
      t.status = status.data();
      return packed ? ehh::run_scan(pg, tasks, p, 2)
                    : ehh::run_scan(bg, tasks, p, code, 2);
    };
    std::vector<double> out_b, out_p;
    std::vector<int> st_b, st_p;
    CHECK_EQ(run(false, out_b, st_b), 0);
    CHECK_EQ(run(true, out_p, st_p), 0);
    CHECK(st_p == st_b);
    size_t n_ok = 0;
    for (size_t k = 0; k < out_b.size(); k++) {
      if (std::isnan(out_b[k])) {
        CHECK(std::isnan(out_p[k]));
      } else {
        CHECK_EQ(out_p[k], out_b[k]);
        n_ok++;
      }
    }
    CHECK(n_ok > ncol);
    // a missing genotype in the task (row 5 of column 20): an error
    masks.resize(masks.size() + mw, 0);
    masks[masks.size() - mw] = 1ULL << 5;
    index[20] = static_cast<int64_t>(masks.size() / mw - 1);
    pg.missing = masks.data();
    pg.n_masks = masks.size() / mw;
    CHECK_EQ(run(true, out_p, st_p), 1);
    masks.resize(masks.size() - mw);
    index[20] = -1;
    pg.missing = masks.data();
    pg.n_masks = masks.size() / mw;
  }
  // the checks of the matrix: words_per_col too small for the rows, and a
  // mask that the matrix does not have
  std::vector<ehh::ScanTask> none;
  ehh::ScanParams p{};
  p.stat = 0; p.phased = true; p.cutoff = 0.05; p.max_extend = 1e6;
  p.gap_scale = 20000; p.max_gap = 2e5; p.maf = 0.05;
  std::string msg;
  CHECK_EQ(ehh::validate_tasks(pg, none, p, &msg), int(ehh::VAL_OK));
  pg.words_per_col = wpc - 1;
  CHECK_EQ(ehh::validate_tasks(pg, none, p, &msg), int(ehh::VAL_MATRIX));
  CHECK(msg.find("words_per_col") != std::string::npos);
  pg.words_per_col = wpc;
  index[3] = static_cast<int64_t>(pg.n_masks);
  CHECK_EQ(ehh::validate_tasks(pg, none, p, &msg), int(ehh::VAL_MATRIX));
  CHECK(msg.find("missing_index") != std::string::npos);
  index[3] = -1;
}
