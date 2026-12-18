// Unit tests of the VCF reader: phased, unphased, missing, multiallelic,
// gzipped files, line endings and malformed records.
#include "test_helpers.h"
#include "test_main.h"
#include "util.h"
#include "vcf.h"

using namespace gensel;
using namespace testing;

static std::vector<int> all_rows(size_t n) {
  std::vector<int> r(n);
  for (size_t i = 0; i < n; i++) r[i] = static_cast<int>(i);
  return r;
}

// the numbers parse_double() accepts (decimal only, the whole string, finite)
TEST(util_parse_double) {
  double x = 0;
  CHECK(parse_double("0.00002031604011221", x));
  CHECK_EQ(x, 0.00002031604011221);
  CHECK(parse_double("+1.5", x));
  CHECK_EQ(x, 1.5);
  CHECK(parse_double("-2", x));
  CHECK_EQ(x, -2.0);
  CHECK(parse_double(".5", x));
  CHECK_EQ(x, 0.5);
  CHECK(parse_double("5.", x));
  CHECK_EQ(x, 5.0);
  CHECK(parse_double("1e-3", x));
  CHECK_EQ(x, 0.001);
  CHECK(parse_double("2.5E+2", x));
  CHECK_EQ(x, 250.0);
  CHECK(parse_double("1e-400", x)); // underflow: 0, as strtod
  CHECK_EQ(x, 0.0);
  const char* bad[] = {"", "+", "-", "+-1", "1e", "1.5x", " 1", "1 ",
                       "0x1p3", "inf", "nan", "1e400", "1..2", "--1"};
  for (const char* b : bad) {
    if (parse_double(b, x)) {
      CHECK_EQ(std::string("accepted"), std::string(b));
    }
  }
}

// ByteBuffer keeps its bytes as it grows (its pages populated ahead of the
// writes, on one or several threads), after clear() and after release()
TEST(util_byte_buffer) {
  for (int threads : {1, 4}) {
    ByteBuffer b;
    b.set_threads(threads);
    // pieces of an odd size, past several growths and the 32 MB step
    const size_t piece = 186 * 1024 + 7;
    const size_t n_pieces = 600;
    for (size_t k = 0; k < n_pieces; k++) {
      unsigned char* p = b.append(piece);
      for (size_t i = 0; i < piece; i++) {
        p[i] = static_cast<unsigned char>((k * 131 + i) & 0xFF);
      }
    }
    CHECK_EQ(b.size(), piece * n_pieces);
    bool same = true;
    for (size_t k = 0; k < n_pieces && same; k++) {
      const unsigned char* p = b.data() + k * piece;
      for (size_t i = 0; i < piece; i++) {
        if (p[i] != static_cast<unsigned char>((k * 131 + i) & 0xFF)) {
          same = false;
          break;
        }
      }
    }
    CHECK(same);
    b.shrink_by(piece);
    CHECK_EQ(b.size(), piece * (n_pieces - 1));
    // reused after clear(), and after release()
    for (int round = 0; round < 2; round++) {
      if (round == 0) {
        b.clear();
      } else {
        b.release();
      }
      CHECK_EQ(b.size(), static_cast<size_t>(0));
      unsigned char* p = b.append(3 * piece);
      std::memset(p, 0xAB, 3 * piece);
      CHECK_EQ(b.size(), 3 * piece);
      CHECK_EQ(static_cast<int>(b.data()[3 * piece - 1]), 0xAB);
    }
  }
}

TEST(vcf_phased_genotypes) {
  std::vector<std::string> s = {"a", "b", "c", "d", "e", "f"};
  std::string path = write_file(
    "phased.vcf",
    vcf_header(s) +
      vcf_row("1", 10, "rs1", "A", "T",
              {"0|0", "0|1", "1|1", "1|0", ".|.", "."}) +
      vcf_row("1", 20, "rs2", "C", "G",
              {"0|1:12", "1|0:3", "0|0:1", "1|1:.", "0|.:3", ".|1"},
              "GT:DP"));
  VcfFile v(path);
  CHECK_EQ(v.samples().size(), 6u);
  CHECK_EQ(v.samples()[5], std::string("f"));
  unsigned char col[6];
  CHECK(v.next_record());
  CHECK(v.chrom() == "1");
  CHECK_EQ(v.pos(), 10LL);
  CHECK(v.id() == "rs1");
  CHECK(v.is_biallelic_snp());
  DecodeInfo info = v.decode(all_rows(6), col);
  CHECK_EQ(info.n_unphased, 0u);
  const unsigned char expect1[6] = {G_00, G_01, G_11, G_10, G_MISSING,
                                    G_MISSING};
  for (int i = 0; i < 6; i++) CHECK_EQ(int(col[i]), int(expect1[i]));
  CHECK(v.next_record());
  info = v.decode(all_rows(6), col);
  const unsigned char expect2[6] = {G_01, G_10, G_00, G_11, G_MISSING,
                                    G_MISSING};
  for (int i = 0; i < 6; i++) CHECK_EQ(int(col[i]), int(expect2[i]));
  CHECK(!v.next_record());
}

TEST(vcf_unphased_genotypes_and_subset) {
  std::vector<std::string> s = {"a", "b", "c", "d", "e"};
  std::string path = write_file(
    "unphased.vcf",
    vcf_header(s) +
      vcf_row("2", 5, ".", "G", "A", {"0/0", "0/1", "1/0", "1/1", "./."}));
  VcfFile v(path);
  CHECK(v.next_record());
  unsigned char col[5];
  DecodeInfo info = v.decode(all_rows(5), col);
  CHECK_EQ(info.n_unphased, 4u);
  CHECK_EQ(info.first_unphased, 0u);
  const unsigned char expect[5] = {0, 1, 1, 2, G_MISSING};
  for (int i = 0; i < 5; i++) CHECK_EQ(int(col[i]), int(expect[i]));
  // only samples b and d, in rows 1 and 0
  unsigned char col2[2] = {99, 99};
  std::vector<int> rows = {-1, 1, -1, 0, -1};
  info = v.decode(rows, col2);
  CHECK_EQ(int(col2[0]), 2);
  CHECK_EQ(int(col2[1]), 1);
  CHECK_EQ(info.n_unphased, 2u);
  CHECK_EQ(info.first_unphased, 1u);
}

TEST(vcf_mixed_phasing) {
  std::vector<std::string> s = {"a", "b"};
  std::string path = write_file(
    "mixed.vcf", vcf_header(s) + vcf_row("1", 1, "x", "A", "C", {"1|0", "0/1"}));
  VcfFile v(path);
  CHECK(v.next_record());
  unsigned char col[2];
  DecodeInfo info = v.decode(all_rows(2), col);
  CHECK_EQ(int(col[0]), int(G_10));
  CHECK_EQ(int(col[1]), int(G_01));
  CHECK_EQ(info.n_unphased, 1u);
  CHECK_EQ(info.first_unphased, 1u);
}

TEST(vcf_biallelic_snps) {
  std::vector<std::string> s = {"a"};
  std::string path = write_file(
    "snps.vcf",
    vcf_header(s) + vcf_row("1", 1, ".", "A", "T", {"0|1"}) +
      vcf_row("1", 2, ".", "AT", "A", {"0|1"}) +
      vcf_row("1", 3, ".", "A", "T,C", {"0|1"}) +
      vcf_row("1", 4, ".", "A", ".", {"0|0"}) +
      vcf_row("1", 5, ".", "A", "*", {"0|1"}) +
      vcf_row("1", 6, ".", "A", "<DEL>", {"0|1"}) +
      vcf_row("1", 7, ".", "c", "g", {"0|1"}));
  VcfFile v(path);
  const bool expect[7] = {true, false, false, true, false, false, true};
  for (int i = 0; i < 7; i++) {
    CHECK(v.next_record());
    CHECK_EQ(v.is_biallelic_snp(), expect[i]);
  }
  CHECK(!v.next_record());
}

TEST(vcf_gzip_crlf_and_last_line) {
  std::vector<std::string> s = {"a", "b"};
  std::string text = vcf_header(s) + vcf_row("1", 1, "x", "A", "C", {"0|1", "1|1"}) +
                     vcf_row("1", 2, "y", "A", "C", {"1|0", "0|0"});
  // CRLF line endings and no final end of line
  std::string crlf;
  for (char c : text) {
    if (c == '\n') crlf += '\r';
    crlf += c;
  }
  crlf.pop_back();
  crlf.pop_back();
  for (int gz = 0; gz < 2; gz++) {
    for (size_t bs : {size_t(1) << 22, size_t(7), size_t(1)}) {
      std::string path = write_file(gz ? "crlf.vcf.gz" : "crlf.vcf", crlf, gz);
      VcfFile v(path, bs);
      CHECK_EQ(v.samples().size(), 2u);
      CHECK_EQ(v.samples()[1], std::string("b"));
      unsigned char col[2];
      CHECK(v.next_record());
      v.decode(all_rows(2), col);
      CHECK_EQ(int(col[0]), int(G_01));
      CHECK_EQ(int(col[1]), int(G_11));
      CHECK(v.next_record());
      CHECK(v.id() == "y");
      v.decode(all_rows(2), col);
      CHECK_EQ(int(col[0]), int(G_10));
      CHECK_EQ(int(col[1]), int(G_00));
      CHECK(!v.next_record());
    }
  }
}

TEST(vcf_line_reader_long_lines) {
  // lines longer than the buffer, empty lines
  std::string a(1000, 'a'), b(10, 'b');
  std::string path = write_file("lines.txt", a + "\n\n" + b + "\n" + a);
  LineReader r(path, 64);
  const char* line;
  size_t len;
  CHECK(r.next(line, len));
  CHECK_EQ(std::string(line, len), a);
  CHECK(r.next(line, len));
  CHECK_EQ(len, 0u);
  CHECK(r.next(line, len));
  CHECK_EQ(std::string(line), b);
  CHECK(r.next(line, len));
  CHECK_EQ(std::string(line, len), a);
  CHECK(!r.next(line, len));
  CHECK_EQ(r.line_number(), 4u);
}

static void decode_one(const std::string& name, const std::string& text) {
  VcfFile v(write_file(name, text));
  v.next_record();
  std::vector<unsigned char> col(v.samples().size());
  v.decode(all_rows(v.samples().size()), col.data());
}

TEST(vcf_errors) {
  std::vector<std::string> s = {"a", "b"};
  std::string h = vcf_header(s);
  CHECK_ERROR(decode_one("e1.vcf", h + vcf_row("1", 1, ".", "A", "C", {"0|1", "1"})),
              "not diploid");
  CHECK_ERROR(decode_one("e2.vcf", h + vcf_row("1", 1, ".", "A", "C", {"0|1", "0/0/1"})),
              "not diploid");
  CHECK_ERROR(decode_one("e3.vcf", h + vcf_row("1", 1, ".", "A", "C", {"0|2", "0|0"})),
              "invalid allele");
  CHECK_ERROR(decode_one("e4.vcf", h + vcf_row("1", 1, ".", "A", ".", {"0|1", "0|0"})),
              "no ALT");
  CHECK_ERROR(decode_one("e5.vcf", h + vcf_row("1", 1, ".", "A", "C", {"0|1"})),
              "header lists 2 samples");
  CHECK_ERROR(decode_one("e6.vcf", h + vcf_row("1", 1, ".", "A", "C", {"0|1", "0|0", "1|1"})),
              "more genotypes");
  CHECK_ERROR(decode_one("e7.vcf", h + vcf_row("1", 1, ".", "A", "C", {"5:0|1", "3:0|0"}, "DP:GT")),
              "does not start with GT");
  CHECK_ERROR(decode_one("e8.vcf", h + vcf_row("1", 1, ".", "A", "C", {"0|1", "0|10"})),
              "invalid genotype");
  CHECK_ERROR(decode_one("e9.vcf", h + vcf_row("1", 1, ".", "A", "C", {"0|1", ""})),
              "empty genotype");
  CHECK_ERROR(decode_one("e10.vcf", h + "1\tx\t.\tA\tC\t.\t.\t.\tGT\t0|0\t0|0\n"),
              "invalid position");
  CHECK_ERROR(decode_one("e10b.vcf", h + "1\t-5\t.\tA\tC\t.\t.\t.\tGT\t0|0\t0|0\n"),
              "invalid position '-5'");
  CHECK_ERROR(
    decode_one("e10c.vcf",
               h + "1\t99999999999999999999\t.\tA\tC\t.\t.\t.\tGT\t0|0\t0|0\n"),
    "invalid position '99999999999999999999'");
  CHECK_ERROR(VcfFile(write_file("e11.vcf", "1\t1\t.\tA\tC\n")), "no #CHROM");
  CHECK_ERROR(VcfFile(tmp_path("does_not_exist.vcf")), "cannot open");
  CHECK_ERROR(decode_one("e12.vcf", h + "\t1\t.\tA\tC\t.\t.\t.\tGT\t0|0\t0|1\n"),
              "empty CHROM");
  // a trailing tab on the #CHROM line does not add a sample
  {
    VcfFile v(write_file("trail.vcf", "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF"
                         "\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\t\n"));
    CHECK_EQ(v.samples().size(), 2u);
  }
  CHECK_ERROR(VcfFile(write_file("e13.vcf", "#CHROM\tPOS\tID\tREF\tALT\tQUAL"
                                 "\tFILTER\tINFO\tFORMAT\ta\t\tb\n")),
              "empty sample name");
  // an empty trailing field is tolerated
  decode_one("ok1.vcf", h + "1\t1\t.\tA\tC\t.\t.\t.\tGT\t0|0\t0|1\t\n");
}

// records whose genotypes all have 3 characters are decoded in one pass
// (decode_fixed_width()); the others, and those with mixed phasing, sample by
// sample: both must give the same results
TEST(vcf_fixed_width_records) {
  std::vector<std::string> s = {"a", "b", "c", "d", "e"};
  std::string path = write_file(
    "fixed.vcf",
    vcf_header(s) +
      vcf_row("1", 1, ".", "A", "C", {"0|0", "0|1", "1|0", "1|1", "1|0"}) +
      vcf_row("1", 2, ".", "A", "C", {"0/0", "0/1", "1/0", "1/1", "0/1"}) +
      vcf_row("1", 3, ".", "A", "C", {"0|0", "0|1", "1/0", "1|1", "0|1"}) +
      vcf_row("1", 4, ".", "A", ".", {"0|0", "0|0", "0|0", "0|0", "0|0"}) +
      vcf_row("1", 5, ".", "A", "C", {"0|0", "0|1", "1|0", "1|1", "1|0"},
              "GT:DP"));
  VcfFile v(path);
  unsigned char col[5];
  std::vector<int> rows = {-1, 2, 0, -1, 1};
  // phased
  CHECK(v.next_record());
  DecodeInfo info = v.decode(all_rows(5), col);
  const unsigned char e1[5] = {G_00, G_01, G_10, G_11, G_10};
  for (int i = 0; i < 5; i++) CHECK_EQ(int(col[i]), int(e1[i]));
  CHECK_EQ(info.n_unphased, 0u);
  unsigned char sub[3] = {99, 99, 99};
  info = v.decode(rows, sub);
  CHECK_EQ(int(sub[0]), int(G_10));
  CHECK_EQ(int(sub[1]), int(G_10));
  CHECK_EQ(int(sub[2]), int(G_01));
  CHECK_EQ(info.n_unphased, 0u);
  // unphased: only the samples kept are counted
  CHECK(v.next_record());
  info = v.decode(all_rows(5), col);
  const unsigned char e2[5] = {0, 1, 1, 2, 1};
  for (int i = 0; i < 5; i++) CHECK_EQ(int(col[i]), int(e2[i]));
  CHECK_EQ(info.n_unphased, 5u);
  CHECK_EQ(info.first_unphased, 0u);
  info = v.decode(rows, sub);
  CHECK_EQ(int(sub[0]), 1);
  CHECK_EQ(int(sub[1]), 1);
  CHECK_EQ(int(sub[2]), 1);
  CHECK_EQ(info.n_unphased, 3u);
  CHECK_EQ(info.first_unphased, 1u);
  // mixed phasing
  CHECK(v.next_record());
  info = v.decode(all_rows(5), col);
  const unsigned char e3[5] = {G_00, G_01, 1, G_11, G_01};
  for (int i = 0; i < 5; i++) CHECK_EQ(int(col[i]), int(e3[i]));
  CHECK_EQ(info.n_unphased, 1u);
  CHECK_EQ(info.first_unphased, 2u);
  // no ALT allele
  CHECK(v.next_record());
  info = v.decode(all_rows(5), col);
  for (int i = 0; i < 5; i++) CHECK_EQ(int(col[i]), int(G_00));
  // GT:DP without DP values: also 3 characters per genotype
  CHECK(v.next_record());
  info = v.decode(all_rows(5), col);
  for (int i = 0; i < 5; i++) CHECK_EQ(int(col[i]), int(e1[i]));
  // errors found in one pass are reported as sample by sample
  std::vector<std::string> s2 = {"a", "b"};
  std::string h = vcf_header(s2);
  CHECK_ERROR(decode_one("f1.vcf", h + vcf_row("1", 1, ".", "A", "C", {"0|1", "0|2"})),
              "invalid allele in the genotype of sample b");
  CHECK_ERROR(decode_one("f2.vcf", h + vcf_row("1", 1, ".", "A", ".", {"0|0", "1|0"})),
              "no ALT");
  CHECK_ERROR(decode_one("f3.vcf", h + vcf_row("1", 1, ".", "A", "C", {"0|1", "0-1"})),
              "invalid genotype for sample b");
}

// the same with enough samples for the SIMD pass of decode_fixed_width()
// (16 genotypes at a time), the sample-by-sample decoding being the
// reference: the genotypes in consecutive rows, in other rows, and records
// where one genotype (in the SIMD pass, or in the last ones) needs the
// sample-by-sample decoding
TEST(vcf_fixed_width_records_many_samples) {
  const size_t n = 41;
  std::vector<std::string> s;
  for (size_t i = 0; i < n; i++) s.push_back("s" + std::to_string(i));
  const char* phased[4] = {"0|0", "0|1", "1|0", "1|1"};
  const char* unphased[4] = {"0/0", "0/1", "1/0", "1/1"};
  const unsigned char e_ph[4] = {G_00, G_01, G_10, G_11};
  const unsigned char e_un[4] = {0, 1, 1, 2};
  std::vector<std::string> gp(n), gu(n), gm(n), gb(n), gl(n);
  for (size_t i = 0; i < n; i++) {
    gp[i] = phased[(i * 7 + 3) % 4];
    gu[i] = unphased[(i * 5 + 1) % 4];
  }
  gm = gp;
  gm[20] = ".|1"; // a missing genotype in the SIMD pass
  gb = gp;
  gb[25] = "0|2"; // an invalid allele in the SIMD pass
  gl = gu;
  gl[n - 1] = "0|1"; // mixed phasing, in the last genotype
  std::string text = vcf_header(s) + vcf_row("1", 1, ".", "A", "C", gp) +
                     vcf_row("1", 2, ".", "A", "C", gu) +
                     vcf_row("1", 3, ".", "A", "C", gm) +
                     vcf_row("1", 4, ".", "A", "C", gl);
  VcfFile v(write_file("fixed_many.vcf", text));
  // consecutive rows (with an offset), and every other sample, reversed
  std::vector<int> shifted(n), others(n);
  for (size_t i = 0; i < n; i++) {
    shifted[i] = static_cast<int>(i) + 3;
    others[i] = (i % 2 == 0) ? static_cast<int>((n - 1 - i) / 2) : -1;
  }
  std::vector<unsigned char> col(n + 3), sub((n + 1) / 2);
  // phased
  CHECK(v.next_record());
  DecodeInfo info = v.decode(shifted, col.data());
  CHECK_EQ(info.n_unphased, 0u);
  for (size_t i = 0; i < n; i++) {
    CHECK_EQ(int(col[i + 3]), int(e_ph[(i * 7 + 3) % 4]));
  }
  info = v.decode(others, sub.data());
  for (size_t i = 0; i < n; i += 2) {
    CHECK_EQ(int(sub[(n - 1 - i) / 2]), int(e_ph[(i * 7 + 3) % 4]));
  }
  // unphased
  CHECK(v.next_record());
  info = v.decode(shifted, col.data());
  CHECK_EQ(info.n_unphased, n);
  CHECK_EQ(info.first_unphased, 0u);
  for (size_t i = 0; i < n; i++) {
    CHECK_EQ(int(col[i + 3]), int(e_un[(i * 5 + 1) % 4]));
  }
  info = v.decode(others, sub.data());
  CHECK_EQ(info.n_unphased, (n + 1) / 2);
  // a missing genotype
  CHECK(v.next_record());
  info = v.decode(shifted, col.data());
  for (size_t i = 0; i < n; i++) {
    const unsigned char e = (i == 20) ? G_MISSING : e_ph[(i * 7 + 3) % 4];
    CHECK_EQ(int(col[i + 3]), int(e));
  }
  // mixed phasing in the last genotype
  CHECK(v.next_record());
  info = v.decode(shifted, col.data());
  CHECK_EQ(info.n_unphased, n - 1);
  CHECK_EQ(int(col[n - 1 + 3]), int(G_01));
  // an invalid allele
  CHECK_ERROR(decode_one("fixed_bad.vcf",
                         vcf_header(s) + vcf_row("1", 1, ".", "A", "C", gb)),
              "invalid allele in the genotype of sample s25");
}

TEST(count_alleles_many_rows) {
  // groups of 37, 5 and 20 rows (and 3 rows ignored), with every byte value
  // the decoder writes, compared with a direct count
  const size_t n = 65;
  const unsigned char values[5] = {G_00, G_01, G_11, G_MISSING, G_10};
  const int alt[5] = {0, 1, 2, 0, 1};
  std::vector<unsigned char> col(n);
  std::vector<int> group(n);
  for (size_t i = 0; i < n; i++) {
    col[i] = values[(i * 3 + i / 7) % 5];
    group[i] = (i < 37) ? 0 : (i < 42) ? 2 : (i < 45) ? -1 : 1;
  }
  AlleleCounts c;
  count_alleles(col.data(), group, 3, c);
  for (int g = 0; g < 3; g++) {
    double e_alt = 0, e_valid = 0, e_missing = 0;
    for (size_t i = 0; i < n; i++) {
      if (group[i] != g) continue;
      const int k = (i * 3 + i / 7) % 5;
      if (values[k] == G_MISSING) {
        e_missing++;
      } else {
        e_alt += alt[k];
        e_valid += 2;
      }
    }
    CHECK_EQ(c.n_alt[g], e_alt);
    CHECK_EQ(c.n_valid[g], e_valid);
    CHECK_EQ(c.n_missing[g], e_missing);
  }
}

TEST(count_alleles_by_group) {
  const unsigned char col[6] = {G_00, G_01, G_11, G_10, G_MISSING, G_11};
  std::vector<int> group = {0, 0, 1, 1, 1, -1};
  AlleleCounts c;
  count_alleles(col, group, 2, c);
  CHECK_EQ(c.n_alt[0], 1.0);
  CHECK_EQ(c.n_valid[0], 4.0);
  CHECK_EQ(c.n_missing[0], 0.0);
  CHECK_EQ(c.n_alt[1], 3.0);
  CHECK_EQ(c.n_valid[1], 4.0);
  CHECK_EQ(c.n_missing[1], 1.0);
}

// packed columns: the bits of each genotype, and back to the bytes, for
// every number of rows around the word boundaries (32 rows per packed word,
// 64 per mask word)
TEST(pack_column_round_trip) {
  // the two bits of each genotype byte: first allele in the lower bit
  const unsigned char some[5] = {G_00, G_01, G_11, G_MISSING, G_10};
  const uint64_t pair[5] = {0, 2, 3, 0, 1};
  for (size_t nrow : {1, 2, 31, 32, 33, 63, 64, 65, 100, 129}) {
    std::vector<unsigned char> col(nrow), back(nrow, 99);
    for (size_t r = 0; r < nrow; r++) col[r] = some[(r * 7 + r / 3) % 5];
    // (with a guard word after each array, which must stay untouched)
    std::vector<uint64_t> packed(packed_words(nrow) + 1, ~0ULL);
    std::vector<uint64_t> mask(mask_words(nrow) + 1, ~0ULL);
    pack_column(col.data(), nrow, packed.data());
    const bool any = missing_mask(col.data(), nrow, mask.data());
    CHECK_EQ(packed.back(), ~0ULL);
    CHECK_EQ(mask.back(), ~0ULL);
    bool expect_any = false;
    for (size_t r = 0; r < nrow; r++) {
      const unsigned char g = col[r];
      const uint64_t bits = (packed[r / 32] >> (2 * (r % 32))) & 3;
      CHECK_EQ(bits, pair[g == G_10 ? 4 : g]);
      CHECK_EQ((mask[r / 64] >> (r % 64)) & 1, uint64_t(g == G_MISSING));
      expect_any |= g == G_MISSING;
    }
    CHECK_EQ(any, expect_any);
    // the bits beyond the last row are 0
    const size_t used = (2 * nrow) % 64, mused = nrow % 64;
    if (used) CHECK_EQ(packed[packed_words(nrow) - 1] >> used, 0ULL);
    if (mused) CHECK_EQ(mask[mask_words(nrow) - 1] >> mused, 0ULL);
    unpack_column(packed.data(), mask.data(), nrow, back.data());
    CHECK(back == col);
    // without the mask, a missing genotype reads as 0|0
    unpack_column(packed.data(), nullptr, nrow, back.data());
    for (size_t r = 0; r < nrow; r++) {
      CHECK_EQ(int(back[r]), int(col[r] == G_MISSING ? G_00 : col[r]));
    }
  }
}

TEST(vcf_bgzf_parallel_and_errors) {
  std::vector<std::string> s = {"s1", "s2", "s3", "s4", "s5", "s6"};
  std::string text = vcf_header(s);
  const std::vector<std::string> gts = {"0|0", "0|1", "1|0", "1|1", ".|.", "."};
  for (int i = 0; i < 200; i++) {
    std::vector<std::string> row_gt(6);
    for (int j = 0; j < 6; j++) row_gt[j] = gts[(i + j) % gts.size()];
    text += vcf_row("1", (i + 1) * 100, "rs" + std::to_string(i), "A", "T",
                    row_gt, (i % 3 == 0) ? "GT:DP" : "GT");
    if (i % 3 == 0) {
      // append :DP to the last sample's GT field before '\n'
      text.pop_back();
      text += ":99\n";
    }
  }
  std::string plain_path = write_file("bgzf_ref.vcf", text);
  // Small BGZF blocks (256 B) create dozens of independent blocks so lines
  // cross block boundaries and OpenMP inflates blocks in parallel.
  std::string bgzf_path = write_bgzf_file("bgzf_ref.vcf.gz", text, 256);

  for (int nt : {1, 4}) {
    for (size_t bs : {size_t(1) << 23, size_t(128)}) {
      VcfFile vp(plain_path);
      VcfFile vb(bgzf_path, bs, nt);
      CHECK(!vp.is_bgzf());
      CHECK(vb.is_bgzf());
      CHECK_EQ(vb.samples().size(), s.size());
      std::vector<unsigned char> cp(6), cb(6);
      int nrec = 0;
      while (vp.next_record()) {
        CHECK(vb.next_record());
        CHECK(vp.chrom() == vb.chrom());
        CHECK_EQ(vp.pos(), vb.pos());
        CHECK(vp.id() == vb.id());
        DecodeInfo ip = vp.decode(all_rows(6), cp.data());
        DecodeInfo ib = vb.decode(all_rows(6), cb.data());
        CHECK_EQ(ip.n_unphased, ib.n_unphased);
        for (size_t j = 0; j < 6; j++) CHECK_EQ(int(cp[j]), int(cb[j]));
        nrec++;
      }
      CHECK(!vb.next_record());
      CHECK_EQ(nrec, 200);
    }
  }

  // Skipped samples with short "." genotypes must not misalign subsequent
  // selected samples in the fast-skip path.
  {
    std::string short_skip = write_file(
      "short_skip.vcf",
      vcf_header(s) +
        vcf_row("1", 10, "r1", "A", "T", {".", ".", "1|0", ".", "0|1", "1|1"}));
    VcfFile v(short_skip);
    CHECK(v.next_record());
    std::vector<int> rows = {-1, -1, 0, -1, 1, 2};
    unsigned char col[3] = {99, 99, 99};
    v.decode(rows, col);
    CHECK_EQ(int(col[0]), int(G_10));
    CHECK_EQ(int(col[1]), int(G_01));
    CHECK_EQ(int(col[2]), int(G_11));
  }

  // Empty BGZF file (EOF marker only)
  {
    std::string empty_bgzf = write_bgzf_file("empty.bgzf", "");
    LineReader r(empty_bgzf, 1024, 4);
    CHECK(r.is_bgzf());
    const char* line;
    size_t len;
    CHECK(!r.next(line, len));
  }

  // Corrupted BGZF CRC32
  {
    std::string bad_crc = write_bgzf_file("bad_crc.vcf.gz", text, 512);
    FILE* f = std::fopen(bad_crc.c_str(), "r+b");
    std::fseek(f, 20, SEEK_SET);
    int b = std::fgetc(f);
    std::fseek(f, 20, SEEK_SET);
    std::fputc(b ^ 0xff, f);
    std::fclose(f);
    CHECK_ERROR(VcfFile(bad_crc, 1 << 23, 4), "decompressing BGZF");
  }

  // Truncated BGZF file
  {
    std::string trunc = write_bgzf_file("trunc.vcf.gz", text, 512);
    std::filesystem::resize_file(trunc, 24);
    CHECK_ERROR(VcfFile(trunc, 1 << 23, 4), "truncated BGZF");
  }

  // The same lines, and the same errors, from a BGZF file mapped into memory
  // and read with fread() (on 1 and 4 threads, with chunks of a few blocks)
  {
    auto read_all = [](const std::string& path, size_t bs, int nt, bool map) {
      LineReader r(path, bs, nt, map);
      std::vector<std::string> lines;
      const char* line;
      size_t len;
      while (r.next(line, len)) lines.emplace_back(line, len);
      return lines;
    };
    const std::vector<std::string> ref = read_all(plain_path, 1 << 23, 1, true);
    for (int nt : {1, 4}) {
      for (size_t bs : {size_t(1) << 23, size_t(700)}) {
        for (bool map : {true, false}) {
          CHECK(read_all(bgzf_path, bs, nt, map) == ref);
        }
      }
    }
    std::string trunc = write_bgzf_file("trunc2.vcf.gz", text, 512);
    // (within the last data block, and within the end-of-file block)
    const size_t full = std::filesystem::file_size(trunc);
    for (size_t cut : {full - 40, full - 10, size_t(30)}) {
      std::filesystem::resize_file(trunc, cut);
      for (bool map : {true, false}) {
        CHECK_ERROR(read_all(trunc, 1 << 23, 4, map), "BGZF");
      }
    }
  }
}
