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
}
