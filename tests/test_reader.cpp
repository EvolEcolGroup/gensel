// Unit tests of the chromosome reader (filters on sites, allele
// frequencies, phasing, genetic map), of the populations and of the options.
#include <cmath>
#include <cstring>
#include <memory>

#include "genetic_map.h"
#include "options.h"
#include "reader.h"
#include "samples.h"
#include "test_helpers.h"
#include "test_main.h"
#include "util.h"
#include "vcf.h"

using namespace gensel;
using namespace testing;

namespace {

// an analysis set up from options and VCF text
struct Setup {
  Options opt;
  std::unique_ptr<VcfFile> vcf, ref;
  SampleLayout layout;
  GeneticMap map;
  std::unique_ptr<InputReader> reader;

  void start(size_t buf_a = 1 << 23, size_t buf_b = 1 << 23) {
    vcf.reset(new VcfFile(opt.vcf, buf_a, opt.threads));
    if (!opt.vcf_ref.empty()) {
      ref.reset(new VcfFile(opt.vcf_ref, buf_b, opt.threads));
    }
    layout = make_layout(opt, vcf->samples(), ref ? &ref->samples() : nullptr);
    if (!opt.map_file.empty()) map.load(opt.map_file);
    reader.reset(new InputReader(opt, layout, *vcf, ref.get(),
                                 opt.map_file.empty() ? nullptr : &map));
  }
};

Options ihs_options(const std::string& vcf_path) {
  Options o;
  o.stat = Stat::IHS;
  o.stats = {Stat::IHS};
  o.command = "ihs";
  o.vcf = vcf_path;
  o.pmap = true;
  o.maf = 0.2;
  return o;
}

// 4 samples (8 haplotypes)
const std::vector<std::string> S4 = {"s1", "s2", "s3", "s4"};

} // namespace

TEST(reader_frequencies_and_maf_filter) {
  std::string text = vcf_header(S4) +
    vcf_row("1", 100, "a", "A", "T", {"0|1", "0|0", "1|1", "0|0"}) + // 3/8
    vcf_row("1", 200, "b", "A", "T", {"0|0", "0|0", "1|0", "0|0"}) + // 1/8
    vcf_row("1", 250, "indel", "AT", "A", {"0|1", "0|0", "1|1", "0|0"}) +
    vcf_row("1", 300, "c", "A", "T", {"1|1", "1|1", "1|1", "0|1"}) + // 7/8
    vcf_row("2", 50, "d", "A", "T", {"0|1", "1|0", "0|1", "1|0"}) +  // 4/8
    vcf_row("2", 60, "e", "A", "T,G", {"0|1", "1|0", "0|1", "1|0"});
  Setup s;
  s.opt = ihs_options(write_file("freq.vcf", text));
  s.start();
  ChromData cd;
  CHECK(s.reader->next_chromosome(cd));
  CHECK_EQ(cd.name, std::string("1"));
  CHECK_EQ(cd.n_sites(), 3u);
  CHECK_NEAR(cd.freq(0, 0), 3.0 / 8, 1e-15);
  CHECK_NEAR(cd.freq(1, 0), 1.0 / 8, 1e-15);
  CHECK_NEAR(cd.freq(2, 0), 7.0 / 8, 1e-15);
  CHECK(cd.id(2) == "c");
  // MAF 1/8 <= 0.2: not stored
  CHECK_EQ(cd.col[0], 0);
  CHECK_EQ(cd.col[1], -1);
  CHECK_EQ(cd.col[2], -1);
  CHECK_EQ(cd.ncol, 1u);
  CHECK_EQ(int(cd.retained[0]), 1);
  CHECK_EQ(int(cd.core[0]), 1);
  CHECK_EQ(int(cd.retained[1]), 0);
  CHECK_EQ(int(cd.core[1]), 0);
  CHECK_EQ(cd.nrow, 4u);
  const unsigned char expect[4] = {G_01, G_00, G_11, G_00};
  for (int i = 0; i < 4; i++) CHECK_EQ(int(cd.genotype(0, i)), int(expect[i]));
  CHECK_EQ(cd.words_per_col, 1u);
  CHECK_EQ(cd.geno.size(), 8u);   // one packed column of one word
  CHECK_EQ(cd.missing_index[0], -1LL);
  CHECK_NEAR(cd.gpos[0], 100e-6, 0); // --pmap: physical positions in Mb
  CHECK(s.reader->next_chromosome(cd));
  CHECK_EQ(cd.name, std::string("2"));
  CHECK_EQ(cd.n_sites(), 1u);
  CHECK_EQ(cd.pos[0], 50LL);
  CHECK(!s.reader->next_chromosome(cd));
  const ReadStats& rs = s.reader->stats();
  CHECK_EQ(rs.records, 6u);
  CHECK_EQ(rs.not_snp, 2u);
  CHECK_EQ(rs.sites, 4u);
  CHECK_EQ(rs.stored, 2u);
  CHECK_EQ(rs.chromosomes, 2u);
  CHECK(!s.reader->unphased_seen());
  // a minor allele frequency equal to maf is kept (as tidygensel)
  Setup t;
  t.opt = ihs_options(write_file("freq.vcf", text));
  t.opt.maf = 0.125;
  t.start();
  CHECK(t.reader->next_chromosome(cd));
  CHECK_EQ(cd.ncol, 3u);
  CHECK_EQ(int(cd.core[1]), 1);
  // with --keep-low-freq, every site is stored, but the cores are those
  // with MAF >= maf
  Setup k;
  k.opt = ihs_options(write_file("freq.vcf", text));
  k.opt.keep_low_freq = true;
  k.start();
  CHECK(k.reader->next_chromosome(cd));
  CHECK_EQ(cd.ncol, 3u);
  CHECK_EQ(int(cd.retained[1]), 1);
  CHECK_EQ(int(cd.core[0]), 1);
  CHECK_EQ(int(cd.core[1]), 0);
  CHECK_EQ(int(cd.core[2]), 0);
}

TEST(reader_populations) {
  // tab separated, space separated, and a comment line
  std::string pops = write_file("pops.txt",
                                "# comment\ns1\tp1\ns2 p2\ns3\tp1\nzz\tp2\n");
  std::string text = vcf_header(S4) +
    vcf_row("1", 100, "a", "A", "T", {"0|1", "0|0", "1|1", "1|1"}) +
    vcf_row("1", 200, "b", "A", "T", {"0|0", "1|1", "0|0", "1|1"});
  Setup s;
  s.opt = ihs_options(write_file("pops.vcf", text));
  s.opt.pops_file = pops;
  s.start();
  CHECK_EQ(s.layout.pops.size(), 2u);
  CHECK_EQ(s.layout.pops[0].name, std::string("p1"));
  CHECK_EQ(s.layout.pops[0].rows.size(), 2u); // s1, s3
  CHECK_EQ(s.layout.pops[1].rows.size(), 1u); // s2
  CHECK_EQ(s.layout.n_not_in_pops, 1u);       // s4
  CHECK_EQ(s.layout.n_pops_absent, 1u);       // zz
  CHECK_EQ(s.layout.row_of_sample[3], -1);
  // the rows are numbered population by population: s1, s3 (p1), then s2
  CHECK_EQ(s.layout.row_of_sample[0], 0);
  CHECK_EQ(s.layout.row_of_sample[2], 1);
  CHECK_EQ(s.layout.row_of_sample[1], 2);
  CHECK(s.layout.row_group == std::vector<int>({0, 0, 1}));
  ChromData cd;
  CHECK(s.reader->next_chromosome(cd));
  // site a: p1 has 3/4 alternate alleles, p2 0/2; site b: p1 0/4, p2 2/2
  CHECK_NEAR(cd.freq(0, 0), 0.75, 0);
  CHECK_NEAR(cd.freq(0, 1), 0.0, 0);
  CHECK_EQ(int(cd.retained[0]), 1);
  CHECK_EQ(int(cd.retained[1]), 0);
  CHECK_EQ(int(cd.core[0]), 1);
  CHECK_EQ(int(cd.core[1]), 0);
  // site b is monomorphic in both populations: not stored
  CHECK_EQ(cd.col[1], -1);
  // --pop selects populations
  Setup t;
  t.opt = s.opt;
  t.opt.pops = {"p2"};
  t.start();
  CHECK_EQ(t.layout.pops.size(), 1u);
  CHECK_EQ(t.layout.nrow, 1);
  t.opt.pops = {"p3"};
  CHECK_ERROR(t.start(), "population 'p3' is not in");
  // a population without samples in the VCF
  Setup u;
  u.opt = ihs_options(s.opt.vcf);
  u.opt.pops_file = write_file("pops2.txt", "s1\tp1\nzz\tp9\n");
  CHECK_ERROR(u.start(), "population 'p9' has no samples");
  u.opt.pops_file = write_file("pops3.txt", "s1\tp1\ns1\tp2\n");
  CHECK_ERROR(u.start(), "listed more than once");
  u.opt.pops_file = write_file("pops4.txt", "s1\tp/1\n");
  CHECK_ERROR(u.start(), "invalid population name");
  u.opt.pops_file = write_file("pops5.txt", "s1\tp1\tx\n");
  CHECK_ERROR(u.start(), "expected two columns");
  u.opt.pops_file = write_file("pops5b.txt", "s1\tp1\n\tp2\n");
  CHECK_ERROR(u.start(), "expected two columns");
  u.opt.pops_file = write_file("pops6.txt", "");
  CHECK_ERROR(u.start(), "no samples listed");
  // a sample name with a space, in a tab separated file
  Setup w;
  w.opt = ihs_options(s.opt.vcf);
  w.opt.pops_file = write_file("pops7.txt", "s 1\tp1\ns2\tp1\n");
  w.start();
  CHECK_EQ(w.layout.n_pops_absent, 1u); // "s 1" is not a sample of the VCF
  CHECK_EQ(w.layout.pops[0].rows.size(), 1u);
}

TEST(reader_missing_genotypes) {
  std::string text = vcf_header(S4) +
    vcf_row("1", 100, "a", "A", "T", {"0|1", "0|0", "1|1", "0|0"}) +
    vcf_row("1", 200, "rare", "A", "T", {"0|0", "./.", "0|0", "0|0"}) +
    vcf_row("1", 300, "miss", "A", "T", {"0|1", "1|1", ".|.", "0|0"}) +
    vcf_row("1", 400, "d", "A", "T", {"0|1", "1|1", "0|0", "0|0"});
  std::string path = write_file("missing.vcf", text);
  Setup s;
  s.opt = ihs_options(path);
  s.start();
  ChromData cd;
  // the low-frequency site with a missing genotype is accepted (not used),
  // as in tidygensel; the used one is an error naming the site
  CHECK_ERROR(s.reader->next_chromosome(cd), "site 1:300 (miss) has 1 missing");
  Setup k;
  k.opt = ihs_options(path);
  k.opt.skip_missing_sites = true;
  k.start();
  CHECK(k.reader->next_chromosome(cd));
  CHECK_EQ(cd.n_sites(), 2u);
  CHECK_EQ(cd.pos[1], 400LL);
  CHECK_EQ(k.reader->stats().missing, 2u);
  // XP statistics use every site that segregates in the pooled sample (as
  // selscan v3.1.0): "rare" is monomorphic there, so its missing genotype
  // is accepted, and the error names the next site
  Setup x;
  x.opt = ihs_options(path);
  x.opt.stat = Stat::XPEHH;
  x.opt.stats = {Stat::XPEHH};
  x.opt.pops_file = write_file("pops_xp.txt", "s1\tA\ns2\tA\ns3\tB\ns4\tB\n");
  x.start();
  CHECK_ERROR(x.reader->next_chromosome(cd), "site 1:300 (miss)");
}

TEST(reader_duplicates_and_order) {
  std::string text = vcf_header(S4) +
    vcf_row("1", 100, "a", "A", "T", {"0|1", "0|0", "1|1", "0|0"}) +
    vcf_row("1", 200, "b1", "A", "T", {"0|1", "0|0", "1|1", "0|0"}) +
    vcf_row("1", 200, "b2", "A", "C", {"0|1", "0|0", "1|1", "0|0"}) +
    vcf_row("1", 200, "b3", "AT", "C", {"0|1", "0|0", "1|1", "0|0"}) +
    vcf_row("1", 200, "b4", "A", "G", {"0|1", "0|0", "1|1", "0|0"}) +
    vcf_row("1", 300, "c", "A", "T", {"0|1", "0|0", "1|1", "0|0"});
  std::string path = write_file("dup.vcf", text);
  Setup s;
  s.opt = ihs_options(path);
  s.start();
  ChromData cd;
  CHECK_ERROR(s.reader->next_chromosome(cd), "duplicated position");
  Setup k;
  k.opt = ihs_options(path);
  k.opt.skip_duplicates = true;
  k.start();
  CHECK(k.reader->next_chromosome(cd));
  CHECK_EQ(cd.n_sites(), 2u);
  CHECK_EQ(cd.pos[1], 300LL);
  CHECK_EQ(k.reader->stats().duplicates, 3u);
  CHECK_EQ(k.reader->stats().not_snp, 1u);
  // unsorted positions, and chromosomes that are not contiguous
  Setup u;
  u.opt = ihs_options(write_file("unsorted.vcf", vcf_header(S4) +
    vcf_row("1", 200, "a", "A", "T", {"0|1", "0|0", "1|1", "0|0"}) +
    vcf_row("1", 100, "b", "A", "T", {"0|1", "0|0", "1|1", "0|0"})));
  u.start();
  CHECK_ERROR(u.reader->next_chromosome(cd), "not sorted");
  Setup c;
  c.opt = ihs_options(write_file("chroms.vcf", vcf_header(S4) +
    vcf_row("1", 100, "a", "A", "T", {"0|1", "0|0", "1|1", "0|0"}) +
    vcf_row("2", 100, "b", "A", "T", {"0|1", "0|0", "1|1", "0|0"}) +
    vcf_row("1", 300, "c", "A", "T", {"0|1", "0|0", "1|1", "0|0"})));
  c.start();
  CHECK(c.reader->next_chromosome(cd));
  CHECK(c.reader->next_chromosome(cd));
  CHECK_ERROR(c.reader->next_chromosome(cd), "appears again");
}

TEST(reader_phasing) {
  std::string text = vcf_header(S4) +
    vcf_row("1", 100, "a", "A", "T", {"0|1", "0|0", "1|1", "0|0"}) +
    vcf_row("2", 100, "b", "A", "T", {"0|1", "0/1", "1|1", "0|0"});
  std::string path = write_file("phasing.vcf", text);
  Setup s;
  s.opt = ihs_options(path);
  s.start();
  ChromData cd;
  CHECK(s.reader->next_chromosome(cd));
  CHECK(!s.reader->unphased_seen());
  s.reader->set_phased(true);
  CHECK_ERROR(s.reader->next_chromosome(cd), "use --unphased");
  // unphased genotypes on the first chromosome: unphased data
  Setup u;
  u.opt = ihs_options(write_file("phasing2.vcf", vcf_header(S4) +
    vcf_row("1", 100, "a", "A", "T", {"0|1", "0/1", "1|1", "0|0"}) +
    vcf_row("2", 100, "b", "A", "T", {"1|0", "0|0", "1|1", "0|0"})));
  u.start();
  CHECK(u.reader->next_chromosome(cd));
  CHECK(u.reader->unphased_seen());
  CHECK(u.reader->unphased_where().find("s2 at 1:100 (a)") != std::string::npos);
  u.reader->set_phased(false);
  CHECK(u.reader->next_chromosome(cd));
  CHECK_EQ(int(cd.genotype(0, 0)), int(G_10)); // decoded as dosage 1
  // iHH12 needs phased data from the start
  Setup h;
  h.opt = ihs_options(u.opt.vcf);
  h.opt.stat = Stat::IHH12;
  h.opt.stats = {Stat::IHH12};
  h.start();
  CHECK_ERROR(h.reader->next_chromosome(cd), "iHH12 needs phased");
  // --unphased accepts both
  Setup f;
  f.opt = ihs_options(path);
  f.opt.unphased = true;
  f.start();
  CHECK(f.reader->next_chromosome(cd));
  CHECK(f.reader->next_chromosome(cd));
}

TEST(reader_genetic_map) {
  std::string text = vcf_header(S4) +
    vcf_row("1", 100, "a", "A", "T", {"0|1", "0|0", "1|1", "0|0"}) +
    vcf_row("1", 200, "b", "A", "T", {"0|0", "0|0", "0|0", "0|0"}) +
    vcf_row("1", 300, "c", "A", "T", {"0|1", "1|0", "1|1", "0|0"});
  std::string path = write_file("map.vcf", text);
  Setup s;
  s.opt = ihs_options(path);
  s.opt.pmap = false;
  // site b is not used (monomorphic), so it need not be in the map
  s.opt.map_file = write_file("map1.map", "1 c 0.3 300\n1 a 0.1 100\n");
  s.start();
  ChromData cd;
  CHECK(s.reader->next_chromosome(cd));
  CHECK_EQ(cd.ncol, 2u);
  CHECK_NEAR(cd.gpos[0], 0.1, 0);
  CHECK_NEAR(cd.gpos[1], 0.3, 0);
  Setup m;
  m.opt = s.opt;
  m.opt.map_file = write_file("map2.map", "1 a 0.1 100\n1 b 0.2 200\n");
  m.start();
  CHECK_ERROR(m.reader->next_chromosome(cd), "site 1:300 (c) is not in the genetic map");
  m.opt.map_file = write_file("map3.map", "1 a 0.1 100\n1 c 0.1 300\n");
  m.start();
  CHECK_ERROR(m.reader->next_chromosome(cd), "chromosome 1 has no genetic map");
  m.opt.map_file = write_file("map4.map", "1 a 0.5 100\n1 c 0.1 300\n");
  CHECK_ERROR(m.start(), "genetic positions decrease");
  m.opt.map_file = write_file("map5.map", "1 a 0.5 100\n1 c 0.1\n");
  CHECK_ERROR(m.start(), "expected 4 columns");
  m.opt.map_file = write_file("map6.map", "1 a 0.5 100\n1 c x 300\n");
  CHECK_ERROR(m.start(), "invalid genetic position");
  m.opt.map_file = write_file("map7.map", "1 a 0.5 100\n1 c 0.6 100\n");
  CHECK_ERROR(m.start(), "listed more than once");
}

// The map is the same, and its errors too, whatever the threads that parse
// it and the chunks it is read in (plain and bgzipped files)
TEST(genetic_map_threads_and_chunks) {
  // two chromosomes, the second not sorted by position, with comments,
  // blank lines, and tabs and spaces between the fields
  std::string text = "# chromosome id cM bp\n";
  std::vector<std::pair<long long, double>> rows1, rows2;
  for (int i = 0; i < 12000; i++) {
    long long pos = 1000 + 37LL * i;
    // (the genetic position as written, and as read back)
    const std::string gs = format_double(0.001 * i);
    double g = 0;
    parse_double(gs, g);
    rows1.emplace_back(pos, g);
    text += "1\tr" + std::to_string(i) + (i % 3 ? " " : "\t") + gs + " " +
            std::to_string(pos) + "\n";
    if (i % 1000 == 0) text += "\n";
  }
  for (int i = 0; i < 9000; i++) {
    // positions 500 + 11 k in the order k = 0, 8999, 1, 8998, ...
    int k = (i % 2) ? 8999 - i / 2 : i / 2;
    long long pos = 500 + 11LL * k;
    const std::string gs = format_double(0.002 * k);
    double g = 0;
    parse_double(gs, g);
    rows2.emplace_back(pos, g);
    text += "2 s" + std::to_string(k) + " " + gs + " " +
            std::to_string(pos) + "\n";
  }
  const std::string plain = write_file("big.map", text);
  const std::string bgzf = write_bgzf_file("big.map.gz", text);
  for (const std::string& path : {plain, bgzf}) {
    for (int threads : {1, 4}) {
      for (size_t buf : {static_cast<size_t>(1) << 12,
                         static_cast<size_t>(1) << 18,
                         static_cast<size_t>(1) << 23}) {
        GeneticMap m;
        m.load(path, threads, buf);
        CHECK_EQ(m.size(), rows1.size() + rows2.size());
        bool same = true;
        double g;
        for (const auto& r : rows1) {
          same = same && m.lookup("1", r.first, g) && g == r.second;
        }
        for (const auto& r : rows2) {
          same = same && m.lookup("2", r.first, g) && g == r.second;
        }
        CHECK(same);
        CHECK(!m.lookup("2", 501, g));
        CHECK(!m.lookup("3", 500, g));
      }
    }
  }
  // the first error in the file, with its line number, whatever the chunks
  // and threads (a later error is not reported)
  std::string bad = text;
  size_t at = 0;
  for (int line = 1; line < 15001; line++) at = bad.find('\n', at) + 1;
  bad.insert(at, "1 bad x 99999999\n");
  bad += "1 c 0.5\n";
  const std::string bad_plain = write_file("bad.map", bad);
  const std::string bad_bgzf = write_bgzf_file("bad.map.gz", bad);
  for (const std::string& path : {bad_plain, bad_bgzf}) {
    for (int threads : {1, 4}) {
      for (size_t buf : {static_cast<size_t>(1) << 12,
                         static_cast<size_t>(1) << 23}) {
        GeneticMap m;
        CHECK_ERROR(m.load(path, threads, buf),
                    ", line 15001: invalid genetic position 'x'");
      }
    }
  }
}

TEST(reader_two_files) {
  std::vector<std::string> sa = {"a1", "a2"}, sb = {"b1", "b2", "b3"};
  std::string va = write_file("xa.vcf", vcf_header(sa) +
    vcf_row("1", 100, "x", "A", "T", {"0|1", "0|0"}) +
    vcf_row("1", 150, "y", "A", "T,C", {"0|1", "0|0"}) +
    vcf_row("1", 200, "z", "A", ".", {"0|0", "0|0"}));
  std::string vb = write_file("xb.vcf", vcf_header(sb) +
    vcf_row("1", 100, "x", "A", "T", {"1|1", "0|0", "1|0"}) +
    vcf_row("1", 150, "y", "A", "T", {"0|1", "0|0", "1|1"}) +
    vcf_row("1", 200, "z", "A", "G", {"0|0", "1|0", "0|0"}));
  Setup s;
  s.opt = ihs_options(va);
  s.opt.stat = Stat::XPEHH;
  s.opt.stats = {Stat::XPEHH};
  s.opt.vcf_ref = vb;
  s.start();
  CHECK_EQ(s.layout.nrow, 5);
  CHECK_EQ(s.layout.pops[1].rows[0], 2);
  ChromData cd;
  CHECK(s.reader->next_chromosome(cd));
  CHECK_EQ(cd.n_sites(), 2u); // y is not biallelic in --vcf
  CHECK_EQ(cd.ncol, 2u);      // XP: every site is stored
  // XP: the role of a site is that of the pair (both populations), and its
  // cores segregate in the two populations pooled
  for (int g = 0; g < 2; g++) {
    CHECK_EQ(int(cd.retained[g]), 1);
    CHECK_EQ(int(cd.core[g]), 1);     // x: 1/4 and 3/6
    CHECK_EQ(int(cd.retained[2 + g]), 1);
    CHECK_EQ(int(cd.core[2 + g]), 1); // z: 0/4 and 1/6
  }
  CHECK_NEAR(cd.freq(0, 0), 0.25, 0);
  CHECK_NEAR(cd.freq(0, 1), 0.5, 0);
  CHECK_NEAR(cd.freq(1, 1), 1.0 / 6, 1e-15);
  const unsigned char expect[5] = {G_01, G_00, G_11, G_00, G_10};
  for (int i = 0; i < 5; i++) CHECK_EQ(int(cd.genotype(0, i)), int(expect[i]));
  // different sites, or alleles
  Setup d;
  d.opt = s.opt;
  d.opt.vcf_ref = write_file("xc.vcf", vcf_header(sb) +
    vcf_row("1", 100, "x", "A", "T", {"1|1", "0|0", "1|0"}) +
    vcf_row("1", 160, "y", "A", "T", {"0|1", "0|0", "1|1"}));
  d.start();
  CHECK_ERROR(d.reader->next_chromosome(cd), "different sites");
  d.opt.vcf_ref = write_file("xd.vcf", vcf_header(sb) +
    vcf_row("1", 100, "x", "A", "G", {"1|1", "0|0", "1|0"}));
  d.start();
  CHECK_ERROR(d.reader->next_chromosome(cd), "different alleles");
  d.opt.vcf_ref = write_file("xe.vcf", vcf_header(sb) +
    vcf_row("1", 100, "x", "A", "T", {"1|1", "0|0", "1|0"}));
  d.start();
  CHECK_ERROR(d.reader->next_chromosome(cd), "fewer records");
}

static bool parse(std::vector<std::string> args, Options& o) {
  o = Options();
  std::vector<char*> argv;
  args.insert(args.begin(), "gensel");
  for (std::string& a : args) argv.push_back(&a[0]);
  return parse_options(static_cast<int>(argv.size()), argv.data(), o);
}

TEST(options) {
  Options o;
  CHECK(parse({"ihs", "--vcf", "x.vcf", "--map=m.map", "--maf", "0.1",
               "--threads", "2", "--pop", "a,b", "--pop", "c", "--pops", "p"},
              o));
  CHECK(o.stat == Stat::IHS);
  CHECK_NEAR(o.maf, 0.1, 0);
  CHECK_EQ(o.threads, 2);
  CHECK_EQ(o.pops.size(), 3u);
  CHECK_NEAR(o.max_extend, 1e6, 0);
  CHECK_EQ(o.map_file, std::string("m.map"));
  // the options reach the kernel through ehh::scan_params()
  ehh::ScanParams p = ehh::scan_params(o.stat, true, o.scan_options(o.stat));
  CHECK_EQ(p.stat, 0);
  CHECK(!p.xp);
  CHECK_NEAR(p.maf, 0.1, 0);
  CHECK_NEAR(p.cutoff, 0.05, 0);
  CHECK_NEAR(p.max_extend, 1e6, 0);
  CHECK_NEAR(p.gap_scale, 20000, 0);
  CHECK_NEAR(p.max_gap, 200000, 0);
  CHECK_EQ(p.min_chunk, 2000);
  Options n;
  CHECK(parse({"nsl", "--vcf", "x.vcf", "--alt", "--trunc-ok"}, n));
  CHECK_NEAR(n.max_extend_nsl, 100, 0);
  p = ehh::scan_params(n.stat, false, n.scan_options(n.stat));
  CHECK_EQ(p.stat, 1);
  CHECK(!p.phased);
  CHECK(p.alt && p.trunc_ok);
  CHECK_NEAR(p.cutoff, 0, 0); // nSL has no cutoff
  CHECK_NEAR(p.max_extend, 100, 0);
  Options x;
  CHECK(parse({"xpnsl", "--vcf", "x.vcf", "--pops", "p", "--cutoff", "0.2",
               "--min-chunk", "100"}, x));
  p = ehh::scan_params(x.stat, true, x.scan_options(x.stat));
  CHECK(p.xp);
  CHECK_EQ(p.stat, 1);
  CHECK_NEAR(p.cutoff, 0.2, 0); // applied to the pooled EHH
  CHECK_NEAR(p.maf, 0, 0);      // XP statistics have no maf
  CHECK_EQ(p.min_chunk, 100);
  Options e;
  CHECK_ERROR(parse({"ihs", "--vcf", "x.vcf"}, e), "needs a genetic map");
  CHECK_ERROR(parse({"nsl", "--vcf", "x.vcf", "--map", "m"}, e),
              "does not apply to nsl");
  CHECK_ERROR(parse({"nsl", "--vcf", "x.vcf", "--cutoff", "0.1"}, e),
              "does not apply");
  CHECK_ERROR(parse({"xpnsl", "--vcf", "x.vcf"}, e), "needs two populations");
  CHECK_ERROR(parse({"xpnsl", "--vcf", "x.vcf", "--maf", "0.1"}, e),
              "does not apply");
  CHECK_ERROR(parse({"ihh12", "--vcf", "x.vcf", "--pmap", "--unphased"}, e),
              "does not apply");
  CHECK_ERROR(parse({"ihs", "--vcf", "x.vcf", "--pmap", "--maf", "0.5"}, e),
              "--maf");
  CHECK_ERROR(parse({"ihs", "--vcf", "x.vcf", "--pmap", "--threads", "1.5"}, e),
              "whole number");
  CHECK_ERROR(parse({"ihs", "--vcf", "x.vcf", "--pmap", "--foo"}, e),
              "unknown option");
  CHECK_ERROR(parse({"ihs", "--vcf", "x.vcf", "--pmap", "--pop", "a"}, e),
              "--pop needs --pops");
  CHECK_ERROR(parse({"ihs", "--vcf", "x.vcf", "--pmap", "--map", "m"}, e),
              "can not be used together");
  CHECK_ERROR(parse({"ihs", "--vcf", "x.vcf", "--pmap", "--cutoff", "x"}, e),
              "invalid value");
  CHECK_ERROR(parse({"ihs", "--vcf", "x.vcf", "--pmap", "--maf", "0x0.1"}, e),
              "invalid value");
  CHECK_ERROR(parse({"ihs", "--vcf", "x.vcf", "--pmap", "--maf", " 0.1"}, e),
              "invalid value");
  CHECK_ERROR(parse({"ihs", "--vcf", "x.vcf", "--pmap", "--max-gap", "inf"}, e),
              "invalid value");
  CHECK(parse({"ihs", "--vcf", "x.vcf", "--pmap", "--max-extend", "-1e3"}, e));
  CHECK_NEAR(e.max_extend, -1000, 0);
  CHECK_ERROR(parse({"xpehh", "--vcf", "x.vcf", "--vcf-ref", "y.vcf",
                     "--pmap", "--pop-a", "a", "--pop-b", "b"}, e),
              "need --pops");
  CHECK_ERROR(parse({"foo"}, e), "unknown statistic");
}

// several statistics in one run (gensel ihs,nsl,ihh12)
TEST(options_several_statistics) {
  Options o;
  CHECK(parse({"ihs,nsl,ihh12", "--vcf", "x.vcf", "--map", "m.map",
               "--max-extend", "5e5", "--max-extend-nsl", "200", "--cutoff",
               "0.1"}, o));
  CHECK_EQ(o.stats.size(), 3u);
  CHECK(o.stats[0] == Stat::IHS && o.stats[1] == Stat::NSL &&
        o.stats[2] == Stat::IHH12);
  CHECK_EQ(o.commands[1], std::string("nsl"));
  CHECK(o.stat == Stat::IHS && o.uses_map() && !o.is_xp());
  // --max-extend is in bp for iHS and iHH12, --max-extend-nsl in loci for
  // nSL; the cutoff does not reach nSL (ehh::scan_params())
  ehh::ScanParams p = ehh::scan_params(Stat::IHS, true,
                                       o.scan_options(Stat::IHS));
  CHECK_NEAR(p.max_extend, 5e5, 0);
  CHECK_NEAR(p.cutoff, 0.1, 0);
  p = ehh::scan_params(Stat::NSL, true, o.scan_options(Stat::NSL));
  CHECK_NEAR(p.max_extend, 200, 0);
  CHECK_NEAR(p.cutoff, 0, 0);
  // without --max-extend-nsl, nSL keeps its default (100 loci)
  Options d;
  CHECK(parse({"ihs,nsl", "--vcf", "x.vcf", "--pmap", "--max-extend", "5e5"},
              d));
  CHECK_NEAR(ehh::scan_params(Stat::NSL, true, d.scan_options(Stat::NSL))
               .max_extend, 100, 0);
  // in a run of only nSL and XP-nSL, --max-extend is in loci, as for one
  Options n;
  CHECK(parse({"xpnsl,xpehh", "--vcf", "x.vcf", "--pops", "p", "--pmap",
               "--max-extend-nsl", "50"}, n));
  CHECK(n.is_xp());
  CHECK_NEAR(n.max_extend_nsl, 50, 0);
  CHECK_NEAR(n.max_extend, 1e6, 0);
  Options m;
  CHECK(parse({"nsl", "--vcf", "x.vcf", "--max-extend", "30"}, m));
  CHECK_NEAR(m.max_extend_nsl, 30, 0);
  Options e;
  CHECK_ERROR(parse({"nsl", "--vcf", "x.vcf", "--max-extend", "30",
                     "--max-extend-nsl", "40"}, e),
              "can not be used together");
  // single-population and XP statistics together: --pops is needed
  CHECK_ERROR(parse({"ihs,xpehh", "--vcf", "x.vcf", "--pmap"}, e),
              "needs two populations: --pops");
  CHECK_ERROR(parse({"ihs,xpehh", "--vcf", "x.vcf", "--vcf-ref", "y.vcf",
                     "--pmap"}, e),
              "--vcf-ref can not be used with single-population");
  Options mx;
  CHECK(parse({"nsl,xpnsl,ihs", "--vcf", "x.vcf", "--pops", "p", "--pop",
               "c", "--pop-a", "a", "--pop-b", "b", "--maf", "0.1", "--pmap"},
              mx));
  CHECK(mx.mixed() && mx.has_xp() && mx.has_single() && !mx.is_xp());
  CHECK_EQ(mx.stats.size(), 3u);
  CHECK_ERROR(parse({"ihs,ihs", "--vcf", "x.vcf", "--pmap"}, e),
              "two statistics of the list are named 'ihs'");
  CHECK_ERROR(parse({"ihs,foo", "--vcf", "x.vcf", "--pmap"}, e),
              "unknown statistic 'foo'");
  CHECK_ERROR(parse({"ihs,ihh12", "--vcf", "x.vcf", "--pmap", "--unphased"},
                    e),
              "--unphased does not apply to ihh12");
  // an option applies if it applies to one of the statistics
  CHECK(parse({"nsl,ihh12", "--vcf", "x.vcf", "--pmap", "--cutoff", "0.2"},
              e));
  // (--alt reaches nSL; iHH12 has no alt: ehh::scan_params())
  Options a;
  CHECK(parse({"nsl,ihh12", "--vcf", "x.vcf", "--pmap", "--alt"}, a));
  CHECK(ehh::scan_params(Stat::NSL, true, a.scan_options(Stat::NSL)).alt);
  CHECK(!ehh::scan_params(Stat::IHH12, true, a.scan_options(Stat::IHH12)).alt);
}

// a statistic several times with different parameters: options of the
// items of the list (ihs:maf=0.01) and --multi-param files
TEST(options_parameter_sets) {
  Options o;
  CHECK(parse({"ihs,ihs:maf=0.01:cutoff=0.1,nsl:max-extend=200:alt,"
               "ihs:keep-low-freq:name=ihs_k",
               "--vcf", "x.vcf", "--pmap", "--maf", "0.1", "--out", "r"}, o));
  CHECK_EQ(o.runs.size(), 4u);
  CHECK_EQ(o.stats.size(), 4u);
  const std::vector<StatRun>& r = o.runs;
  CHECK_EQ(r[0].name, std::string("ihs"));
  CHECK_EQ(r[1].name, std::string("ihs_maf0.01_cutoff0.1"));
  CHECK_EQ(r[2].name, std::string("nsl_max-extend200_alt"));
  CHECK_EQ(r[3].name, std::string("ihs_k"));
  CHECK_EQ(r[1].prefix, std::string("r"));
  // the options of an item override those of the command line
  CHECK_NEAR(r[0].maf, 0.1, 0);
  CHECK_NEAR(r[1].maf, 0.01, 0);
  CHECK_NEAR(r[1].cutoff, 0.1, 0);
  CHECK_NEAR(r[0].cutoff, 0.05, 0);
  CHECK_NEAR(r[2].max_extend, 200, 0);  // in loci for nSL
  CHECK_NEAR(r[0].max_extend, 1e6, 0);
  CHECK(r[2].alt && !r[0].alt && r[3].keep_low_freq);
  // loci sets: (0.1, no) for ihs and nsl, (0.01, no), (0.1, yes)
  std::vector<LociSet> sets = o.loci_sets();
  CHECK_EQ(sets.size(), 3u);
  std::vector<StatRun> rr = o.resolved_runs();
  CHECK(rr[0].loci_set == 0 && rr[1].loci_set == 1 && rr[2].loci_set == 0 &&
        rr[3].loci_set == 2);
  Options e;
  CHECK_ERROR(parse({"ihs:foo=1", "--vcf", "x.vcf", "--pmap"}, e),
              "unknown option 'foo'");
  CHECK_ERROR(parse({"xpehh:maf=0.1", "--vcf", "x.vcf", "--pops", "p",
                     "--pmap"}, e),
              "option maf does not apply to xpehh");
  CHECK_ERROR(parse({"nsl:cutoff=0.1", "--vcf", "x.vcf"}, e),
              "option cutoff does not apply to nsl");
  CHECK_ERROR(parse({"ihs:maf", "--vcf", "x.vcf", "--pmap"}, e),
              "option maf needs a value");
  CHECK_ERROR(parse({"ihs:maf=0.6", "--vcf", "x.vcf", "--pmap"}, e),
              "in 'ihs:maf=0.6': maf should be >= 0 and < 0.5");
  CHECK_ERROR(parse({"ihs:alt=maybe", "--vcf", "x.vcf", "--pmap"}, e),
              "alt should be yes or no");
  CHECK_ERROR(parse({"ihs:name=a/b", "--vcf", "x.vcf", "--pmap"}, e),
              "invalid name 'a/b'");
  CHECK_ERROR(parse({"ihs:maf=0.1:maf=0.2", "--vcf", "x.vcf", "--pmap"}, e),
              "option maf given twice");
  CHECK_ERROR(parse({"ihs:maf=0.1,ihs:maf=0.1", "--vcf", "x.vcf", "--pmap"},
                    e),
              "named 'ihs_maf0.1'");

  // --multi-param (selscan's format): the list for each set, outputs
  // <out>.pconfig<i>; the options of an item override those of the set
  std::string mp = write_file("mp.json",
    "{\"params\": [ {\"maf\": 0.01, \"cutoff\": 0.1},\n"
    "  {\"max-extend\": 500000, \"max-extend-nsl\": 50},\n  {} ]}\n");
  Options m;
  CHECK(parse({"ihs,nsl:maf=0.2", "--vcf", "x.vcf", "--pmap", "--out", "r",
               "--multi-param", mp}, m));
  CHECK_EQ(m.runs.size(), 6u);
  CHECK_EQ(m.runs[0].prefix, std::string("r.pconfig0"));
  CHECK_EQ(m.runs[5].prefix, std::string("r.pconfig2"));
  CHECK_EQ(m.runs[1].name, std::string("nsl_maf0.2"));
  CHECK_NEAR(m.runs[0].maf, 0.01, 0);
  CHECK_NEAR(m.runs[0].cutoff, 0.1, 0);
  CHECK_NEAR(m.runs[1].maf, 0.2, 0);    // the item's
  CHECK_NEAR(m.runs[2].max_extend, 5e5, 0);
  CHECK_NEAR(m.runs[3].max_extend, 50, 0);
  CHECK_NEAR(m.runs[4].maf, 0.05, 0);   // the default
  CHECK_EQ(m.loci_sets().size(), 3u);   // 0.01, 0.2, 0.05
  // in a run of only nSL, max-extend is in loci
  std::string mp2 = write_file("mp2.json",
                               "{\"params\": [{\"max-extend\": 30}]}");
  Options n;
  CHECK(parse({"nsl", "--vcf", "x.vcf", "--multi-param", mp2}, n));
  CHECK_NEAR(n.runs[0].max_extend, 30, 0);
  // errors (as selscan's)
  auto bad = [&](const std::string& text, const std::string& msg) {
    std::string f = write_file("mp_bad.json", text);
    CHECK_ERROR(parse({"ihs", "--vcf", "x.vcf", "--pmap", "--multi-param",
                       f}, e), msg);
  };
  bad("{\"params\": []}", "non-empty \"params\" array");
  bad("[1, 2]", "non-empty \"params\" array");
  bad("{\"params\": [{\"maf\": 0.1,}]}", "expected a key");
  bad("{\"params\": [{\"gap\": 1}]}", "unknown key \"gap\"");
  bad("{\"params\": [{\"maf\": \"x\"}]}", "\"maf\" must be a number");
  bad("{\"params\": [{\"max-extend\": 1.5}]}",
      "\"max-extend\" must be an integer");
  bad("{\"params\": [{\"maf\": 0.7}]}", "params[0]: maf should be");
  bad("{\"params\": [3]}", "params[0] is not an object");
  CHECK_ERROR(parse({"ihs", "--vcf", "x.vcf", "--pmap", "--multi-param",
                     tmp_path("no_such.json")}, e),
              "could not open --multi-param file");
}

TEST(layout_xp_with_pops) {
  std::string path = write_file("xp_layout.vcf", vcf_header(S4) +
    vcf_row("1", 100, "a", "A", "T", {"0|1", "0|0", "1|1", "0|0"}));
  Setup s;
  s.opt = ihs_options(path);
  s.opt.stat = Stat::XPNSL;
  s.opt.stats = {Stat::XPNSL};
  s.opt.pops_file = write_file("xp3.txt", "s1\tA\ns2\tB\ns3\tC\n");
  CHECK_ERROR(s.start(), "set --pop-a and --pop-b");
  s.opt.pop_a = "C";
  s.opt.pop_b = "A";
  s.start();
  CHECK_EQ(s.layout.pops[0].name, std::string("C"));
  CHECK_EQ(s.layout.pops[0].rows.size(), 1u);
  CHECK_EQ(s.layout.row_of_sample[1], -1); // s2 (B) is not analysed
  CHECK_EQ(s.layout.nrow, 2);
  // with a single-population statistic too (on B): the rows of the XP
  // pair come first, C then A, whatever their order in the VCF, then B
  s.opt.stats = {Stat::IHS, Stat::XPNSL};
  s.opt.pops = {"B"};
  s.start();
  CHECK_EQ(s.layout.pops[0].name, std::string("B"));
  CHECK_EQ(s.layout.xp_a, 1); // C
  CHECK_EQ(s.layout.xp_b, 2); // A
  CHECK(s.layout.row_of_sample == std::vector<int>({1, 2, 0, -1}));
  CHECK(s.layout.row_group == std::vector<int>({1, 2, 0}));
}

// single-population and XP statistics together: the populations of the
// single-population statistics, then those of the pair; a role slot for the
// pair
TEST(layout_and_roles_mixed) {
  std::string pops = write_file("mixed.txt", "s1\tA\ns2\tA\ns3\tB\ns4\tC\n");
  std::string path = write_file("mixed.vcf", vcf_header(S4) +
    // C monomorphic, the pair segregating
    vcf_row("1", 100, "a", "A", "T", {"0|1", "0|0", "0|0", "0|0"}) +
    // monomorphic everywhere: not stored
    vcf_row("1", 200, "b", "A", "T", {"0|0", "0|0", "0|0", "0|0"}) +
    // C segregating, the pair monomorphic
    vcf_row("1", 300, "c", "A", "T", {"0|0", "0|0", "0|0", "0|1"}));
  Setup s;
  s.opt = ihs_options(path);
  s.opt.stats = {Stat::IHS, Stat::XPEHH};
  s.opt.pops_file = pops;
  s.opt.pops = {"C"};
  s.opt.pop_a = "A";
  s.opt.pop_b = "B";
  s.start();
  CHECK_EQ(s.layout.pops.size(), 3u);
  CHECK_EQ(s.layout.pops[0].name, std::string("C"));
  CHECK_EQ(s.layout.n_single, 1);
  CHECK_EQ(s.layout.xp_a, 1);
  CHECK_EQ(s.layout.xp_b, 2);
  CHECK_EQ(s.layout.n_roles, 4);
  CHECK_EQ(s.layout.xp_slot, 3);
  // the rows of the XP pair come first (A, then B), then those of C
  CHECK(s.layout.row_of_sample == std::vector<int>({0, 1, 2, 3}));
  CHECK(s.layout.row_group == std::vector<int>({1, 1, 2, 0}));
  CHECK(s.layout.pops[0].rows == std::vector<int>({3}));
  CHECK(s.layout.pops[1].rows == std::vector<int>({0, 1}));
  ChromData cd;
  CHECK(s.reader->next_chromosome(cd));
  CHECK_EQ(cd.n_sites(), 3u);
  CHECK_EQ(cd.n_roles, 4);
  // slots: C, A and B (no role of their own), the pair (which uses the
  // loci segregating in the two populations together)
  const std::vector<unsigned char> roles = {0, 0, 0, 1,  0, 0, 0, 0,
                                            1, 0, 0, 0};
  CHECK(cd.retained == roles);
  CHECK(cd.core == roles);
  CHECK_EQ(cd.ncol, 2u); // site b is used by none
  CHECK_NEAR(cd.freq(0, 1), 0.25, 1e-12); // A
  CHECK_NEAR(cd.freq(2, 0), 0.5, 1e-12);  // C
  // a missing genotype in a population of the pair is an error, as with
  // only XP statistics
  Setup m;
  m.opt = s.opt;
  m.opt.vcf = write_file("mixed_missing.vcf", vcf_header(S4) +
    vcf_row("1", 100, "a", "A", "T", {"0|1", "0|0", ".|.", "0|1"}));
  m.start();
  CHECK_ERROR(m.reader->next_chromosome(cd), "in population B");
}

static void check_chrom_equal(const ChromData& a, const ChromData& b) {
  CHECK_EQ(a.name, b.name);
  CHECK_EQ(a.n_groups, b.n_groups);
  CHECK_EQ(a.nrow, b.nrow);
  CHECK_EQ(a.n_sites(), b.n_sites());
  CHECK_EQ(a.ncol, b.ncol);
  CHECK_EQ(a.ids, b.ids);
  CHECK(a.pos == b.pos);
  CHECK(a.id_end == b.id_end);
  CHECK(a.n_alt == b.n_alt);
  CHECK(a.n_valid == b.n_valid);
  CHECK(a.retained == b.retained);
  CHECK(a.core == b.core);
  CHECK(a.col == b.col);
  CHECK(a.gpos == b.gpos);
  CHECK_EQ(a.words_per_col, b.words_per_col);
  CHECK_EQ(a.geno.size(), b.geno.size());
  for (size_t i = 0; i < a.geno.size(); i++) {
    CHECK_EQ(int(a.geno.data()[i]), int(b.geno.data()[i]));
  }
  CHECK(a.missing_index == b.missing_index);
  CHECK(a.missing == b.missing);
}

static void check_stats_equal(const ReadStats& a, const ReadStats& b) {
  CHECK_EQ(a.records, b.records);
  CHECK_EQ(a.not_snp, b.not_snp);
  CHECK_EQ(a.missing, b.missing);
  CHECK_EQ(a.duplicates, b.duplicates);
  CHECK_EQ(a.sites, b.sites);
  CHECK_EQ(a.stored, b.stored);
  CHECK_EQ(a.chromosomes, b.chromosomes);
}

TEST(reader_multithreaded_bgzf_and_parity) {
  std::vector<std::string> samples;
  for (int i = 0; i < 10; i++) samples.push_back("s" + std::to_string(i));
  std::string pops = write_file(
    "mt_pops.txt",
    "s0\tp1\ns1\tp1\ns2\tp1\ns3\tp1\ns5\tp2\ns6\tp2\ns7\tp2\ns8\tp2\n");
  std::string text = vcf_header(samples);
  const std::vector<std::string> gts = {"0|0", "0|1", "1|0", "1|1"};
  int site_id = 0;
  for (int chr = 1; chr <= 3; chr++) {
    std::string cname = std::to_string(chr);
    for (int i = 0; i < 80; i++) {
      long pos = (i + 1) * 100;
      std::vector<std::string> row(10);
      for (int j = 0; j < 10; j++) {
        // mix polymorphic and monomorphic sites
        row[j] = (i % 5 == 0) ? "0|0" : gts[(i + j + chr) % 4];
      }
      if (i % 13 == 4) {
        // non-SNP record
        text += vcf_row(cname, pos, "indel" + std::to_string(site_id++), "AT",
                        "A", row);
        continue;
      }
      if (i % 19 == 7) {
        // missing genotype site
        row[2] = ".|.";
      }
      text += vcf_row(cname, pos, "rs" + std::to_string(site_id++), "A", "T",
                      row);
      if (i % 17 == 5) {
        // duplicate position (will cross chunk boundaries for small buffers)
        text += vcf_row(cname, pos, "dup" + std::to_string(site_id++), "A",
                        "G", row);
      }
    }
  }
  std::string plain_path = write_file("mt_test.vcf", text);
  std::string gz_path = write_file("mt_test.vcf.gz", text, true);
  std::string bgzf_path = write_bgzf_file("mt_test.bgz.vcf.gz", text, 512);

  auto run_all = [&](const std::string& path, int threads, size_t bs,
                     std::vector<std::unique_ptr<ChromData>>& out,
                     ReadStats& rs) {
    Setup s;
    s.opt = ihs_options(path);
    s.opt.pops_file = pops;
    s.opt.skip_duplicates = true;
    s.opt.skip_missing_sites = true;
    s.opt.threads = threads;
    s.start(bs);
    out.clear();
    while (true) {
      std::unique_ptr<ChromData> cd(new ChromData());
      if (!s.reader->next_chromosome(*cd)) break;
      out.push_back(std::move(cd));
    }
    rs = s.reader->stats();
  };

  std::vector<std::unique_ptr<ChromData>> ref_cds;
  ReadStats ref_rs;
  run_all(plain_path, 1, 1 << 23, ref_cds, ref_rs);
  CHECK_EQ(ref_cds.size(), 3u);
  CHECK(ref_rs.duplicates > 0);
  CHECK(ref_rs.missing > 0);
  CHECK(ref_rs.not_snp > 0);

  for (const std::string& p : {plain_path, gz_path, bgzf_path}) {
    for (int nt : {1, 4}) {
      for (size_t bs : {size_t(1) << 23, size_t(512)}) {
        std::vector<std::unique_ptr<ChromData>> cds;
        ReadStats rs;
        run_all(p, nt, bs, cds, rs);
        CHECK_EQ(cds.size(), ref_cds.size());
        for (size_t c = 0; c < cds.size(); c++) {
          check_chrom_equal(*ref_cds[c], *cds[c]);
        }
        check_stats_equal(ref_rs, rs);
      }
    }
  }
}

// The packed genotypes: every genotype of every stored site, read back
// from the packed columns (with the rows numbered by population), and the
// missing masks of the sites used by one population while the other, which
// does not use them, has missing genotypes; with batches of one or many
// threads and small buffers, so that the sites carried from one batch to
// the next (Pending) carry their masks too.
TEST(reader_packed_genotypes_and_masks) {
  std::vector<std::string> samples;
  for (int j = 0; j < 70; j++) samples.push_back("s" + std::to_string(j));
  // even samples p1, odd samples p2 (interleaved in the VCF)
  std::string pops_text;
  for (int j = 0; j < 70; j++) {
    pops_text += samples[j] + (j % 2 == 0 ? "\tp1\n" : "\tp2\n");
  }
  std::string pops = write_file("packed_pops.txt", pops_text);
  const std::vector<std::string> gts = {"0|0", "0|1", "1|0", "1|1"};
  const unsigned char bytes[4] = {G_00, G_01, G_10, G_11};
  std::string text = vcf_header(samples);
  // the expected genotype byte of each sample at each site
  std::vector<std::vector<unsigned char>> expect;
  for (int i = 0; i < 300; i++) {
    std::vector<std::string> row(70);
    std::vector<unsigned char> e(70);
    for (int j = 0; j < 70; j++) {
      int g = 0;
      if (j % 2 == 0) {
        // p1: polymorphic (used)
        g = (i * 7 + j * 3 + (i * j) % 5) % 4;
      } else if (i % 3 == 0 && j % 11 == 1) {
        // p2: monomorphic (not used), with some missing genotypes
        g = -1;
      }
      row[j] = g < 0 ? ".|." : gts[g];
      e[j] = g < 0 ? G_MISSING : bytes[g];
    }
    text += vcf_row("1", 100 * (i + 1), "r" + std::to_string(i), "A", "T", row);
    expect.push_back(e);
  }
  std::string path = write_bgzf_file("packed.vcf.gz", text, 700);
  std::unique_ptr<ChromData> first;
  for (int nt : {1, 4}) {
    for (size_t bs : {size_t(1) << 23, size_t(900)}) {
      Setup s;
      s.opt = ihs_options(path);
      s.opt.pops_file = pops;
      s.opt.threads = nt;
      s.start(bs);
      std::unique_ptr<ChromData> cd(new ChromData());
      CHECK(s.reader->next_chromosome(*cd));
      CHECK_EQ(cd->nrow, 70u);
      CHECK_EQ(cd->words_per_col, 3u); // 140 bits
      CHECK_EQ(cd->geno.size(), cd->ncol * 3 * 8);
      CHECK_EQ(cd->missing_index.size(), cd->ncol);
      size_t n_masks = 0;
      for (size_t k = 0; k < cd->n_sites(); k++) {
        const int c = cd->col[k];
        if (c < 0) continue;
        bool any_missing = false;
        for (int j = 0; j < 70; j++) {
          const int r = s.layout.row_of_sample[j];
          CHECK_EQ(int(cd->genotype(c, r)), int(expect[k][j]));
          any_missing |= expect[k][j] == G_MISSING;
        }
        // a mask only where a genotype is missing
        CHECK_EQ(cd->missing_index[c] >= 0, any_missing);
        n_masks += any_missing;
        // the bits beyond the last row are 0
        CHECK_EQ(cd->geno_col(c)[2] >> 12, 0ULL);
      }
      CHECK(n_masks > 50);
      CHECK_EQ(cd->missing.size(), n_masks * 2);
      if (first) {
        check_chrom_equal(*first, *cd);
      } else {
        first = std::move(cd);
      }
    }
  }
}

TEST(reader_multithreaded_two_files_mismatch_buffers) {
  std::vector<std::string> sa = {"a1", "a2", "a3", "a4"};
  std::vector<std::string> sb = {"b1", "b2", "b3", "b4", "b5", "b6"};
  std::string ta = vcf_header(sa), tb = vcf_header(sb);
  const std::vector<std::string> gts = {"0|0", "0|1", "1|0", "1|1"};
  for (int chr = 1; chr <= 2; chr++) {
    std::string cn = std::to_string(chr);
    for (int i = 0; i < 60; i++) {
      long pos = (i + 1) * 50;
      std::vector<std::string> ra(4), rb(6);
      for (int j = 0; j < 4; j++) ra[j] = gts[(i + j) % 4];
      for (int j = 0; j < 6; j++) rb[j] = gts[(i + j + 1) % 4];
      ta += vcf_row(cn, pos, "s" + std::to_string(i), "A", "C", ra);
      tb += vcf_row(cn, pos, "s" + std::to_string(i), "A", "C", rb);
    }
  }
  std::string pa = write_bgzf_file("xp_mt_a.vcf.gz", ta, 384);
  std::string pb = write_bgzf_file("xp_mt_b.vcf.gz", tb, 640);

  Setup s1, s4;
  s1.opt = ihs_options(pa);
  s1.opt.stat = Stat::XPEHH;
  s1.opt.stats = {Stat::XPEHH};
  s1.opt.vcf_ref = pb;
  s1.opt.threads = 1;
  s1.start(1 << 23, 1 << 23);

  s4.opt = s1.opt;
  s4.opt.threads = 4;
  // Deliberately mismatched small buffer sizes so ref_ and vcf_ exhaust their
  // chunks at different points mid-batch.
  s4.start(512, 777);

  ChromData c1, c4;
  int nchr = 0;
  while (s1.reader->next_chromosome(c1)) {
    CHECK(s4.reader->next_chromosome(c4));
    check_chrom_equal(c1, c4);
    nchr++;
  }
  CHECK(!s4.reader->next_chromosome(c4));
  CHECK_EQ(nchr, 2);
  check_stats_equal(s1.reader->stats(), s4.reader->stats());
}

TEST(reader_multithreaded_error_order) {
  std::string h = vcf_header(S4);
  // 1) Multiple malformed records in one parallel batch -> report the FIRST
  {
    std::string text = h;
    for (int i = 0; i < 60; i++) {
      std::vector<std::string> row = {"0|1", "0|0", "1|1", "0|0"};
      if (i == 20 || i == 45) row[1] = "0|2";
      text += vcf_row("1", (i + 1) * 100, "r" + std::to_string(i), "A", "T",
                      row);
    }
    Setup s;
    s.opt = ihs_options(write_file("mt_err1.vcf", text));
    s.opt.threads = 4;
    s.start();
    ChromData cd;
    CHECK_ERROR(s.reader->next_chromosome(cd), "1:2100 (r20)");
  }
  // 2) Decode error on site 20 before unsorted position on site 30 -> report
  //    site 20's decode error, matching serial semantics
  {
    std::string text = h;
    for (int i = 0; i < 40; i++) {
      std::vector<std::string> row = {"0|1", "0|0", "1|1", "0|0"};
      long pos = (i == 30) ? 500 : (i + 1) * 100;
      if (i == 20) row[0] = "0|2";
      text += vcf_row("1", pos, "r" + std::to_string(i), "A", "T", row);
    }
    Setup s;
    s.opt = ihs_options(write_file("mt_err2.vcf", text));
    s.opt.threads = 4;
    s.start();
    ChromData cd;
    CHECK_ERROR(s.reader->next_chromosome(cd), "invalid allele");
  }
  // 3) Multiple unphased sites in one batch -> first site in file order
  {
    std::string text = h;
    for (int i = 0; i < 60; i++) {
      std::vector<std::string> row = {"0|1", "0|0", "1|1", "0|0"};
      if (i == 25) row[2] = "0/1";
      if (i == 50) row[0] = "1/0";
      text += vcf_row("1", (i + 1) * 100, "r" + std::to_string(i), "A", "T",
                      row);
    }
    std::string path = write_file("mt_err3.vcf", text);
    Setup s;
    s.opt = ihs_options(path);
    s.opt.threads = 4;
    s.start();
    ChromData cd;
    CHECK(s.reader->next_chromosome(cd));
    CHECK(s.reader->unphased_seen());
    CHECK(s.reader->unphased_where().find("s3 at 1:2600 (r25)") !=
          std::string::npos);
    // And for iHH12, unphased error at site 25 takes precedence over decode
    // error at site 40
    Setup h12;
    h12.opt = ihs_options(path);
    h12.opt.stat = Stat::IHH12;
    h12.opt.stats = {Stat::IHH12};
    h12.opt.threads = 4;
    h12.start();
    CHECK_ERROR(h12.reader->next_chromosome(cd), "1:2600 (r25)");
  }
}
