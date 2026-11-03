// Streaming VCF reader. The record and genotype parsing is adapted from the
// fast VCF parser of tidypopgen (src/vcf_parser_fast.cpp,
// https://github.com/EvolEcolGroup/tidypopgen, GPL-3, by the same research
// group): header and sample names from the #CHROM line, empty lines and CRLF
// line endings tolerated, biallelic SNPs recognised by single-character
// alleles, and a single pass over each genotype field that jumps from one
// allele to the next. Here the genotypes are decoded into tidygensel's byte
// encoding (keeping the phase), for the selected samples only, and nothing
// is written to disk.
#include "vcf.h"

#include <cstring>

#include "util.h"

namespace gensel {

/******************************************************************************/
// LineReader

LineReader::LineReader(const std::string& path, size_t buffer_size)
    : path_(path) {
  f_ = gzopen(path.c_str(), "rb");
  if (f_ == nullptr) throw Error("cannot open file " + path);
  gzbuffer(f_, 1 << 20);
  buf_.resize(buffer_size > 0 ? buffer_size : 1);
}

LineReader::~LineReader() {
  if (f_ != nullptr) gzclose(f_);
}

bool LineReader::fill() {
  if (eof_) return false;
  int n = gzread(f_, buf_.data(), static_cast<unsigned>(buf_.size()));
  int err = Z_OK;
  const char* msg = gzerror(f_, &err);
  if (n < 0 || (err != Z_OK && err != Z_STREAM_END)) {
    throw Error("error reading " + path_ + ": " +
                (err == Z_BUF_ERROR ? "unexpected end of file (truncated?)"
                                    : std::string(msg)));
  }
  if (n == 0) {
    eof_ = true;
    return false;
  }
  start_ = 0;
  end_ = static_cast<size_t>(n);
  return true;
}

bool LineReader::next(const char*& line, size_t& len) {
  bool use_carry = false;
  carry_.clear();
  while (true) {
    if (start_ == end_ && !fill()) {
      if (!use_carry) return false;
      // last line, without a final end of line
      lineno_++;
      if (!carry_.empty() && carry_.back() == '\r') carry_.pop_back();
      line = carry_.c_str();
      len = carry_.size();
      return true;
    }
    char* b = buf_.data() + start_;
    char* nl = static_cast<char*>(std::memchr(b, '\n', end_ - start_));
    if (nl != nullptr) {
      size_t n = static_cast<size_t>(nl - b);
      start_ += n + 1;
      lineno_++;
      if (!use_carry) {
        *nl = '\0';
        if (n > 0 && b[n - 1] == '\r') b[--n] = '\0';
        line = b;
        len = n;
        return true;
      }
      carry_.append(b, n);
      if (!carry_.empty() && carry_.back() == '\r') carry_.pop_back();
      line = carry_.c_str();
      len = carry_.size();
      return true;
    }
    // the line continues in the next block
    carry_.append(b, end_ - start_);
    use_carry = true;
    start_ = end_;
  }
}

/******************************************************************************/
// VcfFile

VcfFile::VcfFile(const std::string& path, size_t buffer_size)
    : reader_(path, buffer_size) {
  const char* line;
  size_t len;
  bool found = false;
  while (reader_.next(line, len)) {
    if (len == 0) continue;
    if (line[0] != '#') break;
    if (len >= 6 && std::strncmp(line, "#CHROM", 6) == 0) {
      std::vector<std::string> f =
        split_char(std::string_view(line, len), '\t');
      if (f.size() < 8) {
        throw Error(path + ": the #CHROM header line has fewer than 8 "
                    "tab-separated fields");
      }
      // (trailing tabs would give empty sample names)
      while (f.size() > 9 && f.back().empty()) f.pop_back();
      for (size_t i = 9; i < f.size(); i++) {
        if (f[i].empty()) {
          throw Error(path + ": empty sample name in the #CHROM header line");
        }
        samples_.push_back(f[i]);
      }
      found = true;
      break;
    }
  }
  if (!found) {
    throw Error(path + ": no #CHROM header line found (is it a VCF file?)");
  }
}

std::string VcfFile::where() const {
  std::string s = reader_.path() + ", line " +
                  std::to_string(reader_.line_number());
  if (!chrom_.empty()) s += " (" + site_label(chrom_, pos_, id_) + ")";
  return s;
}

void VcfFile::fail(const std::string& msg) const {
  throw Error(where() + ": " + msg);
}

bool VcfFile::next_record() {
  const char* line;
  size_t len;
  // skip empty lines and any header line left
  do {
    if (!reader_.next(line, len)) {
      line_ = nullptr;
      return false;
    }
  } while (len == 0 || line[0] == '#');
  line_ = line;
  len_ = len;
  chrom_ = std::string_view();
  const char* end = line + len;
  // the first 9 fields: CHROM POS ID REF ALT QUAL FILTER INFO FORMAT
  const char* f[10];
  f[0] = line;
  int nf = 1;
  for (const char* p = line; nf < 10;) {
    const char* t = static_cast<const char*>(std::memchr(p, '\t', end - p));
    if (t == nullptr) break;
    f[nf++] = t + 1;
    p = t + 1;
  }
  if (nf < 8) {
    fail("a record has fewer than 8 tab-separated fields");
  }
  auto field = [&](int k) {
    const char* b = f[k];
    const char* e = (k + 1 < nf) ? f[k + 1] - 1 : end;
    return std::string_view(b, static_cast<size_t>(e - b));
  };
  if (field(0).empty()) {
    fail("a record has an empty CHROM field");
  }
  chrom_ = field(0);
  id_ = field(2);
  ref_ = field(3);
  alt_ = field(4);
  if (!parse_int64(field(1), pos_) || pos_ < 0) {
    std::string bad(field(1));
    // do not label the record with a position that could not be read
    chrom_ = std::string_view();
    pos_ = 0;
    fail("invalid position '" + bad + "'");
  }
  format_ = (nf >= 9) ? field(8) : std::string_view();
  genotypes_ = (nf >= 10) ? f[9] : nullptr;
  return true;
}

static inline bool is_base(char c) {
  switch (c) {
  case 'A': case 'C': case 'G': case 'T': case 'N':
  case 'a': case 'c': case 'g': case 't': case 'n':
    return true;
  default:
    return false;
  }
}

bool VcfFile::is_biallelic_snp() const {
  return ref_.size() == 1 && alt_.size() == 1 && is_base(ref_[0]) &&
         (is_base(alt_[0]) || alt_[0] == '.');
}

DecodeInfo VcfFile::decode(const std::vector<int>& row_of_sample,
                           unsigned char* col) const {
  DecodeInfo info;
  size_t n = samples_.size();
  if (n == 0) return info;
  // FORMAT must start with GT (as required by the VCF specification when
  // genotypes are present)
  if (genotypes_ == nullptr) fail("the record has no genotypes");
  if (format_.size() < 2 || format_[0] != 'G' || format_[1] != 'T' ||
      (format_.size() > 2 && format_[2] != ':')) {
    fail("the FORMAT field does not start with GT");
  }
  const char* end = line_ + len_;
  const bool no_alt = (alt_.size() == 1 && alt_[0] == '.');
  const char max_allele = no_alt ? '0' : '1';
  const char* p = genotypes_;
  for (size_t i = 0; i < n; i++) {
    if (p == nullptr) {
      fail("the record has " + std::to_string(i) + " genotypes, but the "
           "header lists " + std::to_string(n) + " samples");
    }
    int r = row_of_sample[i];
    const char* q = p;
    if (r >= 0) {
      auto at_end = [&](const char* x) {
        return x >= end || *x == ':' || *x == '\t';
      };
      unsigned char g;
      if (at_end(q)) {
        fail("empty genotype for sample " + samples_[i]);
      }
      char a1 = *q++;
      if (at_end(q)) {
        // a single allele: only "." (missing) is accepted
        if (a1 != '.') {
          fail("the genotype of sample " + samples_[i] + " is not diploid "
               "(gensel requires diploid genotypes)");
        }
        g = G_MISSING;
      } else {
        char sep = *q++;
        if ((sep != '/' && sep != '|') || at_end(q)) {
          fail("invalid genotype for sample " + samples_[i]);
        }
        char a2 = *q++;
        if (!at_end(q)) {
          if (*q == '/' || *q == '|') {
            fail("the genotype of sample " + samples_[i] + " is not "
                 "diploid (gensel requires diploid genotypes)");
          }
          fail("invalid genotype for sample " + samples_[i] +
               " (a biallelic site can only have alleles 0, 1 or .)");
        }
        bool ok1 = (a1 == '.') || (a1 >= '0' && a1 <= max_allele);
        bool ok2 = (a2 == '.') || (a2 >= '0' && a2 <= max_allele);
        if (!ok1 || !ok2) {
          fail("invalid allele in the genotype of sample " + samples_[i] +
               (no_alt ? " (the site has no ALT allele)"
                       : " (a biallelic site can only have alleles 0, 1 "
                         "or .)"));
        }
        if (a1 == '.' || a2 == '.') {
          g = G_MISSING;
        } else if (sep == '|') {
          g = (a1 == '0') ? (a2 == '0' ? G_00 : G_01)
                          : (a2 == '0' ? G_10 : G_11);
        } else {
          g = static_cast<unsigned char>((a1 - '0') + (a2 - '0'));
          if (info.n_unphased++ == 0) info.first_unphased = i;
        }
      }
      col[r] = g;
    }
    // move to the next field
    const char* t =
      (q < end) ? static_cast<const char*>(std::memchr(q, '\t', end - q))
                : nullptr;
    p = (t != nullptr) ? t + 1 : nullptr;
  }
  // more fields than samples (an empty trailing field is tolerated)
  if (p != nullptr && p < end) {
    fail("the record has more genotypes than the samples in the header");
  }
  return info;
}

/******************************************************************************/

void count_alleles(const unsigned char* col, const std::vector<int>& row_group,
                   int n_groups, AlleleCounts& out) {
  static const int alt_of[5] = {0, 1, 2, 0, 1};
  long long n_alt[64] = {0}, n_valid[64] = {0}, n_miss[64] = {0};
  std::vector<long long> big_alt, big_valid, big_miss;
  long long* a = n_alt;
  long long* v = n_valid;
  long long* m = n_miss;
  if (n_groups > 64) {
    big_alt.assign(n_groups, 0);
    big_valid.assign(n_groups, 0);
    big_miss.assign(n_groups, 0);
    a = big_alt.data();
    v = big_valid.data();
    m = big_miss.data();
  }
  size_t nrow = row_group.size();
  for (size_t r = 0; r < nrow; r++) {
    int g = row_group[r];
    if (g < 0) continue;
    unsigned char b = col[r];
    if (b == G_MISSING || b > G_10) {
      m[g]++;
    } else {
      v[g] += 2;
      a[g] += alt_of[b];
    }
  }
  out.n_alt.resize(n_groups);
  out.n_valid.resize(n_groups);
  out.n_missing.resize(n_groups);
  for (int g = 0; g < n_groups; g++) {
    out.n_alt[g] = static_cast<double>(a[g]);
    out.n_valid[g] = static_cast<double>(v[g]);
    out.n_missing[g] = static_cast<double>(m[g]);
  }
}

} // namespace gensel
