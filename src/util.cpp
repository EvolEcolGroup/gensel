#include "util.h"

#include <charconv>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <new>

namespace gensel {

std::vector<std::string> split_ws(std::string_view s) {
  std::vector<std::string> out;
  size_t i = 0, n = s.size();
  while (i < n) {
    while (i < n && (s[i] == ' ' || s[i] == '\t')) i++;
    size_t j = i;
    while (j < n && s[j] != ' ' && s[j] != '\t') j++;
    if (j > i) out.emplace_back(s.substr(i, j - i));
    i = j;
  }
  return out;
}

std::vector<std::string> split_char(std::string_view s, char sep) {
  std::vector<std::string> out;
  size_t start = 0;
  while (true) {
    size_t k = s.find(sep, start);
    if (k == std::string_view::npos) {
      out.emplace_back(s.substr(start));
      break;
    }
    out.emplace_back(s.substr(start, k - start));
    start = k + 1;
  }
  return out;
}

bool parse_double(std::string_view s, double& x) {
  if (s.empty()) return false;
  // only decimal numbers: strtod would also accept leading whitespace,
  // hexadecimal numbers, "inf" and "nan"
  for (char c : s) {
    if (!((c >= '0' && c <= '9') || c == '.' || c == '-' || c == '+' ||
          c == 'e' || c == 'E')) {
      return false;
    }
  }
#if defined(__cpp_lib_to_chars) && __cpp_lib_to_chars >= 201611L
  // from_chars (correctly rounded, as strtod, but faster and without a copy)
  {
    const char* b = s.data();
    const char* e = s.data() + s.size();
    if (*b == '+' && e - b > 1 && b[1] != '-' && b[1] != '+') b++;
    double v;
    auto res = std::from_chars(b, e, v, std::chars_format::general);
    if (res.ec == std::errc() && res.ptr == e) {
      x = v;
      return std::isfinite(x);
    }
    // (out of range, e.g. underflow: as strtod, below)
    if (res.ec != std::errc::result_out_of_range) return false;
  }
#endif
  // strtod needs a NUL-terminated string
  char buf[64];
  std::string tmp;
  const char* c;
  if (s.size() < sizeof(buf)) {
    std::memcpy(buf, s.data(), s.size());
    buf[s.size()] = '\0';
    c = buf;
  } else {
    tmp.assign(s);
    c = tmp.c_str();
  }
  char* end = nullptr;
  x = std::strtod(c, &end);
  if (end != c + s.size()) return false;
  return std::isfinite(x);
}

bool parse_int64(std::string_view s, long long& x) {
  if (s.empty()) return false;
  const char* b = s.data();
  const char* e = s.data() + s.size();
  if (*b == '+') b++;
  auto res = std::from_chars(b, e, x);
  return res.ec == std::errc() && res.ptr == e;
}

void append_double(std::string& s, double x) {
  if (std::isnan(x)) {
    s += "NA";
    return;
  }
  if (std::isinf(x)) {
    s += (x > 0) ? "Inf" : "-Inf";
    return;
  }
  char buf[64];
  auto res = std::to_chars(buf, buf + sizeof(buf), x,
                           std::chars_format::general, 10);
  s.append(buf, res.ptr);
}

void append_int(std::string& s, long long x) {
  char buf[32];
  auto res = std::to_chars(buf, buf + sizeof(buf), x);
  s.append(buf, res.ptr);
}

std::string format_double(double x) {
  std::string s;
  append_double(s, x);
  return s;
}

std::string site_label(std::string_view chrom, long long pos,
                       std::string_view id) {
  std::string s(chrom);
  s += ':';
  append_int(s, pos);
  if (!id.empty() && id != ".") {
    s += " (";
    s += id;
    s += ')';
  }
  return s;
}

ByteBuffer::~ByteBuffer() { std::free(p_); }

unsigned char* ByteBuffer::append(size_t n) {
  if (size_ + n > cap_) {
    size_t cap = cap_ + cap_ / 2;
    if (cap < size_ + n) cap = size_ + n;
    if (cap < (1u << 20)) cap = 1u << 20;
    void* q = std::realloc(p_, cap);
    if (q == nullptr) throw std::bad_alloc();
    p_ = static_cast<unsigned char*>(q);
    cap_ = cap;
  }
  unsigned char* out = p_ + size_;
  size_ += n;
  return out;
}

void ByteBuffer::release() {
  std::free(p_);
  p_ = nullptr;
  size_ = 0;
  cap_ = 0;
}

} // namespace gensel
