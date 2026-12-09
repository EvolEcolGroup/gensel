// Small utilities shared by gensel: errors, parsing and formatting of
// numbers, and a growable byte buffer.
#ifndef GENSEL_UTIL_H
#define GENSEL_UTIL_H

#include <cstddef>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace gensel {

// an error to report to the user (the program stops with this message)
struct Error : std::runtime_error {
  using std::runtime_error::runtime_error;
};

// split a string on spaces and tabs (empty fields are dropped)
std::vector<std::string> split_ws(std::string_view s);

// split a string on a single character (empty fields are kept)
std::vector<std::string> split_char(std::string_view s, char sep);

// parse a whole string as a number (false if it is not one)
bool parse_double(std::string_view s, double& x);
bool parse_int64(std::string_view s, long long& x);

// append a number to a string: "NA" for NaN, integers without decimals,
// otherwise 10 significant digits
void append_double(std::string& s, double x);
void append_int(std::string& s, long long x);
std::string format_double(double x);

// "chr:pos (id)" description of a site, for messages
std::string site_label(std::string_view chrom, long long pos,
                       std::string_view id);

// A growable array of bytes, enlarged with realloc() so that large buffers
// (which glibc maps with mmap) grow without copying and without holding the
// old and new copies at the same time.
class ByteBuffer {
 public:
  ByteBuffer() = default;
  ~ByteBuffer();
  ByteBuffer(const ByteBuffer&) = delete;
  ByteBuffer& operator=(const ByteBuffer&) = delete;
  // pointer to n new bytes at the end of the buffer (not initialised)
  unsigned char* append(size_t n);
  // remove the last n bytes
  void shrink_by(size_t n) { size_ -= n; }
  // empty the buffer, keeping its memory
  void clear() { size_ = 0; }
  // empty the buffer and free its memory
  void release();
  const unsigned char* data() const { return p_; }
  unsigned char* data() { return p_; }
  size_t size() const { return size_; }

 private:
  unsigned char* p_ = nullptr;
  size_t size_ = 0;
  size_t cap_ = 0;
};

} // namespace gensel

#endif
