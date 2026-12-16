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
//
// On Linux, the pages just beyond the end of the data are made ready for
// writing a step ahead of append() (madvise(MADV_POPULATE_WRITE), Linux 5.14
// and later; nothing is done elsewhere), by set_threads() threads: filling a
// 400 MB matrix of genotypes otherwise takes a page fault every 4 KB, which
// took twice as long on one thread as populating the pages in one call, and
// four times as long as populating them on four threads.
class ByteBuffer {
 public:
  ByteBuffer() = default;
  ~ByteBuffer();
  // the threads that populate the new pages (default 1)
  void set_threads(int n) { threads_ = n > 1 ? n : 1; }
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
  // make the pages of the buffer up to byte `end` (at most cap_) ready for
  // writing
  void populate(size_t end);
  unsigned char* p_ = nullptr;
  size_t size_ = 0;
  size_t cap_ = 0;
  // the bytes whose pages are known to be ready for writing
  size_t populated_ = 0;
  int threads_ = 1;
};

} // namespace gensel

#endif
