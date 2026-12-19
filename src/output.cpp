#include "output.h"

#include <cmath>
#include <cstring>
#include <limits>
#include <memory>

#include <unistd.h>
#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

#include "ehh_results.h"
#include "util.h"
#include "vcf.h"

namespace gensel {

ResultWriter::ResultWriter(const std::string& path,
                           const std::vector<std::string>& columns)
    : path_(path),
      // unique per process, so that two runs with the same --out do not
      // write into each other's temporary files
      tmp_path_(path + "." + std::to_string(getpid()) + ".tmp"),
      part_path_(path + "." + std::to_string(getpid()) + ".part") {
  for (size_t i = 0; i < columns.size(); i++) {
    if (i > 0) header_ += '\t';
    header_ += columns[i];
  }
  header_ += '\n';
  tmp_ = std::fopen(tmp_path_.c_str(), "wb");
  if (tmp_ == nullptr) throw Error("cannot write to " + tmp_path_);
}

ResultWriter::~ResultWriter() {
  if (tmp_ != nullptr) std::fclose(tmp_);
  std::remove(tmp_path_.c_str());
  if (!committed_) std::remove(part_path_.c_str());
}

namespace {
struct FileCloser {
  void operator()(FILE* f) const {
    if (f != nullptr) std::fclose(f);
  }
};
} // namespace

void ResultWriter::add(const std::string& row, const char* status,
                       double score, double freq) {
  buf_ += row;
  buf_ += '\t';
  buf_ += status;
  buf_ += '\n';
  score_.push_back(score);
  freq_.push_back(freq);
  if (buf_.size() > (1u << 20)) {
    if (std::fwrite(buf_.data(), 1, buf_.size(), tmp_) != buf_.size()) {
      throw Error("error writing " + tmp_path_);
    }
    buf_.clear();
  }
}

void ResultWriter::finish(bool by_freq, int n_bins, int min_n) {
  if (!buf_.empty() &&
      std::fwrite(buf_.data(), 1, buf_.size(), tmp_) != buf_.size()) {
    throw Error("error writing " + tmp_path_);
  }
  buf_.clear();
  bool bad = std::fclose(tmp_) != 0;
  tmp_ = nullptr;
  if (bad) throw Error("error writing " + tmp_path_);
  std::vector<double> std_score(score_.size());
  n_std_ = ehh::standardise_by_freq(
    score_.data(), by_freq ? freq_.data() : nullptr, score_.size(), n_bins,
    min_n, std::numeric_limits<double>::quiet_NaN(), std_score.data());
  std::vector<double>().swap(freq_);

  std::unique_ptr<FILE, FileCloser> out(std::fopen(part_path_.c_str(), "wb"));
  if (!out) throw Error("cannot write to " + part_path_);
  auto flush = [&](std::string& buf) {
    if (std::fwrite(buf.data(), 1, buf.size(), out.get()) != buf.size()) {
      throw Error("error writing " + part_path_);
    }
    buf.clear();
  };
  std::string obuf = header_;
  size_t k = 0;
  {
    LineReader in(tmp_path_);
    const char* line;
    size_t len;
    while (in.next(line, len)) {
      if (k >= std_score.size()) {
        throw Error("internal error: " + tmp_path_ + " has too many rows");
      }
      // the status is the last field: insert the standardised score before
      size_t cut = len;
      while (cut > 0 && line[cut - 1] != '\t') cut--;
      if (cut == 0) throw Error("internal error: " + tmp_path_);
      cut--;
      obuf.append(line, cut);
      obuf += '\t';
      append_double(obuf, std_score[k]);
      obuf.append(line + cut, len - cut);
      obuf += '\n';
      k++;
      if (obuf.size() > (1u << 20)) flush(obuf);
    }
  }
  if (k != std_score.size()) {
    throw Error("internal error: " + tmp_path_ + " has too few rows");
  }
  flush(obuf);
  FILE* f = out.release();
  if (std::fclose(f) != 0) throw Error("error writing " + part_path_);
  std::remove(tmp_path_.c_str());
  finished_ = true;
}

void ResultWriter::commit() {
  if (!finished_) throw Error("internal error: " + path_ + " not finished");
#ifdef _WIN32
  // (std::rename() does not replace an existing file on Windows)
  const bool ok = MoveFileExA(part_path_.c_str(), path_.c_str(),
                              MOVEFILE_REPLACE_EXISTING) != 0;
#else
  const bool ok = std::rename(part_path_.c_str(), path_.c_str()) == 0;
#endif
  if (!ok) {
    throw Error("cannot rename " + part_path_ + " to " + path_);
  }
  committed_ = true;
}

void Log::write(const std::string& path) const {
  FILE* f = std::fopen(path.c_str(), "wb");
  if (f == nullptr) throw Error("cannot write to " + path);
  bool ok = std::fwrite(text_.data(), 1, text_.size(), f) == text_.size();
  ok = (std::fclose(f) == 0) && ok;
  if (!ok) throw Error("error writing " + path);
}

} // namespace gensel
