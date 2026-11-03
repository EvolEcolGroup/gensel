#include "output.h"

#include <cmath>
#include <cstring>

#include "scores.h"
#include "util.h"
#include "vcf.h"

namespace gensel {

ResultWriter::ResultWriter(const std::string& path,
                           const std::vector<std::string>& columns)
    : path_(path), tmp_path_(path + ".tmp") {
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
  if (!finished_) std::remove(tmp_path_.c_str());
}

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
  std::vector<double> std_score =
    standardise_by_freq(score_, by_freq ? &freq_ : nullptr, n_bins, min_n);
  std::vector<double>().swap(freq_);

  FILE* out = std::fopen(path_.c_str(), "wb");
  if (out == nullptr) throw Error("cannot write to " + path_);
  std::string obuf = header_;
  {
    LineReader in(tmp_path_);
    const char* line;
    size_t len;
    size_t k = 0;
    while (in.next(line, len)) {
      if (k >= std_score.size()) throw Error("internal error: " + tmp_path_);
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
      if (!std::isnan(std_score[k])) n_std_++;
      k++;
      if (obuf.size() > (1u << 20)) {
        if (std::fwrite(obuf.data(), 1, obuf.size(), out) != obuf.size()) {
          std::fclose(out);
          throw Error("error writing " + path_);
        }
        obuf.clear();
      }
    }
  }
  bool ok = std::fwrite(obuf.data(), 1, obuf.size(), out) == obuf.size();
  ok = (std::fclose(out) == 0) && ok;
  if (!ok) throw Error("error writing " + path_);
  std::remove(tmp_path_.c_str());
  finished_ = true;
}

void Log::write(const std::string& path) const {
  FILE* f = std::fopen(path.c_str(), "wb");
  if (f == nullptr) throw Error("cannot write to " + path);
  bool ok = std::fwrite(text_.data(), 1, text_.size(), f) == text_.size();
  ok = (std::fclose(f) == 0) && ok;
  if (!ok) throw Error("error writing " + path);
}

} // namespace gensel
