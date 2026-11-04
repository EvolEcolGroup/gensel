// Output files: the table of results of a population (or pair of
// populations), and the log.
#ifndef GENSEL_OUTPUT_H
#define GENSEL_OUTPUT_H

#include <cstdio>
#include <string>
#include <vector>

namespace gensel {

// Writes a tab-separated table of results. The rows are written to a
// temporary file as they are computed (one chromosome at a time), keeping
// in memory only the score and frequency of each row; finish() then
// standardises the scores over all the rows and writes the table, inserting
// the standardised score before the last column (status), to
// "<path>.part"; commit() renames it to its final name. Calling commit()
// only once every output is finished makes the outputs of a run
// all-or-nothing. Unfinished or uncommitted files are removed by the
// destructor.
class ResultWriter {
 public:
  // columns: all the columns of the final file (the standardised score is
  // the second to last)
  ResultWriter(const std::string& path, const std::vector<std::string>& columns);
  ~ResultWriter();
  ResultWriter(const ResultWriter&) = delete;
  ResultWriter& operator=(const ResultWriter&) = delete;

  // add a row: `row` holds all the fields up to the unstandardised score
  // (without a trailing tab), then the status label
  void add(const std::string& row, const char* status, double score,
           double freq);
  // standardise (ehh::standardise_by_freq(): in frequency bins if by_freq,
  // genome-wide otherwise) and write the final file
  void finish(bool by_freq, int n_bins, int min_n);
  // move the finished table to its final name
  void commit();

  const std::string& path() const { return path_; }
  size_t n_rows() const { return score_.size(); }
  size_t n_standardised() const { return n_std_; }

 private:
  std::string path_, tmp_path_, part_path_;
  std::string header_;
  FILE* tmp_ = nullptr;
  std::string buf_;
  std::vector<double> score_, freq_;
  size_t n_std_ = 0;
  bool finished_ = false, committed_ = false;
};

// Collects the lines of the log, and writes them to a file.
class Log {
 public:
  void line(const std::string& s) { text_ += s + "\n"; }
  void write(const std::string& path) const;

 private:
  std::string text_;
};

} // namespace gensel

#endif
