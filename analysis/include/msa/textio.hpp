// Plain and gzip-compressed text input, and the 10x MEX matrix format.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "msa/h5io.hpp"

namespace msa {

struct EmbeddedFile;

// Line reader over plain or gzip/BGZF text (via zlib), or over a compiled-in data file.
class LineReader {
 public:
  explicit LineReader(const std::string& path);
  ~LineReader();
  LineReader(const LineReader&) = delete;
  LineReader& operator=(const LineReader&) = delete;
  // Reads the next line without the trailing newline; false at EOF.
  bool next(std::string& line);
  const std::string& path() const { return path_; }

 private:
  std::string path_;
  void* gz_ = nullptr;
  std::vector<char> buf_;
  const EmbeddedFile* embedded_ = nullptr;  // plain text served from memory
  size_t embedded_pos_ = 0;
};

// One barcode per line (first tab-separated field); '#'-comments and blank lines skipped.
std::vector<std::string> read_barcode_list(const std::string& path);

// Two-column translation table (from \t to); used to map ATAC to GEX barcodes.
std::vector<std::pair<std::string, std::string>> read_pairs(const std::string& path);

// 10x MEX directory (matrix.mtx[.gz], barcodes.tsv[.gz], features.tsv[.gz] or genes.tsv[.gz]).
FeatureMatrix read_mex(const std::string& dir);

// Write a vector of strings, one per line.
void write_lines(const std::string& path, const std::vector<std::string>& lines);

}  // namespace msa
