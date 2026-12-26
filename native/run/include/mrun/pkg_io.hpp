// Inputs of the native packager: delimited tables read with pandas.read_csv's default type
// inference, and 10x MEX directories read as scipy's Matrix Market reader reads them.
#pragma once

#include <string>
#include <vector>

#include "mrun/pkg_model.hpp"

namespace mrun {
namespace pkg {

// Plain or gzip text, one line at a time (the trailing newline removed; "\r\n" kept as "\r").
class TextReader {
 public:
  explicit TextReader(const std::string& path);
  ~TextReader();
  TextReader(const TextReader&) = delete;
  TextReader& operator=(const TextReader&) = delete;
  bool next(std::string& line);

 private:
  void* gz_ = nullptr;
  std::string path_;
};

// pandas.read_csv(path) (comma) or read_csv(path, sep="\t"), C parser defaults: the first line is
// the header, blank lines are skipped, quotes follow csv rules, the default NA strings are
// missing, and each column is int64 (all integers, none missing), float64 (numbers, or integers
// with missing values, or all missing), bool (True/False words, none missing) or a string column
// with missing values.
struct Table {
  std::vector<std::string> header;
  std::vector<std::vector<std::string>> raw;  // raw[column][row]
  std::vector<Col> cols;
  size_t rows = 0;
  const Col* find(const std::string& name) const;
  int column(const std::string& name) const;
};
Table read_table(const std::string& path, char separator);
// Comma for *.csv / *.csv.gz, tab otherwise (build_multiome_mudata.read_table_auto).
Table read_table_auto(const std::string& path);
// A column parsed from raw strings with read_csv's inference.
Col infer_column(const std::string& name, const std::vector<std::string>& raw);
bool is_default_na(const std::string& value);

// A 10x MEX directory: features.tsv[.gz] rows (tab-split), barcodes (first field) and the matrix
// as barcodes x features CSR (duplicates summed, explicit zeros kept, column indices sorted).
struct Mex {
  std::vector<std::vector<std::string>> features;
  std::vector<std::string> barcodes;
  Csr X;
};
Mex read_mex(const std::string& dir, bool strip_suffix);
// The features of one type selected from a combined MEX (extract_cr_feature_type_mex): rows
// whose third field equals feature_type, in file order, with zero values dropped.
Mex select_feature_type(const std::string& combined_dir, const std::string& feature_type, bool strip_suffix);
// The first file of dir/stem or dir/stem.gz.
std::string resolve_required(const std::string& dir, const std::string& stem);
std::string normalize_barcode(const std::string& barcode, bool strip_suffix);
// One barcode per non-empty line (first tab field), normalized.
std::vector<std::string> read_barcodes(const std::string& path, bool strip_suffix);

// A real-valued Matrix Market coordinate file as (row, col, value) triplets, 0-based.
struct Triplets {
  int64_t rows = 0, cols = 0;
  std::vector<int64_t> r, c;
  std::vector<double> v;
};
Triplets read_matrix_market_real(const std::string& path);

}  // namespace pkg
}  // namespace mrun
