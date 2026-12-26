#include "mrun/pkg_io.hpp"

#include <zlib.h>

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <numeric>
#include <set>
#include <unordered_map>

#include "mrun/util.hpp"

namespace mrun {
namespace pkg {

TextReader::TextReader(const std::string& path) : path_(path) {
  gz_ = gzopen(path.c_str(), "rb");  // reads plain files too
  if (gz_ == nullptr) usage_error("cannot read " + path);
  gzbuffer(static_cast<gzFile>(gz_), 1 << 20);
}

TextReader::~TextReader() {
  if (gz_ != nullptr) gzclose(static_cast<gzFile>(gz_));
}

bool TextReader::next(std::string& line) {
  line.clear();
  char buffer[1 << 16];
  bool any = false;
  while (gzgets(static_cast<gzFile>(gz_), buffer, sizeof(buffer)) != nullptr) {
    any = true;
    line += buffer;
    if (!line.empty() && line.back() == '\n') {
      line.pop_back();
      return true;
    }
  }
  int error = 0;
  gzerror(static_cast<gzFile>(gz_), &error);
  if (error != Z_OK && error != Z_STREAM_END) usage_error("read error in " + path_);
  return any;
}

// ---------------------------------------------------------------------------- tables

bool is_default_na(const std::string& v) {
  static const std::set<std::string> na = {"",     "#N/A", "#N/A N/A", "#NA",  "-1.#IND", "-1.#QNAN", "-NaN",
                                           "-nan", "1.#IND", "1.#QNAN", "<NA>", "N/A",     "NA",       "NULL",
                                           "NaN",  "None", "n/a",      "nan",  "null"};
  return na.count(v) > 0;
}

namespace {

bool parse_int(const std::string& s, int64_t* out) {
  if (s.empty()) return false;
  size_t k = 0;
  if (s[0] == '+' || s[0] == '-') k = 1;
  if (k == s.size()) return false;
  for (size_t j = k; j < s.size(); ++j)
    if (s[j] < '0' || s[j] > '9') return false;
  errno = 0;
  char* end = nullptr;
  const long long v = std::strtoll(s.c_str(), &end, 10);
  if (errno == ERANGE || *end != '\0') return false;
  *out = v;
  return true;
}

bool parse_float(const std::string& s, double* out) {
  if (s.empty()) return false;
  const std::string l = lower(s);
  if (l == "inf" || l == "+inf" || l == "infinity" || l == "+infinity") {
    *out = std::numeric_limits<double>::infinity();
    return true;
  }
  if (l == "-inf" || l == "-infinity") {
    *out = -std::numeric_limits<double>::infinity();
    return true;
  }
  // Decimal forms only (no hexadecimal, no "nan" words: those are missing values already).
  for (char c : s)
    if (!(std::isdigit(static_cast<unsigned char>(c)) || c == '.' || c == 'e' || c == 'E' || c == '+' || c == '-'))
      return false;
  char* end = nullptr;
  const double v = std::strtod(s.c_str(), &end);
  if (end == s.c_str() || *end != '\0') return false;
  *out = v;
  return true;
}

std::vector<std::string> split_delimited(const std::string& line, char sep, const std::string& where) {
  std::vector<std::string> fields;
  std::string field;
  bool quoted = false;
  for (size_t k = 0; k < line.size(); ++k) {
    const char c = line[k];
    if (quoted) {
      if (c == '"') {
        if (k + 1 < line.size() && line[k + 1] == '"') {
          field.push_back('"');
          ++k;
        } else {
          quoted = false;
        }
      } else {
        field.push_back(c);
      }
    } else if (c == '"' && field.empty()) {
      quoted = true;
    } else if (c == sep) {
      fields.push_back(field);
      field.clear();
    } else {
      field.push_back(c);
    }
  }
  if (quoted) usage_error(where + ": unterminated quote");
  fields.push_back(field);
  return fields;
}

}  // namespace

Col infer_column(const std::string& name, const std::vector<std::string>& raw) {
  const size_t n = raw.size();
  std::vector<uint8_t> na(n);
  size_t missing = 0;
  for (size_t r = 0; r < n; ++r) {
    na[r] = is_default_na(raw[r]);
    missing += na[r];
  }
  if (missing == n) return Col::float64(name, std::vector<double>(n, std::nan("")));
  bool ints = true;
  std::vector<int64_t> iv(n, 0);
  for (size_t r = 0; r < n && ints; ++r)
    if (!na[r]) ints = parse_int(raw[r], &iv[r]);
  if (ints && missing == 0) return Col::int64(name, iv);
  bool floats = true;
  std::vector<double> fv(n, std::nan(""));
  for (size_t r = 0; r < n && floats; ++r)
    if (!na[r]) floats = parse_float(raw[r], &fv[r]);
  if (floats) return Col::float64(name, fv);
  static const std::set<std::string> true_words = {"True", "TRUE", "true"}, false_words = {"False", "FALSE", "false"};
  bool bools = missing == 0;
  std::vector<uint8_t> bv(n, 0);
  for (size_t r = 0; r < n && bools; ++r) {
    if (true_words.count(raw[r])) bv[r] = 1;
    else if (!false_words.count(raw[r])) bools = false;
  }
  if (bools) return Col::boolean(name, bv);
  Col c = Col::string(name, raw);
  c.na = na;
  for (size_t r = 0; r < n; ++r)
    if (na[r]) c.s[r].clear();
  return c;
}

const Col* Table::find(const std::string& name) const {
  for (const auto& c : cols)
    if (c.name == name) return &c;
  return nullptr;
}

int Table::column(const std::string& name) const {
  for (size_t k = 0; k < header.size(); ++k)
    if (header[k] == name) return static_cast<int>(k);
  return -1;
}

Table read_table(const std::string& path, char separator) {
  Table t;
  TextReader reader(path);
  std::string line;
  size_t number = 0;
  while (reader.next(line)) {
    ++number;
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty()) continue;
    const auto fields = split_delimited(line, separator, path + ":" + std::to_string(number));
    if (t.header.empty()) {
      t.header = fields;
      t.raw.assign(fields.size(), {});
      continue;
    }
    if (fields.size() > t.header.size()) usage_error(path + ":" + std::to_string(number) + ": more fields than the header");
    for (size_t k = 0; k < t.header.size(); ++k) t.raw[k].push_back(k < fields.size() ? fields[k] : "");
    ++t.rows;
  }
  if (t.header.empty()) usage_error(path + ": empty table");
  for (size_t k = 0; k < t.header.size(); ++k) t.cols.push_back(infer_column(t.header[k], t.raw[k]));
  return t;
}

Table read_table_auto(const std::string& path) {
  const std::string l = lower(path);
  return read_table(path, ends_with(l, ".csv") || ends_with(l, ".csv.gz") ? ',' : '\t');
}

// ---------------------------------------------------------------------------- MEX

std::string resolve_required(const std::string& dir, const std::string& stem) {
  if (is_regular_file(dir + "/" + stem)) return dir + "/" + stem;
  if (is_regular_file(dir + "/" + stem + ".gz")) return dir + "/" + stem + ".gz";
  usage_error("Missing required file: " + dir + "/" + stem + "(.gz)");
}

std::string normalize_barcode(const std::string& barcode, bool strip_suffix) {
  if (strip_suffix && ends_with(barcode, "-1")) return barcode.substr(0, barcode.size() - 2);
  return barcode;
}

std::vector<std::string> read_barcodes(const std::string& path, bool strip_suffix) {
  std::vector<std::string> out;
  TextReader reader(path);
  std::string line;
  while (reader.next(line)) {
    const std::string t = trim(line);
    if (t.empty()) continue;
    out.push_back(normalize_barcode(t.substr(0, t.find('\t')), strip_suffix));
  }
  return out;
}

namespace {

std::vector<std::vector<std::string>> read_features(const std::string& path, std::vector<int64_t>* line_of_row) {
  std::vector<std::vector<std::string>> rows;
  TextReader reader(path);
  std::string line;
  int64_t number = 0;
  while (reader.next(line)) {
    ++number;
    if (line.empty()) continue;
    rows.push_back(split(line, '\t'));
    if (line_of_row) line_of_row->push_back(number);
  }
  return rows;
}

struct Entry {
  int64_t row, col, value;
};

// Reads the coordinate entries of an integer Matrix Market file (1-based in the file).
void read_integer_entries(const std::string& path, int64_t* rows, int64_t* cols, std::vector<Entry>* entries,
                          const std::vector<int64_t>& keep_row, bool drop_zeros) {
  TextReader reader(path);
  std::string line;
  bool header = false, dims = false;
  while (reader.next(line)) {
    if (!header) {
      header = true;
      const std::string l = lower(trim(line));
      if (!starts_with(l, "%%matrixmarket matrix coordinate integer"))
        usage_error(path + ": expected an integer coordinate Matrix Market file");
      continue;
    }
    if (line.empty() || line[0] == '%') continue;
    char* p = &line[0];
    char* end = nullptr;
    const long long a = std::strtoll(p, &end, 10);
    const long long b = std::strtoll(end, &end, 10);
    const long long c = std::strtoll(end, &end, 10);
    if (!dims) {
      *rows = a;
      *cols = b;
      entries->reserve(static_cast<size_t>(std::min<long long>(c, 1ll << 26)));
      dims = true;
      continue;
    }
    if (drop_zeros && c == 0) continue;
    const int64_t r = a - 1;
    if (!keep_row.empty()) {
      if (r < 0 || r >= static_cast<int64_t>(keep_row.size()) || keep_row[static_cast<size_t>(r)] < 0) continue;
      entries->push_back({keep_row[static_cast<size_t>(r)], b - 1, c});
    } else {
      entries->push_back({r, b - 1, c});
    }
  }
  if (!dims) usage_error(path + ": no size line");
}

// Features x barcodes entries to barcodes x features CSR: duplicates summed, columns sorted.
Csr to_cell_csr(int64_t n_features, int64_t n_barcodes, std::vector<Entry>& entries) {
  Csr m;
  m.rows = n_barcodes;
  m.cols = n_features;
  std::sort(entries.begin(), entries.end(), [](const Entry& x, const Entry& y) {
    return x.col != y.col ? x.col < y.col : x.row < y.row;  // barcode, then feature
  });
  m.indptr.assign(static_cast<size_t>(n_barcodes + 1), 0);
  for (size_t k = 0; k < entries.size();) {
    size_t j = k;
    int64_t sum = 0;
    while (j < entries.size() && entries[j].col == entries[k].col && entries[j].row == entries[k].row) sum += entries[j++].value;
    if (entries[k].col < 0 || entries[k].col >= n_barcodes || entries[k].row < 0 || entries[k].row >= n_features)
      usage_error("Matrix Market entry out of range");
    m.indices.push_back(entries[k].row);
    m.vi.push_back(sum);
    ++m.indptr[static_cast<size_t>(entries[k].col + 1)];
    k = j;
  }
  for (size_t r = 0; r < static_cast<size_t>(n_barcodes); ++r) m.indptr[r + 1] += m.indptr[r];
  return m;
}

}  // namespace

Mex read_mex(const std::string& dir, bool strip_suffix) {
  Mex mex;
  mex.features = read_features(resolve_required(dir, "features.tsv"), nullptr);
  mex.barcodes = read_barcodes(resolve_required(dir, "barcodes.tsv"), strip_suffix);
  int64_t rows = 0, cols = 0;
  std::vector<Entry> entries;
  read_integer_entries(resolve_required(dir, "matrix.mtx"), &rows, &cols, &entries, {}, false);
  if (rows != static_cast<int64_t>(mex.features.size()) || cols != static_cast<int64_t>(mex.barcodes.size()))
    usage_error(dir + ": matrix shape (" + std::to_string(rows) + ", " + std::to_string(cols) +
                ") differs from features/barcodes (" + std::to_string(mex.features.size()) + ", " +
                std::to_string(mex.barcodes.size()) + ")");
  mex.X = to_cell_csr(rows, cols, entries);
  return mex;
}

Mex select_feature_type(const std::string& combined_dir, const std::string& feature_type, bool strip_suffix) {
  Mex mex;
  std::vector<int64_t> lines;
  const auto all = read_features(resolve_required(combined_dir, "features.tsv"), &lines);
  // Row numbers of the matrix are 1-based feature lines, blank lines included (never selected).
  const int64_t max_line = lines.empty() ? 0 : lines.back();
  std::vector<int64_t> keep(static_cast<size_t>(max_line), -1);
  for (size_t k = 0; k < all.size(); ++k) {
    if (all[k].size() < 3 || all[k][2] != feature_type) continue;
    keep[static_cast<size_t>(lines[k] - 1)] = static_cast<int64_t>(mex.features.size());
    mex.features.push_back(all[k]);
  }
  if (mex.features.empty())
    usage_error("No features matched feature_type='" + feature_type + "' in " + combined_dir);
  mex.barcodes = read_barcodes(resolve_required(combined_dir, "barcodes.tsv"), strip_suffix);
  int64_t rows = 0, cols = 0;
  std::vector<Entry> entries;
  read_integer_entries(resolve_required(combined_dir, "matrix.mtx"), &rows, &cols, &entries, keep, true);
  if (cols != static_cast<int64_t>(mex.barcodes.size()))
    usage_error("Barcode count mismatch: barcodes=" + std::to_string(mex.barcodes.size()) +
                " matrix_cols=" + std::to_string(cols));
  mex.X = to_cell_csr(static_cast<int64_t>(mex.features.size()), cols, entries);
  return mex;
}

Triplets read_matrix_market_real(const std::string& path) {
  Triplets t;
  TextReader reader(path);
  std::string line;
  bool header = false, dims = false;
  while (reader.next(line)) {
    if (!header) {
      header = true;
      if (!starts_with(lower(trim(line)), "%%matrixmarket matrix coordinate"))
        usage_error(path + ": expected a coordinate Matrix Market file");
      continue;
    }
    if (line.empty() || line[0] == '%') continue;
    char* end = nullptr;
    const char* p = line.c_str();
    const long long a = std::strtoll(p, &end, 10);
    const long long b = std::strtoll(end, &end, 10);
    if (!dims) {
      t.rows = a;
      t.cols = b;
      dims = true;
      continue;
    }
    const double v = std::strtod(end, &end);
    t.r.push_back(a - 1);
    t.c.push_back(b - 1);
    t.v.push_back(v);
  }
  if (!dims) usage_error(path + ": no size line");
  return t;
}

}  // namespace pkg
}  // namespace mrun
