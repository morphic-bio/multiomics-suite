#include "msa/textio.hpp"

#include <zlib.h>

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <fstream>

#include "msa/common.hpp"
#include "msa/embedded_data.hpp"

namespace msa {

LineReader::LineReader(const std::string& path) : path_(path), buf_(1 << 16) {
  if ((embedded_ = embedded_file(path))) return;
  gzFile f = gzopen(path.c_str(), "rb");
  if (!f) fail("cannot open " + path);
  gzbuffer(f, 1 << 20);
  gz_ = f;
}

LineReader::~LineReader() {
  if (gz_) gzclose(static_cast<gzFile>(gz_));
}

bool LineReader::next(std::string& line) {
  line.clear();
  if (embedded_) {  // same line semantics as the zlib path below
    if (embedded_pos_ >= embedded_->size) return false;
    const char* begin = embedded_->data + embedded_pos_;
    const char* end = embedded_->data + embedded_->size;
    const char* newline = std::find(begin, end, '\n');
    line.assign(begin, newline);
    embedded_pos_ = static_cast<size_t>(newline - embedded_->data) + (newline < end ? 1 : 0);
    if (newline == end) return !line.empty();
    if (!line.empty() && line.back() == '\r') line.pop_back();
    return true;
  }
  gzFile f = static_cast<gzFile>(gz_);
  for (;;) {
    char* p = gzgets(f, buf_.data(), static_cast<int>(buf_.size()));
    if (!p) return !line.empty();
    size_t n = std::strlen(p);
    if (n > 0 && p[n - 1] == '\n') {
      line.append(p, n - 1);
      if (!line.empty() && line.back() == '\r') line.pop_back();
      return true;
    }
    line.append(p, n);
  }
}

std::vector<std::string> read_barcode_list(const std::string& path) {
  LineReader r(path);
  std::vector<std::string> out;
  std::string line;
  while (r.next(line)) {
    if (line.empty() || line[0] == '#') continue;
    auto tab = line.find('\t');
    std::string bc = trim(tab == std::string::npos ? line : line.substr(0, tab));
    if (bc.empty() || bc == "barcode" || bc == "barcodes") continue;
    out.push_back(bc);
  }
  return out;
}

std::vector<std::pair<std::string, std::string>> read_pairs(const std::string& path) {
  LineReader r(path);
  std::vector<std::pair<std::string, std::string>> out;
  std::string line;
  while (r.next(line)) {
    if (line.empty() || line[0] == '#') continue;
    auto f = split(line, '\t');
    if (f.size() < 2) f = split(line, ',');
    if (f.size() < 2) fail("expected two columns in " + path);
    out.emplace_back(trim(f[0]), trim(f[1]));
  }
  return out;
}

namespace {
std::string first_existing(const std::string& dir, const std::vector<std::string>& names) {
  for (const auto& n : names) {
    std::string p = join_path(dir, n);
    if (file_exists(p)) return p;
  }
  fail("none of the expected files found in " + dir);
}
}  // namespace

FeatureMatrix read_mex(const std::string& dir) {
  FeatureMatrix out;
  const std::string mtx = first_existing(dir, {"matrix.mtx.gz", "matrix.mtx"});
  const std::string bcs = first_existing(dir, {"barcodes.tsv.gz", "barcodes.tsv"});
  const std::string fts = first_existing(dir, {"features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv"});
  {
    LineReader r(bcs);
    std::string line;
    while (r.next(line))
      if (!line.empty()) out.barcodes.push_back(split(line, '\t')[0]);
  }
  {
    LineReader r(fts);
    std::string line;
    while (r.next(line)) {
      if (line.empty()) continue;
      auto f = split(line, '\t');
      out.feature_ids.push_back(f[0]);
      out.feature_names.push_back(f.size() > 1 ? f[1] : f[0]);
      out.feature_types.push_back(f.size() > 2 ? f[2] : "Gene Expression");
    }
  }
  LineReader r(mtx);
  std::string line;
  bool header_seen = false;
  int64_t n_feat = 0, n_bc = 0, nnz = 0;
  bool is_integer_pattern = false;
  std::vector<Triplet> trip;
  while (r.next(line)) {
    if (line.empty()) continue;
    if (line[0] == '%') {
      if (line.find("pattern") != std::string::npos) is_integer_pattern = true;
      continue;
    }
    const char* p = line.c_str();
    char* e = nullptr;
    if (!header_seen) {
      n_feat = std::strtoll(p, &e, 10);
      n_bc = std::strtoll(e, &e, 10);
      nnz = std::strtoll(e, &e, 10);
      trip.reserve(static_cast<size_t>(nnz));
      header_seen = true;
      continue;
    }
    const int64_t fi = std::strtoll(p, &e, 10) - 1;
    const int64_t bi = std::strtoll(e, &e, 10) - 1;
    const double v = is_integer_pattern ? 1.0 : std::strtod(e, &e);
    trip.push_back({bi, static_cast<int32_t>(fi), static_cast<float>(v)});
  }
  if (n_feat != static_cast<int64_t>(out.feature_ids.size()) || n_bc != static_cast<int64_t>(out.barcodes.size()))
    fail("MEX dimensions do not match features/barcodes in " + dir);
  out.counts = csr_from_triplets(n_bc, n_feat, std::move(trip));
  return out;
}

void write_lines(const std::string& path, const std::vector<std::string>& lines) {
  std::ofstream out(path);
  if (!out) fail("cannot write " + path);
  for (const auto& l : lines) out << l << '\n';
}

}  // namespace msa
