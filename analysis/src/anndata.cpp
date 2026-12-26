#include "msa/anndata.hpp"

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <set>
#include <map>

#include "msa/common.hpp"

namespace msa {

size_t Column::size() const {
  switch (type) {
    case Type::Float64: return f64.size();
    case Type::Float32: return f32.size();
    case Type::Int64: return i64.size();
    case Type::Int32: return i32.size();
    case Type::Bool: return b.size();
    case Type::String: return str.size();
    case Type::Categorical: return codes.size();
  }
  return 0;
}

std::string Column::text(size_t i) const {
  switch (type) {
    case Type::Float64: return format_double(f64[i], 8);
    case Type::Float32: return format_double(f32[i], 7);
    case Type::Int64: return std::to_string(i64[i]);
    case Type::Int32: return std::to_string(i32[i]);
    case Type::Bool: return b[i] ? "True" : "False";
    case Type::String: return str[i];
    case Type::Categorical: return codes[i] < 0 ? "" : categories[codes[i]];
  }
  return "";
}

std::vector<std::string> Column::labels() const {
  std::vector<std::string> out(size());
  for (size_t i = 0; i < out.size(); ++i) out[i] = text(i);
  return out;
}

Column& Frame::add(Column c) {
  if (!index.empty() && c.size() != index.size()) fail("column " + c.name + " has wrong length");
  remove(c.name);
  columns.push_back(std::move(c));
  return columns.back();
}

Column& Frame::add_f64(const std::string& name, std::vector<double> v) {
  Column c;
  c.name = name;
  c.type = Column::Type::Float64;
  c.f64 = std::move(v);
  return add(std::move(c));
}
Column& Frame::add_f32(const std::string& name, std::vector<float> v) {
  Column c;
  c.name = name;
  c.type = Column::Type::Float32;
  c.f32 = std::move(v);
  return add(std::move(c));
}
Column& Frame::add_i64(const std::string& name, std::vector<int64_t> v) {
  Column c;
  c.name = name;
  c.type = Column::Type::Int64;
  c.i64 = std::move(v);
  return add(std::move(c));
}
Column& Frame::add_bool(const std::string& name, const std::vector<bool>& v) {
  Column c;
  c.name = name;
  c.type = Column::Type::Bool;
  c.b.assign(v.begin(), v.end());
  return add(std::move(c));
}
Column& Frame::add_str(const std::string& name, std::vector<std::string> v) {
  Column c;
  c.name = name;
  c.type = Column::Type::String;
  c.str = std::move(v);
  return add(std::move(c));
}

namespace {
bool natural_less(const std::string& a, const std::string& b) {
  char* ea = nullptr;
  char* eb = nullptr;
  const long long na = std::strtoll(a.c_str(), &ea, 10);
  const long long nb = std::strtoll(b.c_str(), &eb, 10);
  const bool ia = !a.empty() && *ea == '\0';
  const bool ib = !b.empty() && *eb == '\0';
  if (ia && ib) return na < nb;
  if (ia != ib) return ia;
  return a < b;
}
}  // namespace

Column& Frame::add_categorical(const std::string& name, const std::vector<std::string>& labels) {
  Column c;
  c.name = name;
  c.type = Column::Type::Categorical;
  std::vector<std::string> cats;
  for (const auto& l : labels)
    if (!l.empty()) cats.push_back(l);
  std::sort(cats.begin(), cats.end(), natural_less);
  cats.erase(std::unique(cats.begin(), cats.end()), cats.end());
  std::map<std::string, int32_t> code;
  for (size_t i = 0; i < cats.size(); ++i) code[cats[i]] = static_cast<int32_t>(i);
  c.codes.resize(labels.size());
  for (size_t i = 0; i < labels.size(); ++i) c.codes[i] = labels[i].empty() ? -1 : code[labels[i]];
  c.categories = std::move(cats);
  return add(std::move(c));
}

Column& Frame::add_categorical_codes(const std::string& name, const std::vector<int32_t>& codes) {
  Column c;
  c.name = name;
  c.type = Column::Type::Categorical;
  int32_t k = 0;
  for (int32_t v : codes) k = std::max(k, v + 1);
  c.codes = codes;
  for (int32_t i = 0; i < k; ++i) c.categories.push_back(std::to_string(i));
  return add(std::move(c));
}

const Column* Frame::find(const std::string& name) const {
  for (const auto& c : columns)
    if (c.name == name) return &c;
  return nullptr;
}
Column* Frame::find(const std::string& name) {
  for (auto& c : columns)
    if (c.name == name) return &c;
  return nullptr;
}
void Frame::remove(const std::string& name) {
  columns.erase(std::remove_if(columns.begin(), columns.end(), [&](const Column& c) { return c.name == name; }),
                columns.end());
}

const CsrMatrix& AnnData::counts() const {
  if (const CsrMatrix* c = find_named(layers, "counts")) return *c;
  if (!has_x) fail("AnnData has neither X nor layers['counts']");
  return X;
}

namespace {
template <typename T>
std::vector<T> take(const std::vector<T>& v, const std::vector<int64_t>& rows) {
  std::vector<T> out(rows.size());
  for (size_t i = 0; i < rows.size(); ++i) out[i] = v[rows[i]];
  return out;
}
DenseMatrix take_rows(const DenseMatrix& m, const std::vector<int64_t>& rows) {
  DenseMatrix out(static_cast<int64_t>(rows.size()), m.cols);
  for (size_t i = 0; i < rows.size(); ++i) std::copy(m.row(rows[i]), m.row(rows[i]) + m.cols, out.row(i));
  return out;
}
}  // namespace

Frame subset_frame(const Frame& f, const std::vector<int64_t>& rows) {
  Frame out;
  out.index = take(f.index, rows);
  for (const auto& c : f.columns) {
    Column n;
    n.name = c.name;
    n.type = c.type;
    n.categories = c.categories;
    switch (c.type) {
      case Column::Type::Float64: n.f64 = take(c.f64, rows); break;
      case Column::Type::Float32: n.f32 = take(c.f32, rows); break;
      case Column::Type::Int64: n.i64 = take(c.i64, rows); break;
      case Column::Type::Int32: n.i32 = take(c.i32, rows); break;
      case Column::Type::Bool: n.b = take(c.b, rows); break;
      case Column::Type::String: n.str = take(c.str, rows); break;
      case Column::Type::Categorical: n.codes = take(c.codes, rows); break;
    }
    out.columns.push_back(std::move(n));
  }
  return out;
}

AnnData subset_obs(const AnnData& a, const std::vector<int64_t>& rows) {
  AnnData out;
  out.obs = subset_frame(a.obs, rows);
  out.var = a.var;
  out.has_x = a.has_x;
  if (a.has_x) out.X = select_rows(a.X, rows);
  for (const auto& kv : a.layers) out.layers.emplace_back(kv.first, select_rows(kv.second, rows));
  for (const auto& kv : a.obsm) out.obsm.emplace_back(kv.first, take_rows(kv.second, rows));
  for (const auto& kv : a.obsm_sparse) out.obsm_sparse.emplace_back(kv.first, select_rows(kv.second, rows));
  out.varm = a.varm;
  for (const auto& kv : a.obsp) out.obsp.emplace_back(kv.first, select_cols(select_rows(kv.second, rows), rows));
  out.uns = a.uns;
  return out;
}

MuData subset_mudata_cells(const MuData& m, const std::vector<int64_t>& rows) {
  MuData out;
  out.obs = subset_frame(m.obs, rows);
  for (const auto& kv : m.obsm) out.obsm.emplace_back(kv.first, take_rows(kv.second, rows));
  for (const auto& kv : m.obsp) out.obsp.emplace_back(kv.first, select_cols(select_rows(kv.second, rows), rows));
  out.uns = m.uns;
  std::set<std::string> kept(out.obs.index.begin(), out.obs.index.end());
  for (const auto& kv : m.mods) {
    if (kv.second.obs.index == m.obs.index) {
      out.mods.emplace_back(kv.first, subset_obs(kv.second, rows));
      continue;
    }
    std::vector<int64_t> mod_rows;
    for (size_t i = 0; i < kv.second.obs.index.size(); ++i)
      if (kept.count(kv.second.obs.index[i])) mod_rows.push_back(static_cast<int64_t>(i));
    out.mods.emplace_back(kv.first, subset_obs(kv.second, mod_rows));
  }
  return out;
}

AnnData subset_var(const AnnData& a, const std::vector<int64_t>& cols) {
  AnnData out;
  out.obs = a.obs;
  out.var = subset_frame(a.var, cols);
  out.has_x = a.has_x;
  if (a.has_x) out.X = select_cols(a.X, cols);
  for (const auto& kv : a.layers) out.layers.emplace_back(kv.first, select_cols(kv.second, cols));
  out.obsm = a.obsm;
  out.obsm_sparse = a.obsm_sparse;
  for (const auto& kv : a.varm) out.varm.emplace_back(kv.first, take_rows(kv.second, cols));
  out.obsp = a.obsp;
  out.uns = a.uns;
  return out;
}

void write_frame_tsv(const Frame& f, const std::string& index_name, const std::string& path) {
  std::ofstream out(path);
  if (!out) fail("cannot write " + path);
  out << index_name;
  for (const auto& c : f.columns) out << '\t' << c.name;
  out << '\n';
  for (size_t i = 0; i < f.rows(); ++i) {
    out << f.index[i];
    for (const auto& c : f.columns) out << '\t' << c.text(i);
    out << '\n';
  }
}

}  // namespace msa
