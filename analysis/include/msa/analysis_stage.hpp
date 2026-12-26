// Shared helpers for standalone analysis stages on existing, aligned MuData.
#pragma once
#include <cmath>
#include <filesystem>
#include <set>

#include "msa/common.hpp"
#include "msa/h5io.hpp"
namespace msa {
inline CsrMatrix dense_csr(const DenseMatrix& d) {
  CsrMatrix x = CsrMatrix::zeros(d.rows, d.cols);
  for (int64_t i = 0; i < d.rows; ++i) {
    for (int j = 0; j < d.cols; ++j)
      if (d.at(i, j) != 0) {
        x.indices.push_back(j);
        x.data.push_back(d.at(i, j));
      }
    x.indptr[i + 1] = x.data.size();
  }
  return x;
}
inline std::vector<std::string> frame_labels(const Frame& a, const std::string& key) {
  const auto* c = a.find(key);
  if (!c) fail("missing metadata column: " + key);
  auto v = c->labels();
  for (auto& s : v)
    if (s.empty()) fail("missing label in " + key);
  return v;
}
inline const CsrMatrix& stage_layer(const AnnData& a, const std::string& layer) {
  const CsrMatrix* matrix = nullptr;
  if (layer == "X") {
    if (!a.has_x) fail("requested X is missing");
    matrix = &a.X;
  } else
    matrix = find_named(a.layers, layer);
  if (!matrix) fail("requested layer missing: " + layer + "; use --layer X only for actual count input");
  if (matrix->n_rows != a.n_obs() || matrix->n_cols != a.n_vars())
    fail("layer dimensions do not match observation/feature metadata: " + layer);
  return *matrix;
}
inline void stage_output(const std::string& dir) {
  if (std::filesystem::exists(dir) && !std::filesystem::is_empty(dir))
    fail("output directory must be new or empty: " + dir);
  make_dirs(dir);
  make_dirs(join_path(dir, "tables"));
}
inline void validate_cell_alignment(const MuData& m, const AnnData& a) {
  if (m.obs.index != a.obs.index) fail("modality barcodes must exactly match MuData observations");
  std::set<std::string> ids(a.obs.index.begin(), a.obs.index.end());
  if (ids.size() != a.obs.rows() || ids.count("")) fail("empty or duplicate cell barcodes");
}
inline std::vector<std::string> feature_symbols(const AnnData& a, const std::string& column) {
  return column.empty() ? a.var.index : frame_labels(a.var, column);
}
inline Value stage_table_value(const Frame& frame) {
  Value value = Value::dict();
  value["row_id"] = frame.index;
  for (const auto& column : frame.columns) {
    switch (column.type) {
      case Column::Type::Float64:
        value[column.name] = column.f64;
        break;
      case Column::Type::Float32:
        value[column.name] = std::vector<double>(column.f32.begin(), column.f32.end());
        break;
      case Column::Type::Int64:
        value[column.name] = column.i64;
        break;
      case Column::Type::Int32:
        value[column.name] = std::vector<int64_t>(column.i32.begin(), column.i32.end());
        break;
      case Column::Type::Bool:
        value[column.name] = std::vector<int64_t>(column.b.begin(), column.b.end());
        break;
      default:
        value[column.name] = column.labels();
        break;
    }
  }
  return value;
}
}  // namespace msa
