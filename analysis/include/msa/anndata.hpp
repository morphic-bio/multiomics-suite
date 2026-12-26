// In-memory AnnData / MuData model, mirroring the parts of the on-disk specification the
// analysis layer reads and writes.
#pragma once

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "msa/sparse.hpp"
#include "msa/value.hpp"

namespace msa {

struct Column {
  enum class Type { Float64, Float32, Int64, Int32, Bool, String, Categorical };
  std::string name;
  Type type = Type::Float64;
  std::vector<double> f64;
  std::vector<float> f32;
  std::vector<int64_t> i64;
  std::vector<int32_t> i32;
  std::vector<uint8_t> b;
  std::vector<std::string> str;
  std::vector<int32_t> codes;  // categorical codes (-1 = missing)
  std::vector<std::string> categories;

  size_t size() const;
  // Value of row i rendered as text (for TSV tables).
  std::string text(size_t i) const;
  // Labels of a categorical or string column.
  std::vector<std::string> labels() const;
};

struct Frame {
  std::vector<std::string> index;
  std::vector<Column> columns;

  size_t rows() const { return index.size(); }
  Column& add(Column c);
  Column& add_f64(const std::string& name, std::vector<double> v);
  Column& add_f32(const std::string& name, std::vector<float> v);
  Column& add_i64(const std::string& name, std::vector<int64_t> v);
  Column& add_bool(const std::string& name, const std::vector<bool>& v);
  Column& add_str(const std::string& name, std::vector<std::string> v);
  // Categorical from labels; categories sorted naturally (numbers numerically).
  Column& add_categorical(const std::string& name, const std::vector<std::string>& labels);
  // Categorical from integer codes; categories are "0".."k-1" (codes < 0 are missing).
  Column& add_categorical_codes(const std::string& name, const std::vector<int32_t>& codes);
  const Column* find(const std::string& name) const;
  Column* find(const std::string& name);
  void remove(const std::string& name);
};

template <typename T>
using Named = std::vector<std::pair<std::string, T>>;

template <typename T>
T* find_named(Named<T>& v, const std::string& key) {
  for (auto& kv : v)
    if (kv.first == key) return &kv.second;
  return nullptr;
}
template <typename T>
const T* find_named(const Named<T>& v, const std::string& key) {
  for (const auto& kv : v)
    if (kv.first == key) return &kv.second;
  return nullptr;
}
template <typename T>
void set_named(Named<T>& v, const std::string& key, T value) {
  for (auto& kv : v) {
    if (kv.first == key) {
      kv.second = std::move(value);
      return;
    }
  }
  v.emplace_back(key, std::move(value));
}

struct AnnData {
  Frame obs;
  Frame var;
  bool has_x = false;
  CsrMatrix X;  // cells x features
  Named<CsrMatrix> layers;
  Named<DenseMatrix> obsm;
  Named<CsrMatrix> obsm_sparse;
  Named<DenseMatrix> varm;
  Named<CsrMatrix> obsp;
  Value uns = Value::dict();

  int64_t n_obs() const { return static_cast<int64_t>(obs.rows()); }
  int64_t n_vars() const { return static_cast<int64_t>(var.rows()); }
  // The counts matrix: layers["counts"] if present, else X.
  const CsrMatrix& counts() const;
};

struct MuData {
  Named<AnnData> mods;
  Frame obs;
  Named<DenseMatrix> obsm;
  Named<CsrMatrix> obsp;
  Value uns = Value::dict();
};

// Subset an AnnData to the given observation rows (all obs-aligned slots are subset).
AnnData subset_obs(const AnnData& a, const std::vector<int64_t>& rows);
// Subset an AnnData to the given variables (var-aligned slots are subset; obsp kept).
AnnData subset_var(const AnnData& a, const std::vector<int64_t>& cols);
Frame subset_frame(const Frame& f, const std::vector<int64_t>& rows);
// Subset a MuData to the given rows of its observations: the global obs, obsm and obsp by row, and
// each modality to the same cells (by position when its barcodes equal the global ones, else by
// barcode); uns is kept.
MuData subset_mudata_cells(const MuData& m, const std::vector<int64_t>& rows);

// Write a Frame as a TSV with the index as the first column.
void write_frame_tsv(const Frame& f, const std::string& index_name, const std::string& path);

}  // namespace msa
