// In-memory AnnData/MuData for the native packager (`multiomics package`), with the exact
// dtypes the Python packager (scripts/build_multiome_mudata.py through anndata/mudata) writes.
#pragma once

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace mrun {
namespace pkg {

// A dataframe column. String columns may hold missing values (pandas NaN in an object column).
struct Col {
  enum class Kind { Int64, Float64, Float32, Bool, String, Categorical };
  std::string name;
  Kind kind = Kind::Float64;
  std::vector<int64_t> i;
  std::vector<double> f;
  std::vector<float> f32;
  std::vector<uint8_t> b;
  std::vector<std::string> s;
  std::vector<uint8_t> na;  // String: 1 = missing
  std::vector<int64_t> codes;  // Categorical: -1 = missing
  std::vector<std::string> categories;

  size_t size() const;
  static Col int64(std::string name, std::vector<int64_t> v);
  static Col float64(std::string name, std::vector<double> v);
  static Col boolean(std::string name, std::vector<uint8_t> v);
  static Col string(std::string name, std::vector<std::string> v);
  static Col constant_string(std::string name, const std::string& value, size_t n);
};

struct Frame {
  std::vector<std::string> index;
  std::vector<Col> cols;
  size_t rows() const { return index.size(); }
  const Col* find(const std::string& name) const;
  Col* find(const std::string& name);
  // pandas `df[name] = values`: replaces an existing column in place, else appends.
  void set(Col c);
};

// Compressed sparse rows with int64 or float64 values.
struct Csr {
  int64_t rows = 0, cols = 0;
  std::vector<int64_t> indptr, indices;
  std::vector<int64_t> vi;
  std::vector<double> vf;
  bool floating = false;
  int64_t nnz() const { return static_cast<int64_t>(indices.size()); }
};

struct Dense {
  int64_t rows = 0, cols = 0;
  bool is_f32 = true;
  std::vector<float> f32;
  std::vector<double> f64;
};

struct Layer {
  bool is_dense = false;
  Csr csr;
  Dense dense;
};

// uns values: an ordered tree of strings, integers, floats, booleans, string lists and dicts.
struct Uns {
  enum class Kind { Dict, String, Int, Float, Bool, StringArray };
  Kind kind = Kind::Dict;
  std::string s;
  int64_t i = 0;
  double f = 0;
  bool b = false;
  std::vector<std::string> sa;
  std::vector<std::pair<std::string, Uns>> items;

  static Uns str(std::string v);
  static Uns integer(int64_t v);
  static Uns number(double v);
  static Uns boolean(bool v);
  static Uns strings(std::vector<std::string> v);
  static Uns dict();
  Uns& set(const std::string& key, Uns value);  // replaces in place, else appends
  const Uns* find(const std::string& key) const;
};

struct Ann {
  Frame obs, var;
  Csr X;
  std::vector<std::pair<std::string, Layer>> layers;
  Uns uns = Uns::dict();
};

struct Mu {
  std::vector<std::pair<std::string, Ann>> mods;
  Frame obs, var;
  Uns uns = Uns::dict();
};

// anndata's strings_to_categoricals: a string column (missing values allowed) whose distinct
// values are fewer than its length becomes a categorical with sorted categories.
void strings_to_categoricals(Frame& frame);

// MuData 0.3 global axes on update(): obs/var index and the columns every modality shares
// (values of the first modality for obs, concatenated for var), before the caller's columns.
void mudata_update(Mu& mu);

struct WriteOptions {
  std::string encoder = "multiomics-package";
  std::string encoder_version;
};
// Writes the .h5mu with HDF5 object modification times off, so equal content gives equal bytes.
void write_h5mu(const std::string& path, Mu& mu, const WriteOptions& options);

}  // namespace pkg
}  // namespace mrun
