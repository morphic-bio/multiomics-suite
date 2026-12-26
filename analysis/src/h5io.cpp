#include "msa/h5io.hpp"

#include <hdf5.h>

#include <algorithm>
#include <cstring>
#include <limits>
#include <map>
#include <sstream>

#include "msa/common.hpp"

namespace msa {

namespace {

// ---------------------------------------------------------------------------
// RAII handle and error helpers.
class Hid {
 public:
  Hid() = default;
  Hid(hid_t id, herr_t (*closer)(hid_t)) : id_(id), closer_(closer) {}
  Hid(const Hid&) = delete;
  Hid& operator=(const Hid&) = delete;
  Hid(Hid&& o) noexcept : id_(o.id_), closer_(o.closer_) { o.id_ = -1; }
  Hid& operator=(Hid&& o) noexcept {
    if (this != &o) {
      reset();
      id_ = o.id_;
      closer_ = o.closer_;
      o.id_ = -1;
    }
    return *this;
  }
  ~Hid() { reset(); }
  void reset() {
    if (id_ >= 0 && closer_) closer_(id_);
    id_ = -1;
  }
  hid_t get() const { return id_; }
  operator hid_t() const { return id_; }  // NOLINT

 private:
  hid_t id_ = -1;
  herr_t (*closer_)(hid_t) = nullptr;
};

hid_t check(hid_t id, const std::string& what) {
  if (id < 0) fail("HDF5 error: " + what);
  return id;
}
void check_status(herr_t st, const std::string& what) {
  if (st < 0) fail("HDF5 error: " + what);
}

Hid vlen_str_type() {
  hid_t t = check(H5Tcopy(H5T_C_S1), "copy string type");
  H5Tset_size(t, H5T_VARIABLE);
  H5Tset_cset(t, H5T_CSET_UTF8);
  return Hid(t, H5Tclose);
}

Hid bool_type() {
  hid_t t = check(H5Tenum_create(H5T_NATIVE_INT8), "create bool enum");
  int8_t v = 0;
  H5Tenum_insert(t, "FALSE", &v);
  v = 1;
  H5Tenum_insert(t, "TRUE", &v);
  return Hid(t, H5Tclose);
}

std::string number_text(double v) {
  std::ostringstream o;
  o.precision(17);
  o << v;
  return o.str();
}

// Little-endian file type of an integer StoredType.
hid_t integer_file_type(StoredType t) {
  switch (t) {
    case StoredType::Int8: return H5T_STD_I8LE;
    case StoredType::Int16: return H5T_STD_I16LE;
    case StoredType::Int32: return H5T_STD_I32LE;
    case StoredType::Int64: return H5T_STD_I64LE;
    case StoredType::UInt8: return H5T_STD_U8LE;
    case StoredType::UInt16: return H5T_STD_U16LE;
    case StoredType::UInt32: return H5T_STD_U32LE;
    case StoredType::UInt64: return H5T_STD_U64LE;
    default: fail(std::string("internal error: ") + stored_type_name(t) + " is not an integer type");
  }
}

// ---------------------------------------------------------------------------
// Writer.
class Writer {
 public:
  explicit Writer(const H5WriteOptions& opt) : opt_(opt) {}

  Hid create_group(hid_t parent, const std::string& name) {
    return Hid(check(H5Gcreate2(parent, name.c_str(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), "create group " + name),
               H5Gclose);
  }

  Hid encoded_group(hid_t parent, const std::string& name, const std::string& type, const std::string& version) {
    Hid g = create_group(parent, name);
    attr_str(g, "encoding-type", type);
    attr_str(g, "encoding-version", version);
    return g;
  }

  void attr_str(hid_t obj, const std::string& name, const std::string& value) {
    Hid t = vlen_str_type();
    Hid s(H5Screate(H5S_SCALAR), H5Sclose);
    Hid a(check(H5Acreate2(obj, name.c_str(), t, s, H5P_DEFAULT, H5P_DEFAULT), "attr " + name), H5Aclose);
    const char* p = value.c_str();
    check_status(H5Awrite(a, t, &p), "write attr " + name);
  }

  void attr_str_array(hid_t obj, const std::string& name, const std::vector<std::string>& values) {
    Hid t = vlen_str_type();
    hsize_t dims[1] = {values.size()};
    Hid s(H5Screate_simple(1, dims, nullptr), H5Sclose);
    Hid a(check(H5Acreate2(obj, name.c_str(), t, s, H5P_DEFAULT, H5P_DEFAULT), "attr " + name), H5Aclose);
    std::vector<const char*> ptrs(values.size());
    for (size_t i = 0; i < values.size(); ++i) ptrs[i] = values[i].c_str();
    if (!values.empty()) check_status(H5Awrite(a, t, ptrs.data()), "write attr " + name);
  }

  void attr_i64_array(hid_t obj, const std::string& name, const std::vector<int64_t>& values) {
    hsize_t dims[1] = {values.size()};
    Hid s(H5Screate_simple(1, dims, nullptr), H5Sclose);
    Hid a(check(H5Acreate2(obj, name.c_str(), H5T_STD_I64LE, s, H5P_DEFAULT, H5P_DEFAULT), "attr " + name),
          H5Aclose);
    check_status(H5Awrite(a, H5T_NATIVE_INT64, values.data()), "write attr " + name);
  }

  void attr_i64(hid_t obj, const std::string& name, int64_t value) {
    Hid s(H5Screate(H5S_SCALAR), H5Sclose);
    Hid a(check(H5Acreate2(obj, name.c_str(), H5T_STD_I64LE, s, H5P_DEFAULT, H5P_DEFAULT), "attr " + name),
          H5Aclose);
    check_status(H5Awrite(a, H5T_NATIVE_INT64, &value), "write attr " + name);
  }

  void attr_bool(hid_t obj, const std::string& name, bool value) {
    Hid t = bool_type();
    Hid s(H5Screate(H5S_SCALAR), H5Sclose);
    Hid a(check(H5Acreate2(obj, name.c_str(), t, s, H5P_DEFAULT, H5P_DEFAULT), "attr " + name), H5Aclose);
    int8_t v = value ? 1 : 0;
    check_status(H5Awrite(a, t, &v), "write attr " + name);
  }

  void mark(hid_t obj, const std::string& type, const std::string& version) {
    attr_str(obj, "encoding-type", type);
    attr_str(obj, "encoding-version", version);
  }

  // Numeric dataset (1-D or 2-D, row-major).
  Hid dataset(hid_t parent, const std::string& name, hid_t file_type, hid_t mem_type, const void* data,
              const std::vector<hsize_t>& dims) {
    Hid space(H5Screate_simple(static_cast<int>(dims.size()), dims.data(), nullptr), H5Sclose);
    Hid dcpl(H5Pcreate(H5P_DATASET_CREATE), H5Pclose);
    hsize_t total = 1;
    for (auto d : dims) total *= d;
    if (opt_.gzip_level > 0 && total > 0) {
      std::vector<hsize_t> chunk = dims;
      if (dims.size() == 1) {
        chunk[0] = std::min<hsize_t>(dims[0], 1 << 18);
      } else {
        chunk[0] = std::min<hsize_t>(dims[0], std::max<hsize_t>(1, (1 << 18) / std::max<hsize_t>(1, dims[1])));
      }
      H5Pset_chunk(dcpl, static_cast<int>(chunk.size()), chunk.data());
      H5Pset_shuffle(dcpl);
      H5Pset_deflate(dcpl, static_cast<unsigned>(opt_.gzip_level));
    }
    Hid d(check(H5Dcreate2(parent, name.c_str(), file_type, space, H5P_DEFAULT, dcpl, H5P_DEFAULT),
                "create dataset " + name),
          H5Dclose);
    if (total > 0) check_status(H5Dwrite(d, mem_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, data), "write " + name);
    return d;
  }

  void array_f64(hid_t parent, const std::string& name, const std::vector<double>& v) {
    Hid d = dataset(parent, name, H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, v.data(), {v.size()});
    mark(d, "array", "0.2.0");
  }
  void array_f32(hid_t parent, const std::string& name, const std::vector<float>& v) {
    Hid d = dataset(parent, name, H5T_IEEE_F32LE, H5T_NATIVE_FLOAT, v.data(), {v.size()});
    mark(d, "array", "0.2.0");
  }
  void array_i64(hid_t parent, const std::string& name, const std::vector<int64_t>& v) {
    Hid d = dataset(parent, name, H5T_STD_I64LE, H5T_NATIVE_INT64, v.data(), {v.size()});
    mark(d, "array", "0.2.0");
  }
  void array_i32(hid_t parent, const std::string& name, const std::vector<int32_t>& v) {
    Hid d = dataset(parent, name, H5T_STD_I32LE, H5T_NATIVE_INT32, v.data(), {v.size()});
    mark(d, "array", "0.2.0");
  }
  void array_u32(hid_t parent, const std::string& name, const std::vector<uint32_t>& v) {
    Hid d = dataset(parent, name, H5T_STD_U32LE, H5T_NATIVE_UINT32, v.data(), {v.size()});
    mark(d, "array", "0.2.0");
  }
  void array_bool(hid_t parent, const std::string& name, const std::vector<uint8_t>& v) {
    Hid t = bool_type();
    std::vector<int8_t> b(v.begin(), v.end());
    Hid d = dataset(parent, name, t, t, b.data(), {v.size()});
    mark(d, "array", "0.2.0");
  }
  void string_array(hid_t parent, const std::string& name, const std::vector<std::string>& v) {
    Hid t = vlen_str_type();
    std::vector<const char*> ptrs(v.size());
    for (size_t i = 0; i < v.size(); ++i) ptrs[i] = v[i].c_str();
    Hid d = dataset(parent, name, t, t, ptrs.data(), {v.size()});
    mark(d, "string-array", "0.2.0");
  }

  void dense(hid_t parent, const std::string& name, const DenseMatrix& m) {
    // Embeddings are written as float32 (precision is ample for coordinates).
    std::vector<float> v(m.values.begin(), m.values.end());
    Hid d = dataset(parent, name, H5T_IEEE_F32LE, H5T_NATIVE_FLOAT, v.data(),
                    {static_cast<hsize_t>(m.rows), static_cast<hsize_t>(m.cols)});
    mark(d, "array", "0.2.0");
  }

  // The values in the matrix's stored type. Every value must belong to that type: one that does
  // not means the type was left on computed values.
  Hid csr_data(hid_t g, const CsrMatrix& m) {
    if (m.stored == StoredType::Float32)
      return dataset(g, "data", H5T_IEEE_F32LE, H5T_NATIVE_FLOAT, m.data.data(), {m.data.size()});
    for (float v : m.data)
      if (!holds_exactly(m.stored, v))
        fail("internal error: the matrix is stored as " + std::string(stored_type_name(m.stored)) + " and holds " +
             number_text(v));
    if (m.stored == StoredType::Float64) {
      std::vector<double> v(m.data.begin(), m.data.end());
      return dataset(g, "data", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, v.data(), {v.size()});
    }
    std::vector<int64_t> v(m.data.size());
    for (size_t k = 0; k < v.size(); ++k) v[k] = static_cast<int64_t>(m.data[k]);
    return dataset(g, "data", integer_file_type(m.stored), H5T_NATIVE_INT64, v.data(), {v.size()});
  }

  void csr(hid_t parent, const std::string& name, const CsrMatrix& m) {
    Hid g = create_group(parent, name);
    mark(g, "csr_matrix", "0.1.0");
    attr_i64_array(g, "shape", {m.n_rows, m.n_cols});
    Hid d1 = csr_data(g, m);
    // indices and indptr share one integer type, as anndata writes them (scipy cannot convert a
    // CSR matrix with mixed index dtypes): int32 when nnz fits, else int64.
    if (m.nnz() <= static_cast<int64_t>(std::numeric_limits<int32_t>::max())) {
      std::vector<int32_t> ptr(m.indptr.begin(), m.indptr.end());
      Hid d2 = dataset(g, "indices", H5T_STD_I32LE, H5T_NATIVE_INT32, m.indices.data(), {m.indices.size()});
      Hid d3 = dataset(g, "indptr", H5T_STD_I32LE, H5T_NATIVE_INT32, ptr.data(), {ptr.size()});
    } else {
      std::vector<int64_t> idx(m.indices.begin(), m.indices.end());
      Hid d2 = dataset(g, "indices", H5T_STD_I64LE, H5T_NATIVE_INT64, idx.data(), {idx.size()});
      Hid d3 = dataset(g, "indptr", H5T_STD_I64LE, H5T_NATIVE_INT64, m.indptr.data(), {m.indptr.size()});
    }
  }

  void frame(hid_t parent, const std::string& name, const Frame& f) {
    Hid g = create_group(parent, name);
    mark(g, "dataframe", "0.2.0");
    attr_str(g, "_index", "_index");
    std::vector<std::string> order;
    for (const auto& c : f.columns) order.push_back(c.name);
    attr_str_array(g, "column-order", order);
    string_array(g, "_index", f.index);
    for (const auto& c : f.columns) {
      if (c.size() != f.rows()) fail("column " + c.name + " length differs from index");
      switch (c.type) {
        case Column::Type::Float64: array_f64(g, c.name, c.f64); break;
        case Column::Type::Float32: array_f32(g, c.name, c.f32); break;
        case Column::Type::Int64: array_i64(g, c.name, c.i64); break;
        case Column::Type::Int32: array_i32(g, c.name, c.i32); break;
        case Column::Type::Bool: array_bool(g, c.name, c.b); break;
        case Column::Type::String: string_array(g, c.name, c.str); break;
        case Column::Type::Categorical: {
          Hid cg = create_group(g, c.name);
          mark(cg, "categorical", "0.2.0");
          attr_bool(cg, "ordered", false);
          string_array(cg, "categories", c.categories);
          // The width pandas gives the codes: int8 below 127 categories, int16 below 32767.
          if (c.categories.size() < 127) {
            std::vector<int8_t> codes(c.codes.begin(), c.codes.end());
            Hid d = dataset(cg, "codes", H5T_STD_I8LE, H5T_NATIVE_INT8, codes.data(), {codes.size()});
            mark(d, "array", "0.2.0");
          } else if (c.categories.size() < 32767) {
            std::vector<int16_t> codes(c.codes.begin(), c.codes.end());
            Hid d = dataset(cg, "codes", H5T_STD_I16LE, H5T_NATIVE_INT16, codes.data(), {codes.size()});
            mark(d, "array", "0.2.0");
          } else {
            array_i32(cg, "codes", c.codes);
          }
          break;
        }
      }
    }
  }

  void value(hid_t parent, const std::string& name, const Value& v) {
    switch (v.kind()) {
      case Value::Kind::Null: return;  // not representable; skipped
      case Value::Kind::Bool: {
        Hid t = bool_type();
        Hid s(H5Screate(H5S_SCALAR), H5Sclose);
        Hid d(check(H5Dcreate2(parent, name.c_str(), t, s, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), name), H5Dclose);
        int8_t b = v.as_bool();
        H5Dwrite(d, t, H5S_ALL, H5S_ALL, H5P_DEFAULT, &b);
        mark(d, "numeric-scalar", "0.2.0");
        return;
      }
      case Value::Kind::Int: {
        Hid s(H5Screate(H5S_SCALAR), H5Sclose);
        Hid d(check(H5Dcreate2(parent, name.c_str(), H5T_STD_I64LE, s, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), name),
              H5Dclose);
        int64_t x = v.as_int();
        H5Dwrite(d, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, &x);
        mark(d, "numeric-scalar", "0.2.0");
        return;
      }
      case Value::Kind::Float: {
        Hid s(H5Screate(H5S_SCALAR), H5Sclose);
        Hid d(check(H5Dcreate2(parent, name.c_str(), H5T_IEEE_F64LE, s, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), name),
              H5Dclose);
        double x = v.as_float();
        H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &x);
        mark(d, "numeric-scalar", "0.2.0");
        return;
      }
      case Value::Kind::String: {
        Hid t = vlen_str_type();
        Hid s(H5Screate(H5S_SCALAR), H5Sclose);
        Hid d(check(H5Dcreate2(parent, name.c_str(), t, s, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), name), H5Dclose);
        const char* p = v.as_string().c_str();
        H5Dwrite(d, t, H5S_ALL, H5S_ALL, H5P_DEFAULT, &p);
        mark(d, "string", "0.2.0");
        return;
      }
      case Value::Kind::IntArray: array_i64(parent, name, v.as_int_array()); return;
      case Value::Kind::FloatArray: array_f64(parent, name, v.as_float_array()); return;
      case Value::Kind::StringArray: string_array(parent, name, v.as_string_array()); return;
      case Value::Kind::Dict: {
        Hid g = create_group(parent, name);
        mark(g, "dict", "0.1.0");
        for (const auto& kv : v.items()) value(g, kv.first, kv.second);
        return;
      }
    }
  }

  // Every aligned slot must match obs/var, or anndata refuses the file; catch it before writing.
  static void check_aligned(const std::string& name, const AnnData& a) {
    const int64_t n = a.n_obs(), p = a.n_vars();
    auto bad = [&](const std::string& slot, const std::string& key, int64_t got, int64_t want) {
      if (got != want)
        fail("internal error: AnnData '" + name + "' " + slot + "['" + key + "'] has " + std::to_string(got) +
             " rows, expected " + std::to_string(want));
    };
    if (a.has_x) {
      bad("X", "", a.X.n_rows, n);
      bad("X (columns)", "", a.X.n_cols, p);
    }
    for (const auto& kv : a.layers) bad("layers", kv.first, kv.second.n_rows, n);
    for (const auto& kv : a.obsm) bad("obsm", kv.first, kv.second.rows, n);
    for (const auto& kv : a.obsm_sparse) bad("obsm", kv.first, kv.second.n_rows, n);
    for (const auto& kv : a.varm) bad("varm", kv.first, kv.second.rows, p);
    for (const auto& kv : a.obsp) bad("obsp", kv.first, kv.second.n_rows, n);
  }

  void anndata(hid_t parent, const std::string& name, const AnnData& a, bool is_root) {
    check_aligned(name.empty() ? std::string("root") : name, a);
    Hid owned;
    hid_t g = parent;
    if (!is_root) {
      owned = create_group(parent, name);
      g = owned;
    }
    if (!opt_.encoder.empty()) {
      attr_str(g, "encoder", opt_.encoder);
      attr_str(g, "encoder-version", opt_.encoder_version);
    }
    mark(g, "anndata", "0.1.0");
    if (a.has_x) csr(g, "X", a.X);
    frame(g, "obs", a.obs);
    frame(g, "var", a.var);
    {
      Hid l = encoded_group(g, "layers", "dict", "0.1.0");
      for (const auto& kv : a.layers) csr(l, kv.first, kv.second);
    }
    {
      Hid m = encoded_group(g, "obsm", "dict", "0.1.0");
      for (const auto& kv : a.obsm) dense(m, kv.first, kv.second);
      for (const auto& kv : a.obsm_sparse) csr(m, kv.first, kv.second);
    }
    {
      Hid m = encoded_group(g, "varm", "dict", "0.1.0");
      for (const auto& kv : a.varm) dense(m, kv.first, kv.second);
    }
    {
      Hid p = encoded_group(g, "obsp", "dict", "0.1.0");
      for (const auto& kv : a.obsp) csr(p, kv.first, kv.second);
    }
    Hid vp = encoded_group(g, "varp", "dict", "0.1.0");
    {
      Hid u = encoded_group(g, "uns", "dict", "0.1.0");
      for (const auto& kv : a.uns.items()) value(u, kv.first, kv.second);
    }
  }

 private:
  H5WriteOptions opt_;
};

Hid create_file(const std::string& path) {
  Hid fapl(H5Pcreate(H5P_FILE_ACCESS), H5Pclose);
  H5Pset_fclose_degree(fapl, H5F_CLOSE_STRONG);
  hid_t f = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, fapl);
  if (f < 0) fail("cannot create HDF5 file " + path);
  return Hid(f, H5Fclose);
}

// ---------------------------------------------------------------------------
// Reader.
bool has_link(hid_t loc, const std::string& name) {
  return H5Lexists(loc, name.c_str(), H5P_DEFAULT) > 0;
}

bool has_attr(hid_t obj, const std::string& name) { return H5Aexists(obj, name.c_str()) > 0; }

std::string read_attr_str(hid_t obj, const std::string& name) {
  Hid a(check(H5Aopen(obj, name.c_str(), H5P_DEFAULT), "open attr " + name), H5Aclose);
  Hid ft(H5Aget_type(a), H5Tclose);
  if (H5Tget_class(ft) != H5T_STRING) fail("attribute " + name + " is not a string");
  if (H5Tis_variable_str(ft) > 0) {
    Hid mt = vlen_str_type();
    char* p = nullptr;
    check_status(H5Aread(a, mt, &p), "read attr " + name);
    std::string s = p ? p : "";
    Hid space(H5Aget_space(a), H5Sclose);
    H5Dvlen_reclaim(mt, space, H5P_DEFAULT, &p);
    return s;
  }
  const size_t n = H5Tget_size(ft);
  std::string s(n, '\0');
  Hid mt(H5Tcopy(ft), H5Tclose);
  check_status(H5Aread(a, mt, &s[0]), "read attr " + name);
  s.erase(std::find(s.begin(), s.end(), '\0'), s.end());
  return s;
}

std::string encoding_type(hid_t obj) {
  return has_attr(obj, "encoding-type") ? read_attr_str(obj, "encoding-type") : "";
}

std::vector<std::string> read_attr_str_array(hid_t obj, const std::string& name) {
  Hid a(check(H5Aopen(obj, name.c_str(), H5P_DEFAULT), "open attr " + name), H5Aclose);
  Hid ft(H5Aget_type(a), H5Tclose);
  Hid space(H5Aget_space(a), H5Sclose);
  const hssize_t n = H5Sget_simple_extent_npoints(space);
  std::vector<std::string> out;
  if (n <= 0) return out;
  if (H5Tget_class(ft) != H5T_STRING) return out;  // e.g. an empty float array
  if (H5Tis_variable_str(ft) > 0) {
    Hid mt = vlen_str_type();
    std::vector<char*> ptrs(n, nullptr);
    check_status(H5Aread(a, mt, ptrs.data()), "read attr " + name);
    for (auto* p : ptrs) out.emplace_back(p ? p : "");
    H5Dvlen_reclaim(mt, space, H5P_DEFAULT, ptrs.data());
  } else {
    const size_t w = H5Tget_size(ft);
    std::vector<char> buf(w * n);
    Hid mt(H5Tcopy(ft), H5Tclose);
    check_status(H5Aread(a, mt, buf.data()), "read attr " + name);
    for (hssize_t i = 0; i < n; ++i) {
      std::string s(buf.data() + i * w, w);
      s.erase(std::find(s.begin(), s.end(), '\0'), s.end());
      out.push_back(s);
    }
  }
  return out;
}

std::vector<int64_t> read_attr_i64_array(hid_t obj, const std::string& name) {
  Hid a(check(H5Aopen(obj, name.c_str(), H5P_DEFAULT), "open attr " + name), H5Aclose);
  Hid space(H5Aget_space(a), H5Sclose);
  const hssize_t n = H5Sget_simple_extent_npoints(space);
  std::vector<int64_t> out(n);
  check_status(H5Aread(a, H5T_NATIVE_INT64, out.data()), "read attr " + name);
  return out;
}

std::vector<hsize_t> dataset_dims(hid_t d) {
  Hid space(H5Dget_space(d), H5Sclose);
  const int nd = H5Sget_simple_extent_ndims(space);
  std::vector<hsize_t> dims(std::max(nd, 0));
  if (nd > 0) H5Sget_simple_extent_dims(space, dims.data(), nullptr);
  return dims;
}

template <typename T>
std::vector<T> read_numeric(hid_t loc, const std::string& name, hid_t mem_type) {
  Hid d(check(H5Dopen2(loc, name.c_str(), H5P_DEFAULT), "open dataset " + name), H5Dclose);
  auto dims = dataset_dims(d);
  hsize_t n = 1;
  for (auto x : dims) n *= x;
  std::vector<T> out(n);
  if (n > 0) check_status(H5Dread(d, mem_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data()), "read " + name);
  return out;
}

std::vector<std::string> read_strings(hid_t loc, const std::string& name) {
  Hid d(check(H5Dopen2(loc, name.c_str(), H5P_DEFAULT), "open dataset " + name), H5Dclose);
  Hid ft(H5Dget_type(d), H5Tclose);
  Hid space(H5Dget_space(d), H5Sclose);
  const hssize_t n = H5Sget_simple_extent_npoints(space);
  std::vector<std::string> out;
  if (n <= 0) return out;
  if (H5Tget_class(ft) != H5T_STRING) fail("dataset " + name + " is not a string array");
  if (H5Tis_variable_str(ft) > 0) {
    Hid mt = vlen_str_type();
    std::vector<char*> ptrs(n, nullptr);
    check_status(H5Dread(d, mt, H5S_ALL, H5S_ALL, H5P_DEFAULT, ptrs.data()), "read " + name);
    out.reserve(n);
    for (auto* p : ptrs) out.emplace_back(p ? p : "");
    H5Dvlen_reclaim(mt, space, H5P_DEFAULT, ptrs.data());
  } else {
    const size_t w = H5Tget_size(ft);
    std::vector<char> buf(w * n);
    Hid mt(H5Tcopy(ft), H5Tclose);
    check_status(H5Dread(d, mt, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data()), "read " + name);
    out.reserve(n);
    for (hssize_t i = 0; i < n; ++i) {
      const char* p = buf.data() + i * w;
      size_t len = strnlen(p, w);
      out.emplace_back(p, len);
    }
  }
  return out;
}

std::vector<std::string> list_members(hid_t g) {
  std::vector<std::string> names;
  H5G_info_t info;
  check_status(H5Gget_info(g, &info), "group info");
  for (hsize_t i = 0; i < info.nlinks; ++i) {
    ssize_t len = H5Lget_name_by_idx(g, ".", H5_INDEX_NAME, H5_ITER_INC, i, nullptr, 0, H5P_DEFAULT);
    std::string s(static_cast<size_t>(len), '\0');
    H5Lget_name_by_idx(g, ".", H5_INDEX_NAME, H5_ITER_INC, i, &s[0], static_cast<size_t>(len) + 1, H5P_DEFAULT);
    names.push_back(s);
  }
  return names;
}

bool is_group(hid_t loc, const std::string& name) {
  H5O_info_t info;
#if H5_VERSION_GE(1, 12, 0)
  if (H5Oget_info_by_name3(loc, name.c_str(), &info, H5O_INFO_BASIC, H5P_DEFAULT) < 0) return false;
#else
  if (H5Oget_info_by_name(loc, name.c_str(), &info, H5P_DEFAULT) < 0) return false;
#endif
  return info.type == H5O_TYPE_GROUP;
}

Hid open_group(hid_t loc, const std::string& name) {
  return Hid(check(H5Gopen2(loc, name.c_str(), H5P_DEFAULT), "open group " + name), H5Gclose);
}

// The StoredType of a numeric dataset's values; float32 for a type it does not name.
StoredType stored_type_of(hid_t loc, const std::string& name) {
  Hid d(check(H5Dopen2(loc, name.c_str(), H5P_DEFAULT), "open dataset " + name), H5Dclose);
  Hid t(H5Dget_type(d), H5Tclose);
  const size_t size = H5Tget_size(t);
  const H5T_class_t cls = H5Tget_class(t);
  if (cls == H5T_FLOAT && size == 8) return StoredType::Float64;
  if (cls != H5T_INTEGER) return StoredType::Float32;
  const bool is_signed = H5Tget_sign(t) == H5T_SGN_2;
  switch (size) {
    case 1: return is_signed ? StoredType::Int8 : StoredType::UInt8;
    case 2: return is_signed ? StoredType::Int16 : StoredType::UInt16;
    case 4: return is_signed ? StoredType::Int32 : StoredType::UInt32;
    case 8: return is_signed ? StoredType::Int64 : StoredType::UInt64;
    default: return StoredType::Float32;
  }
}

// The values of a sparse matrix element; with keep_stored, in their own type (*stored) after
// checking that float holds each exactly.
std::vector<float> read_sparse_values(hid_t g, const std::string& name, bool keep_stored, StoredType* stored) {
  *stored = keep_stored ? stored_type_of(g, "data") : StoredType::Float32;
  if (*stored == StoredType::Float32) return read_numeric<float>(g, "data", H5T_NATIVE_FLOAT);
  const auto exact = read_numeric<double>(g, "data", H5T_NATIVE_DOUBLE);
  std::vector<float> data(exact.size());
  for (size_t k = 0; k < exact.size(); ++k) {
    if (!holds_exactly(*stored, exact[k]))
      fail(name + ": the " + stored_type_name(*stored) + " value " + number_text(exact[k]) +
           " cannot be held exactly in single precision");
    data[k] = static_cast<float>(exact[k]);
  }
  return data;
}

// Read a matrix element (csr/csc group or dense 2-D dataset) as CSR. A dense matrix is float32.
CsrMatrix read_matrix(hid_t loc, const std::string& name, bool keep_stored = false) {
  if (is_group(loc, name)) {
    Hid g = open_group(loc, name);
    const std::string enc = encoding_type(g);
    auto shape = read_attr_i64_array(g, has_attr(g, "shape") ? "shape" : "h5sparse_shape");
    CsrMatrix m;
    StoredType stored = StoredType::Float32;
    auto data = read_sparse_values(g, name, keep_stored, &stored);
    auto indices = read_numeric<int64_t>(g, "indices", H5T_NATIVE_INT64);
    auto indptr = read_numeric<int64_t>(g, "indptr", H5T_NATIVE_INT64);
    const bool is_csc = enc == "csc_matrix" || (has_attr(g, "h5sparse_format") && read_attr_str(g, "h5sparse_format") == "csc");
    CsrMatrix raw;
    raw.n_rows = is_csc ? shape[1] : shape[0];
    raw.n_cols = is_csc ? shape[0] : shape[1];
    raw.indptr = std::move(indptr);
    raw.indices.assign(indices.begin(), indices.end());
    raw.data = std::move(data);
    raw.stored = stored;
    // Some writers leave indices unsorted within rows; sort defensively.
    for (int64_t r = 0; r < raw.n_rows; ++r) {
      const int64_t a = raw.indptr[r], b = raw.indptr[r + 1];
      if (!std::is_sorted(raw.indices.begin() + a, raw.indices.begin() + b)) {
        std::vector<std::pair<int32_t, float>> tmp;
        for (int64_t k = a; k < b; ++k) tmp.emplace_back(raw.indices[k], raw.data[k]);
        std::sort(tmp.begin(), tmp.end());
        for (int64_t k = a; k < b; ++k) {
          raw.indices[k] = tmp[k - a].first;
          raw.data[k] = tmp[k - a].second;
        }
      }
    }
    return is_csc ? transpose(raw) : raw;
  }
  Hid d(check(H5Dopen2(loc, name.c_str(), H5P_DEFAULT), "open " + name), H5Dclose);
  auto dims = dataset_dims(d);
  if (dims.size() != 2) fail("matrix " + name + " is not 2-D");
  auto v = read_numeric<float>(loc, name, H5T_NATIVE_FLOAT);
  CsrMatrix m;
  m.n_rows = static_cast<int64_t>(dims[0]);
  m.n_cols = static_cast<int64_t>(dims[1]);
  m.indptr.assign(m.n_rows + 1, 0);
  for (int64_t r = 0; r < m.n_rows; ++r) {
    for (int64_t c = 0; c < m.n_cols; ++c) {
      float x = v[r * m.n_cols + c];
      if (x != 0.f) {
        m.indices.push_back(static_cast<int32_t>(c));
        m.data.push_back(x);
      }
    }
    m.indptr[r + 1] = static_cast<int64_t>(m.indices.size());
  }
  return m;
}

DenseMatrix read_dense(hid_t loc, const std::string& name) {
  Hid d(check(H5Dopen2(loc, name.c_str(), H5P_DEFAULT), "open " + name), H5Dclose);
  auto dims = dataset_dims(d);
  auto v = read_numeric<double>(loc, name, H5T_NATIVE_DOUBLE);
  DenseMatrix m;
  m.rows = dims.empty() ? 0 : static_cast<int64_t>(dims[0]);
  m.cols = dims.size() > 1 ? static_cast<int64_t>(dims[1]) : 1;
  m.values = std::move(v);
  return m;
}

// With keep, a float32 or int32 column keeps its type, and a column whose type Column cannot hold
// (another integer width, a nullable column) is an error rather than a float64 or int64 column.
Column read_column(hid_t g, const std::string& name, bool keep = false) {
  Column c;
  c.name = name;
  if (is_group(g, name)) {
    Hid cg = open_group(g, name);
    const std::string enc = encoding_type(cg);
    if (enc == "categorical") {
      c.type = Column::Type::Categorical;
      c.categories = read_strings(cg, "categories");
      c.codes = read_numeric<int32_t>(cg, "codes", H5T_NATIVE_INT32);
      return c;
    }
    if (enc == "nullable-integer" || enc == "nullable-boolean") {
      if (keep) fail("column " + name + ": a " + enc + " column cannot keep its type");
      auto values = read_numeric<double>(cg, "values", H5T_NATIVE_DOUBLE);
      auto mask = read_numeric<int8_t>(cg, "mask", H5T_NATIVE_INT8);
      c.type = Column::Type::Float64;
      c.f64 = values;
      for (size_t i = 0; i < mask.size(); ++i)
        if (mask[i]) c.f64[i] = std::numeric_limits<double>::quiet_NaN();
      return c;
    }
    fail("unsupported dataframe column encoding '" + enc + "' for " + name);
  }
  Hid d(check(H5Dopen2(g, name.c_str(), H5P_DEFAULT), "open " + name), H5Dclose);
  Hid ft(H5Dget_type(d), H5Tclose);
  const H5T_class_t cls = H5Tget_class(ft);
  // Legacy (anndata < 0.7, dataframe encoding 0.1.0): categorical codes with an object reference
  // to the categories in <frame>/__categories/<column>.
  if (cls == H5T_INTEGER && H5Aexists(d, "categories") > 0) {
    Hid a(check(H5Aopen(d, "categories", H5P_DEFAULT), "open categories attr"), H5Aclose);
    Hid at(H5Aget_type(a), H5Tclose);
    if (H5Tget_class(at) == H5T_REFERENCE) {
      hobj_ref_t ref;
      check_status(H5Aread(a, H5T_STD_REF_OBJ, &ref), "read categories reference");
      Hid obj(check(H5Rdereference2(d, H5P_DEFAULT, H5R_OBJECT, &ref), "dereference categories"), H5Oclose);
      char nm[1024];
      H5Iget_name(obj, nm, sizeof(nm));
      Hid f(H5Iget_file_id(d), H5Fclose);
      c.type = Column::Type::Categorical;
      c.categories = read_strings(f, nm);
      c.codes = read_numeric<int32_t>(g, name, H5T_NATIVE_INT32);
      return c;
    }
  }
  if (cls == H5T_STRING) {
    c.type = Column::Type::String;
    c.str = read_strings(g, name);
  } else if (cls == H5T_ENUM) {
    c.type = Column::Type::Bool;
    auto v = read_numeric<int8_t>(g, name, H5T_NATIVE_INT8);
    c.b.assign(v.begin(), v.end());
  } else if (cls == H5T_INTEGER) {
    const size_t size = H5Tget_size(ft);
    const bool is_signed = H5Tget_sign(ft) == H5T_SGN_2;
    if (keep && is_signed && size == 4) {
      c.type = Column::Type::Int32;
      c.i32 = read_numeric<int32_t>(g, name, H5T_NATIVE_INT32);
      return c;
    }
    if (keep && !(is_signed && size == 8))
      fail("column " + name + ": " + (is_signed ? "an int" : "a uint") + std::to_string(8 * size) +
           " column cannot keep its type");
    c.type = Column::Type::Int64;
    c.i64 = read_numeric<int64_t>(g, name, H5T_NATIVE_INT64);
  } else {
    const size_t size = H5Tget_size(ft);
    if (keep && cls == H5T_FLOAT && size == 4) {
      c.type = Column::Type::Float32;
      c.f32 = read_numeric<float>(g, name, H5T_NATIVE_FLOAT);
      return c;
    }
    if (keep && !(cls == H5T_FLOAT && size == 8)) fail("column " + name + ": its type cannot be kept");
    c.type = Column::Type::Float64;
    c.f64 = read_numeric<double>(g, name, H5T_NATIVE_DOUBLE);
  }
  return c;
}

Frame read_frame(hid_t loc, const std::string& name, bool keep = false) {
  Frame f;
  Hid g = open_group(loc, name);
  const std::string index_name = has_attr(g, "_index") ? read_attr_str(g, "_index") : "_index";
  f.index = read_strings(g, index_name);
  std::vector<std::string> order;
  if (has_attr(g, "column-order")) order = read_attr_str_array(g, "column-order");
  for (const auto& col : order) f.columns.push_back(read_column(g, col, keep));
  return f;
}

Value read_value(hid_t loc, const std::string& name) {
  if (is_group(loc, name)) {
    Hid g = open_group(loc, name);
    const std::string enc = encoding_type(g);
    Value v = Value::dict();
    if (!enc.empty() && enc != "dict") return Value();  // unsupported element type
    for (const auto& m : list_members(g)) {
      Value child = read_value(g, m);
      if (child.kind() != Value::Kind::Null) v[m] = child;
    }
    return v;
  }
  Hid d(check(H5Dopen2(loc, name.c_str(), H5P_DEFAULT), "open " + name), H5Dclose);
  Hid ft(H5Dget_type(d), H5Tclose);
  auto dims = dataset_dims(d);
  const H5T_class_t cls = H5Tget_class(ft);
  if (cls == H5T_STRING) {
    auto s = read_strings(loc, name);
    if (dims.empty()) return Value(s.empty() ? std::string() : s[0]);
    return Value(s);
  }
  if (dims.size() > 1) return Value();  // 2-D arrays in uns are not carried
  if (cls == H5T_ENUM) {
    auto v = read_numeric<int8_t>(loc, name, H5T_NATIVE_INT8);
    if (dims.empty()) return Value(v.empty() ? false : v[0] != 0);
    std::vector<int64_t> iv(v.begin(), v.end());
    return Value(iv);
  }
  if (cls == H5T_INTEGER) {
    auto v = read_numeric<int64_t>(loc, name, H5T_NATIVE_INT64);
    if (dims.empty()) return Value(v.empty() ? int64_t(0) : v[0]);
    return Value(v);
  }
  auto v = read_numeric<double>(loc, name, H5T_NATIVE_DOUBLE);
  if (dims.empty()) return Value(v.empty() ? 0.0 : v[0]);
  return Value(v);
}

AnnData read_anndata_group(hid_t g, const H5ReadOptions& ropt) {
  AnnData a;
  a.obs = read_frame(g, "obs", ropt.keep_stored_types);
  a.var = read_frame(g, "var", ropt.keep_stored_types);
  bool has_counts_layer = false;
  if (has_link(g, "layers")) {
    Hid l = open_group(g, "layers");
    has_counts_layer = has_link(l, "counts");
  }
  if (has_link(g, "X") && !(ropt.skip_x_if_counts_layer && has_counts_layer)) {
    a.X = read_matrix(g, "X", ropt.keep_stored_types);
    a.has_x = true;
  }
  if (has_link(g, "layers")) {
    Hid l = open_group(g, "layers");
    for (const auto& m : list_members(l)) a.layers.emplace_back(m, read_matrix(l, m, ropt.keep_stored_types));
  }
  if (has_link(g, "obsm")) {
    Hid o = open_group(g, "obsm");
    for (const auto& m : list_members(o)) {
      if (is_group(o, m)) {
        Hid mg = open_group(o, m);
        const std::string enc = encoding_type(mg);
        if (enc == "csr_matrix" || enc == "csc_matrix") a.obsm_sparse.emplace_back(m, read_matrix(o, m, ropt.keep_stored_types));
        // dataframes and other element types in obsm are not carried
      } else {
        a.obsm.emplace_back(m, read_dense(o, m));
      }
    }
  }
  if (has_link(g, "varm") && !ropt.skip_varm) {
    Hid o = open_group(g, "varm");
    for (const auto& m : list_members(o))
      if (!is_group(o, m)) a.varm.emplace_back(m, read_dense(o, m));
  }
  if (has_link(g, "obsp") && !ropt.skip_obsp) {
    Hid o = open_group(g, "obsp");
    for (const auto& m : list_members(o)) a.obsp.emplace_back(m, read_matrix(o, m, ropt.keep_stored_types));
  }
  if (has_link(g, "uns")) {
    a.uns = read_value(g, "uns");
    if (!a.uns.is_dict()) a.uns = Value::dict();
  }
  return a;
}

Hid open_file(const std::string& path) {
  if (!file_exists(path)) fail("file not found: " + path);
  hid_t f = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  if (f < 0) fail("cannot open HDF5 file " + path);
  return Hid(f, H5Fclose);
}

}  // namespace

// ---------------------------------------------------------------------------
void write_h5ad(const std::string& path, const AnnData& a, const H5WriteOptions& opt) {
  Hid f = create_file(path);
  Writer w(opt);
  Hid root = Hid(check(H5Gopen2(f, "/", H5P_DEFAULT), "open root"), H5Gclose);
  w.anndata(root, "/", a, true);
}

void write_h5mu(const std::string& path, const MuData& m, const H5WriteOptions& opt) {
  Hid f = create_file(path);
  Writer w(opt);
  Hid root(check(H5Gopen2(f, "/", H5P_DEFAULT), "open root"), H5Gclose);
  w.attr_i64(root, "axis", 0);
  if (!opt.encoder.empty()) {
    w.attr_str(root, "encoder", opt.encoder);
    w.attr_str(root, "encoder-version", opt.encoder_version);
  }
  w.mark(root, "MuData", "0.1.0");
  {
    Hid mod = w.create_group(root, "mod");
    std::vector<std::string> order;
    for (const auto& kv : m.mods) order.push_back(kv.first);
    w.attr_str_array(mod, "mod-order", order);
    for (const auto& kv : m.mods) w.anndata(mod, kv.first, kv.second, false);
  }
  w.frame(root, "obs", m.obs);
  // Global var: concatenation of modality var indices (columns are not pulled up).
  Frame var;
  for (const auto& kv : m.mods)
    var.index.insert(var.index.end(), kv.second.var.index.begin(), kv.second.var.index.end());
  w.frame(root, "var", var);
  // obsmap/varmap (1-based positions, 0 = absent) and boolean membership in obsm/varm,
  // as mudata writes them.
  std::map<std::string, size_t> obs_pos;
  for (size_t i = 0; i < m.obs.index.size(); ++i) obs_pos[m.obs.index[i]] = i;
  {
    Hid obsm = w.encoded_group(root, "obsm", "dict", "0.1.0");
    Hid obsmap = w.encoded_group(root, "obsmap", "dict", "0.1.0");
    for (const auto& kv : m.mods) {
      std::vector<uint32_t> map(m.obs.index.size(), 0);
      std::vector<uint8_t> present(m.obs.index.size(), 0);
      for (size_t i = 0; i < kv.second.obs.index.size(); ++i) {
        auto it = obs_pos.find(kv.second.obs.index[i]);
        if (it == obs_pos.end()) fail("modality " + kv.first + " has an observation missing from the global obs");
        map[it->second] = static_cast<uint32_t>(i + 1);
        present[it->second] = 1;
      }
      w.array_u32(obsmap, kv.first, map);
      w.array_bool(obsm, kv.first, present);
    }
    for (const auto& kv : m.obsm) w.dense(obsm, kv.first, kv.second);
  }
  {
    Hid varm = w.encoded_group(root, "varm", "dict", "0.1.0");
    Hid varmap = w.encoded_group(root, "varmap", "dict", "0.1.0");
    size_t offset = 0;
    for (const auto& kv : m.mods) {
      std::vector<uint32_t> map(var.index.size(), 0);
      std::vector<uint8_t> present(var.index.size(), 0);
      for (size_t i = 0; i < kv.second.var.index.size(); ++i) {
        map[offset + i] = static_cast<uint32_t>(i + 1);
        present[offset + i] = 1;
      }
      offset += kv.second.var.index.size();
      w.array_u32(varmap, kv.first, map);
      w.array_bool(varm, kv.first, present);
    }
  }
  {
    Hid obsp = w.encoded_group(root, "obsp", "dict", "0.1.0");
    for (const auto& kv : m.obsp) w.csr(obsp, kv.first, kv.second);
  }
  Hid varp = w.encoded_group(root, "varp", "dict", "0.1.0");
  Hid uns = w.encoded_group(root, "uns", "dict", "0.1.0");
  for (const auto& kv : m.uns.items()) w.value(uns, kv.first, kv.second);
}

AnnData read_h5ad(const std::string& path, const H5ReadOptions& opt) {
  Hid f = open_file(path);
  Hid root(check(H5Gopen2(f, "/", H5P_DEFAULT), "open root"), H5Gclose);
  return read_anndata_group(root, opt);
}

MuData read_h5mu(const std::string& path, const H5ReadOptions& opt) {
  Hid f = open_file(path);
  Hid root(check(H5Gopen2(f, "/", H5P_DEFAULT), "open root"), H5Gclose);
  MuData m;
  Hid mod = open_group(root, "mod");
  std::vector<std::string> order =
      has_attr(mod, "mod-order") ? read_attr_str_array(mod, "mod-order") : list_members(mod);
  for (const auto& name : order) {
    if (std::find(opt.skip_mods.begin(), opt.skip_mods.end(), name) != opt.skip_mods.end()) {
      m.mods.emplace_back(name, AnnData());
      continue;
    }
    Hid g = open_group(mod, name);
    m.mods.emplace_back(name, read_anndata_group(g, opt));
  }
  m.obs = read_frame(root, "obs", opt.keep_stored_types);
  if (has_link(root, "obsm")) {
    Hid o = open_group(root, "obsm");
    for (const auto& name : list_members(o)) {
      if (find_named(m.mods, name) != nullptr || is_group(o, name)) continue;
      DenseMatrix d = read_dense(o, name);
      if (d.cols > 1 || name.rfind("X_", 0) == 0) m.obsm.emplace_back(name, std::move(d));
    }
  }
  if (has_link(root, "obsp")) {
    Hid o = open_group(root, "obsp");
    for (const auto& name : list_members(o)) m.obsp.emplace_back(name, read_matrix(o, name, opt.keep_stored_types));
  }
  if (has_link(root, "uns")) {
    m.uns = read_value(root, "uns");
    if (!m.uns.is_dict()) m.uns = Value::dict();
  }
  return m;
}

// ---------------------------------------------------------------------------
FeatureMatrix read_10x_h5(const std::string& path) {
  Hid f = open_file(path);
  Hid g = open_group(f, "matrix");
  FeatureMatrix out;
  auto shape = read_numeric<int64_t>(g, "shape", H5T_NATIVE_INT64);  // features, barcodes
  out.barcodes = read_strings(g, "barcodes");
  Hid feat = open_group(g, "features");
  out.feature_ids = read_strings(feat, "id");
  out.feature_names = read_strings(feat, "name");
  out.feature_types = read_strings(feat, "feature_type");
  if (has_link(feat, "genome")) out.genomes = read_strings(feat, "genome");
  if (has_link(feat, "interval")) out.intervals = read_strings(feat, "interval");
  // Stored as CSC features x barcodes == CSR barcodes x features.
  out.counts.n_rows = shape[1];
  out.counts.n_cols = shape[0];
  out.counts.indptr = read_numeric<int64_t>(g, "indptr", H5T_NATIVE_INT64);
  auto idx = read_numeric<int64_t>(g, "indices", H5T_NATIVE_INT64);
  out.counts.indices.assign(idx.begin(), idx.end());
  out.counts.data = read_numeric<float>(g, "data", H5T_NATIVE_FLOAT);
  if (static_cast<int64_t>(out.barcodes.size()) != out.counts.n_rows ||
      static_cast<int64_t>(out.feature_ids.size()) != out.counts.n_cols)
    fail("10x h5 shape does not match barcodes/features: " + path);
  return out;
}

FeatureMatrix select_feature_type(const FeatureMatrix& m, const std::string& type) {
  std::vector<int64_t> keep;
  for (size_t j = 0; j < m.feature_types.size(); ++j)
    if (m.feature_types[j] == type) keep.push_back(static_cast<int64_t>(j));
  FeatureMatrix out;
  out.counts = select_cols(m.counts, keep);
  out.barcodes = m.barcodes;
  auto take = [&](const std::vector<std::string>& v) {
    std::vector<std::string> o;
    if (v.empty()) return o;
    for (auto j : keep) o.push_back(v[j]);
    return o;
  };
  out.feature_ids = take(m.feature_ids);
  out.feature_names = take(m.feature_names);
  out.feature_types = take(m.feature_types);
  out.genomes = take(m.genomes);
  out.intervals = take(m.intervals);
  return out;
}

AnnData feature_matrix_to_anndata(const FeatureMatrix& m, const std::string& modality) {
  AnnData a;
  a.obs.index = m.barcodes;
  // Feature names are made unique the way anndata's var_names_make_unique does (-1, -2, ...).
  std::map<std::string, int> seen;
  a.var.index.reserve(m.feature_names.size());
  for (const auto& n : m.feature_names) {
    int& k = seen[n];
    a.var.index.push_back(k == 0 ? n : n + "-" + std::to_string(k));
    ++k;
  }
  a.var.add_str("gene_ids", m.feature_ids);
  a.var.add_str("feature_types", m.feature_types);
  if (!m.genomes.empty()) a.var.add_str("genome", m.genomes);
  if (!m.intervals.empty()) a.var.add_str("interval", m.intervals);
  a.has_x = true;
  a.X = m.counts;
  a.layers.emplace_back("counts", m.counts);
  a.uns["modality"] = modality;
  return a;
}

}  // namespace msa
