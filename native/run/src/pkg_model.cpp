#include "mrun/pkg_model.hpp"

#include <hdf5.h>

#include <algorithm>
#include <limits>
#include <map>
#include <set>

#include "mrun/util.hpp"

namespace mrun {
namespace pkg {

size_t Col::size() const {
  switch (kind) {
    case Kind::Int64: return i.size();
    case Kind::Float64: return f.size();
    case Kind::Float32: return f32.size();
    case Kind::Bool: return b.size();
    case Kind::String: return s.size();
    case Kind::Categorical: return codes.size();
  }
  return 0;
}

Col Col::int64(std::string name, std::vector<int64_t> v) {
  Col c;
  c.name = std::move(name);
  c.kind = Kind::Int64;
  c.i = std::move(v);
  return c;
}

Col Col::float64(std::string name, std::vector<double> v) {
  Col c;
  c.name = std::move(name);
  c.kind = Kind::Float64;
  c.f = std::move(v);
  return c;
}

Col Col::boolean(std::string name, std::vector<uint8_t> v) {
  Col c;
  c.name = std::move(name);
  c.kind = Kind::Bool;
  c.b = std::move(v);
  return c;
}

Col Col::string(std::string name, std::vector<std::string> v) {
  Col c;
  c.name = std::move(name);
  c.kind = Kind::String;
  c.na.assign(v.size(), 0);
  c.s = std::move(v);
  return c;
}

Col Col::constant_string(std::string name, const std::string& value, size_t n) {
  return string(std::move(name), std::vector<std::string>(n, value));
}

const Col* Frame::find(const std::string& name) const {
  for (const auto& c : cols)
    if (c.name == name) return &c;
  return nullptr;
}

Col* Frame::find(const std::string& name) {
  for (auto& c : cols)
    if (c.name == name) return &c;
  return nullptr;
}

void Frame::set(Col c) {
  if (c.size() != index.size())
    usage_error("internal error: column " + c.name + " has " + std::to_string(c.size()) + " rows, the frame " +
                std::to_string(index.size()));
  if (Col* existing = find(c.name)) {
    *existing = std::move(c);
    return;
  }
  cols.push_back(std::move(c));
}

Uns Uns::str(std::string v) {
  Uns u;
  u.kind = Kind::String;
  u.s = std::move(v);
  return u;
}
Uns Uns::integer(int64_t v) {
  Uns u;
  u.kind = Kind::Int;
  u.i = v;
  return u;
}
Uns Uns::number(double v) {
  Uns u;
  u.kind = Kind::Float;
  u.f = v;
  return u;
}
Uns Uns::boolean(bool v) {
  Uns u;
  u.kind = Kind::Bool;
  u.b = v;
  return u;
}
Uns Uns::strings(std::vector<std::string> v) {
  Uns u;
  u.kind = Kind::StringArray;
  u.sa = std::move(v);
  return u;
}
Uns Uns::dict() { return Uns(); }

Uns& Uns::set(const std::string& key, Uns value) {
  for (auto& kv : items)
    if (kv.first == key) {
      kv.second = std::move(value);
      return kv.second;
    }
  items.emplace_back(key, std::move(value));
  return items.back().second;
}

const Uns* Uns::find(const std::string& key) const {
  for (const auto& kv : items)
    if (kv.first == key) return &kv.second;
  return nullptr;
}

namespace {

// natsort's default key (natsort.natsorted, alg=ns.DEFAULT): the string split into runs of digits
// and non-digits, digit runs compared as integers, and a leading "" when the string starts with a
// digit, so text and numbers alternate; keys compare as Python tuples.
struct NatChunk {
  bool number;
  std::string text;  // text, or the digits without leading zeros
};

std::vector<NatChunk> natsort_key(const std::string& s) {
  std::vector<NatChunk> key;
  size_t k = 0;
  while (k < s.size()) {
    const bool digit = std::isdigit(static_cast<unsigned char>(s[k])) != 0;
    size_t j = k;
    while (j < s.size() && (std::isdigit(static_cast<unsigned char>(s[j])) != 0) == digit) ++j;
    std::string run = s.substr(k, j - k);
    if (digit) {
      const size_t nz = run.find_first_not_of('0');
      run = nz == std::string::npos ? "0" : run.substr(nz);
      if (key.empty()) key.push_back({false, ""});
    }
    key.push_back({digit, run});
    k = j;
  }
  return key;
}

bool natsort_less(const std::string& a, const std::string& b) {
  const auto ka = natsort_key(a), kb = natsort_key(b);
  for (size_t k = 0; k < ka.size() && k < kb.size(); ++k) {
    const NatChunk& x = ka[k];
    const NatChunk& y = kb[k];
    if (x.number && y.number) {
      if (x.text.size() != y.text.size()) return x.text.size() < y.text.size();
      if (x.text != y.text) return x.text < y.text;
    } else if (x.text != y.text) {
      return x.text < y.text;
    }
  }
  return ka.size() < kb.size();
}

}  // namespace

void strings_to_categoricals(Frame& frame) {
  for (auto& c : frame.cols) {
    if (c.kind != Col::Kind::String) continue;
    std::set<std::string> distinct;
    for (size_t r = 0; r < c.s.size(); ++r)
      if (!c.na[r]) distinct.insert(c.s[r]);
    if (distinct.size() >= c.s.size()) continue;
    // pandas sorts the categories (byte order = Python str order for UTF-8), then anndata
    // reorders them with natsort's stable natural order.
    std::vector<std::string> categories(distinct.begin(), distinct.end());
    std::stable_sort(categories.begin(), categories.end(), natsort_less);
    std::map<std::string, int64_t> code;
    for (size_t k = 0; k < categories.size(); ++k) code[categories[k]] = static_cast<int64_t>(k);
    std::vector<int64_t> codes(c.s.size());
    for (size_t r = 0; r < c.s.size(); ++r) codes[r] = c.na[r] ? -1 : code[c.s[r]];
    Col cat;
    cat.name = c.name;
    cat.kind = Col::Kind::Categorical;
    cat.codes = std::move(codes);
    cat.categories = std::move(categories);
    c = std::move(cat);
  }
}

namespace {

Col concat(const std::vector<const Col*>& parts, const std::string& name) {
  Col out;
  out.name = name;
  out.kind = parts.front()->kind;
  for (const Col* p : parts) {
    if (p->kind != out.kind) usage_error("internal error: shared var column " + name + " differs in type");
    out.i.insert(out.i.end(), p->i.begin(), p->i.end());
    out.f.insert(out.f.end(), p->f.begin(), p->f.end());
    out.b.insert(out.b.end(), p->b.begin(), p->b.end());
    out.s.insert(out.s.end(), p->s.begin(), p->s.end());
    out.na.insert(out.na.end(), p->na.begin(), p->na.end());
  }
  if (out.kind == Col::Kind::Categorical || out.kind == Col::Kind::Float32)
    usage_error("internal error: shared var column " + name + " has an unsupported type");
  return out;
}

}  // namespace

void mudata_update(Mu& mu) {
  if (mu.mods.empty()) usage_error("internal error: MuData without modalities");
  const Ann& first = mu.mods.front().second;
  mu.obs = Frame();
  mu.obs.index = first.obs.index;
  for (const auto& kv : mu.mods)
    if (kv.second.obs.index != mu.obs.index) usage_error("internal error: modalities differ in obs");
  // mudata 0.3.8 pulls modality columns into the global obs only as "<mod>:<column>" copies, which
  // write_h5mu does not write; the written global obs holds only the columns set on it afterwards,
  // in the order they were set. So no column is pulled here.
  mu.var = Frame();
  for (const auto& kv : mu.mods) mu.var.index.insert(mu.var.index.end(), kv.second.var.index.begin(),
                                                     kv.second.var.index.end());
  for (const auto& c : first.var.cols) {
    std::vector<const Col*> parts;
    for (const auto& kv : mu.mods)
      if (const Col* p = kv.second.var.find(c.name)) parts.push_back(p);
    if (parts.size() == mu.mods.size()) mu.var.cols.push_back(concat(parts, c.name));
  }
}

// ---------------------------------------------------------------------------- HDF5

namespace {

class Hid {
 public:
  Hid() = default;
  Hid(hid_t id, herr_t (*closer)(hid_t)) : id_(id), closer_(closer) {}
  Hid(const Hid&) = delete;
  Hid& operator=(const Hid&) = delete;
  Hid(Hid&& o) noexcept : id_(o.id_), closer_(o.closer_) { o.id_ = -1; }
  ~Hid() {
    if (id_ >= 0 && closer_) closer_(id_);
  }
  operator hid_t() const { return id_; }  // NOLINT

 private:
  hid_t id_ = -1;
  herr_t (*closer_)(hid_t) = nullptr;
};

hid_t check(hid_t id, const std::string& what) {
  if (id < 0) usage_error("HDF5 error: " + what);
  return id;
}

void check_status(herr_t status, const std::string& what) {
  if (status < 0) usage_error("HDF5 error: " + what);
}

Hid string_type() {
  hid_t t = check(H5Tcopy(H5T_C_S1), "string type");
  H5Tset_size(t, H5T_VARIABLE);
  H5Tset_cset(t, H5T_CSET_UTF8);
  return Hid(t, H5Tclose);
}

Hid bool_type() {
  hid_t t = check(H5Tenum_create(H5T_NATIVE_INT8), "bool type");
  int8_t v = 0;
  H5Tenum_insert(t, "FALSE", &v);
  v = 1;
  H5Tenum_insert(t, "TRUE", &v);
  return Hid(t, H5Tclose);
}

class Writer {
 public:
  explicit Writer(const WriteOptions& options)
      : options_(options), gcpl_(H5Pcreate(H5P_GROUP_CREATE), H5Pclose) {
    H5Pset_obj_track_times(gcpl_, false);
  }

  Hid group(hid_t parent, const std::string& name) {
    return Hid(check(H5Gcreate2(parent, name.c_str(), H5P_DEFAULT, gcpl_, H5P_DEFAULT), "group " + name), H5Gclose);
  }

  void attr_str(hid_t obj, const std::string& name, const std::string& value) {
    Hid t = string_type();
    Hid s(H5Screate(H5S_SCALAR), H5Sclose);
    Hid a(check(H5Acreate2(obj, name.c_str(), t, s, H5P_DEFAULT, H5P_DEFAULT), "attr " + name), H5Aclose);
    const char* p = value.c_str();
    check_status(H5Awrite(a, t, &p), "attr " + name);
  }

  void attr_strs(hid_t obj, const std::string& name, const std::vector<std::string>& values) {
    if (values.empty()) {  // anndata writes an empty column order as an empty float64 array
      hsize_t dims[1] = {0};
      Hid s(H5Screate_simple(1, dims, nullptr), H5Sclose);
      Hid a(check(H5Acreate2(obj, name.c_str(), H5T_IEEE_F64LE, s, H5P_DEFAULT, H5P_DEFAULT), "attr " + name),
            H5Aclose);
      return;
    }
    Hid t = string_type();
    hsize_t dims[1] = {values.size()};
    Hid s(H5Screate_simple(1, dims, nullptr), H5Sclose);
    Hid a(check(H5Acreate2(obj, name.c_str(), t, s, H5P_DEFAULT, H5P_DEFAULT), "attr " + name), H5Aclose);
    std::vector<const char*> p(values.size());
    for (size_t k = 0; k < values.size(); ++k) p[k] = values[k].c_str();
    check_status(H5Awrite(a, t, p.data()), "attr " + name);
  }

  void attr_i64s(hid_t obj, const std::string& name, const std::vector<int64_t>& values) {
    hsize_t dims[1] = {values.size()};
    Hid s(H5Screate_simple(1, dims, nullptr), H5Sclose);
    Hid a(check(H5Acreate2(obj, name.c_str(), H5T_STD_I64LE, s, H5P_DEFAULT, H5P_DEFAULT), "attr " + name), H5Aclose);
    check_status(H5Awrite(a, H5T_NATIVE_INT64, values.data()), "attr " + name);
  }

  void attr_i64(hid_t obj, const std::string& name, int64_t value) {
    Hid s(H5Screate(H5S_SCALAR), H5Sclose);
    Hid a(check(H5Acreate2(obj, name.c_str(), H5T_STD_I64LE, s, H5P_DEFAULT, H5P_DEFAULT), "attr " + name), H5Aclose);
    check_status(H5Awrite(a, H5T_NATIVE_INT64, &value), "attr " + name);
  }

  void attr_bool(hid_t obj, const std::string& name, bool value) {
    Hid t = bool_type();
    Hid s(H5Screate(H5S_SCALAR), H5Sclose);
    Hid a(check(H5Acreate2(obj, name.c_str(), t, s, H5P_DEFAULT, H5P_DEFAULT), "attr " + name), H5Aclose);
    int8_t v = value ? 1 : 0;
    check_status(H5Awrite(a, t, &v), "attr " + name);
  }

  void mark(hid_t obj, const std::string& type, const std::string& version) {
    attr_str(obj, "encoding-type", type);
    attr_str(obj, "encoding-version", version);
  }

  Hid encoded_group(hid_t parent, const std::string& name, const std::string& type, const std::string& version) {
    Hid g = group(parent, name);
    mark(g, type, version);
    return g;
  }

  Hid dataset(hid_t parent, const std::string& name, hid_t file_type, hid_t mem_type, const void* data,
              const std::vector<hsize_t>& dims) {
    Hid space = dims.empty() ? Hid(H5Screate(H5S_SCALAR), H5Sclose)
                             : Hid(H5Screate_simple(static_cast<int>(dims.size()), dims.data(), nullptr), H5Sclose);
    Hid dcpl(H5Pcreate(H5P_DATASET_CREATE), H5Pclose);
    H5Pset_obj_track_times(dcpl, false);
    Hid d(check(H5Dcreate2(parent, name.c_str(), file_type, space, H5P_DEFAULT, dcpl, H5P_DEFAULT), "dataset " + name),
          H5Dclose);
    hsize_t total = 1;
    for (auto x : dims) total *= x;
    if (total > 0) check_status(H5Dwrite(d, mem_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, data), "write " + name);
    return d;
  }

  template <typename T>
  void array(hid_t parent, const std::string& name, hid_t file_type, hid_t mem_type, const std::vector<T>& v) {
    Hid d = dataset(parent, name, file_type, mem_type, v.data(), {v.size()});
    mark(d, "array", "0.2.0");
  }

  void bools(hid_t parent, const std::string& name, const std::vector<uint8_t>& v) {
    Hid t = bool_type();
    std::vector<int8_t> x(v.begin(), v.end());
    Hid d = dataset(parent, name, t, t, x.data(), {v.size()});
    mark(d, "array", "0.2.0");
  }

  void strings(hid_t parent, const std::string& name, const std::vector<std::string>& v) {
    Hid t = string_type();
    std::vector<const char*> p(v.size());
    for (size_t k = 0; k < v.size(); ++k) p[k] = v[k].c_str();
    Hid d = dataset(parent, name, t, t, p.data(), {v.size()});
    mark(d, "string-array", "0.2.0");
  }

  void csr(hid_t parent, const std::string& name, const Csr& m) {
    Hid g = group(parent, name);
    mark(g, "csr_matrix", "0.1.0");
    attr_i64s(g, "shape", {m.rows, m.cols});
    if (m.floating) Hid d = dataset(g, "data", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, m.vf.data(), {m.vf.size()});
    else Hid d = dataset(g, "data", H5T_STD_I64LE, H5T_NATIVE_INT64, m.vi.data(), {m.vi.size()});
    // scipy's index dtype: int32 when the number of stored values and both dimensions fit.
    const int64_t limit = std::numeric_limits<int32_t>::max();
    if (m.nnz() <= limit && m.rows <= limit && m.cols <= limit) {
      std::vector<int32_t> idx(m.indices.begin(), m.indices.end()), ptr(m.indptr.begin(), m.indptr.end());
      Hid a = dataset(g, "indices", H5T_STD_I32LE, H5T_NATIVE_INT32, idx.data(), {idx.size()});
      Hid b = dataset(g, "indptr", H5T_STD_I32LE, H5T_NATIVE_INT32, ptr.data(), {ptr.size()});
    } else {
      Hid a = dataset(g, "indices", H5T_STD_I64LE, H5T_NATIVE_INT64, m.indices.data(), {m.indices.size()});
      Hid b = dataset(g, "indptr", H5T_STD_I64LE, H5T_NATIVE_INT64, m.indptr.data(), {m.indptr.size()});
    }
  }

  void dense(hid_t parent, const std::string& name, const Dense& m) {
    const std::vector<hsize_t> dims = {static_cast<hsize_t>(m.rows), static_cast<hsize_t>(m.cols)};
    Hid d = m.is_f32 ? dataset(parent, name, H5T_IEEE_F32LE, H5T_NATIVE_FLOAT, m.f32.data(), dims)
                     : dataset(parent, name, H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, m.f64.data(), dims);
    mark(d, "array", "0.2.0");
  }

  void column(hid_t g, const Col& c) {
    switch (c.kind) {
      case Col::Kind::Int64: array(g, c.name, H5T_STD_I64LE, H5T_NATIVE_INT64, c.i); break;
      case Col::Kind::Float64: array(g, c.name, H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, c.f); break;
      case Col::Kind::Float32: array(g, c.name, H5T_IEEE_F32LE, H5T_NATIVE_FLOAT, c.f32); break;
      case Col::Kind::Bool: bools(g, c.name, c.b); break;
      case Col::Kind::String:
        for (auto missing : c.na)
          if (missing) usage_error("internal error: string column " + c.name + " has missing values");
        strings(g, c.name, c.s);
        break;
      case Col::Kind::Categorical: {
        Hid cg = group(g, c.name);
        mark(cg, "categorical", "0.2.0");
        attr_bool(cg, "ordered", false);
        strings(cg, "categories", c.categories);
        // pandas' code dtype: the smallest signed integer type whose maximum exceeds the category count.
        const size_t n = c.categories.size();
        if (n < 127) {
          std::vector<int8_t> v(c.codes.begin(), c.codes.end());
          array(cg, "codes", H5T_STD_I8LE, H5T_NATIVE_INT8, v);
        } else if (n < 32767) {
          std::vector<int16_t> v(c.codes.begin(), c.codes.end());
          array(cg, "codes", H5T_STD_I16LE, H5T_NATIVE_INT16, v);
        } else if (n < 2147483647) {
          std::vector<int32_t> v(c.codes.begin(), c.codes.end());
          array(cg, "codes", H5T_STD_I32LE, H5T_NATIVE_INT32, v);
        } else {
          array(cg, "codes", H5T_STD_I64LE, H5T_NATIVE_INT64, c.codes);
        }
        break;
      }
    }
  }

  void frame(hid_t parent, const std::string& name, Frame f) {
    strings_to_categoricals(f);
    Hid g = group(parent, name);
    attr_str(g, "_index", "_index");
    std::vector<std::string> order;
    for (const auto& c : f.cols) order.push_back(c.name);
    attr_strs(g, "column-order", order);
    mark(g, "dataframe", "0.2.0");
    strings(g, "_index", f.index);
    for (const auto& c : f.cols) {
      if (c.size() != f.rows()) usage_error("internal error: column " + c.name + " length");
      column(g, c);
    }
  }

  void uns(hid_t parent, const std::string& name, const Uns& u) {
    switch (u.kind) {
      case Uns::Kind::Dict: {
        Hid g = encoded_group(parent, name, "dict", "0.1.0");
        for (const auto& kv : u.items) uns(g, kv.first, kv.second);
        return;
      }
      case Uns::Kind::String: {
        Hid t = string_type();
        const char* p = u.s.c_str();
        Hid d = dataset(parent, name, t, t, &p, {});
        mark(d, "string", "0.2.0");
        return;
      }
      case Uns::Kind::Int: {
        Hid d = dataset(parent, name, H5T_STD_I64LE, H5T_NATIVE_INT64, &u.i, {});
        mark(d, "numeric-scalar", "0.2.0");
        return;
      }
      case Uns::Kind::Float: {
        Hid d = dataset(parent, name, H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, &u.f, {});
        mark(d, "numeric-scalar", "0.2.0");
        return;
      }
      case Uns::Kind::Bool: {
        Hid t = bool_type();
        int8_t v = u.b ? 1 : 0;
        Hid d = dataset(parent, name, t, t, &v, {});
        mark(d, "numeric-scalar", "0.2.0");
        return;
      }
      case Uns::Kind::StringArray:
        if (u.sa.empty()) {  // an empty list is written as numpy's default empty array (float64)
          std::vector<double> none;
          array(parent, name, H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, none);
          return;
        }
        strings(parent, name, u.sa);
        return;
    }
  }

  void anndata(hid_t parent, const std::string& name, const Ann& a) {
    Hid g = group(parent, name);
    attr_str(g, "encoder", options_.encoder);
    attr_str(g, "encoder-version", options_.encoder_version);
    mark(g, "anndata", "0.1.0");
    csr(g, "X", a.X);
    {
      Hid l = encoded_group(g, "layers", "dict", "0.1.0");
      for (const auto& kv : a.layers) {
        if (kv.second.is_dense) dense(l, kv.first, kv.second.dense);
        else csr(l, kv.first, kv.second.csr);
      }
    }
    frame(g, "obs", a.obs);
    Hid obsm = encoded_group(g, "obsm", "dict", "0.1.0");
    Hid obsp = encoded_group(g, "obsp", "dict", "0.1.0");
    uns(g, "uns", a.uns);
    frame(g, "var", a.var);
    Hid varm = encoded_group(g, "varm", "dict", "0.1.0");
    Hid varp = encoded_group(g, "varp", "dict", "0.1.0");
  }

  void mudata(const std::string& path, Mu& mu) {
    Hid fcpl(H5Pcreate(H5P_FILE_CREATE), H5Pclose);
    H5Pset_obj_track_times(fcpl, false);
    Hid fapl(H5Pcreate(H5P_FILE_ACCESS), H5Pclose);
    H5Pset_fclose_degree(fapl, H5F_CLOSE_STRONG);
    Hid file(check(H5Fcreate(path.c_str(), H5F_ACC_TRUNC, fcpl, fapl), "create " + path), H5Fclose);
    attr_i64(file, "axis", 0);
    attr_str(file, "encoder", options_.encoder);
    attr_str(file, "encoder-version", options_.encoder_version);
    mark(file, "MuData", "0.1.0");
    {
      Hid mod = group(file, "mod");
      std::vector<std::string> order;
      for (const auto& kv : mu.mods) order.push_back(kv.first);
      attr_strs(mod, "mod-order", order);
      for (const auto& kv : mu.mods) anndata(mod, kv.first, kv.second);
    }
    frame(file, "obs", mu.obs);
    {
      Hid obsm = encoded_group(file, "obsm", "dict", "0.1.0");
      Hid obsmap = encoded_group(file, "obsmap", "dict", "0.1.0");
      for (const auto& kv : mu.mods) {
        std::map<std::string, uint32_t> position;
        for (size_t k = 0; k < kv.second.obs.index.size(); ++k)
          position.emplace(kv.second.obs.index[k], static_cast<uint32_t>(k + 1));
        std::vector<uint8_t> member(mu.obs.rows());
        std::vector<uint32_t> map(mu.obs.rows());
        for (size_t k = 0; k < mu.obs.rows(); ++k) {
          const auto it = position.find(mu.obs.index[k]);
          member[k] = it != position.end();
          map[k] = it != position.end() ? it->second : 0;
        }
        bools(obsm, kv.first, member);
        array(obsmap, kv.first, H5T_STD_U32LE, H5T_NATIVE_UINT32, map);
      }
    }
    Hid obsp = encoded_group(file, "obsp", "dict", "0.1.0");
    uns(file, "uns", mu.uns);
    frame(file, "var", mu.var);
    {
      Hid varm = encoded_group(file, "varm", "dict", "0.1.0");
      Hid varmap = encoded_group(file, "varmap", "dict", "0.1.0");
      size_t offset = 0;
      for (const auto& kv : mu.mods) {
        const size_t n = kv.second.var.rows();
        std::vector<uint8_t> member(mu.var.rows(), 0);
        std::vector<uint32_t> map(mu.var.rows(), 0);
        for (size_t k = 0; k < n; ++k) {
          member[offset + k] = 1;
          map[offset + k] = static_cast<uint32_t>(k + 1);
        }
        offset += n;
        bools(varm, kv.first, member);
        array(varmap, kv.first, H5T_STD_U32LE, H5T_NATIVE_UINT32, map);
      }
    }
    Hid varp = encoded_group(file, "varp", "dict", "0.1.0");
  }

 private:
  WriteOptions options_;
  Hid gcpl_;
};

}  // namespace

void write_h5mu(const std::string& path, Mu& mu, const WriteOptions& options) {
  Writer writer(options);
  writer.mudata(path, mu);
}

}  // namespace pkg
}  // namespace mrun
