// The MuData build of scripts/build_multiome_mudata.py (main, read_mex_as_anndata, build_var,
// merge_feature_ref, reindex_anndata_obs, add_feature_library_metrics, add_protein_clr_layer,
// attach_celltag_qvalues, add_metrics_and_calls, attach_obs_table, summarize_modality_overlap),
// for the options the profiles use.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <regex>
#include <set>
#include <unordered_map>
#include <unordered_set>

#include "mrun/package.hpp"
#include "mrun/pkg_io.hpp"
#include "mrun/pkg_model.hpp"
#include "mrun/util.hpp"

namespace mrun {

using namespace pkg;

namespace {

const char* const kFeatureLibraryModalities[] = {"protein", "guide", "hash", "state", "celltag"};

void ensure_unique(const std::vector<std::string>& values, const std::string& label) {
  std::unordered_set<std::string> seen;
  std::vector<std::string> dupes;
  for (const auto& v : values) {
    if (!seen.insert(v).second) {
      dupes.push_back(v);
      if (dupes.size() >= 5) break;
    }
  }
  if (!dupes.empty()) usage_error("Duplicate " + label + " after normalization: " + join(dupes, ", "));
}

// build_var
Frame build_var(const std::vector<std::vector<std::string>>& features, const std::string& modality) {
  Frame var;
  std::vector<std::string> ids, names, types;
  for (const auto& row : features) {
    ids.push_back(row[0]);
    names.push_back(row.size() > 1 ? row[1] : row[0]);
    types.push_back(row.size() > 2 ? row[2] : modality);
  }
  ensure_unique(ids, modality + " feature ids");
  var.index = ids;
  var.set(Col::string("feature_ids", ids));
  if (modality == "rna") var.set(Col::string("gene_symbols", names));
  else if (modality == "atac") var.set(Col::string("peak_ids", names));
  else var.set(Col::string("feature_names", names));
  var.set(Col::string("feature_types", types));
  static const std::regex peak("^(.+):([0-9]+)-([0-9]+)$");
  std::vector<std::string> chroms;
  std::vector<int64_t> starts, ends;
  bool have_any = false;
  auto python_int = [](const std::string& s, int64_t* out) {
    // int(): surrounding whitespace allowed, optional sign, digits (underscores are ignored here).
    const std::string t = trim(s);
    size_t k = (!t.empty() && (t[0] == '+' || t[0] == '-')) ? 1 : 0;
    if (k == t.size()) return false;
    for (size_t j = k; j < t.size(); ++j)
      if (!std::isdigit(static_cast<unsigned char>(t[j]))) return false;
    *out = std::stoll(t);
    return true;
  };
  for (const auto& row : features) {
    std::string chrom;
    int64_t start = -1, end = -1;
    if (row.size() >= 6) {
      chrom = row[3];
      int64_t s = 0, e = 0;
      if (python_int(row[4], &s) && python_int(row[5], &e)) {
        start = s;
        end = e;
        have_any = true;
      }
    } else if (modality == "atac") {
      std::smatch m;
      if (std::regex_match(row[0], m, peak)) {
        chrom = m[1];
        start = std::stoll(m[2]);
        end = std::stoll(m[3]);
        have_any = true;
      }
    }
    chroms.push_back(chrom);
    starts.push_back(start);
    ends.push_back(end);
  }
  if (modality == "atac" || have_any) {
    var.set(Col::string("chrom", chroms));
    var.set(Col::int64("chromStart", starts));
    var.set(Col::int64("chromEnd", ends));
  }
  return var;
}

std::string normalize_ref_column(const std::string& name) {
  const std::string l = lower(trim(name));
  std::string out;
  bool run = false;
  for (char c : l) {
    if ((c >= 'a' && c <= 'z') || (c >= '0' && c <= '9')) {
      out.push_back(c);
      run = false;
    } else if (!run) {
      out.push_back('_');
      run = true;
    }
  }
  const size_t first = out.find_first_not_of('_');
  if (first == std::string::npos) return "";
  const size_t last = out.find_last_not_of('_');
  return out.substr(first, last - first + 1);
}

// Python str() of a table value, for astype(str) on the id/name columns.
std::string python_str(const Col& c, size_t r) {
  switch (c.kind) {
    case Col::Kind::String: return c.na[r] ? "nan" : c.s[r];
    case Col::Kind::Int64: return std::to_string(c.i[r]);
    case Col::Kind::Bool: return c.b[r] ? "True" : "False";
    default: break;
  }
  usage_error("a feature reference id or name column is numeric; not supported");
}

// load_feature_ref + merge_feature_ref
void merge_feature_ref(Frame& var, const std::string& path) {
  Table ref = read_table_auto(path);
  for (size_t k = 0; k < ref.cols.size(); ++k) {
    ref.cols[k].name = normalize_ref_column(ref.cols[k].name);
    ref.header[k] = ref.cols[k].name;
  }
  auto rename_first = [&ref](const std::string& target, const std::vector<std::string>& candidates) {
    if (ref.find(target)) return;
    for (const auto& c : candidates)
      for (auto& col : ref.cols)
        if (col.name == c) {
          col.name = target;
          return;
        }
  };
  rename_first("id", {"feature_id", "feature_ids", "gene_id"});
  rename_first("name", {"feature_name", "feature_names", "target_name"});
  std::string local, key;
  if (ref.find("id") && var.find("feature_ids")) {
    local = "feature_ids";
    key = "id";
  } else if (ref.find("name") && var.find("feature_names")) {
    local = "feature_names";
    key = "name";
  } else {
    return;
  }
  const Col& key_col = *ref.find(key);
  std::unordered_map<std::string, size_t> first_row;  // drop_duplicates(keep="first")
  for (size_t r = 0; r < ref.rows; ++r) first_row.emplace(python_str(key_col, r), r);
  const Col& local_col = *var.find(local);
  std::vector<long> mapped(var.rows(), -1);
  for (size_t r = 0; r < var.rows(); ++r) {
    const auto it = first_row.find(local_col.s[r]);
    if (it != first_row.end()) mapped[r] = static_cast<long>(it->second);
  }
  for (const auto& c : ref.cols) {
    if (c.name == "read" || c.name == "pattern" || c.name == "id" || c.name == "name") continue;
    if (var.find(c.name)) continue;
    Col out;
    out.name = c.name;
    out.kind = c.kind;
    const size_t n = var.rows();
    switch (c.kind) {
      case Col::Kind::String:
        out.s.assign(n, "");
        out.na.assign(n, 0);  // fillna("")
        for (size_t r = 0; r < n; ++r)
          if (mapped[r] >= 0 && !c.na[static_cast<size_t>(mapped[r])]) out.s[r] = c.s[static_cast<size_t>(mapped[r])];
        break;
      case Col::Kind::Int64:
      case Col::Kind::Float64:
      case Col::Kind::Bool: {
        // After reindex, a row without a reference entry is NaN; fillna("") then gives "" there.
        // All missing: a column of "" (an all-empty reference column reads as float64 NaN).
        // None missing: the column keeps its type. Some missing: a mixed column, not supported.
        size_t n_missing = 0;
        for (size_t r = 0; r < n; ++r) {
          const bool absent = mapped[r] < 0 ||
                              (c.kind == Col::Kind::Float64 && std::isnan(c.f[static_cast<size_t>(mapped[r])]));
          n_missing += absent;
        }
        if (n_missing == n) {
          out = Col::string(c.name, std::vector<std::string>(n, ""));
          break;
        }
        if (n_missing > 0)
          usage_error("feature reference " + path + ": numeric column " + c.name +
                      " is missing for some features; mixed text/number columns are not supported");
        for (size_t r = 0; r < n; ++r) {
          const size_t m = static_cast<size_t>(mapped[r]);
          if (c.kind == Col::Kind::Int64) out.i.push_back(c.i[m]);
          else if (c.kind == Col::Kind::Float64) out.f.push_back(c.f[m]);
          else out.b.push_back(c.b[m]);
        }
        break;
      }
      default:
        usage_error("internal error: feature reference column type");
    }
    var.set(out);
  }
  if (!var.find("tag_sequence"))
    for (const char* candidate : {"sequence", "barcode", "adt_sequence"})
      if (const Col* c = var.find(candidate)) {
        Col copy = *c;
        copy.name = "tag_sequence";
        var.set(copy);
        break;
      }
}

Ann anndata_from_mex(const Mex& mex, const std::string& modality, const std::string& source_dir) {
  ensure_unique(mex.barcodes, modality + " barcodes");
  Ann a;
  a.obs.index = mex.barcodes;
  a.obs.set(Col::string("barcode_raw", mex.barcodes));
  a.obs.set(Col::string("barcode_canonical", mex.barcodes));
  a.var = build_var(mex.features, modality);
  a.X = mex.X;
  Layer counts;
  counts.csr = mex.X;
  a.layers.emplace_back("counts", counts);
  a.uns.set(modality + "_mex_source", Uns::str(source_dir));
  return a;
}

Csr take_rows(const Csr& m, const std::vector<long>& rows) {
  Csr out;
  out.rows = static_cast<int64_t>(rows.size());
  out.cols = m.cols;
  out.floating = m.floating;
  out.indptr.push_back(0);
  for (long r : rows) {
    if (r >= 0) {
      const auto b = m.indptr[static_cast<size_t>(r)], e = m.indptr[static_cast<size_t>(r) + 1];
      out.indices.insert(out.indices.end(), m.indices.begin() + b, m.indices.begin() + e);
      if (m.floating) out.vf.insert(out.vf.end(), m.vf.begin() + b, m.vf.begin() + e);
      else out.vi.insert(out.vi.end(), m.vi.begin() + b, m.vi.begin() + e);
    }
    out.indptr.push_back(static_cast<int64_t>(out.indices.size()));
  }
  return out;
}

std::vector<long> indexer(const std::vector<std::string>& index, const std::vector<std::string>& target) {
  std::unordered_map<std::string, long> position;
  for (size_t k = 0; k < index.size(); ++k) position.emplace(index[k], static_cast<long>(k));
  std::vector<long> out(target.size(), -1);
  for (size_t k = 0; k < target.size(); ++k) {
    const auto it = position.find(target[k]);
    if (it != position.end()) out[k] = it->second;
  }
  return out;
}

Col take_col(const Col& c, const std::vector<long>& rows) {
  Col out;
  out.name = c.name;
  out.kind = c.kind;
  for (long r : rows) {
    if (r < 0) usage_error("internal error: take_col with missing rows");
    const size_t k = static_cast<size_t>(r);
    switch (c.kind) {
      case Col::Kind::Int64: out.i.push_back(c.i[k]); break;
      case Col::Kind::Float64: out.f.push_back(c.f[k]); break;
      case Col::Kind::Float32: out.f32.push_back(c.f32[k]); break;
      case Col::Kind::Bool: out.b.push_back(c.b[k]); break;
      case Col::Kind::String:
        out.s.push_back(c.s[k]);
        out.na.push_back(c.na[k]);
        break;
      case Col::Kind::Categorical: out.codes.push_back(c.codes[k]); break;
    }
  }
  out.categories = c.categories;
  return out;
}

// adata[common, :].copy(): every common barcode is present.
Ann subset_obs(const Ann& a, const std::vector<std::string>& target) {
  const auto rows = indexer(a.obs.index, target);
  Ann out;
  out.obs.index = target;
  for (const auto& c : a.obs.cols) out.obs.set(take_col(c, rows));
  out.var = a.var;
  out.X = take_rows(a.X, rows);
  for (const auto& kv : a.layers) {
    Layer l;
    l.csr = take_rows(kv.second.csr, rows);
    out.layers.emplace_back(kv.first, l);
  }
  out.uns = a.uns;
  return out;
}

// reindex_anndata_obs: rows of absent barcodes are empty; barcode columns name the target.
Ann reindex_obs(const Ann& a, const std::vector<std::string>& target, const std::string& modality) {
  const auto rows = indexer(a.obs.index, target);
  Ann out;
  out.obs.index = target;
  for (const auto& c : a.obs.cols) {
    if (c.name != "barcode_raw" && c.name != "barcode_canonical")
      usage_error("internal error: reindex of obs column " + c.name + " is not implemented");
    out.obs.set(Col::string(c.name, target));
  }
  out.obs.set(Col::string("barcode_raw", target));
  out.obs.set(Col::string("barcode_canonical", target));
  std::vector<uint8_t> present(rows.size());
  for (size_t k = 0; k < rows.size(); ++k) present[k] = rows[k] >= 0;
  out.obs.set(Col::boolean(modality + "_barcode_present", present));
  out.var = a.var;
  out.X = take_rows(a.X, rows);
  for (const auto& kv : a.layers) {
    Layer l;
    l.csr = take_rows(kv.second.csr, rows);
    out.layers.emplace_back(kv.first, l);
  }
  out.uns = a.uns;
  return out;
}

const Csr& counts_of(const Ann& a) {
  for (const auto& kv : a.layers)
    if (kv.first == "counts" && !kv.second.is_dense) return kv.second.csr;
  return a.X;
}

void add_feature_library_metrics(Ann& a, const std::string& modality) {
  const Csr& m = counts_of(a);
  const size_t n = static_cast<size_t>(m.rows);
  std::vector<int64_t> umis(n, 0), detected(n, 0), max_count(n, 0);
  for (size_t r = 0; r < n; ++r) {
    int64_t best = 0;
    bool any = false;
    for (auto k = m.indptr[r]; k < m.indptr[r + 1]; ++k) {
      const int64_t v = m.vi[static_cast<size_t>(k)];
      umis[r] += v;
      detected[r] += v > 0;
      best = any ? std::max(best, v) : v;
      any = true;
    }
    // scipy's row max includes the implicit zeros of a row with empty columns.
    const int64_t stored = m.indptr[r + 1] - m.indptr[r];
    if (!any || stored < m.cols) best = std::max<int64_t>(best, 0);
    max_count[r] = best;
  }
  a.obs.set(Col::int64(modality + "_umis", umis));
  a.obs.set(Col::int64(modality + "_features_detected", detected));
  if (!a.obs.find(modality + "_barcode_present")) {
    std::vector<uint8_t> present(n);
    for (size_t r = 0; r < n; ++r) present[r] = umis[r] > 0;
    a.obs.set(Col::boolean(modality + "_barcode_present", present));
  }
  std::vector<uint8_t> call(n);
  for (size_t r = 0; r < n; ++r) call[r] = umis[r] > 0;
  a.obs.set(Col::boolean(modality + "_module_call", call));
  std::vector<double> top(n, 0.0);
  if (m.cols > 0 && n > 0)
    for (size_t r = 0; r < n; ++r)
      top[r] = static_cast<double>(max_count[r]) / std::max(static_cast<double>(umis[r]), 1.0);
  a.obs.set(Col::float64(modality + "_top_feature_fraction", top));
}

// numpy's pairwise float32 summation (FLOAT_pairwise_sum, blocks of 128, 8 accumulators).
float pairwise_sum(const float* a, size_t n) {
  if (n < 8) {
    float res = 0.f;
    for (size_t k = 0; k < n; ++k) res += a[k];
    return res;
  }
  if (n <= 128) {
    float r[8];
    for (int k = 0; k < 8; ++k) r[k] = a[k];
    size_t k = 8;
    for (; k < n - (n % 8); k += 8)
      for (int j = 0; j < 8; ++j) r[j] += a[k + static_cast<size_t>(j)];
    float res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
    for (; k < n; ++k) res += a[k];
    return res;
  }
  size_t n2 = n / 2;
  n2 -= n2 % 8;
  return pairwise_sum(a, n2) + pairwise_sum(a + n2, n - n2);
}

// add_protein_clr_layer: log1p of the float32 counts minus each row's float32 mean.
void add_protein_clr(Ann& a) {
  if (a.var.rows() == 0) {
    Layer l;
    l.csr = a.X;
    a.layers.emplace_back("clr", l);
    return;
  }
  const Csr& m = counts_of(a);
  Layer l;
  l.is_dense = true;
  l.dense.rows = m.rows;
  l.dense.cols = m.cols;
  l.dense.is_f32 = true;
  std::vector<float>& d = l.dense.f32;
  d.assign(static_cast<size_t>(m.rows * m.cols), 0.f);
  const float zero = std::log1p(0.f);
  for (auto& x : d) x = zero;
  for (int64_t r = 0; r < m.rows; ++r)
    for (auto k = m.indptr[static_cast<size_t>(r)]; k < m.indptr[static_cast<size_t>(r) + 1]; ++k)
      d[static_cast<size_t>(r * m.cols + m.indices[static_cast<size_t>(k)])] =
          log1pf(static_cast<float>(m.vi[static_cast<size_t>(k)]));
  const size_t cols = static_cast<size_t>(m.cols);
  for (int64_t r = 0; r < m.rows; ++r) {
    float* row = d.data() + static_cast<size_t>(r) * cols;
    const float mean = pairwise_sum(row, cols) / static_cast<float>(cols);
    for (size_t j = 0; j < cols; ++j) row[j] -= mean;
  }
  a.layers.emplace_back("clr", l);
}

void attach_celltag_qvalues(Ann& a, const std::string& dir, bool strip_suffix) {
  const std::string prefix = dir + "/feature_qvalues";
  const auto barcodes = read_barcodes(prefix + "_barcodes.tsv", strip_suffix);
  std::vector<std::string> features;
  {
    TextReader reader(prefix + "_features.tsv");
    std::string line;
    while (reader.next(line)) {
      if (!line.empty() && line.back() == '\r') line.pop_back();
      if (line.empty()) continue;
      features.push_back(line.substr(0, line.find('\t')));
    }
  }
  ensure_unique(barcodes, "CellTag qvalue barcodes");
  ensure_unique(features, "CellTag qvalue features");
  if (std::set<std::string>(features.begin(), features.end()) !=
      std::set<std::string>(a.var.index.begin(), a.var.index.end()))
    usage_error("CellTag qvalue features must match CellTag count features");
  const Triplets t = read_matrix_market_real(prefix + ".mtx");
  if (t.rows != static_cast<int64_t>(barcodes.size()) || t.cols != static_cast<int64_t>(features.size()))
    usage_error("CellTag qvalue matrix dimensions do not match axes");
  std::set<std::pair<int64_t, int64_t>> seen;
  for (size_t k = 0; k < t.v.size(); ++k) {
    if (!std::isfinite(t.v[k]) || t.v[k] < 0 || t.v[k] > 1) usage_error("Invalid CellTag qvalues");
    if (!seen.insert({t.r[k], t.c[k]}).second) usage_error("Duplicate CellTag qvalue matrix coordinates");
  }
  const auto row_idx = indexer(a.obs.index, barcodes);
  const auto col_idx = indexer(a.var.index, features);
  const size_t n = a.obs.rows(), p = a.var.rows();
  Layer l;
  l.is_dense = true;
  l.dense.rows = static_cast<int64_t>(n);
  l.dense.cols = static_cast<int64_t>(p);
  l.dense.is_f32 = false;
  l.dense.f64.assign(n * p, 1.0);
  for (size_t k = 0; k < t.v.size(); ++k) {
    const long r = row_idx[static_cast<size_t>(t.r[k])];
    if (r < 0) continue;
    l.dense.f64[static_cast<size_t>(r) * p + static_cast<size_t>(col_idx[static_cast<size_t>(t.c[k])])] = t.v[k];
  }
  std::vector<double> minimum(n, 1.0);
  if (p > 0)
    for (size_t r = 0; r < n; ++r) minimum[r] = *std::min_element(l.dense.f64.begin() + r * p,
                                                                    l.dense.f64.begin() + (r + 1) * p);
  a.layers.emplace_back("qvalue", l);
  a.obs.set(Col::float64("celltag_min_qvalue", minimum));
  Uns fdr = Uns::dict();
  fdr.set("source", Uns::str(dir));
  fdr.set("missing_qvalue", Uns::number(1.0));
  fdr.set("filter_recipe", Uns::str("celltag.layers['qvalue'] <= fdr; also apply caller min_umi"));
  a.uns.set("ambient_fdr", fdr);
}

// pandas reindex of a table column to target rows (-1 = missing): int64/bool gain NaN only when
// a row is missing (int64 -> float64; bool -> object, not supported), strings keep a missing mask.
Col reindex_col(const Col& c, const std::vector<long>& rows) {
  bool missing = false;
  for (long r : rows) missing = missing || r < 0;
  Col out;
  out.name = c.name;
  const size_t n = rows.size();
  switch (c.kind) {
    case Col::Kind::Int64:
      if (!missing) {
        out = take_col(c, rows);
      } else {
        out.kind = Col::Kind::Float64;
        for (long r : rows) out.f.push_back(r < 0 ? std::nan("") : static_cast<double>(c.i[static_cast<size_t>(r)]));
      }
      break;
    case Col::Kind::Float64:
      out.kind = Col::Kind::Float64;
      for (long r : rows) out.f.push_back(r < 0 ? std::nan("") : c.f[static_cast<size_t>(r)]);
      break;
    case Col::Kind::Bool:
      if (missing) usage_error("table column " + c.name + ": booleans with missing rows are not supported");
      out = take_col(c, rows);
      break;
    case Col::Kind::String:
      out.kind = Col::Kind::String;
      out.s.assign(n, "");
      out.na.assign(n, 1);
      for (size_t k = 0; k < n; ++k)
        if (rows[k] >= 0) {
          out.s[k] = c.s[static_cast<size_t>(rows[k])];
          out.na[k] = c.na[static_cast<size_t>(rows[k])];
        }
      break;
    default:
      usage_error("internal error: reindex of column " + c.name);
  }
  return out;
}

bool normalize_bool(const Col& c, size_t r) {
  switch (c.kind) {
    case Col::Kind::Bool: return c.b[r] != 0;
    case Col::Kind::Int64: {
      const int64_t v = c.i[r];
      return v == 1;
    }
    case Col::Kind::Float64: return c.f[r] == 1.0;
    case Col::Kind::String: {
      if (c.na[r]) return false;
      const std::string t = lower(trim(c.s[r]));
      return t == "1" || t == "true" || t == "t" || t == "yes" || t == "y";
    }
    default: return false;
  }
}

// pd.to_numeric(errors="coerce").fillna(0) >= threshold
std::vector<uint8_t> numeric_at_least(const Col& c, double threshold) {
  std::vector<uint8_t> out(c.size(), 0);
  for (size_t r = 0; r < c.size(); ++r) {
    double v = 0;
    switch (c.kind) {
      case Col::Kind::Int64: v = static_cast<double>(c.i[r]); break;
      case Col::Kind::Float64: v = std::isnan(c.f[r]) ? 0.0 : c.f[r]; break;
      case Col::Kind::Bool: v = c.b[r]; break;
      case Col::Kind::String: {
        char* end = nullptr;
        v = c.na[r] ? 0.0 : std::strtod(c.s[r].c_str(), &end);
        if (c.na[r] || end == c.s[r].c_str() || *end != '\0') v = 0.0;
        break;
      }
      default: break;
    }
    out[r] = v >= threshold;
  }
  return out;
}

Frame add_metrics_and_calls(Ann& rna, Ann& atac, const BuildArgs& args, const std::vector<std::string>& common) {
  Frame obs;
  obs.index = common;
  obs.set(Col::string("barcode_raw", common));
  obs.set(Col::string("barcode_canonical", common));
  if (!args.per_barcode_metrics.empty()) {
    Table metrics = read_table_auto(args.per_barcode_metrics);
    const int bc = metrics.column("barcode");
    if (bc < 0) usage_error("Missing metrics barcode column 'barcode' in " + args.per_barcode_metrics);
    std::vector<std::string> barcodes;
    const Col& bcol = metrics.cols[static_cast<size_t>(bc)];
    for (size_t r = 0; r < metrics.rows; ++r) {
      if (bcol.kind != Col::Kind::String || bcol.na[r]) usage_error("metrics barcode column must be text");
      barcodes.push_back(normalize_barcode(bcol.s[r], args.strip_suffix));
    }
    std::unordered_map<std::string, long> first;
    for (size_t r = 0; r < barcodes.size(); ++r) first.emplace(barcodes[r], static_cast<long>(r));
    std::vector<long> rows(common.size(), -1);
    for (size_t k = 0; k < common.size(); ++k) {
      const auto it = first.find(common[k]);
      if (it != first.end()) rows[k] = it->second;
    }
    std::vector<Col> columns;
    for (size_t k = 0; k < metrics.cols.size(); ++k)
      if (static_cast<int>(k) != bc) columns.push_back(reindex_col(metrics.cols[k], rows));
    bool has_fraction = false, has_region = false, has_fragments = false;
    for (const auto& c : columns) {
      has_fraction = has_fraction || c.name == "atac_peak_fraction";
      has_region = has_region || c.name == "atac_peak_region_fragments";
      has_fragments = has_fragments || c.name == "atac_fragments";
    }
    if (!has_fraction && has_region && has_fragments)
      usage_error("metrics without atac_peak_fraction are not supported by the native packager");
    for (auto& c : columns) {
      if (c.kind == Col::Kind::String)
        usage_error("metrics column " + c.name + " is text; the profiles' metrics tables are numeric");
      obs.set(c);
    }
  }
  std::unordered_set<std::string> filtered;
  if (!args.filtered_barcodes.empty()) {
    const auto list = read_barcodes(args.filtered_barcodes, args.strip_suffix);
    filtered.insert(list.begin(), list.end());
  }
  std::vector<uint8_t> is_cell(common.size(), 0);
  for (size_t k = 0; k < common.size(); ++k) is_cell[k] = filtered.count(common[k]) > 0;
  if (args.filtered_barcodes.empty()) usage_error("the native packager needs the final cells (filtered barcodes)");
  obs.set(Col::boolean("is_cell", is_cell));
  obs.set(Col::constant_string("cell_call_source", args.cell_call_source, common.size()));
  obs.set(Col::constant_string("call_provenance", args.cell_call_source, common.size()));
  if (!obs.find("arc_is_cell")) obs.set(Col::boolean("arc_is_cell", std::vector<uint8_t>(common.size(), 0)));
  if (!obs.find("gex_module_call")) {
    if (const Col* umis = obs.find("gex_umis_count")) obs.set(Col::boolean("gex_module_call", numeric_at_least(*umis, 1e-300)));
    else obs.set(Col::boolean("gex_module_call", is_cell));
  }
  if (!obs.find("atac_module_call")) {
    if (const Col* cutsites = obs.find("atac_peak_region_cutsites"))
      obs.set(Col::boolean("atac_module_call", numeric_at_least(*cutsites, 1.0)));
    else if (const Col* fragments = obs.find("atac_fragments"))
      obs.set(Col::boolean("atac_module_call", numeric_at_least(*fragments, 1e-300)));
    else obs.set(Col::boolean("atac_module_call", std::vector<uint8_t>(common.size(), 0)));
  }
  if (!obs.find("atac_low_targeting"))
    obs.set(Col::boolean("atac_low_targeting", std::vector<uint8_t>(common.size(), 0)));
  if (!obs.find("effective_atac_module_call")) {
    const Col& call = *obs.find("atac_module_call");
    const Col& low = *obs.find("atac_low_targeting");
    std::vector<uint8_t> v(common.size());
    for (size_t k = 0; k < common.size(); ++k) v[k] = normalize_bool(call, k) && !normalize_bool(low, k);
    obs.set(Col::boolean("effective_atac_module_call", v));
  }
  if (!obs.find("gex_rescue_eligible")) {
    const Col& atac_call = *obs.find("effective_atac_module_call");
    const Col& gex_call = *obs.find("gex_module_call");
    std::vector<uint8_t> v(common.size());
    for (size_t k = 0; k < common.size(); ++k) v[k] = normalize_bool(atac_call, k) && !normalize_bool(gex_call, k);
    obs.set(Col::boolean("gex_rescue_eligible", v));
  }
  static const char* const rna_columns[] = {"barcode_raw",     "barcode_canonical",   "is_cell",
                                            "cell_call_source", "call_provenance",     "gex_module_call",
                                            "gex_rescue_eligible", "arc_is_cell",      "gex_umis_count",
                                            "gex_genes_count", "gex_exonic_umis",      "gex_intronic_umis"};
  static const char* const atac_columns[] = {
      "barcode_raw",          "barcode_canonical",          "is_cell",
      "cell_call_source",     "call_provenance",            "atac_fragments",
      "atac_TSS_fragments",   "atac_peak_region_fragments", "atac_peak_region_cutsites",
      "atac_peak_fraction",   "atac_module_call",           "effective_atac_module_call",
      "gex_rescue_eligible",  "atac_low_targeting",         "arc_is_cell"};
  for (const char* c : rna_columns)
    if (const Col* col = obs.find(c)) rna.obs.set(*col);
  for (const char* c : atac_columns)
    if (const Col* col = obs.find(c)) atac.obs.set(*col);
  return obs;
}

// attach_obs_table
void attach_obs_table(Frame& obs, const std::string& path, bool strip_suffix) {
  Table t = read_table_auto(path);
  const int bc = t.column("barcode");
  if (bc < 0) usage_error("Obs table " + path + " requires barcode");
  const Col& bcol = t.cols[static_cast<size_t>(bc)];
  std::vector<std::string> barcodes;
  for (size_t r = 0; r < t.rows; ++r) {
    if (bcol.kind != Col::Kind::String || bcol.na[r]) usage_error("Missing barcode in " + path);
    barcodes.push_back(normalize_barcode(bcol.s[r], strip_suffix));
  }
  ensure_unique(barcodes, "obs table " + path);
  const auto rows = indexer(barcodes, obs.index);
  for (size_t k = 0; k < t.cols.size(); ++k) {
    if (static_cast<int>(k) == bc) continue;
    Col c = reindex_col(t.cols[k], rows);
    if (obs.find(c.name)) usage_error("obs table " + path + " repeats column " + c.name + "; not supported");
    if (c.kind == Col::Kind::String) std::fill(c.na.begin(), c.na.end(), 0);  // fillna("") (text already "")
    obs.set(c);
  }
}

std::string resolved(const std::string& path) {
  if (path.empty()) return "";
  return path_exists(path) ? canonical_path(path) : absolute_path(path);
}

}  // namespace

std::vector<std::string> build_mudata(const BuildArgs& args) {
  const bool strip = args.strip_suffix;
  // ATAC and RNA.
  const std::string atac_dir = resolved(args.atac_mex_dir);
  Ann atac = anndata_from_mex(read_mex(atac_dir, strip), "atac", atac_dir);
  Ann rna;
  if (!args.rna_mex_dir.empty()) {
    const std::string dir = resolved(args.rna_mex_dir);
    rna = anndata_from_mex(read_mex(dir, strip), "rna", dir);
  } else {
    rna = anndata_from_mex(select_feature_type(args.combined_mex_dir, args.rna_feature_type, strip), "rna",
                           args.rna_recorded_dir);
  }
  // The cell universe.
  std::vector<std::string> common;
  if (args.cell_join_filtered) {
    common = read_barcodes(args.filtered_barcodes, strip);
    ensure_unique(common, "finalized cell universe");
    std::unordered_set<std::string> in_rna(rna.obs.index.begin(), rna.obs.index.end());
    for (const auto& b : common)
      if (!in_rna.count(b)) usage_error("Finalized cells must all be present in RNA");
  } else {
    usage_error("the native packager uses the filtered cell join");
  }
  if (args.subset_to_filtered) {
    const auto list = read_barcodes(args.filtered_barcodes, strip);
    std::unordered_set<std::string> keep(list.begin(), list.end());
    std::vector<std::string> kept;
    for (const auto& b : common)
      if (keep.count(b)) kept.push_back(b);
    common = kept;
  }
  if (common.empty()) usage_error("RNA and ATAC modalities have no overlapping barcodes");
  rna = subset_obs(rna, common);
  atac = reindex_obs(atac, common, "atac");
  Frame obs = add_metrics_and_calls(rna, atac, args, common);

  Mu mu;
  mu.mods.emplace_back("rna", rna);
  mu.mods.emplace_back("atac", atac);
  std::map<std::string, Uns> qc;
  std::vector<std::string> qc_order;
  std::map<std::string, size_t> source_barcodes;
  for (const char* modality : kFeatureLibraryModalities) {
    const BuildArgs::Library* lib = nullptr;
    for (const auto& l : args.libraries)
      if (l.modality == modality) lib = &l;
    if (!lib) continue;
    Mex mex = select_feature_type(args.combined_mex_dir, lib->feature_type, strip);
    Ann a = anndata_from_mex(mex, modality, lib->recorded_dir);
    if (!lib->feature_ref.empty()) merge_feature_ref(a.var, lib->feature_ref);
    const std::string ref = resolved(lib->feature_ref);
    a.uns.set(std::string(modality) + "_feature_ref", Uns::str(ref));
    a.uns.set(std::string(modality) + "_source", Uns::str(lib->source));
    a.uns.set(std::string(modality) + "_mex_dir", Uns::str(lib->recorded_dir));
    const size_t n_source = a.obs.rows();
    a = reindex_obs(a, common, modality);
    add_feature_library_metrics(a, modality);
    const bool protein = std::string(modality) == "protein";
    if (protein && args.protein_clr) add_protein_clr(a);
    if (std::string(modality) == "celltag" && !args.celltag_ambient_fdr_dir.empty())
      attach_celltag_qvalues(a, resolved(args.celltag_ambient_fdr_dir), strip);
    Uns q = Uns::dict();
    const Col& present = *a.obs.find(std::string(modality) + "_barcode_present");
    const Col& call = *a.obs.find(std::string(modality) + "_module_call");
    int64_t n_present = 0, n_call = 0;
    for (auto v : present.b) n_present += v;
    for (auto v : call.b) n_call += v;
    q.set(std::string(modality) + "_mex_dir", Uns::str(lib->recorded_dir));
    q.set(std::string(modality) + "_feature_ref", Uns::str(ref));
    q.set(std::string(modality) + "_source", Uns::str(lib->source));
    q.set("n_source_barcodes", Uns::integer(static_cast<int64_t>(n_source)));
    q.set("n_source_features", Uns::integer(static_cast<int64_t>(a.var.rows())));
    q.set("n_joined_cells", Uns::integer(static_cast<int64_t>(common.size())));
    q.set("n_barcodes_present_on_joined_cells", Uns::integer(n_present));
    q.set("n_module_call_cells", Uns::integer(n_call));
    q.set("barcode_overlap_fraction",
          Uns::number(static_cast<double>(n_present) / static_cast<double>(std::max<size_t>(common.size(), 1))));
    q.set("module_call_rule", Uns::str(std::string(modality) + "_umis > 0"));
    if (protein) q.set("normalization", Uns::str(args.protein_clr ? "clr" : "none"));
    qc_order.push_back(std::string(modality) + "_qc");
    qc[qc_order.back()] = q;
    mu.mods.emplace_back(modality, a);
  }
  for (const auto& table : args.obs_tables) attach_obs_table(obs, resolved(table), strip);
  if (!args.celltag_ambient_fdr_dir.empty()) {
    bool has = false;
    for (const auto& kv : mu.mods) has = has || kv.first == "celltag";
    if (!has) usage_error("--celltag-ambient-fdr-dir requires --celltag-mex-dir");
  }
  mudata_update(mu);
  for (const auto& c : obs.cols) mu.obs.set(c);

  // summarize_modality_overlap
  auto find_mod = [&mu](const std::string& name) -> const Ann* {
    for (const auto& kv : mu.mods)
      if (kv.first == name) return &kv.second;
    return nullptr;
  };
  const size_t n = common.size();
  Uns meta = Uns::dict();
  meta.set("builder", Uns::str(args.builder));
  meta.set("rna_input", Uns::str(args.rna_mex_dir.empty() ? args.rna_recorded_dir : resolved(args.rna_mex_dir)));
  meta.set("atac_mex_dir", Uns::str(atac_dir));
  meta.set("per_barcode_metrics", Uns::str(resolved(args.per_barcode_metrics)));
  auto source_of = [&args](const std::string& modality) {
    for (const auto& l : args.libraries)
      if (l.modality == modality) return l.source;
    return std::string();
  };
  meta.set("rna_source", Uns::str(""));
  meta.set("atac_source", Uns::str(""));
  meta.set("protein_source", Uns::str(source_of("protein")));
  meta.set("guide_source", Uns::str(source_of("guide")));
  meta.set("hash_source", Uns::str(source_of("hash")));
  meta.set("state_source", Uns::str(source_of("state")));
  meta.set("celltag_source", Uns::str(source_of("celltag")));
  std::vector<std::string> tables;
  for (const auto& t : args.obs_tables) tables.push_back(resolved(t));
  meta.set("obs_tables", Uns::strings(tables));
  meta.set("celltag_n_vars", Uns::integer(find_mod("celltag") ? static_cast<int64_t>(find_mod("celltag")->var.rows()) : 0));
  meta.set("hash_demux_assignments", Uns::str(""));
  meta.set("subset_to_filtered_barcodes", Uns::boolean(args.subset_to_filtered));
  meta.set("cell_join", Uns::str(args.cell_join_filtered ? "filtered" : "intersection"));
  meta.set("fragments_source", Uns::str(""));
  meta.set("peaks_source", Uns::str(""));
  meta.set("evidence_source", Uns::str(""));
  meta.set("cell_call_source", Uns::str(args.cell_call_source));
  meta.set("y_removal_enabled", Uns::str("unknown"));
  meta.set("n_obs", Uns::integer(static_cast<int64_t>(n)));
  for (const char* m : {"rna", "atac", "protein", "guide", "hash", "state"})
    meta.set(std::string(m) + "_n_vars", Uns::integer(find_mod(m) ? static_cast<int64_t>(find_mod(m)->var.rows()) : 0));
  meta.set("n_rna_cells", Uns::integer(static_cast<int64_t>(n)));
  meta.set("n_atac_cells", Uns::integer(static_cast<int64_t>(n)));
  meta.set("n_joined_cells", Uns::integer(static_cast<int64_t>(n)));
  auto present_mask = [&find_mod, n](const std::string& m) {
    std::vector<uint8_t> v(n, 0);
    if (const Ann* a = find_mod(m)) v = a->obs.find(m + "_barcode_present")->b;
    return v;
  };
  std::vector<std::vector<uint8_t>> present_masks, identity_masks;
  for (const char* m : kFeatureLibraryModalities) {
    if (!find_mod(m)) {
      meta.set(std::string("n_") + m + "_barcodes_present", Uns::integer(0));
      continue;
    }
    const auto mask = present_mask(m);
    int64_t count = 0;
    for (auto x : mask) count += x;
    meta.set(std::string("n_") + m + "_barcodes_present", Uns::integer(count));
    present_masks.push_back(mask);
  }
  for (const char* m : {"guide", "hash", "state", "celltag"})
    if (find_mod(m)) identity_masks.push_back(present_mask(m));
  auto count_any = [n](const std::vector<std::vector<uint8_t>>& masks) {
    int64_t c = 0;
    for (size_t k = 0; k < n; ++k) {
      bool any = false;
      for (const auto& m : masks) any = any || m[k];
      c += any;
    }
    return c;
  };
  meta.set("n_guide_or_state_cells", Uns::integer(identity_masks.empty() ? 0 : count_any(identity_masks)));
  const bool has_protein = find_mod("protein") != nullptr;
  int64_t protein_count = 0;
  if (has_protein)
    for (auto x : present_mask("protein")) protein_count += x;
  meta.set("n_rna_atac_protein_overlap", Uns::integer(has_protein ? protein_count : 0));
  int64_t all_present = 0;
  if (!present_masks.empty())
    for (size_t k = 0; k < n; ++k) {
      bool all = true;
      for (const auto& m : present_masks) all = all && m[k];
      all_present += all;
    }
  meta.set("n_feature_library_overlap", Uns::integer(all_present));
  int64_t four = 0;
  if (has_protein && !identity_masks.empty()) {
    const auto protein_mask = present_mask("protein");
    for (size_t k = 0; k < n; ++k) {
      bool any = false;
      for (const auto& m : identity_masks) any = any || m[k];
      four += protein_mask[k] && any;
    }
  }
  meta.set("n_four_factor_overlap", Uns::integer(four));
  mu.uns.set("multiome", meta);
  for (const auto& key : qc_order) mu.uns.set(key, qc[key]);

  make_dirs(parent_dir(absolute_path(args.output_h5mu)));
  WriteOptions options;
  options.encoder_version = args.version;
  const std::string tmp = args.output_h5mu + ".partial";
  write_h5mu(tmp, mu, options);
  if (std::rename(tmp.c_str(), args.output_h5mu.c_str()) != 0) usage_error("cannot rename " + tmp);
  std::vector<std::string> summary = {"obs=" + std::to_string(n)};
  for (const auto& kv : mu.mods) summary.push_back(kv.first + "_vars=" + std::to_string(kv.second.var.rows()));
  return summary;
}

}  // namespace mrun
