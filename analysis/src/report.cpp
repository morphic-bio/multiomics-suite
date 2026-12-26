#include "msa/report.hpp"

#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <unordered_map>
#include <unordered_set>

#include "msa/bigwig.hpp"
#include "msa/build_info.hpp"
#include "msa/common.hpp"
#include "msa/embedded_data.hpp"
#include "msa/h5io.hpp"
#include "msa/record.hpp"
#include "msa/textio.hpp"

namespace msa {

namespace {

namespace fs = std::filesystem;
const double kNaN = std::nan("");

// ---------------------------------------------------------------- JSON text

std::string number_text(double v, int digits) {
  if (!std::isfinite(v)) return "null";
  if (v == std::floor(v) && std::fabs(v) < 1e15) {
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%.0f", v);
    return buf;
  }
  char buf[40];
  std::snprintf(buf, sizeof(buf), "%.*g", digits, v);
  return buf;
}

// A JSON value as text. Objects and arrays grow by set() and push().
class Js {
 public:
  Js() : s_("null") {}
  Js(const char* v) : s_("\"" + json_escape(v) + "\"") {}          // NOLINT
  Js(const std::string& v) : s_("\"" + json_escape(v) + "\"") {}   // NOLINT
  Js(double v) : s_(number_text(v, 6)) {}                          // NOLINT
  Js(int v) : s_(std::to_string(v)) {}                             // NOLINT
  Js(int64_t v) : s_(std::to_string(v)) {}                         // NOLINT
  Js(uint64_t v) : s_(std::to_string(v)) {}                        // NOLINT
  static Js boolean(bool v) { return raw(v ? "true" : "false"); }
  static Js raw(std::string s) {
    Js j;
    j.s_ = std::move(s);
    return j;
  }
  static Js obj() { return raw("{}"); }
  static Js arr() { return raw("[]"); }
  static Js num(double v, int digits) { return raw(number_text(v, digits)); }
  static Js nums(const std::vector<double>& v, int digits = 4) {
    std::string s = "[";
    for (size_t i = 0; i < v.size(); ++i) {
      if (i) s += ',';
      s += number_text(v[i], digits);
    }
    return raw(s + "]");
  }
  static Js ints(const std::vector<int64_t>& v) {
    std::string s = "[";
    for (size_t i = 0; i < v.size(); ++i) {
      if (i) s += ',';
      s += std::to_string(v[i]);
    }
    return raw(s + "]");
  }
  static Js strs(const std::vector<std::string>& v) {
    std::string s = "[";
    for (size_t i = 0; i < v.size(); ++i) {
      if (i) s += ',';
      s += "\"" + json_escape(v[i]) + "\"";
    }
    return raw(s + "]");
  }
  Js& set(const std::string& key, const Js& v) {
    s_.pop_back();
    if (s_.size() > 1) s_ += ',';
    s_ += "\"" + json_escape(key) + "\":" + v.s_ + "}";
    return *this;
  }
  Js& push(const Js& v) {
    s_.pop_back();
    if (s_.size() > 1) s_ += ',';
    s_ += v.s_ + "]";
    return *this;
  }
  bool empty_container() const { return s_.size() == 2; }
  const std::string& text() const { return s_; }

 private:
  std::string s_;
};

// ---------------------------------------------------------------- small helpers

struct NaturalLess {
  static bool number(const std::string& s, double* v) {
    if (s.empty()) return false;
    char* end = nullptr;
    *v = std::strtod(s.c_str(), &end);
    return end && *end == '\0';
  }
  bool operator()(const std::string& a, const std::string& b) const {
    double x, y;
    const bool na = number(a, &x), nb = number(b, &y);
    if (na != nb) return na;
    if (na && x != y) return x < y;
    return a < b;
  }
};

double to_number(const std::string& s) {
  if (s.empty() || s == "NA" || s == "nan" || s == "NaN") return kNaN;
  char* end = nullptr;
  const double v = std::strtod(s.c_str(), &end);
  return end && *end == '\0' ? v : kNaN;
}

double median(std::vector<double> v) {
  v.erase(std::remove_if(v.begin(), v.end(), [](double x) { return !std::isfinite(x); }), v.end());
  if (v.empty()) return kNaN;
  std::sort(v.begin(), v.end());
  const size_t n = v.size();
  return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

// The value at a fraction of the sorted finite values (nearest rank).
double quantile(std::vector<double> v, double q) {
  v.erase(std::remove_if(v.begin(), v.end(), [](double x) { return !std::isfinite(x); }), v.end());
  if (v.empty()) return kNaN;
  std::sort(v.begin(), v.end());
  return v[std::min(v.size() - 1, static_cast<size_t>(q * static_cast<double>(v.size() - 1) + 0.5))];
}

// Positions into a sorted series: the head in full, then spaced evenly on a log scale.
std::vector<size_t> thin_sorted(size_t n, size_t head, size_t total) {
  std::vector<size_t> out;
  if (n <= total) {
    for (size_t i = 0; i < n; ++i) out.push_back(i);
    return out;
  }
  for (size_t i = 0; i < head; ++i) out.push_back(i);
  const double lo = std::log10(static_cast<double>(head)), hi = std::log10(static_cast<double>(n - 1));
  for (size_t k = 0; k < total - head; ++k) {
    const size_t i = static_cast<size_t>(std::llround(std::pow(10.0, lo + (hi - lo) * static_cast<double>(k) / static_cast<double>(total - head - 1))));
    if (i > out.back() && i < n) out.push_back(i);
  }
  return out;
}

std::string with_commas(double v) {
  if (!std::isfinite(v)) return "";
  char buf[32];
  std::snprintf(buf, sizeof(buf), "%.0f", std::fabs(v));
  std::string s = buf, out;
  for (size_t i = 0; i < s.size(); ++i) {
    if (i && (s.size() - i) % 3 == 0) out += ',';
    out += s[i];
  }
  return v < 0 ? "-" + out : out;
}
std::string fixed(double v, int digits) {
  if (!std::isfinite(v)) return "";
  char buf[40];
  std::snprintf(buf, sizeof(buf), "%.*f", digits, v);
  return buf;
}
std::string percent(double v, int digits = 1) { return std::isfinite(v) ? fixed(100 * v, digits) + "%" : ""; }
std::string general(double v, int digits = 2) {
  if (!std::isfinite(v)) return "";
  char buf[40];
  std::snprintf(buf, sizeof(buf), "%.*g", digits, v);
  return buf;
}
std::string signed_fixed(double v, int digits = 2) { return std::isfinite(v) ? (v >= 0 ? "+" : "") + fixed(v, digits) : ""; }

// ---------------------------------------------------------------- tables and records

struct Table {
  std::vector<std::string> names;
  std::vector<std::vector<std::string>> cols;
  size_t rows = 0;
  int find(const std::string& name) const {
    for (size_t i = 0; i < names.size(); ++i)
      if (names[i] == name) return static_cast<int>(i);
    return -1;
  }
  bool has(const std::string& name) const { return find(name) >= 0; }
  const std::vector<std::string>& operator[](const std::string& name) const {
    const int i = find(name);
    if (i < 0) fail("report: a table has no column " + name);
    return cols[static_cast<size_t>(i)];
  }
  std::vector<double> num(const std::string& name) const {
    const auto& c = (*this)[name];
    std::vector<double> out(c.size());
    for (size_t i = 0; i < c.size(); ++i) out[i] = to_number(c[i]);
    return out;
  }
};

// A delimited table with a header line. With `wanted`, only those columns are kept (those present).
Table read_table(const std::string& path, const std::vector<std::string>& wanted = {}, char delim = '\t') {
  Table t;
  LineReader in(path);
  std::string line;
  if (!in.next(line)) return t;
  const std::vector<std::string> head = split(line, delim);
  std::vector<int> keep;
  for (size_t i = 0; i < head.size(); ++i)
    if (wanted.empty() || std::find(wanted.begin(), wanted.end(), head[i]) != wanted.end()) {
      keep.push_back(static_cast<int>(i));
      t.names.push_back(head[i]);
    }
  t.cols.assign(keep.size(), {});
  while (in.next(line)) {
    if (line.empty()) continue;
    const std::vector<std::string> f = split(line, delim);
    if (f.size() != head.size()) continue;
    for (size_t k = 0; k < keep.size(); ++k) t.cols[k].push_back(f[static_cast<size_t>(keep[k])]);
    ++t.rows;
  }
  return t;
}

const Value* at(const Value* v, std::initializer_list<const char*> keys) {
  for (const char* k : keys) {
    if (!v || !v->is_dict()) return nullptr;
    v = v->find(k);
  }
  return v;
}
double number(const Value* v) {
  if (!v) return kNaN;
  if (v->kind() == Value::Kind::Int || v->kind() == Value::Kind::Float) return v->as_float();
  if (v->kind() == Value::Kind::String) return to_number(v->as_string());
  return kNaN;
}
std::string text(const Value* v) {
  if (!v) return "";
  switch (v->kind()) {
    case Value::Kind::String: return v->as_string();
    case Value::Kind::Int: return std::to_string(v->as_int());
    case Value::Kind::Float: return general(v->as_float(), 6);
    case Value::Kind::Bool: return v->as_bool() ? "true" : "false";
    default: return "";
  }
}

using Tree = boost::property_tree::ptree;
bool read_json(const std::string& path, Tree* out) {
  std::ifstream in(path);
  if (!in) return false;
  try {
    boost::property_tree::read_json(in, *out);
  } catch (const std::exception& e) {
    fail("report: " + path + " is not valid JSON: " + e.what());
  }
  return true;
}
double tree_number(const Tree& t, const std::string& key) { return to_number(t.get<std::string>(key, "")); }

// ---------------------------------------------------------------- figure pieces

const char* const kHues[8] = {"#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"};
const char* const kGrey = "#b9b8b2";
const char* const kInk = "#0b0b0b";
const char* const kInk2 = "#52514e";

std::string mix(const std::string& a, const std::string& b, double w) {
  char out[8];
  int v[3];
  for (int i = 0; i < 3; ++i) {
    const int x = static_cast<int>(std::strtol(a.substr(1 + 2 * static_cast<size_t>(i), 2).c_str(), nullptr, 16));
    const int y = static_cast<int>(std::strtol(b.substr(1 + 2 * static_cast<size_t>(i), 2).c_str(), nullptr, 16));
    v[i] = static_cast<int>(std::lround(x * (1 - w) + y * w));
  }
  std::snprintf(out, sizeof(out), "#%02x%02x%02x", v[0], v[1], v[2]);
  return out;
}

// Colours for categories in a fixed order: the eight hues, their tints, their shades, then grey.
std::vector<std::string> palette(size_t n) {
  std::vector<std::string> out;
  for (size_t i = 0; i < n; ++i) {
    if (i < 8) out.push_back(kHues[i]);
    else if (i < 16) out.push_back(mix(kHues[i - 8], "#ffffff", 0.45));
    else if (i < 24) out.push_back(mix(kHues[i - 16], "#000000", 0.35));
    else out.push_back(kGrey);
  }
  return out;
}

Js sequential_scale() {
  return Js::raw("[[0,\"#e6eef9\"],[0.5,\"#5a96e0\"],[1,\"#0d2f5e\"]]");
}
Js diverging_scale() {
  return Js::raw("[[0,\"#2a78d6\"],[0.5,\"#f3f2ee\"],[1,\"#eb6834\"]]");
}

Js font(double size, const char* colour) { return Js::obj().set("size", size).set("color", colour); }

Js layout() {
  return Js::obj()
      .set("margin", Js::obj().set("l", 60).set("r", 16).set("t", 10).set("b", 48))
      .set("paper_bgcolor", "#ffffff")
      .set("plot_bgcolor", "#ffffff")
      .set("font", font(12, kInk))
      .set("legend", Js::obj().set("orientation", "h").set("y", 1.08).set("x", 0).set("font", Js::obj().set("size", 11)))
      .set("hoverlabel", Js::obj().set("font", Js::obj().set("size", 12)));
}
Js axis(const std::string& title) {
  return Js::obj()
      .set("title", Js::obj().set("text", title).set("font", font(12, kInk2)))
      .set("gridcolor", "#eeede8")
      .set("zeroline", Js::boolean(false))
      .set("linecolor", "#c9c8c2")
      .set("ticks", "outside")
      .set("tickcolor", "#c9c8c2")
      .set("tickfont", Js::obj().set("color", kInk2));
}
Js category_axis(const std::string& title, const std::vector<std::string>& order) {
  return axis(title).set("type", "category").set("categoryorder", "array").set("categoryarray", Js::strs(order));
}
Js dotted(bool vertical, double v) {
  Js line = Js::obj().set("type", "line");
  if (vertical) line.set("x0", v).set("x1", v).set("y0", 0).set("y1", 1).set("xref", "x").set("yref", "paper");
  else line.set("x0", 0).set("x1", 1).set("y0", v).set("y1", v).set("xref", "paper").set("yref", "y");
  return line.set("line", Js::obj().set("color", kInk2).set("width", 1).set("dash", "dot"));
}
Js marker(double size, const std::string& colour) { return Js::obj().set("size", size).set("color", colour); }
Js trace(const char* type) { return Js::obj().set("type", type); }
Js figure(const Js& data, const Js& lay) { return Js::obj().set("data", data).set("layout", lay); }

Js table_js(const std::vector<std::string>& columns, const std::vector<std::vector<Js>>& rows, std::vector<bool> numeric = {}) {
  if (numeric.empty()) {
    numeric.assign(columns.size(), true);
    numeric[0] = false;
  }
  Js r = Js::arr(), n = Js::arr();
  for (const auto& row : rows) {
    Js one = Js::arr();
    for (const auto& c : row) one.push(c);
    r.push(one);
  }
  for (bool b : numeric) n.push(Js::boolean(b));
  return Js::obj().set("columns", Js::strs(columns)).set("rows", r).set("numeric", n);
}

struct Section {
  std::string id, title, lead;
  bool three = false;
  Js items = Js::arr();
  Js js() const {
    Js s = Js::obj().set("id", id).set("title", title).set("items", items);
    if (!lead.empty()) s.set("lead", lead);
    if (three) s.set("three", Js::boolean(true));
    return s;
  }
};

struct Page {
  std::string title, subtitle;
  Js tiles = Js::arr();
  Js sections = Js::arr();
  Js embedding, tracks;
  bool has_embedding = false, has_tracks = false;
  std::string json() const {
    Js d = Js::obj().set("title", title).set("subtitle", subtitle).set("tiles", tiles).set("sections", sections).set("sequential", sequential_scale());
    if (has_embedding) d.set("embedding", embedding);
    if (has_tracks) d.set("tracks", tracks);
    return d.text();
  }
};

Js tile(const std::string& value, const std::string& label) { return Js::obj().set("value", value).set("label", label); }

// The values of some columns of a cells x features matrix, as dense vectors.
std::unordered_map<int32_t, std::vector<float>> dense_columns(const CsrMatrix& x, const std::vector<int32_t>& wanted) {
  std::unordered_map<int32_t, std::vector<float>> out;
  for (int32_t c : wanted) out[c].assign(static_cast<size_t>(x.n_rows), 0.0f);
  for (int64_t r = 0; r < x.n_rows; ++r)
    for (int64_t k = x.indptr[static_cast<size_t>(r)]; k < x.indptr[static_cast<size_t>(r) + 1]; ++k) {
      const auto it = out.find(x.indices[static_cast<size_t>(k)]);
      if (it != out.end()) it->second[static_cast<size_t>(r)] = x.data[static_cast<size_t>(k)];
    }
  return out;
}

std::string safe_name(const std::string& s) {
  std::string out;
  for (char c : s) out += (std::isalnum(static_cast<unsigned char>(c)) || c == '-' || c == '_' || c == '.') ? c : '_';
  return out.empty() ? "_" : out;
}

// ---------------------------------------------------------------- the report

class Report {
 public:
  explicit Report(const Args& a) : args_(a) {
    analysis_ = a.require("analysis-dir");
    out_ = a.require("out-dir");
    base_ = a.get("base-dir", fs::path(analysis_).parent_path().string());
    title_ = a.get("title", fs::path(base_).filename().string());
    knee_ = a.get("rna-barcode-counts", "");
    solo_summary_ = a.get("rna-library-summary", "");
    atac_barcodes_ = a.get("atac-barcode-metrics", "");
    guide_summary_ = a.get("guide-summary", "");
    guide_sweep_ = a.get("guide-sweep", "");
    max_cells_ = a.get_int("max-cells", 200000);
    alpha_ = a.get_double("alpha", -1);
    if (max_cells_ < 1000) fail("--max-cells must be at least 1000");
  }

  void run() {
    if (fs::exists(out_) && !fs::is_empty(out_)) fail("output directory must be new or empty: " + out_);
    if (!file_exists(path("run/tables/cells.tsv")) || !file_exists(path("run/analysis.h5mu")))
      fail("report: " + analysis_ + " holds no finished run stage (run/tables/cells.tsv, run/analysis.h5mu)");
    make_dirs(join_path(out_, "figures"));
    make_dirs(join_path(out_, "assets"));
    rec_.params()["command_line_options"] = args_.as_value();
    load();
    summary();
    quality();
    embedding();
    markers();
    protein();
    identity();
    regulatory();
    tracks();
    perturbation();
    methods();
    write();
  }

 private:
  // ---- files
  std::string path(const std::string& rel) const { return join_path(analysis_, rel); }
  // A source file of a figure: its path as the pages show it, recorded with size and SHA-256.
  std::string src(const std::string& file) {
    std::string shown = file;
    const std::string prefix = base_ + "/";
    if (starts_with(file, prefix)) shown = file.substr(prefix.size());
    else shown = fs::path(file).filename().string();
    if (!sources_.count(shown) && file_exists(file)) {
      const uint64_t bytes = file_size(file);
      // A large object is identified by the record of the stage that wrote it; hashing it again would dominate the stage.
      sources_[shown] = {bytes, bytes <= (256ull << 20) ? sha256_file(file) : std::string("not computed here (larger than 256 MiB); see the record of its stage")};
    }
    return shown;
  }
  std::string rel(const std::string& r) { return src(path(r)); }

  Js item(const std::string& id, const std::string& title, const std::string& note, const Js* fig, const Js* table,
          const std::vector<std::string>& sources, int height = 0, bool wide = false, bool main_page = true) {
    Js it = Js::obj().set("id", id).set("title", title);
    if (!note.empty()) it.set("note", note);
    if (fig) {
      it.set("fig", *fig);
      if (main_page) figures_[id] = fig->text();
    }
    if (table) it.set("table", *table);
    if (!sources.empty()) it.set("sources", Js::strs(sources));
    if (height) it.set("height", height);
    if (wide) it.set("wide", Js::boolean(true));
    return it;
  }

  // ---- inputs
  void load() {
    H5ReadOptions ro;
    ro.skip_obsp = true;
    ro.skip_varm = true;
    ro.skip_mods = {"atac_input_peaks", "gene_activity", "guide"};
    m_ = read_h5mu(path("run/analysis.h5mu"), ro);
    rel("run/analysis.h5mu");
    record_ = m_.uns.find("analysis");
    results_ = at(record_, {"results"});
    cells_ = read_table(path("run/tables/cells.tsv"));
    rel("run/tables/cells.tsv");
    n_ = cells_.rows;
    if (m_.obs.index != cells_["barcode"]) fail("report: the object and tables/cells.tsv list the cells in another order");
    if (file_exists(path("run/tables/cells_before_qc.tsv"))) before_ = read_table(path("run/tables/cells_before_qc.tsv"));
    if (file_exists(path("run/tables/cells_before_doublet_removal.tsv")))
      scored_ = read_table(path("run/tables/cells_before_doublet_removal.tsv"), {"barcode", "doublet_score", "predicted_doublet"});
    rna_ = find_named(m_.mods, "rna");
    atac_ = find_named(m_.mods, "atac");
    protein_ = find_named(m_.mods, "protein");
    joint_key_ = m_.obs.find("wnn_leiden") ? "wnn_leiden" : m_.obs.find("joint_leiden") ? "joint_leiden" : "";
    has_guides_ = cells_.has("guide_target");
    if (file_exists(path("perturbation/tables/cells.tsv"))) {
      const Table p = read_table(path("perturbation/tables/cells.tsv"), {"barcode", "mixscape_class.global", "mixscape_initial_projection"});
      if (p.has("mixscape_class.global")) {
        rel("perturbation/tables/cells.tsv");
        std::unordered_map<std::string, size_t> row;
        for (size_t i = 0; i < p.rows; ++i) row[p["barcode"][i]] = i;
        mix_class_.assign(n_, "");
        mix_score_.assign(n_, kNaN);
        const bool scores = p.has("mixscape_initial_projection");
        for (size_t i = 0; i < n_; ++i) {
          const auto it = row.find(cells_["barcode"][i]);
          if (it == row.end()) continue;
          mix_class_[i] = p["mixscape_class.global"][it->second];
          if (scores) mix_score_[i] = to_number(p["mixscape_initial_projection"][it->second]);
        }
        for (const auto& c : mix_class_)
          if (c == "KD") perturbed_ = "KD";
      }
    }
    Tree assoc;
    if (read_json(path("association/run_record.json"), &assoc)) {
      rel("association/run_record.json");
      normalisr_ = assoc.get<std::string>("params.resolved.method", "") == "normalisr";
      high_moi_ = assoc.get<std::string>("params.resolved.moi", "") == "high";
      if (const auto tests = assoc.get_child_optional("params.resolved.tests")) {
        for (const auto& entry : *tests) {
          const auto name = entry.second.data();
          families_.push_back(name);
          family_alpha_[name] = assoc.get<double>("results.tests." + name + ".alpha", 0.1);
        }
      }
      prior_warning_ = assoc.get<std::string>("results.prior_warning", "");
      held_hits_ = assoc.get<int64_t>("results.held_out_bh", 0);
      if (families_.empty()) {
        if (const auto tests = assoc.get_child_optional("results.tests"))
          for (const auto& test : *tests) held_hits_ += test.second.get<int64_t>("held_out_bh", 0);
      }
      if (high_moi_) {
        if (const auto map = assoc.get_child_optional("results.target_guides")) {
          for (const auto& t : *map)
            for (const auto& guide : t.second) target_guides_[t.first].insert(guide.second.data());
        }
      }
      const double a = tree_number(assoc, "params.resolved.alpha");
      if (alpha_ < 0 && std::isfinite(a)) alpha_ = a;
    }
    if (alpha_ < 0) alpha_ = 0.1;
    const Value* host = at(record_, {"build", "host"});
    page_.title = title_;
    page_.subtitle = (text(at(host, {"executable"})).empty() ? std::string("multiomics-analyze") : text(at(host, {"executable"}))) + " " +
                     (text(at(host, {"version"})).empty() ? library_version() : text(at(host, {"version"})));
  }

  std::vector<double> cell_numbers(const std::string& column) const { return cells_.num(column); }

  // ---- summary
  void summary() {
    Section s{"summary", "Summary",
              "Counts of cells at each step and the library-level metrics of each modality. Where the same quantity exists there, "
              "names follow the STARsolo summary and the Perturb-seq quality metrics of public repositories.",
              false, Js::arr()};
    Js metrics = Js::obj();
    if (!prior_warning_.empty()) {
      page_.subtitle = prior_warning_ + " · " + page_.subtitle;
      metrics.set("prior_exceeded", Js::boolean(true));
      s.items.push(item("prior_warning", prior_warning_,
                        "Check the expected number of discoveries and the eligible family size. "
                        "Rerun with a revised plan in a fresh directory.",
                        nullptr, nullptr, {rel("association/run_record.json")}));
    }
    if (held_hits_) {
      const auto warning = "WARNING: " + std::to_string(held_hits_) + " held-out controls pass after calibration";
      page_.subtitle = warning + " · " + page_.subtitle;
      metrics.set("held_out_bh", held_hits_);
      s.items.push(item("control_warning", warning, "Review the held-out controls before interpreting associations.",
                        nullptr, nullptr, {rel("association/run_record.json")}));
    }
    const Value* filter = at(results_, {"cell_filter"});
    const double called = before_.rows ? static_cast<double>(before_.rows) : number(at(filter, {"n_before"}));
    const double passed = high_moi_ && scored_.rows ? static_cast<double>(scored_.rows) : number(at(filter, {"n_after"}));
    std::vector<std::vector<Js>> rows = {{"Barcodes called as cells", with_commas(called)}, {"Pass cell QC", with_commas(passed)},
                                         {"Singlets kept for analysis", with_commas(static_cast<double>(n_))}};
    if (const Value* removed = at(filter, {"removed_by"}))
      for (const auto& kv : removed->items())
        if (number(&kv.second) > 0) {
          std::string k = kv.first;
          std::replace(k.begin(), k.end(), '_', ' ');
          rows.push_back({"   removed by " + k, with_commas(number(&kv.second))});
        }
    if (scored_.rows) rows.push_back({"   called doublets and removed", with_commas(static_cast<double>(scored_.rows) - static_cast<double>(n_))});
    const Js t = table_js({"Step", "Cells"}, rows);
    s.items.push(item("cell_accounting", "Cell accounting", "", nullptr, &t, {rel("run/tables/cells.tsv")}));
    metrics.set("cells", Js::obj().set("called", called).set("pass_cell_qc", passed).set("singlets_kept", static_cast<int64_t>(n_)));

    if (!solo_summary_.empty() && file_exists(solo_summary_)) {
      const Table st = read_table(solo_summary_, {}, ',');   // two columns without a header: the first line is a metric too
      std::vector<std::vector<Js>> r;
      Js lib = Js::obj();
      const auto add = [&](const std::string& k, const std::string& v) {
        const double x = to_number(v);
        const bool fraction = std::isfinite(x) && v.find('.') != std::string::npos && x > 0 && x <= 1;
        r.push_back({k, std::isfinite(x) ? (fraction ? percent(x) : with_commas(x)) : v});
        if (std::isfinite(x)) lib.set(k, x);
      };
      if (st.names.size() == 2) {
        add(st.names[0], st.names[1]);
        for (size_t i = 0; i < st.rows; ++i) add(st.cols[0][i], st.cols[1][i]);
      }
      const Js tt = table_js({"Metric", "Value"}, r);
      s.items.push(item("rna_library", "RNA library (STARsolo summary)", "", nullptr, &tt, {src(solo_summary_)}));
      metrics.set("rna_library", lib);
    }
    if (atac_) {
      const Value* frag = at(results_, {"fragments"});
      const double total = number(at(frag, {"records_total"})), in_cells = number(at(frag, {"records_in_cells"}));
      const double med_f = median(cell_numbers("atac_n_fragment")), med_t = median(cell_numbers("atac_tsse"));
      const double frip = cells_.has("atac_frip") ? median(cell_numbers("atac_frip")) : kNaN;
      const double lib_tsse = number(at(results_, {"atac_qc", "library_tsse"})), peaks = number(at(results_, {"peaks", "n_peaks"}));
      const std::vector<std::vector<Js>> r = {
          {"Fragment records read", with_commas(total)},
          {"Fragment records in cells", with_commas(in_cells)},
          {"Fraction of fragment records in cells", percent(in_cells / total)},
          {"Median fragments per cell", with_commas(med_f)},
          {"Median TSS enrichment per cell", fixed(med_t, 2)},
          {"Library TSS enrichment", fixed(lib_tsse, 2)},
          {"Median fraction of fragments in peaks", percent(frip)},
          {"Median nucleosome signal", fixed(median(cell_numbers("atac_nucleosome_signal")), 2)},
          {"Median duplicate fraction", percent(median(cell_numbers("atac_frac_dup")))},
          {"Peaks", with_commas(peaks)}};
      const Js tt = table_js({"Metric", "Value"}, r);
      s.items.push(item("atac_library", "ATAC library", "", nullptr, &tt, {rel("run/tables/cells.tsv")}));
      metrics.set("atac", Js::obj().set("median_fragment_count", med_f).set("median_tss_enrichment", med_t).set("library_tss_enrichment", lib_tsse).set("median_frip", frip).set("n_peaks", peaks));
      page_.tiles.push(tile(with_commas(med_f), "median ATAC fragments per cell")).push(tile(fixed(med_t, 2), "median TSS enrichment")).push(tile(with_commas(peaks), "peaks"));
    }
    if (has_guides_) {
      const std::vector<double> gc = cell_numbers("guide_count");
      int64_t with_guide = 0, one = 0;
      double sum = 0;
      for (double v : gc) {
        with_guide += v > 0;
        one += v == 1;
        sum += std::isfinite(v) ? v : 0;
      }
      std::vector<std::vector<Js>> r;
      std::vector<std::string> from;
      Tree g;
      if (!guide_summary_.empty() && read_json(guide_summary_, &g)) {
        from.push_back(src(guide_summary_));
        r.push_back({"Caller", g.get<std::string>("caller", "")});
        r.push_back({"Cells with a guide call, of called cells", with_commas(tree_number(g, "assigned_cells")) + " (" + percent(tree_number(g, "assignment_rate")) + ")"});
        r.push_back({"   one guide feature", with_commas(tree_number(g, "cells_1_feature"))});
        r.push_back({"   several guide features", with_commas(tree_number(g, "cells_multi_feature"))});
        r.push_back({"   no call", with_commas(tree_number(g, "cells_no_call"))});
      }
      r.push_back({"Kept cells with at least one guide", with_commas(static_cast<double>(with_guide)) + " (" + percent(static_cast<double>(with_guide) / static_cast<double>(n_)) + ")"});
      r.push_back({"Kept cells with exactly one guide", with_commas(static_cast<double>(one))});
      r.push_back({"Mean guides per kept cell", fixed(sum / static_cast<double>(n_), 2)});
      from.push_back(rel("run/tables/cells.tsv"));
      const Js tt = table_js({"Metric", "Value"}, r);
      s.items.push(item("guide_summary", "Guide capture and assignment", "", nullptr, &tt, from));
      metrics.set("perturb_seq", Js::obj().set("total_cells_passing_filters", static_cast<int64_t>(n_)).set("n_cells_with_guide", with_guide).set("frac_cells_with_guide", static_cast<double>(with_guide) / static_cast<double>(n_)).set("n_cells_exactly_1_guide", one).set("mean_guides_per_cell", sum / static_cast<double>(n_)));
    }
    Js tiles = Js::arr();
    tiles.push(tile(with_commas(static_cast<double>(n_)), "cells kept"));
    if (cells_.has("rna_total_counts")) tiles.push(tile(with_commas(median(cell_numbers("rna_total_counts"))), "median RNA UMIs per cell")).push(tile(with_commas(median(cell_numbers("rna_n_genes"))), "median genes per cell"));
    // The modality tiles pushed above follow the first three.
    const std::string rest = page_.tiles.text();
    if (rest.size() > 2) tiles = Js::raw(tiles.text().substr(0, tiles.text().size() - 1) + "," + rest.substr(1));
    page_.tiles = tiles;
    metrics_ = metrics;
    page_.sections.push(s.js());
  }

  // ---- read and cell QC
  Js rank_figure(std::vector<double> v, const std::string& ylabel, double called) {
    v.erase(std::remove_if(v.begin(), v.end(), [](double x) { return !(x > 0); }), v.end());
    std::sort(v.begin(), v.end(), std::greater<double>());
    std::vector<double> x, y;
    for (size_t i : thin_sorted(v.size(), 200, 1200)) {
      x.push_back(static_cast<double>(i + 1));
      y.push_back(v[i]);
    }
    Js lay = layout().set("xaxis", axis("Barcode rank").set("type", "log")).set("yaxis", axis(ylabel).set("type", "log")).set("showlegend", Js::boolean(false));
    if (called > 0) lay.set("shapes", Js::arr().push(dotted(true, called)));
    return figure(Js::arr().push(trace("scatter").set("mode", "lines").set("x", Js::nums(x, 7)).set("y", Js::nums(y, 7)).set("line", Js::obj().set("color", kHues[0]).set("width", 2)).set("hovertemplate", "rank %{x:,}<br>%{y:,}<extra></extra>")), lay);
  }

  Js status_scatter(const std::string& xc, const std::string& yc, const std::string& xt, const std::string& yt, double xline, double yline, bool logy) {
    const std::vector<double> x = before_.num(xc), y = before_.num(yc);
    Js data = Js::arr();
    const char* names[3] = {"kept", "called a doublet", "removed by cell QC"};
    const char* colours[3] = {kHues[0], kHues[1], kGrey};
    for (int k = 0; k < 3; ++k) {
      std::vector<size_t> idx;
      for (size_t i = 0; i < status_.size(); ++i)
        if (status_[i] == k) idx.push_back(i);
      const size_t total = idx.size();
      if (k == 0 && total > 15000) {   // drawn as vector graphics: the kept cells are thinned by a fixed stride
        const size_t stride = (total + 14999) / 15000;
        std::vector<size_t> t;
        for (size_t i = 0; i < total; i += stride) t.push_back(idx[i]);
        idx.swap(t);
      }
      std::vector<double> xs, ys;
      for (size_t i : idx) {
        xs.push_back(x[i]);
        ys.push_back(y[i]);
      }
      const std::string label = std::string(names[k]) + " (" + with_commas(static_cast<double>(total)) + (idx.size() < total ? "; " + with_commas(static_cast<double>(idx.size())) + " drawn)" : ")");
      data.push(trace("scatter").set("mode", "markers").set("name", label).set("x", Js::nums(xs)).set("y", Js::nums(ys)).set("marker", marker(3.5, colours[k]).set("opacity", 0.7)).set("hovertemplate", xt + ": %{x:,}<br>" + yt + ": %{y:.3g}<extra>" + names[k] + "</extra>"));
    }
    Js shapes = Js::arr();
    if (std::isfinite(xline) && xline > 0) shapes.push(dotted(true, xline));
    if (std::isfinite(yline) && (yline > 0 || !logy)) shapes.push(dotted(false, yline));
    return figure(data, layout().set("xaxis", axis(xt).set("type", "log")).set("yaxis", axis(yt).set("type", logy ? "log" : "linear")).set("shapes", shapes));
  }

  Js line_figure(const Table& t, const std::string& xc, const std::string& yc, const std::string& xt, const std::string& yt, double xmax = kNaN) {
    Js xa = axis(xt);
    if (std::isfinite(xmax)) xa.set("range", Js::arr().push(0).push(xmax));
    return figure(Js::arr().push(trace("scatter").set("mode", "lines").set("x", Js::nums(t.num(xc), 7)).set("y", Js::nums(t.num(yc), 7)).set("line", Js::obj().set("color", kHues[0]).set("width", 2)).set("hovertemplate", "%{x}<br>%{y:,}<extra></extra>")),
                  layout().set("xaxis", xa).set("yaxis", axis(yt)).set("showlegend", Js::boolean(false)));
  }

  void quality() {
    Section s{"qc", "Read and cell QC", "Every threshold drawn is the one this run applied; they are read from the run record.", false, Js::arr()};
    const double called = static_cast<double>(before_.rows);
    if (!knee_.empty() && file_exists(knee_)) {
      std::vector<double> v;
      LineReader in(knee_);
      std::string line;
      while (in.next(line)) v.push_back(to_number(trim(line)));
      const Js f = rank_figure(v, "RNA UMIs", called);
      s.items.push(item("qc_barcode_rank_rna", "RNA barcode rank", "UMIs per barcode, all barcodes, sorted. The dotted line marks the number of called cells.", &f, nullptr, {src(knee_)}));
    }
    if (!atac_barcodes_.empty() && file_exists(atac_barcodes_)) {
      const Table t = read_table(atac_barcodes_, {"atac_fragments"});
      if (t.has("atac_fragments")) {
        const Js f = rank_figure(t.num("atac_fragments"), "ATAC fragments", called);
        s.items.push(item("qc_barcode_rank_atac", "ATAC barcode rank", "Fragments per barcode, all barcodes, sorted. The dotted line marks the number of called cells.", &f, nullptr, {src(atac_barcodes_)}));
      }
    }
    if (before_.rows) {
      const std::string source = rel("run/tables/cells_before_qc.tsv");
      std::unordered_set<std::string> kept(cells_["barcode"].begin(), cells_["barcode"].end()), scored;
      if (scored_.rows) scored.insert(scored_["barcode"].begin(), scored_["barcode"].end());
      status_.clear();
      for (const auto& b : before_["barcode"]) status_.push_back(kept.count(b) ? 0 : scored.count(b) ? 1 : 2);
      const Value* thr = at(results_, {"cell_filter", "thresholds"});
      double mito = kNaN;
      if (const Value* per = at(results_, {"cell_filter", "mitochondrial", "per_sample"}))
        if (!per->items().empty()) mito = number(at(&per->items().front().second, {"threshold"}));
      if (before_.has("rna_total_counts") && before_.has("rna_n_genes")) {
        Js f = status_scatter("rna_total_counts", "rna_n_genes", "RNA UMIs", "Genes detected", number(at(thr, {"min_rna_counts"})), number(at(thr, {"min_rna_genes"})), true);
        s.items.push(item("qc_rna_scatter", "RNA: UMIs and genes per cell", "Every called cell, by what happened to it. Dotted lines: minimum UMIs and minimum genes.", &f, nullptr, {source}));
        f = status_scatter("rna_total_counts", "rna_pct_mito", "RNA UMIs", "Mitochondrial UMIs (%)", kNaN, mito, false);
        s.items.push(item("qc_rna_mito", "RNA: mitochondrial fraction", "Dotted line: this run's mitochondrial threshold.", &f, nullptr, {source}));
      }
      if (before_.has("atac_n_fragment") && before_.has("atac_tsse")) {
        Js f = status_scatter("atac_n_fragment", "atac_tsse", "ATAC fragments", "TSS enrichment", number(at(thr, {"min_atac_fragments"})), number(at(thr, {"min_tsse"})), false);
        s.items.push(item("qc_atac_scatter", "ATAC: TSS enrichment and fragments per cell", "Dotted lines: minimum fragments and minimum TSS enrichment.", &f, nullptr, {source}));
        f = status_scatter("atac_n_fragment", "atac_nucleosome_signal", "ATAC fragments", "Nucleosome signal", kNaN, number(at(thr, {"max_nucleosome_signal"})), false);
        s.items.push(item("qc_atac_nucleosome", "ATAC: nucleosome signal", "Dotted line: maximum nucleosome signal.", &f, nullptr, {source}));
      }
    }
    if (file_exists(path("run/tables/tss_profile.tsv"))) {
      const Js f = line_figure(read_table(path("run/tables/tss_profile.tsv")), "offset", "insertions", "Distance from TSS (bp)", "Insertions");
      s.items.push(item("qc_tss_profile", "TSS profile", "Tn5 insertions by distance from the transcription start site, all kept cells.", &f, nullptr, {rel("run/tables/tss_profile.tsv")}));
    }
    if (file_exists(path("run/tables/fragment_size_histogram.tsv"))) {
      const Js f = line_figure(read_table(path("run/tables/fragment_size_histogram.tsv")), "length", "fragments", "Fragment length (bp)", "Fragments", 800);
      s.items.push(item("qc_fragment_sizes", "Fragment sizes", "Fragment length distribution; the nucleosome-free and mono-nucleosome peaks should be visible.", &f, nullptr, {rel("run/tables/fragment_size_histogram.tsv")}));
    }
    if (scored_.rows && scored_.has("doublet_score")) {
      const std::vector<double> score = scored_.num("doublet_score");
      std::vector<double> kept, dbl;
      for (size_t i = 0; i < score.size(); ++i) (scored_["predicted_doublet"][i] == "True" ? dbl : kept).push_back(score[i]);
      const Js bins = Js::obj().set("start", 0).set("end", 1).set("size", 0.02);
      Js data = Js::arr();
      data.push(trace("histogram").set("name", "kept (" + with_commas(static_cast<double>(kept.size())) + ")").set("x", Js::nums(kept)).set("xbins", bins).set("marker", Js::obj().set("color", kHues[0])));
      data.push(trace("histogram").set("name", "called a doublet (" + with_commas(static_cast<double>(dbl.size())) + ")").set("x", Js::nums(dbl)).set("xbins", bins).set("marker", Js::obj().set("color", kHues[1])));
      const Js f = figure(data, layout().set("barmode", "stack").set("bargap", 0.05).set("xaxis", axis("Doublet score")).set("yaxis", axis("Cells").set("type", "log")));
      const std::string method = text(at(results_, {"doublets", "method"}));
      s.items.push(item("qc_doublets", "Doublet scores", "Cells that passed cell QC, by the caller's decision" + (method.empty() ? std::string(".") : " (" + method + ")."), &f, nullptr, {rel("run/tables/cells_before_doublet_removal.tsv")}));
    }
    if (!s.items.empty_container()) page_.sections.push(s.js());
  }

  // ---- embedding
  struct Cat {
    std::vector<std::string> levels;
    std::vector<int64_t> codes;
  };
  // Levels in natural order, or by size (largest first) for long open-ended lists; an empty label is "none".
  Cat categorical(std::vector<std::string> values, bool by_size, const std::vector<std::string>& fixed_order = {}) const {
    for (auto& v : values)
      if (v.empty()) v = "none";
    std::map<std::string, int64_t> count;
    for (const auto& v : values) ++count[v];
    Cat c;
    if (!fixed_order.empty()) {
      for (const auto& l : fixed_order)
        if (count.count(l)) c.levels.push_back(l);
      for (const auto& kv : count)
        if (std::find(c.levels.begin(), c.levels.end(), kv.first) == c.levels.end()) c.levels.push_back(kv.first);
    } else {
      for (const auto& kv : count) c.levels.push_back(kv.first);
      if (by_size)
        std::stable_sort(c.levels.begin(), c.levels.end(), [&](const std::string& a, const std::string& b) { return count[a] != count[b] ? count[a] > count[b] : a < b; });
      else
        std::sort(c.levels.begin(), c.levels.end(), NaturalLess());
    }
    std::unordered_map<std::string, int64_t> code;
    for (size_t i = 0; i < c.levels.size(); ++i) code[c.levels[i]] = static_cast<int64_t>(i);
    for (const auto& v : values) c.codes.push_back(code[v]);
    return c;
  }
  void add_cat(const std::string& key, const std::string& label, const Cat& c, bool centroids) {
    std::vector<std::string> colours = palette(c.levels.size());
    for (size_t i = 0; i < c.levels.size(); ++i)
      if (c.levels[i] == "none") colours[i] = "#dddcd6";
    std::vector<int64_t> codes;
    for (size_t i : drawn_) codes.push_back(c.codes[i]);
    cat_.set(key, Js::obj().set("levels", Js::strs(c.levels)).set("codes", Js::ints(codes)).set("colours", Js::strs(colours)).set("label_centroids", Js::boolean(centroids)));
    labels_.set(key, label);
  }
  void add_num(const std::string& key, const std::string& label, const std::vector<double>& values) {
    std::vector<double> v;
    for (size_t i : drawn_) v.push_back(values[i]);
    cat_num_.set(key, Js::obj().set("values", Js::nums(v, 3)).set("min", quantile(values, 0.01)).set("max", quantile(values, 0.99)).set("unit", ""));
    labels_.set(key, label);
  }
  static Js group(const std::string& label, const std::vector<std::string>& options) { return Js::obj().set("label", label).set("options", Js::strs(options)); }

  void embedding() {
    Section s{"embedding", "Embedding and clusters",
              "Each panel is one modality's UMAP of the kept cells. One selector recolours all panels, so a cluster, a QC metric, a gene or a guide target can be followed across modalities.",
              true, Js::arr()};
    // Cells drawn: all, or a fixed stride of them above the limit.
    const size_t stride = n_ > static_cast<size_t>(max_cells_) ? (n_ + static_cast<size_t>(max_cells_) - 1) / static_cast<size_t>(max_cells_) : 1;
    for (size_t i = 0; i < n_; i += stride) drawn_.push_back(i);
    Js coords = Js::obj(), panels = Js::arr();
    const auto panel = [&](const std::string& key, const std::string& title, const DenseMatrix* xy) {
      if (!xy || xy->rows != static_cast<int64_t>(n_) || xy->cols < 2) return;
      std::vector<double> x, y;
      for (size_t i : drawn_) {
        x.push_back(xy->at(static_cast<int64_t>(i), 0));
        y.push_back(xy->at(static_cast<int64_t>(i), 1));
      }
      coords.set(key, Js::obj().set("x", Js::nums(x)).set("y", Js::nums(y)));
      panels.push(Js::obj().set("key", key).set("title", title + " UMAP"));
    };
    panel("rna", "RNA", rna_ ? find_named(rna_->obsm, "X_umap") : nullptr);
    panel("atac", "ATAC", atac_ ? find_named(atac_->obsm, "X_umap") : nullptr);
    std::string joint_title = "Joint";
    if (const Value* mods = at(results_, {"wnn", "modalities"}))
      if (mods->kind() == Value::Kind::StringArray) {
        joint_title += " (";
        for (size_t i = 0; i < mods->as_string_array().size(); ++i) {
          const std::string& mname = mods->as_string_array()[i];
          joint_title += (i ? " + " : "") + (mname == "rna" ? std::string("RNA") : mname == "atac" ? std::string("ATAC") : mname);
        }
        joint_title += ")";
      }
    joint_xy_ = find_named(m_.obsm, "X_umap");
    panel("joint", joint_title, joint_xy_);
    panel("protein", "Protein", protein_ ? find_named(protein_->obsm, "X_umap") : nullptr);
    if (panels.empty_container()) return;

    Js groups = Js::arr();
    std::vector<std::string> opts;
    std::string first;
    for (const auto& kv : std::vector<std::pair<std::string, std::string>>{{"rna_leiden", "RNA clusters"}, {"atac_leiden", "ATAC clusters"}, {joint_key_, "Joint clusters"}, {"protein_leiden", "Protein clusters"}}) {
      const Column* c = kv.first.empty() ? nullptr : m_.obs.find(kv.first);
      if (!c) continue;
      add_cat(kv.first, kv.second, categorical(c->labels(), false), true);
      opts.push_back(kv.first);
      if (first.empty()) first = kv.first;
    }
    if (!opts.empty()) groups.push(group("Clusters", opts));
    opts.clear();
    for (const auto& name : {"capture", "sample", "batch"}) {
      const Column* c = m_.obs.find(name);
      if (!c || c->type == Column::Type::Float64 || c->type == Column::Type::Float32) continue;
      const Cat cat = categorical(c->labels(), false);
      if (cat.levels.size() < 2 || cat.levels.size() > 64) continue;
      add_cat(name, std::string(name) == "capture" ? "Capture" : std::string(name) == "sample" ? "Sample" : "Batch", cat, false);
      opts.push_back(name);
    }
    if (!opts.empty()) groups.push(group("Captures", opts));
    opts.clear();
    struct Metric {
      const char* key;
      const char* label;
      bool log;
    };
    for (const Metric& q : {Metric{"rna_total_counts", "RNA UMIs (log10)", true}, Metric{"rna_n_genes", "Genes detected", false}, Metric{"rna_pct_mito", "Mitochondrial UMIs (%)", false},
                            Metric{"atac_n_fragment", "ATAC fragments (log10)", true}, Metric{"atac_tsse", "TSS enrichment", false}, Metric{"atac_frip", "Fraction of fragments in peaks", false},
                            Metric{"atac_nucleosome_signal", "Nucleosome signal", false}, Metric{"doublet_score", "Doublet score", false}, Metric{"rna_weight", "RNA weight in the joint graph", false}}) {
      if (!cells_.has(q.key)) continue;
      std::vector<double> v = cell_numbers(q.key);
      if (q.log)
        for (auto& x : v) x = std::log10(std::max(x, 1.0));
      add_num(q.key, q.label, v);
      opts.push_back(q.key);
    }
    if (!opts.empty()) groups.push(group("Cell QC", opts));
    opts.clear();
    if (has_guides_) {
      add_cat("guide_target", "Guide target", categorical(cells_["guide_target"], true), false);
      opts.push_back("guide_target");
      if (cells_.has("guide_assignment_status")) {
        add_cat("guide_assignment_status", "Guide assignment", categorical(cells_["guide_assignment_status"], true), false);
        opts.push_back("guide_assignment_status");
      }
      if (!mix_class_.empty()) {
        add_cat("mixscape", "Mixscape class", categorical(mix_class_, false, {perturbed_, "NP", "NT", "none"}), false);
        opts.push_back("mixscape");
      }
      groups.push(group("Perturbation", opts));
    }
    embedding_groups_ = groups;
    embedding_default_ = first;
    embedding_coords_ = coords;
    embedding_panels_ = panels;
    has_embedding_ = true;

    // Below the viewer: what the RNA embedding was built on.
    if (rna_ && rna_->var.find("means") && rna_->var.find("variances_norm") && rna_->var.find("highly_variable")) {
      const Column* mu = rna_->var.find("means");
      const Column* vn = rna_->var.find("variances_norm");
      const Column* hv = rna_->var.find("highly_variable");
      const auto value = [](const Column* c, size_t i) { return c->type == Column::Type::Float32 ? static_cast<double>(c->f32[i]) : c->type == Column::Type::Float64 ? c->f64[i] : kNaN; };
      std::vector<double> x[2], y[2];
      std::vector<std::string> names[2];
      size_t count[2] = {0, 0}, seen = 0;
      for (size_t i = 0; i < rna_->var.rows(); ++i) {
        const double a = value(mu, i), b = value(vn, i);
        if (!(a > 0) || !std::isfinite(b)) continue;
        const int k = hv->type == Column::Type::Bool ? hv->b[i] != 0 : hv->text(i) == "True";
        ++count[k];
        if (k == 0 && seen++ % 8) continue;   // the other genes are thinned
        x[k].push_back(a);
        y[k].push_back(b);
        names[k].push_back(rna_->var.index[i]);
      }
      Js data = Js::arr();
      data.push(trace("scatter").set("mode", "markers").set("name", "other genes (" + with_commas(static_cast<double>(count[0])) + "; one in eight drawn)").set("x", Js::nums(x[0])).set("y", Js::nums(y[0])).set("text", Js::strs(names[0])).set("hovertemplate", "%{text}<br>mean %{x:.3g}<br>standardized variance %{y:.3g}<extra></extra>").set("marker", marker(3.5, kGrey).set("opacity", 0.8)));
      data.push(trace("scatter").set("mode", "markers").set("name", "variable genes (" + with_commas(static_cast<double>(count[1])) + ")").set("x", Js::nums(x[1])).set("y", Js::nums(y[1])).set("text", Js::strs(names[1])).set("hovertemplate", "%{text}<br>mean %{x:.3g}<br>standardized variance %{y:.3g}<extra></extra>").set("marker", marker(3.5, kHues[0]).set("opacity", 0.8)));
      const Js f = figure(data, layout().set("xaxis", axis("Mean count").set("type", "log")).set("yaxis", axis("Standardized variance")));
      s.items.push(item("variable_genes", "Variable genes", "Standardized variance against mean count; the genes used for the RNA embedding are coloured.", &f, nullptr, {rel("run/analysis.h5mu")}));
    }
    if (const Value* vr = at(results_, {"rna", "pca", "variance_ratio"}))
      if (vr->kind() == Value::Kind::FloatArray && !vr->as_float_array().empty()) {
        std::vector<double> x, y;
        for (size_t i = 0; i < vr->as_float_array().size(); ++i) {
          x.push_back(static_cast<double>(i + 1));
          y.push_back(100 * vr->as_float_array()[i]);
        }
        const Js f = figure(Js::arr().push(trace("scatter").set("mode", "lines+markers").set("x", Js::nums(x)).set("y", Js::nums(y)).set("line", Js::obj().set("color", kHues[0]).set("width", 2)).set("marker", Js::obj().set("size", 6)).set("hovertemplate", "PC %{x}: %{y:.2f}%<extra></extra>")),
                            layout().set("xaxis", axis("Principal component")).set("yaxis", axis("Variance explained (%)").set("rangemode", "tozero")).set("showlegend", Js::boolean(false)));
        s.items.push(item("pca_variance", "Variance explained by RNA principal components", "", &f, nullptr, {rel("run/analysis.h5mu")}));
      }
    if (cells_.has("rna_weight") && !joint_key_.empty()) {
      const Cat jc = categorical(m_.obs.find(joint_key_)->labels(), false);
      std::vector<std::string> x;
      for (int64_t c : jc.codes) x.push_back(jc.levels[static_cast<size_t>(c)]);
      const Js f = figure(Js::arr().push(trace("box").set("x", Js::strs(x)).set("y", Js::nums(cell_numbers("rna_weight"), 3)).set("line", Js::obj().set("color", kHues[0]).set("width", 1.2)).set("fillcolor", mix(kHues[0], "#ffffff", 0.6)).set("boxpoints", Js::boolean(false)).set("hoverinfo", "y")),
                          layout().set("xaxis", category_axis("Joint cluster", jc.levels)).set("yaxis", axis("RNA weight").set("range", Js::arr().push(0).push(1))).set("showlegend", Js::boolean(false)).set("shapes", Js::arr().push(dotted(false, 0.5))));
      s.items.push(item("modality_weights", "RNA weight in the joint graph, by joint cluster", "Each cell's share of the joint neighbour graph that comes from RNA.", &f, nullptr, {rel("run/tables/cells.tsv")}));
    }
    embedding_section_ = s;
  }

  // ---- markers
  // The top-ranked markers of each cluster of one modality as a dot plot, with a table of the first five. Returns
  // the features offered as colours of the embeddings (two per cluster) with their values.
  std::vector<std::pair<std::string, std::vector<double>>> marker_dots(const AnnData& mod, const std::string& table, const std::string& cluster_column,
                                                                      const std::string& id, const std::string& what, bool counts_from_zero, Section* s) {
    std::vector<std::pair<std::string, std::vector<double>>> offered;
    const Table mk = read_table(path(table), {"group", "feature", "rank"});
    const std::string source = rel(table);
    std::unordered_map<std::string, int32_t> pos;
    for (size_t i = 0; i < mod.var.index.size(); ++i) pos[mod.var.index[i]] = static_cast<int32_t>(i);
    const Cat cl = categorical(m_.obs.find(cluster_column)->labels(), false);
    std::map<std::string, std::vector<std::pair<int, std::string>>> ranked;
    for (size_t i = 0; i < mk.rows; ++i)
      if (pos.count(mk["feature"][i])) ranked[mk["group"][i]].push_back({static_cast<int>(to_number(mk["rank"][i])), mk["feature"][i]});
    std::vector<std::string> top, colour;
    std::vector<std::vector<Js>> rows;
    for (size_t g = 0; g < cl.levels.size(); ++g) {
      auto& v = ranked[cl.levels[g]];
      std::sort(v.begin(), v.end());
      std::string five;
      for (size_t k = 0; k < v.size() && k < 5; ++k) {
        five += (k ? ", " : "") + v[k].second;
        if (k < 4 && std::find(top.begin(), top.end(), v[k].second) == top.end()) top.push_back(v[k].second);
        if (k < 2 && colour.size() < 24 && std::find(colour.begin(), colour.end(), v[k].second) == colour.end()) colour.push_back(v[k].second);
      }
      int64_t size = 0;
      for (int64_t c : cl.codes) size += c == static_cast<int64_t>(g);
      rows.push_back({cl.levels[g], with_commas(static_cast<double>(size)), five});
    }
    std::vector<int32_t> wanted;
    for (const auto& g : top) wanted.push_back(pos[g]);
    for (const auto& g : colour) wanted.push_back(pos[g]);
    const auto dense = dense_columns(mod.X, wanted);
    std::vector<std::string> xs, ys, texts;
    std::vector<double> sizes, colours;
    for (const auto& feature : top) {
      const std::vector<float>& col = dense.at(pos[feature]);
      std::vector<double> mean(cl.levels.size(), 0), above(cl.levels.size(), 0), count(cl.levels.size(), 0);
      for (size_t i = 0; i < n_; ++i) {
        const size_t c = static_cast<size_t>(cl.codes[i]);
        mean[c] += col[i];
        above[c] += col[i] > 0;
        ++count[c];
      }
      double lo = 1e300, hi = -1e300;
      for (size_t c = 0; c < mean.size(); ++c) {
        mean[c] /= std::max(count[c], 1.0);
        above[c] /= std::max(count[c], 1.0);
        lo = std::min(lo, mean[c]);
        hi = std::max(hi, mean[c]);
      }
      if (counts_from_zero) lo = 0;   // expression: scaled to the highest cluster; other values: between the lowest and the highest
      for (size_t c = 0; c < mean.size(); ++c) {
        xs.push_back(cl.levels[c]);
        ys.push_back(feature);
        sizes.push_back(4 + 16 * std::sqrt(above[c]));
        colours.push_back(hi > lo ? (mean[c] - lo) / (hi - lo) : 0);
        texts.push_back(feature + ", cluster " + cl.levels[c] + "<br>mean " + fixed(mean[c], 2) + "<br>" + (counts_from_zero ? "detected in " : "above zero in ") + fixed(100 * above[c], 0) + "% of cells");
      }
    }
    if (!top.empty()) {
      Js mk_js = Js::obj().set("size", Js::nums(sizes, 3)).set("color", Js::nums(colours, 3)).set("colorscale", sequential_scale()).set("cmin", 0).set("cmax", 1).set("line", Js::obj().set("width", 0.5).set("color", "#8a8984")).set("colorbar", Js::obj().set("title", Js::obj().set("text", "scaled mean").set("side", "right")).set("thickness", 12).set("len", 0.5));
      const Js f = figure(Js::arr().push(trace("scatter").set("mode", "markers").set("x", Js::strs(xs)).set("y", Js::strs(ys)).set("text", Js::strs(texts)).set("hovertemplate", "%{text}<extra></extra>").set("marker", mk_js)),
                          layout().set("margin", Js::obj().set("l", 90).set("r", 16).set("t", 10).set("b", 48)).set("xaxis", category_axis(what + " cluster", cl.levels)).set("yaxis", category_axis("", top).set("autorange", "reversed").set("tickfont", font(10.5, kInk2))).set("showlegend", Js::boolean(false)));
      const std::string note = counts_from_zero
                                   ? "The four top-ranked markers of each " + what + " cluster. Dot area: fraction of the cluster's cells with the feature detected. Colour: mean normalized value, scaled to the feature's highest cluster."
                                   : "The four top-ranked markers of each " + what + " cluster. Dot area: fraction of the cluster's cells with a normalized value above zero. Colour: mean normalized value, scaled between the feature's lowest and highest cluster.";
      s->items.push(item(id + "_dotplot", what + " markers by cluster", note, &f, nullptr, {source, rel("run/analysis.h5mu")}, std::max(420, 15 * static_cast<int>(top.size()) + 90), true));
    }
    const Js t = table_js({"Cluster", "Cells", "Top markers"}, rows, {false, true, false});
    s->items.push(item(id + "_table", "Top five " + what + " markers per cluster", "", nullptr, &t, {source}, 0, true));
    for (const auto& f : colour) {
      const std::vector<float>& col = dense.at(pos[f]);
      offered.push_back({f, std::vector<double>(col.begin(), col.end())});
    }
    return offered;
  }

  void markers() {
    if (rna_)
      for (size_t i = 0; i < rna_->var.index.size(); ++i) gene_pos_[rna_->var.index[i]] = static_cast<int32_t>(i);
    if (!rna_ || !rna_->has_x || !file_exists(path("run/tables/markers_rna.tsv")) || !m_.obs.find("rna_leiden")) return;
    Section s{"markers", "Markers", "", false, Js::arr()};
    const auto offered = marker_dots(*rna_, "run/tables/markers_rna.tsv", "rna_leiden", "markers_rna", "RNA", true, &s);
    if (has_embedding_ && !offered.empty()) {
      std::vector<std::string> opts;
      for (const auto& kv : offered) {
        add_num("gene:" + kv.first, kv.first, kv.second);
        opts.push_back("gene:" + kv.first);
      }
      embedding_groups_.push(group("Marker genes (normalized expression)", opts));
    }
    page_sections_after_embedding_.push_back(s.js());
  }

  // ---- protein
  void protein() {
    if (!protein_ || !protein_->has_x || !file_exists(path("run/tables/markers_protein.tsv")) || !m_.obs.find("protein_leiden")) return;
    Section s{"protein", "Protein", "Antibody-derived tags of the kept cells, normalized as the run record states.", false, Js::arr()};
    if (cells_.has("protein_total_counts")) {
      std::vector<double> v = cell_numbers("protein_total_counts");
      for (auto& x : v) x = std::log10(std::max(x, 0.0) + 1);
      const Js f = figure(Js::arr().push(trace("histogram").set("x", Js::nums(v, 3)).set("nbinsx", 60).set("marker", Js::obj().set("color", kHues[0])).set("hovertemplate", "%{y:,} cells<extra></extra>")),
                          layout().set("bargap", 0.05).set("xaxis", axis("Antibody UMIs per cell (log10 of UMIs + 1)")).set("yaxis", axis("Cells")).set("showlegend", Js::boolean(false)));
      s.items.push(item("protein_umis", "Antibody UMIs per cell", "Kept cells.", &f, nullptr, {rel("run/tables/cells.tsv")}));
    }
    const auto offered = marker_dots(*protein_, "run/tables/markers_protein.tsv", "protein_leiden", "markers_protein", "protein", false, &s);
    if (has_embedding_ && !offered.empty()) {
      std::vector<std::string> opts;
      for (const auto& kv : offered) {
        add_num("protein:" + kv.first, kv.first + " (protein)", kv.second);
        opts.push_back("protein:" + kv.first);
      }
      embedding_groups_.push(group("Marker proteins (normalized)", opts));
    }
    page_sections_after_embedding_.push_back(s.js());
  }

  // ---- identity tags counted beside the cells: hashtags, state tags. Counts are shown as counted; no call is made here.
  void identity() {
    Section s{"identity", "Sample and state tags", "Tag modalities counted with the cells. The table and the colours show the counts; the report makes no assignment of its own.", false, Js::arr()};
    for (const auto& name : {std::string("hash"), std::string("state")}) {
      const AnnData* mod = find_named(m_.mods, name);
      if (!mod || mod->n_obs() != static_cast<int64_t>(n_) || mod->n_vars() == 0 || mod->n_vars() > 64) continue;
      const CsrMatrix& x = mod->counts();
      if (x.n_rows != static_cast<int64_t>(n_)) continue;
      const size_t features = static_cast<size_t>(mod->n_vars());
      std::vector<std::vector<double>> col(features, std::vector<double>(n_, 0));
      for (size_t r = 0; r < n_; ++r)
        for (int64_t k = x.indptr[r]; k < x.indptr[r + 1]; ++k) col[static_cast<size_t>(x.indices[static_cast<size_t>(k)])][r] = x.data[static_cast<size_t>(k)];
      std::vector<std::vector<Js>> rows;
      for (size_t j = 0; j < features; ++j) {
        double total = 0;
        std::vector<double> positive;
        for (double v : col[j]) {
          total += v;
          if (v > 0) positive.push_back(v);
        }
        rows.push_back({mod->var.index[j], with_commas(static_cast<double>(positive.size())), percent(static_cast<double>(positive.size()) / static_cast<double>(n_)), with_commas(total), positive.empty() ? std::string() : with_commas(median(positive))});
      }
      const std::string what = name == "hash" ? "Hashtags" : "State tags";
      const Js t = table_js({"Tag", "Cells with a UMI", "Share of kept cells", "UMIs", "Median UMIs in those cells"}, rows);
      s.items.push(item("tags_" + name, what, "Kept cells, by tag.", nullptr, &t, {rel("run/analysis.h5mu")}));
      if (!has_embedding_) continue;
      std::vector<std::string> opts;
      if (features > 2) {   // many tags: the tag with the most UMIs in each cell
        std::vector<std::string> topmost(n_);
        for (size_t r = 0; r < n_; ++r) {
          double best = 0;
          for (size_t j = 0; j < features; ++j)
            if (col[j][r] > best) {
              best = col[j][r];
              topmost[r] = mod->var.index[j];
            }
        }
        add_cat(name + ":top", name == "hash" ? "Hashtag with the most UMIs" : "State tag with the most UMIs", categorical(topmost, false), false);
        opts.push_back(name + ":top");
      } else {
        for (size_t j = 0; j < features; ++j) {
          std::vector<double> v = col[j];
          for (auto& u : v) u = std::log10(u + 1);
          add_num(name + ":" + mod->var.index[j], mod->var.index[j] + " UMIs (log10 of UMIs + 1)", v);
          opts.push_back(name + ":" + mod->var.index[j]);
        }
      }
      embedding_groups_.push(group(what, opts));
    }
    if (!s.items.empty_container()) page_sections_after_embedding_.push_back(s.js());
  }

  // ---- regulatory
  void regulatory() {
    if (!fs::exists(path("regulatory"))) return;
    Section s{"regulatory", "Regulatory analysis", "", false, Js::arr()};
    if (file_exists(path("regulatory/motif_scores.h5ad"))) {
      const AnnData z = read_h5ad(path("regulatory/motif_scores.h5ad"));
      const std::string source = rel("regulatory/motif_scores.h5ad");
      const size_t motifs = static_cast<size_t>(z.n_vars());
      std::vector<std::string> name(motifs);
      const Column* mn = z.var.find("motif_name");
      for (size_t j = 0; j < motifs; ++j) name[j] = mn ? mn->text(j) : z.var.index[j];
      // Standard deviation across cells of each motif's z-score (zeros of the sparse matrix included).
      std::vector<double> sum(motifs, 0), sq(motifs, 0);
      for (size_t k = 0; k < z.X.data.size(); ++k) {
        const double v = z.X.data[k];
        if (!std::isfinite(v)) continue;
        sum[static_cast<size_t>(z.X.indices[k])] += v;
        sq[static_cast<size_t>(z.X.indices[k])] += v * v;
      }
      const double cells = static_cast<double>(z.n_obs());
      std::vector<double> sd(motifs, 0);
      for (size_t j = 0; j < motifs; ++j) sd[j] = cells > 1 ? std::sqrt(std::max(0.0, (sq[j] - sum[j] * sum[j] / cells) / (cells - 1))) : 0;
      std::vector<size_t> order(motifs);
      for (size_t j = 0; j < motifs; ++j) order[j] = j;
      std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return sd[a] > sd[b]; });
      std::vector<double> x, y;
      std::vector<std::string> names;
      std::string listed = "<b>Most variable</b>";
      for (size_t r = 0; r < motifs; ++r) {
        x.push_back(static_cast<double>(r + 1));
        y.push_back(sd[order[r]]);
        names.push_back(name[order[r]] + " (" + z.var.index[order[r]] + ")");
        if (r < 10) listed += "<br>" + std::to_string(r + 1) + ". " + name[order[r]];
      }
      const Js note = Js::obj().set("xref", "paper").set("yref", "paper").set("x", 0.98).set("y", 0.98).set("xanchor", "right").set("yanchor", "top").set("align", "left").set("showarrow", Js::boolean(false)).set("font", font(11, kInk2)).set("bordercolor", "#e3e2dd").set("borderwidth", 1).set("borderpad", 6).set("bgcolor", "#ffffff").set("text", listed);
      const Js f = figure(Js::arr().push(trace("scatter").set("mode", "markers").set("x", Js::nums(x)).set("y", Js::nums(y)).set("text", Js::strs(names)).set("hovertemplate", "%{text}<br>rank %{x}<br>variability %{y:.2f}<extra></extra>").set("marker", marker(5, kHues[0]))),
                          layout().set("xaxis", axis("Motif rank")).set("yaxis", axis("Variability")).set("showlegend", Js::boolean(false)).set("annotations", Js::arr().push(note)));
      s.items.push(item("motif_variability", "Motif variability", "Standard deviation across cells of each motif's deviation z-score, ranked. The ten most variable motifs are listed.", &f, nullptr, {source}));
      if (has_embedding_ && z.n_obs() == static_cast<int64_t>(n_) && z.obs.index == m_.obs.index) {
        std::vector<int32_t> wanted;
        for (size_t r = 0; r < motifs && r < 10; ++r) wanted.push_back(static_cast<int32_t>(order[r]));
        const auto dense = dense_columns(z.X, wanted);
        std::vector<std::string> opts;
        for (int32_t j : wanted) {
          const std::vector<float>& col = dense.at(j);
          const std::string key = "motif:" + z.var.index[static_cast<size_t>(j)];
          add_num(key, name[static_cast<size_t>(j)] + " motif", std::vector<double>(col.begin(), col.end()));
          opts.push_back(key);
        }
        embedding_groups_.push(group("Motif deviation (z-score)", opts));
      }
      if (file_exists(path("regulatory/tables/motif_markers.tsv"))) {
        const Table mm = read_table(path("regulatory/tables/motif_markers.tsv"), {"group", "feature", "rank", "mean_in"});
        std::unordered_map<std::string, std::string> shown;
        for (size_t j = 0; j < motifs; ++j) shown[z.var.index[j]] = name[j];
        std::set<std::string, NaturalLess> groups(mm["group"].begin(), mm["group"].end());
        std::map<std::string, std::vector<std::pair<int, std::string>>> ranked;
        std::map<std::pair<std::string, std::string>, double> value;
        for (size_t i = 0; i < mm.rows; ++i) {
          ranked[mm["group"][i]].push_back({static_cast<int>(to_number(mm["rank"][i])), mm["feature"][i]});
          value[{mm["group"][i], mm["feature"][i]}] = to_number(mm["mean_in"][i]);
        }
        std::vector<std::string> pick;
        for (const auto& g : groups) {
          auto& v = ranked[g];
          std::sort(v.begin(), v.end());
          for (size_t k = 0; k < v.size() && k < 3; ++k)
            if (std::find(pick.begin(), pick.end(), v[k].second) == pick.end()) pick.push_back(v[k].second);
        }
        std::vector<std::string> gl(groups.begin(), groups.end()), yl;
        Js zrows = Js::arr();
        std::vector<double> all;
        for (const auto& f : pick) {
          std::vector<double> row;
          for (const auto& g : gl) {
            const auto it = value.find({g, f});
            row.push_back(it == value.end() ? kNaN : it->second);
            if (it != value.end() && std::isfinite(it->second)) all.push_back(std::fabs(it->second));
          }
          zrows.push(Js::nums(row, 3));
          yl.push_back(shown.count(f) ? shown[f] : f);
        }
        const double lim = all.empty() ? 1 : quantile(all, 0.98);
        const Js f = figure(Js::arr().push(trace("heatmap").set("x", Js::strs(gl)).set("y", Js::strs(yl)).set("z", zrows).set("colorscale", diverging_scale()).set("zmid", 0).set("zmin", -lim).set("zmax", lim).set("xgap", 2).set("ygap", 2).set("colorbar", Js::obj().set("title", Js::obj().set("text", "mean z").set("side", "right")).set("thickness", 12).set("len", 0.6)).set("hovertemplate", "%{y}, cluster %{x}<br>mean z %{z:.2f}<extra></extra>")),
                            layout().set("margin", Js::obj().set("l", 110).set("r", 16).set("t", 10).set("b", 48)).set("xaxis", axis("Cluster").set("type", "category")).set("yaxis", axis("").set("type", "category").set("autorange", "reversed").set("tickfont", font(10.5, kInk2))));
        s.items.push(item("motif_by_cluster", "Motif deviation by cluster", "Mean deviation z-score in each cluster, for the three top-ranked motifs of every cluster.", &f, nullptr, {rel("regulatory/tables/motif_markers.tsv")}, std::max(380, 16 * static_cast<int>(pick.size()) + 90)));
      }
    }
    if (file_exists(path("regulatory/tables/peak_gene_links.tsv"))) {
      const Table lk = read_table(path("regulatory/tables/peak_gene_links.tsv"));
      const std::string qc = lk.has("padj") ? "padj" : lk.has("pval") ? "pval" : lk.has("pvalue") ? "pvalue" : "";
      const std::string rc = lk.has("correlation") ? "correlation" : lk.has("score") ? "score" : "";
      if (!qc.empty() && !rc.empty() && lk.has("distance_to_tss") && lk.has("gene") && lk.has("peak")) {
        const std::vector<double> d = lk.num("distance_to_tss"), r = lk.num(rc), q = lk.num(qc);
        Js data = Js::arr();
        for (int sig = 1; sig >= 0; --sig) {
          std::vector<double> x, y;
          std::vector<std::string> t;
          for (size_t i = 0; i < lk.rows; ++i)
            if ((q[i] < 0.05) == (sig == 1)) {
              x.push_back(d[i] / 1000);
              y.push_back(r[i]);
              t.push_back(lk["gene"][i] + " — " + lk["peak"][i]);
            }
          const std::string label = sig ? std::string(qc == "padj" ? "adjusted P" : "P") + " < 0.05 (" + with_commas(static_cast<double>(x.size())) + ")" : "other tested links (" + with_commas(static_cast<double>(x.size())) + ")";
          data.push(trace("scatter").set("mode", "markers").set("name", label).set("x", Js::nums(x)).set("y", Js::nums(y)).set("text", Js::strs(t)).set("hovertemplate", "%{text}<br>%{x:.1f} kb from the TSS<br>correlation %{y:.2f}<extra></extra>").set("marker", marker(6, sig ? kHues[1] : kGrey).set("line", Js::obj().set("width", 1).set("color", "#ffffff"))));
        }
        const Js f = figure(data, layout().set("xaxis", axis("Distance from TSS (kb)")).set("yaxis", axis("Correlation")));
        s.items.push(item("peak_gene_links", "Peak-gene links", "Correlation between a peak's accessibility and a gene's expression, by the peak's distance from the gene's TSS.", &f, nullptr, {rel("regulatory/tables/peak_gene_links.tsv")}));
      }
    }
    // The enrichment of groups of regions (one table per group), when that is the regulatory stage.
    std::map<std::string, std::string, NaturalLess> enrichment;
    if (fs::exists(path("regulatory/tables")))
      for (const auto& e : fs::directory_iterator(path("regulatory/tables"))) {
        const std::string f = e.path().filename().string();
        if (starts_with(f, "motif_enrichment_") && ends_with(f, ".tsv")) enrichment[f.substr(17, f.size() - 21)] = e.path().string();
      }
    if (!enrichment.empty()) {
      std::vector<std::string> gl, pick, used;
      std::map<std::pair<std::string, std::string>, double> value;
      for (const auto& kv : enrichment) {
        const Table t = read_table(kv.second, {"name", "log2(fold change)", "adjusted p-value"});
        if (!t.has("name") || !t.has("log2(fold change)") || !t.has("adjusted p-value")) continue;
        used.push_back(src(kv.second));
        gl.push_back(kv.first);
        const std::vector<double> lf = t.num("log2(fold change)"), q = t.num("adjusted p-value");
        std::vector<size_t> order;
        for (size_t i = 0; i < t.rows; ++i) {
          value[{kv.first, t["name"][i]}] = lf[i];
          if (q[i] < 0.05 && std::isfinite(lf[i])) order.push_back(i);
        }
        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return lf[a] > lf[b]; });
        for (size_t k = 0; k < order.size() && k < 3; ++k)
          if (std::find(pick.begin(), pick.end(), t["name"][order[k]]) == pick.end()) pick.push_back(t["name"][order[k]]);
      }
      if (!pick.empty()) {
        Js zrows = Js::arr();
        std::vector<double> all;
        for (const auto& f : pick) {
          std::vector<double> row;
          for (const auto& g : gl) {
            const auto it = value.find({g, f});
            row.push_back(it == value.end() ? kNaN : it->second);
            if (it != value.end() && std::isfinite(it->second)) all.push_back(std::fabs(it->second));
          }
          zrows.push(Js::nums(row, 3));
        }
        const double lim = all.empty() ? 1 : quantile(all, 0.98);
        const Js f = figure(Js::arr().push(trace("heatmap").set("x", Js::strs(gl)).set("y", Js::strs(pick)).set("z", zrows).set("colorscale", diverging_scale()).set("zmid", 0).set("zmin", -lim).set("zmax", lim).set("xgap", 2).set("ygap", 2).set("colorbar", Js::obj().set("title", Js::obj().set("text", "log2 fold").set("side", "right")).set("thickness", 12).set("len", 0.6)).set("hovertemplate", "%{y}, cluster %{x}<br>log2 fold %{z:.2f}<extra></extra>")),
                            layout().set("margin", Js::obj().set("l", 110).set("r", 16).set("t", 10).set("b", 48)).set("xaxis", axis("Cluster").set("type", "category")).set("yaxis", axis("").set("type", "category").set("autorange", "reversed").set("tickfont", font(10.5, kInk2))));
        s.items.push(item("motif_enrichment", "Motif enrichment in marker regions", "log2 fold enrichment of each motif in the marker regions of every cluster, for the three most enriched motifs of each cluster (adjusted P < 0.05).", &f, nullptr, used, std::max(380, 16 * static_cast<int>(pick.size()) + 90), true));
      }
    }
    if (!s.items.empty_container()) page_sections_after_embedding_.push_back(s.js());
  }

  // ---- coverage tracks: the signal around each cluster's top marker peak
  void tracks() {
    if (!file_exists(path("run/tables/coverage_tracks.tsv")) || !file_exists(path("run/tables/markers_atac.tsv"))) return;
    const Table tr = read_table(path("run/tables/coverage_tracks.tsv"));
    const Table mk = read_table(path("run/tables/markers_atac.tsv"), {"group", "feature", "rank"});
    if (!tr.rows || !mk.rows || !tr.has("file") || !tr.has("track")) return;
    // One region per marker group: its top-ranked peak with 5 kb on each side.
    std::map<std::string, std::pair<int, std::string>, NaturalLess> best;
    for (size_t i = 0; i < mk.rows; ++i) {
      const int rank = static_cast<int>(to_number(mk["rank"][i]));
      const auto it = best.find(mk["group"][i]);
      if (it == best.end() || rank < it->second.first) best[mk["group"][i]] = {rank, mk["feature"][i]};
    }
    struct Region {
      std::string label, chrom;
      uint32_t start, end, peak_start, peak_end;
    };
    std::vector<Region> regions;
    std::set<std::string> seen;
    for (const auto& kv : best) {
      const std::string& peak = kv.second.second;
      const size_t colon = peak.rfind(':'), dash = peak.rfind('-');
      if (colon == std::string::npos || dash == std::string::npos || dash < colon || !seen.insert(peak).second) continue;
      const double a = to_number(peak.substr(colon + 1, dash - colon - 1)), b = to_number(peak.substr(dash + 1));
      if (!(a >= 0) || !(b > a)) continue;
      const uint32_t ps = static_cast<uint32_t>(a), pe = static_cast<uint32_t>(b);
      regions.push_back({"Top marker peak of cluster " + kv.first + ": " + peak, peak.substr(0, colon), ps > 5000 ? ps - 5000 : 0, pe + 5000, ps, pe});
      if (regions.size() == 24) break;
    }
    if (regions.empty()) return;
    const int bins = 240;
    Js tracks = Js::arr(), values = Js::arr(), region_js = Js::arr();
    std::vector<std::string> used;
    // A track has the colour of its cluster in the embedding (the place of the cluster's number in the
    // palette), whichever clusters have a track.
    std::vector<size_t> colour_of(tr.rows);
    size_t n_colours = tr.rows;
    for (size_t t = 0; t < tr.rows; ++t) {
      colour_of[t] = t;
      const double g = tr.has("group") ? to_number(tr["group"][t]) : kNaN;
      if (g >= 0 && g < 1e6 && g == std::floor(g)) colour_of[t] = static_cast<size_t>(g);
      n_colours = std::max(n_colours, colour_of[t] + 1);
    }
    const std::vector<std::string> colours = palette(n_colours);
    // Clusters under the smallest size of the run stage have no track.
    std::string without_track;
    const Value* coverage = at(results_, {"coverage_tracks"});
    const Value* small = at(coverage, {"cells_of_groups_without_track"});
    if (small && small->kind() == Value::Kind::IntArray && !small->as_int_array().empty()) {
      int64_t cells = 0;
      for (int64_t c : small->as_int_array()) cells += c;
      const size_t n = small->as_int_array().size();
      without_track = " " + std::to_string(n) + (n == 1 ? " cluster" : " clusters") + " with fewer than " + text(at(coverage, {"min_cells"})) + " cells (" +
                      std::to_string(cells) + (cells == 1 ? " cell" : " cells") + " in all) " + (n == 1 ? "has no track; its" : "have no track; their") +
                      " cells are in the all-cells track.";
    }
    std::vector<std::unique_ptr<BigWigReader>> readers;
    for (size_t t = 0; t < tr.rows; ++t) {
      const std::string file = path("run/" + tr["file"][t]);
      if (!file_exists(file)) return;
      readers.emplace_back(new BigWigReader(file));
      const bool all = tr["track"][t] == "all_cells";
      tracks.push(Js::obj().set("name", all ? std::string("all cells") : "cluster " + (tr.has("group") ? tr["group"][t] : tr["track"][t])).set("cells", to_number(tr.has("cells") ? tr["cells"][t] : "")).set("colour", all ? std::string("#52514e") : colours[colour_of[t]]));
    }
    for (auto& r : regions) {
      Js per_track = Js::arr();
      for (auto& reader : readers) {
        uint32_t length = 0;
        for (const auto& c : reader->chroms())
          if (c.first == r.chrom) length = c.second;
        if (!length) {
          per_track.push(Js::arr());
          continue;
        }
        r.end = std::min(r.end, length);
        per_track.push(Js::nums(reader->binned_mean(r.chrom, r.start, r.end, bins), 3));
      }
      values.push(per_track);
      region_js.push(Js::obj().set("label", r.label).set("chrom", r.chrom).set("start", static_cast<int64_t>(r.start)).set("end", static_cast<int64_t>(r.end)).set("peak", Js::arr().push(static_cast<int64_t>(r.peak_start)).push(static_cast<int64_t>(r.peak_end))));
    }
    const std::string normalization = tr.has("normalization") && tr["normalization"][0] == "cpm" ? "insertions per million insertions of the track, per bin" : "insertions per bin";
    page_.tracks = Js::obj().set("regions", region_js).set("tracks", tracks).set("values", values).set("bins", bins).set("unit", normalization).set("note", "Signal of the coverage tracks (" + std::string(tr.has("bin") ? tr["bin"][0] : "") + " bp bins), averaged in " + std::to_string(bins) + " windows across the region. The shaded band is the peak. The bigWig files are under tracks/." + without_track).set("sources", Js::strs({rel("run/tables/coverage_tracks.tsv"), rel("run/tables/markers_atac.tsv")}));
    page_.has_tracks = true;
    Section s{"tracks", "Coverage tracks", "Accessibility around the top marker peak of each cluster, one row per track.", false, Js::arr()};
    page_sections_after_embedding_.push_back(s.js());
  }

  // ---- perturbation
  // One table of tests of targets against features: the association stage's, or the perturbation stage's own.
  struct Assoc {
    std::string id, kind, modality, axis;   // id: <kind>_<modality>; kind: association | effects
    double alpha = 0.1;                     // the level a test is called at
    std::string label, source;
    std::vector<std::string> target, feature;
    std::vector<double> p, q, ratio, model, se;
    std::vector<char> discovery, negative, screened;
    bool inclusive = false;
    bool hit(size_t i) const { return inclusive ? q[i] <= alpha : q[i] < alpha; }
  };
  struct Target {
    int64_t cells = 0, perturbed = -1;
    int64_t classified = 0;   // cells with this target only that have a Mixscape class
    double own = kNaN, own_p = kNaN, promoter = kNaN, promoter_p = kNaN;
    std::map<std::string, std::pair<int64_t, int64_t>> tests;   // modality -> tests, discoveries
    bool tested() const {
      for (const auto& kv : tests)
        if (kv.second.first) return true;
      return false;
    }
  };

  Js qq_figure(std::vector<double> p) {
    p.erase(std::remove_if(p.begin(), p.end(), [](double x) { return !(x > 0) || !std::isfinite(x); }), p.end());
    std::sort(p.begin(), p.end());
    std::vector<double> ex, ob;
    for (size_t i : thin_sorted(p.size(), 300, 1500)) {
      ex.push_back(-std::log10((static_cast<double>(i) + 0.5) / static_cast<double>(p.size())));
      ob.push_back(-std::log10(p[i]));
    }
    const double top = ex.empty() ? 1 : 1.05 * ex.front();
    Js data = Js::arr();
    data.push(trace("scatter").set("mode", "lines").set("x", Js::arr().push(0).push(top)).set("y", Js::arr().push(0).push(top)).set("line", Js::obj().set("color", "#8a8984").set("width", 1).set("dash", "dot")).set("hoverinfo", "skip").set("showlegend", Js::boolean(false)));
    data.push(trace("scatter").set("mode", "markers").set("x", Js::nums(ex)).set("y", Js::nums(ob)).set("marker", marker(5, kHues[0])).set("showlegend", Js::boolean(false)).set("hovertemplate", "expected %{x:.2f}<br>observed %{y:.2f}<extra></extra>"));
    return figure(data, layout().set("xaxis", axis("Expected −log10 P").set("range", Js::arr().push(0).push(top))).set("yaxis", axis("Observed −log10 P").set("rangemode", "tozero")));
  }

  // A volcano of tests: every significant one, and the rest thinned by rank of P.
  Js volcano(const Assoc& a, const std::vector<size_t>& rows, size_t head, size_t total, bool label_top, double size) {
    std::vector<size_t> sig[2], rest;
    for (size_t i : rows) {
      if (a.hit(i)) sig[a.ratio[i] > 0].push_back(i);
      else rest.push_back(i);
    }
    std::stable_sort(rest.begin(), rest.end(), [&](size_t x, size_t y) { return a.p[x] < a.p[y]; });
    std::vector<size_t> drawn;
    for (size_t k : thin_sorted(rest.size(), head, total)) drawn.push_back(rest[k]);
    Js data = Js::arr(), notes = Js::arr();
    const auto add = [&](const std::string& name, const std::vector<size_t>& idx, const char* colour) {
      std::vector<double> x, y;
      std::vector<std::string> t;
      for (size_t i : idx) {
        x.push_back(std::max(-6.0, std::min(6.0, a.ratio[i])));
        y.push_back(-std::log10(std::max(a.p[i], 1e-300)));
        t.push_back(label_top ? a.feature[i] : a.target[i] + " → " + a.feature[i]);
      }
      const char* hover = normalisr_ && a.kind == "association" ? "%{text}<br>log2 coefficient %{x:.2f}<br>−log10 P %{y:.2f}<extra></extra>"
                                                                : "%{text}<br>log2 ratio %{x:.2f}<br>−log10 P %{y:.2f}<extra></extra>";
      data.push(trace("scatter").set("mode", "markers").set("name", name).set("x", Js::nums(x, 3)).set("y", Js::nums(y, 3)).set("text", Js::strs(t)).set("hovertemplate", hover).set("marker", marker(size, colour).set("opacity", 0.85)));
    };
    add("not significant (" + with_commas(static_cast<double>(rest.size())) + "; " + with_commas(static_cast<double>(drawn.size())) + " drawn)", drawn, kGrey);
    add("lower (" + with_commas(static_cast<double>(sig[0].size())) + ")", sig[0], kHues[0]);
    add("higher (" + with_commas(static_cast<double>(sig[1].size())) + ")", sig[1], kHues[1]);
    if (label_top) {
      std::vector<size_t> all = sig[0];
      all.insert(all.end(), sig[1].begin(), sig[1].end());
      std::stable_sort(all.begin(), all.end(), [&](size_t x, size_t y) { return a.p[x] < a.p[y]; });
      for (size_t k = 0; k < all.size() && k < 8; ++k)
        notes.push(Js::obj().set("x", std::max(-6.0, std::min(6.0, a.ratio[all[k]]))).set("y", -std::log10(std::max(a.p[all[k]], 1e-300))).set("text", a.feature[all[k]]).set("showarrow", Js::boolean(false)).set("yshift", 10).set("font", font(10, kInk2)));
    }
    return figure(data, layout().set("xaxis", axis(a.axis)).set("yaxis", axis("−log10 P")).set("annotations", notes));
  }

  void perturbation() {
    if (!has_guides_) return;
    Section q{"perturbation_qc", "Perturbation QC", "Guide capture, assignment and on-target effect, before any discovery is read.", false, Js::arr()};
    const std::vector<std::string>& gt = cells_["guide_target"];
    const std::vector<double> gcount = cell_numbers("guide_count");
    {
      std::map<int64_t, int64_t> by;
      for (double v : gcount) ++by[std::isfinite(v) ? static_cast<int64_t>(v) : 0];
      std::vector<std::string> x, t;
      std::vector<double> y;
      for (const auto& kv : by) {
        x.push_back(std::to_string(kv.first));
        y.push_back(static_cast<double>(kv.second));
        t.push_back(with_commas(static_cast<double>(kv.second)));
      }
      const Js f = figure(Js::arr().push(trace("bar").set("x", Js::strs(x)).set("y", Js::nums(y, 9)).set("marker", Js::obj().set("color", kHues[0])).set("text", Js::strs(t)).set("textposition", "outside").set("cliponaxis", Js::boolean(false)).set("hovertemplate", "%{x} guides: %{y:,} cells<extra></extra>")),
                          layout().set("xaxis", axis("Guides called").set("type", "category")).set("yaxis", axis("Cells")).set("showlegend", Js::boolean(false)));
      q.items.push(item("guides_per_cell", "Guides called per cell", "Kept cells by the number of guides called in them.", &f, nullptr, {rel("run/tables/cells.tsv")}));
    }
    if (!guide_sweep_.empty() && file_exists(guide_sweep_)) {
      const Table sw = read_table(guide_sweep_);
      if (sw.has("fdr") && sw.has("min_umi") && sw.has("assignment_rate")) {
        const std::vector<double> f = sw.num("fdr"), mu = sw.num("min_umi"), ar = sw.num("assignment_rate");
        std::set<double> levels(mu.begin(), mu.end());
        Js data = Js::arr();
        size_t k = 0;
        for (double level : levels) {
          if (k == 4) break;
          std::vector<std::pair<double, double>> pts;
          for (size_t i = 0; i < sw.rows; ++i)
            if (mu[i] == level) pts.push_back({f[i], 100 * ar[i]});
          std::sort(pts.begin(), pts.end());
          std::vector<double> x, y;
          for (const auto& pnt : pts) {
            x.push_back(pnt.first);
            y.push_back(pnt.second);
          }
          data.push(trace("scatter").set("mode", "lines+markers").set("name", "at least " + general(level, 3) + (level > 1 ? " UMIs" : " UMI")).set("x", Js::nums(x)).set("y", Js::nums(y)).set("line", Js::obj().set("color", kHues[k]).set("width", 2)).set("marker", Js::obj().set("size", 7)));
          ++k;
        }
        const Js fig = figure(data, layout().set("xaxis", axis("False-discovery threshold").set("type", "log").set("exponentformat", "power")).set("yaxis", axis("Cells with a guide call (%)").set("rangemode", "tozero")));
        q.items.push(item("guide_fdr_sweep", "Guide assignment rate by threshold", "Share of called cells with a guide call as the false-discovery threshold and the minimum guide UMIs change.", &fig, nullptr, {src(guide_sweep_)}));
      }
    }
    // Cells whose guides name one target.
    single_.assign(n_, 0);
    std::map<std::string, int64_t> per;
    for (size_t i = 0; i < n_; ++i) {
      single_[i] = !gt[i].empty() && gt[i].find('|') == std::string::npos;
      if (single_[i]) ++per[gt[i]];
    }
    if (high_moi_ && !target_guides_.empty()) {
      per.clear();
      std::map<std::string, std::string> target;
      for (const auto& entry : target_guides_) {
        per[entry.first] = 0;
        for (const auto& g : entry.second) target.emplace(g, entry.first);
      }
      const auto& fixed = cells_["guide_call"];
      for (size_t i = 0; i < n_; ++i) {
        for (const auto& g : split(fixed[i], '|')) {
          const auto it = target.find(g);
          if (it != target.end() && carriers_[it->second].insert(i).second) ++per[it->second];
        }
      }
    }
    std::vector<std::string> order;
    for (const auto& kv : per) order.push_back(kv.first);
    std::stable_sort(order.begin(), order.end(), [&](const std::string& a, const std::string& b) { return per[a] > per[b]; });
    {
      Js data = Js::arr();
      const auto bar = [&](const std::string& name, const std::string& cls, bool unclassified, const char* colour) {
        std::vector<double> y;
        for (const auto& t : order) {
          if (high_moi_ && !target_guides_.empty()) {
            int64_t c = per[t];
            if (!mix_class_.empty()) {
              c = 0;
              for (size_t i : carriers_[t])
                c += unclassified ? (mix_class_[i] != perturbed_ && mix_class_[i] != "NP" && mix_class_[i] != "NT") : mix_class_[i] == cls;
            }
            y.push_back(static_cast<double>(c));
            continue;
          }
          int64_t c = 0;
          for (size_t i = 0; i < n_; ++i)
            if (single_[i] && gt[i] == t && (mix_class_.empty() || (unclassified ? (mix_class_[i] != perturbed_ && mix_class_[i] != "NP" && mix_class_[i] != "NT") : mix_class_[i] == cls))) ++c;
          y.push_back(static_cast<double>(c));
        }
        data.push(trace("bar").set("name", name).set("x", Js::strs(order)).set("y", Js::nums(y, 9)).set("marker", Js::obj().set("color", colour)));
      };
      std::string note = high_moi_ ? "Each cell counts once for each target it carries." : "Kept cells whose guides name one target.";
      std::vector<std::string> from = {rel("run/tables/cells.tsv")};
      if (mix_class_.empty()) {
        bar("cells", "", false, kHues[0]);
      } else {
        bar(perturbed_, perturbed_, false, kHues[0]);
        bar("NP", "NP", false, kHues[1]);
        bar("NT", "NT", false, kHues[2]);
        bar("not classified", "", true, kGrey);
        note = high_moi_ && !target_guides_.empty()
                   ? "Each cell counts once for each target it carries, by Mixscape class: perturbed (" + perturbed_ + "), not perturbed (NP), non-targeting (NT). Mixscape labels a cell only when all its guides hit one target."
                   : "Kept cells whose guides name one target, by Mixscape class: perturbed (" + perturbed_ + "), not perturbed (NP), non-targeting (NT).";
        from.push_back(rel("perturbation/tables/cells.tsv"));
      }
      const Js f = figure(data, layout().set("barmode", "stack").set("bargap", 0.25).set("xaxis", axis("Target").set("type", "category").set("tickangle", -60).set("tickfont", font(10, kInk2))).set("yaxis", axis("Cells")).set("margin", Js::obj().set("l", 60).set("r", 16).set("t", 10).set("b", 90)));
      q.items.push(item("cells_per_target", "Cells per target", note, &f, nullptr, from, 0, true));
    }
    for (const auto& t : order) {
      Target& d = targets_[t];
      d.cells = per[t];
      if (!mix_class_.empty()) {
        d.perturbed = 0;
        for (size_t i = 0; i < n_; ++i)
          if (single_[i] && gt[i] == t) {
            d.perturbed += mix_class_[i] == perturbed_;
            d.classified += !mix_class_[i].empty();
          }
      }
    }
    for (const auto& mod : {std::string("rna"), std::string("atac")}) {
      const auto base = std::string("association/") + (families_.empty() ? "" : mod + "/");
      const std::string file = base + "association_" + mod + "_positive/tables/association_" + mod + "_positive.tsv";
      if (!file_exists(path(file))) continue;
      const Table t = read_table(path(file), {"target", "log2fc", "log2fc_se", "p_value", "feature_name", "feature_id"});
      const std::vector<double> lf = t.num("log2fc"), se = t.num("log2fc_se"), p = t.num("p_value");
      std::vector<size_t> idx;
      for (size_t i = 0; i < t.rows; ++i) {
        Target& d = targets_[t["target"][i]];
        (mod == "rna" ? d.own : d.promoter) = lf[i];
        (mod == "rna" ? d.own_p : d.promoter_p) = p[i];
        if (std::isfinite(lf[i])) idx.push_back(i);
      }
      if (idx.empty()) continue;
      std::stable_sort(idx.begin(), idx.end(), [&](size_t a, size_t b) { return lf[a] < lf[b]; });
      std::vector<std::string> names;
      for (size_t i : idx) names.push_back(t["target"][i]);
      std::reverse(names.begin(), names.end());
      Js data = Js::arr();
      for (int sig = 1; sig >= 0; --sig) {
        std::vector<double> x, e;
        std::vector<std::string> y, hover;
        for (size_t i : idx)
          if ((p[i] < 0.05) == (sig == 1)) {
            x.push_back(lf[i]);
            e.push_back(1.96 * se[i]);
            y.push_back(t["target"][i]);
            hover.push_back((t.has("feature_name") ? t["feature_name"][i] : t["feature_id"][i]) + "<br>P = " + general(p[i]));
          }
        data.push(trace("scatter").set("mode", "markers").set("name", sig ? "P < 0.05" : "P ≥ 0.05").set("y", Js::strs(y)).set("x", Js::nums(x)).set("error_x", Js::obj().set("type", "data").set("array", Js::nums(e)).set("color", "#8a8984").set("thickness", 1.2).set("width", 0)).set("text", Js::strs(hover)).set("hovertemplate", normalisr_ ? "%{y}: log2 coefficient %{x:.2f}<br>%{text}<extra></extra>" : "%{y}: log2 fold change %{x:.2f}<br>%{text}<extra></extra>").set("marker", marker(9, sig ? kHues[0] : kGrey)));
      }
      const Js f = figure(data, layout().set("margin", Js::obj().set("l", 90).set("r", 16).set("t", 10).set("b", 48)).set("xaxis", axis(normalisr_ ? "Normalisr coefficient in log2 units" : high_moi_ ? "log2 fold change against cells without the target" : "log2 fold change against non-targeting cells").set("zeroline", Js::boolean(true)).set("zerolinecolor", "#8a8984")).set("yaxis", category_axis("", names).set("tickfont", font(10.5, kInk2))));
      q.items.push(item("on_target_" + mod, mod == "rna" ? "On-target effect: the target's own gene" : "On-target effect: accessibility at the target's promoter", "One point per target, with a 95% interval. A guide that represses should lower its own target.", &f, nullptr, {rel(file)}, std::max(380, 17 * static_cast<int>(idx.size()) + 90)));
    }
    page_sections_last_.push_back(q.js());

    Section d{"perturbation_results", "Perturbation results",
              normalisr_ ? "Normalisr tests RNA associations using linear regression with BH adjustment at " + general(alpha_, 3) +
                            " within each family. The perturbation stage reports its own differential tests." :
              "Tests of each target against features: the association stage's (conditional resampling; BH at " + general(alpha_, 3) + "), where it ran, with its negative controls first, and the perturbation stage's own differential tests.",
              false, Js::arr()};
    if (high_moi_ && !normalisr_) d.lead = "Each target is compared with all cells carrying none of its guides. Conditional resampling and BH adjustment are performed separately for each family.";
    if (!families_.empty() && normalisr_)
      d.lead = "Normalisr uses linear regression with a separate BH adjustment in each family.";
    Js assoc_metrics = Js::obj();
    for (const auto& mod : families_.empty() ? std::vector<std::string>{"rna", "atac"} : families_) {
      const auto assay = mod == "rna" ? "rna" : "atac";
      const auto root = std::string("association/") + (families_.empty() ? "" : mod + "/") + "association_" + assay + "/tables/";
      const std::string file = root + "association_" + assay + ".tsv";
      if (!file_exists(path(file))) {
        if (!families_.empty()) d.items.push(item("empty_" + mod, mod + " not evaluable",
            "No test could run. See the association record for the pair and cell requirements.", nullptr,
            nullptr, {rel("association/run_record.json")}));
        continue;
      }
      const std::string counts_file = root + "tail_counts.tsv";
      if (file_exists(path(counts_file))) {
        const Table counts = read_table(path(counts_file), {"fold", "valid", "before_01", "before_001",
                                         "before_0001", "after_01", "after_001", "after_0001"});
        std::vector<std::vector<Js>> rows;
        for (size_t i = 0; i < counts.rows; ++i)
          rows.push_back({counts["fold"][i], counts["valid"][i], counts["before_01"][i], counts["after_01"][i],
                          counts["before_001"][i], counts["after_001"][i], counts["before_0001"][i], counts["after_0001"][i]});
        const Js view = table_js({"Fold", "Tests", "Before 0.01", "Held out 0.01", "Before 0.001",
                                  "Held out 0.001", "Before 0.0001", "Held out 0.0001"}, rows);
        d.items.push(item("tail_counts_" + mod, "Non-targeting controls for " + mod,
                          "Counts at or below each P threshold. Each fold holds out whole guides.",
                          nullptr, &view, {rel(counts_file)}));
      }
      const Table t = read_table(path(file), {"target", "kind", "test_valid", "fit_status", "p_value", "p_adj_bh", "mean_ratio_log2", "log2fc", "log2fc_se", "feature_name", "feature_id"});
      Assoc a;
      a.id = "association_" + mod;
      a.kind = "association";
      a.modality = mod;
      a.axis = normalisr_ ? "Normalisr coefficient in log2 units" : high_moi_ ? "log2 ratio of mean counts, carriers over cells without this target" :
               "log2 ratio of mean counts, target cells over non-targeting cells";
      a.alpha = family_alpha_.count(mod) ? family_alpha_.at(mod) : alpha_;
      a.inclusive = normalisr_ || !families_.empty();
      a.label = mod == "rna" ? "gene expression" : mod == "sites" ? "on-site accessibility" :
                mod == "peaks" ? "nearby peaks" : "accessibility";
      a.source = rel(file);
      a.target = t["target"];
      a.feature = t.has("feature_name") ? t["feature_name"] : t["feature_id"];
      a.p = t.num("p_value");
      a.q = t.num("p_adj_bh");
      a.ratio = !normalisr_ && t.has("mean_ratio_log2") ? t.num("mean_ratio_log2") : t.num("log2fc");
      a.model = t.num("log2fc");
      a.se = t.num("log2fc_se");
      std::vector<double> negative_p;
      std::vector<size_t> discovery;
      int64_t false_discoveries = 0, discoveries = 0, tested = 0;
      for (size_t i = 0; i < t.rows; ++i) {
        const bool valid = t["test_valid"][i] == "True";
        a.discovery.push_back(valid && t["kind"][i] == "discovery");
        a.negative.push_back(valid && t["kind"][i] == "negative");
        if (a.negative.back()) {
          negative_p.push_back(a.p[i]);
          false_discoveries += a.hit(i);
        }
        // An unpromoted pilot stays in the BH denominator. It has no
        // confirmation P value or effect to put in a volcano plot.
        const bool screened = t["kind"][i] == "discovery" && t.has("fit_status") &&
                              t["fit_status"][i] == "not_promoted";
        a.screened.push_back(screened);
        if (a.discovery.back() || screened) {
          ++tested;
          auto& tt = targets_[a.target[i]].tests[a.id];
          ++tt.first;
          if (!a.discovery.back()) continue;
          discovery.push_back(i);
          const bool hit = a.hit(i);
          discoveries += hit;
          tt.second += hit;
        }
      }
      if (!families_.empty()) {
        std::vector<std::vector<Js>> hits;
        for (size_t i = 0; i < t.rows; ++i) {
          if ((a.discovery[i] && a.hit(i)) || mod == "sites")
            hits.push_back({a.target[i], a.feature[i], a.discovery[i] ? general(a.p[i]) :
                            a.screened[i] ? "screened" : "not tested",
                            a.discovery[i] ? general(a.q[i]) : ""});
        }
        const Js view = table_js({"Target", "Feature", "P", "Adjusted P"}, hits);
        d.items.push(item("results_" + mod, a.label, std::to_string(discoveries) + " discoveries in " +
                    std::to_string(tested) + " tests at BH " + general(a.alpha, 3) +
                    ". The source table includes every requested pair.", nullptr, &view, {a.source}));
      }
      if (!negative_p.empty()) {
        const Js f = qq_figure(negative_p);
        d.items.push(item("calibration_" + mod, "Calibration: negative controls, " + a.label, with_commas(static_cast<double>(negative_p.size())) + " tests of non-targeting guides. Points on the diagonal mean the test is calibrated. " + with_commas(static_cast<double>(false_discoveries)) + " of them pass BH at " + general(a.alpha, 3) + ".", &f, nullptr, {a.source}));
      }
      if (!discovery.empty()) {
        const Js f = volcano(a, discovery, 1500, 5000, false, 4);
        d.items.push(item("discovery_" + mod, "Discoveries: " + a.label, with_commas(static_cast<double>(tested)) + " target-feature tests; " + with_commas(static_cast<double>(discoveries)) + " pass BH at " + general(a.alpha, 3) + ".", &f, nullptr, {a.source}));
      }
      assoc_metrics.set(mod, Js::obj().set("negative_control_tests", static_cast<int64_t>(negative_p.size())).set("negative_control_tests_significant", false_discoveries).set("discovery_tests", tested).set("discoveries", discoveries).set("alpha", a.alpha));
      assoc_.push_back(std::move(a));
    }
    if (!assoc_metrics.empty_container()) metrics_.set("association", assoc_metrics);
    // The perturbation stage's own tests: each target's cells against the control cells, one table per modality.
    Tree perturbation_record;
    const bool has_record = read_json(path("perturbation/run_record.json"), &perturbation_record);
    Js effect_metrics = Js::obj();
    for (const auto& mod : {std::string("rna"), std::string("atac")}) {
      const std::string file = "perturbation/tables/" + mod + "_perturbation_effects.tsv";
      if (!file_exists(path(file))) continue;
      const Table t = read_table(path(file), {"target", "feature", "effect", "pval", "padj"});
      if (!t.rows || !t.has("target") || !t.has("feature") || !t.has("effect") || !t.has("pval") || !t.has("padj")) continue;
      Assoc a;
      a.id = "effects_" + mod;
      a.kind = "effects";
      a.modality = mod;
      a.alpha = 0.05;
      a.label = mod == "rna" ? "gene expression" : "accessibility";
      a.source = rel(file);
      a.target = t["target"];
      a.feature = t["feature"];
      a.p = t.num("pval");
      a.q = t.num("padj");
      a.ratio = t.num("effect");
      a.model = a.ratio;
      a.se.assign(t.rows, kNaN);
      a.discovery.assign(t.rows, 1);
      a.negative.assign(t.rows, 0);
      a.screened.assign(t.rows, 0);
      const std::string effect = has_record ? perturbation_record.get<std::string>("results.effects." + mod + ".effect", "") : "";
      const std::string test = has_record ? perturbation_record.get<std::string>("results.effects." + mod + ".test", "") : "";
      a.axis = "Effect, target cells against control cells" + (effect.empty() || effect.size() > 60 ? std::string() : " (" + effect + ")");
      std::vector<size_t> all(t.rows);
      int64_t called = 0;
      for (size_t i = 0; i < t.rows; ++i) {
        all[i] = i;
        const bool hit = a.hit(i);
        called += hit;
        auto& tt = targets_[a.target[i]].tests[a.id];
        ++tt.first;
        tt.second += hit;
      }
      const Js f = volcano(a, all, 1500, 5000, false, 4);
      std::vector<std::string> from = {a.source};
      if (has_record) from.push_back(rel("perturbation/run_record.json"));
      d.items.push(item("effects_" + mod, "Differential tests of the perturbation stage: " + a.label,
                        with_commas(static_cast<double>(t.rows)) + " tests of a target's cells against the control cells; " + with_commas(static_cast<double>(called)) + " pass BH at 0.05." +
                            (test.empty() ? std::string() : " Test: " + (test.size() > 220 ? test.substr(0, 220) + "…" : test) + "."),
                        &f, nullptr, from));
      effect_metrics.set(mod, Js::obj().set("tests", static_cast<int64_t>(t.rows)).set("called_bh_0_05", called));
      assoc_.push_back(std::move(a));
    }
    if (!effect_metrics.empty_container()) metrics_.set("perturbation_effects", effect_metrics);
    if (!mix_class_.empty()) {
      Js data = Js::arr();
      std::vector<std::string> shown;
      for (const auto& t : order) {
        int64_t c = 0;
        for (size_t i = 0; i < n_; ++i) c += single_[i] && gt[i] == t && (mix_class_[i] == perturbed_ || mix_class_[i] == "NP") && std::isfinite(mix_score_[i]);
        if (c >= 10) shown.push_back(t);
      }
      for (int k = 0; k < 2; ++k) {
        const std::string cls = k == 0 ? perturbed_ : "NP";
        std::vector<std::string> x;
        std::vector<double> y;
        for (size_t i = 0; i < n_; ++i)
          if (single_[i] && mix_class_[i] == cls && std::isfinite(mix_score_[i]) && std::find(shown.begin(), shown.end(), gt[i]) != shown.end()) {
            x.push_back(gt[i]);
            y.push_back(mix_score_[i]);
          }
        data.push(trace("violin").set("name", k == 0 ? "perturbed (" + perturbed_ + ")" : "not perturbed (NP)").set("x", Js::strs(x)).set("y", Js::nums(y, 3)).set("side", k == 0 ? "negative" : "positive").set("line", Js::obj().set("color", kHues[k]).set("width", 1.2)).set("fillcolor", mix(kHues[k], "#ffffff", 0.6)).set("points", Js::boolean(false)).set("spanmode", "hard").set("scalemode", "width").set("meanline", Js::obj().set("visible", Js::boolean(true))));
      }
      if (!shown.empty()) {
        const Js f = figure(data, layout().set("violinmode", "overlay").set("violingap", 0.1).set("xaxis", category_axis("Target", shown).set("tickangle", -60).set("tickfont", font(10, kInk2))).set("yaxis", axis("Perturbation score")).set("margin", Js::obj().set("l", 60).set("r", 16).set("t", 10).set("b", 90)));
        d.items.push(item("mixscape_scores", "Mixscape perturbation scores", "Each target's cells projected on its perturbation signature, split by the class Mixscape gave them.", &f, nullptr, {rel("perturbation/tables/cells.tsv")}, 0, true));
      }
    }
    std::vector<std::vector<Js>> rows;
    for (const auto& t : order) {
      if (t == "NT") continue;
      const Target& x = targets_[t];
      const auto tests = [&](const std::string& mod) {
        const auto it = x.tests.find(mod);
        return it == x.tests.end() || !it->second.first ? std::string() : with_commas(static_cast<double>(it->second.second)) + " of " + with_commas(static_cast<double>(it->second.first));
      };
      int64_t found = 0;
      for (const auto& kv : x.tests) found += kv.second.second;
      const std::string status = !x.tested() ? "not tested: too few cells" : found ? "discoveries" : "tested, no discovery";
      const Js name = x.tested() ? Js::obj().set("text", t).set("href", "targets/" + safe_name(t) + ".html") : Js(t);
      // At high MOI a target's cells include carriers of other targets, which Mixscape does not label.
      const int64_t of = high_moi_ ? x.classified : x.cells;
      rows.push_back({name, with_commas(static_cast<double>(x.cells)), x.perturbed >= 0 && of ? fixed(100.0 * static_cast<double>(x.perturbed) / static_cast<double>(of), 0) + "%" : "",
                      std::isfinite(x.own) ? signed_fixed(x.own) + " (P " + general(x.own_p) + ")" : "", std::isfinite(x.promoter) ? signed_fixed(x.promoter) + " (P " + general(x.promoter_p) + ")" : ""});
      for (const auto& a : assoc_) rows.back().push_back(tests(a.id));
      rows.back().push_back(status);
    }
    std::vector<std::string> columns = {"Target", "Cells", high_moi_ ? "Mixscape " + perturbed_ + ", of classified cells" : "Mixscape " + perturbed_,
                                        normalisr_ ? "Own gene, log2 coefficient" : "Own gene, log2 FC", "Promoter, log2 FC"};
    for (const auto& a : assoc_) columns.push_back(std::string(a.modality == "rna" ? "RNA" : a.modality == "sites" ? "Site" : a.modality == "peaks" ? "Nearby peak" : "ATAC") + (a.kind == "association" ? " association" : " differential tests"));
    columns.push_back("Status");
    std::vector<bool> numeric(columns.size(), true);
    numeric.front() = numeric.back() = false;
    const Js t = table_js(columns, rows, numeric);
    d.items.push(item("target_table", "Targets", "One row per target: support, on-target effect, and tests passed of tests made in each table. A tested target's name opens its page.", nullptr, &t, {}, 0, true));
    page_sections_last_.push_back(d.js());
    target_order_ = order;
  }

  // ---- one page per tested target
  std::string target_page(const std::string& t, const std::unordered_map<int32_t, std::vector<float>>& own_genes) {
    const Target& x = targets_[t];
    const std::vector<std::string>& gt = cells_["guide_target"];
    const std::vector<std::string>& calls = cells_["guide_call"];
    std::vector<char> mine(n_, 0), nt(n_, 0);
    for (size_t i = 0; i < n_; ++i) {
      mine[i] = high_moi_ && !target_guides_.empty() ? carriers_[t].count(i) : single_[i] && gt[i] == t;
      nt[i] = high_moi_ ? !mine[i] : single_[i] && gt[i] == "NT";
    }
    Page p;
    int64_t found = 0;
    for (const auto& kv : x.tests) found += kv.second.second;
    p.title = t;
    p.subtitle = title_ + " · target page · status: " + (found ? "discoveries" : "tested, no discovery");
    p.tiles.push(tile(with_commas(static_cast<double>(x.cells)), high_moi_ ? "cells carrying this target" : "cells with this target only"));
    if (x.perturbed >= 0 && (!high_moi_ || x.classified))
      p.tiles.push(tile(fixed(100.0 * static_cast<double>(x.perturbed) / std::max<double>(1, static_cast<double>(high_moi_ ? x.classified : x.cells)), 0) + "%",
                        high_moi_ ? "classified " + perturbed_ + " of " + with_commas(static_cast<double>(x.classified)) + " cells with a Mixscape class"
                                  : "classified " + perturbed_ + " by Mixscape"));
    p.tiles.push(tile(std::isfinite(x.own) ? signed_fixed(x.own) : "n/a", std::isfinite(x.own) ? std::string(normalisr_ ? "own gene, log2 coefficient (P " : "own gene, log2 fold change (P ") + general(x.own_p) + ")" : "own gene: not estimated"));
    p.tiles.push(tile(std::isfinite(x.promoter) ? signed_fixed(x.promoter) : "n/a", std::isfinite(x.promoter) ? "promoter accessibility, log2 FC (P " + general(x.promoter_p) + ")" : "promoter accessibility: not estimated"));
    for (const auto& a : assoc_) {
      const auto it = x.tests.find(a.id);
      if (it != x.tests.end())
        p.tiles.push(tile(with_commas(static_cast<double>(it->second.second)), std::string(a.modality == "rna" ? "RNA" : "ATAC") + (a.kind == "association" ? " association tests passed of " : " differential tests passed of ") + with_commas(static_cast<double>(it->second.first))));
    }
    // support
    Section a{"support", "Guide support and on-target effect", "How many cells carry each guide of this target, and whether the guides lower the target itself.", false, Js::arr()};
    std::set<std::string> guide_set;
    std::vector<std::vector<std::string>> cell_guides(n_);
    for (size_t i = 0; i < n_; ++i)
      if (mine[i]) {
        cell_guides[i] = split(calls[i], '|');
        for (const auto& g : cell_guides[i])
          if (!g.empty() && (!high_moi_ || target_guides_[t].count(g))) guide_set.insert(g);
      }
    const std::vector<std::string> guides(guide_set.begin(), guide_set.end());
    const auto carries = [&](size_t i, const std::string& g) { return std::find(cell_guides[i].begin(), cell_guides[i].end(), g) != cell_guides[i].end(); };
    {
      std::vector<double> y;
      std::vector<std::string> txt;
      for (const auto& g : guides) {
        int64_t c = 0;
        for (size_t i = 0; i < n_; ++i) c += mine[i] && carries(i, g);
        y.push_back(static_cast<double>(c));
        txt.push_back(with_commas(static_cast<double>(c)));
      }
      const Js f = figure(Js::arr().push(trace("bar").set("x", Js::strs(guides)).set("y", Js::nums(y, 9)).set("marker", Js::obj().set("color", kHues[0])).set("text", Js::strs(txt)).set("textposition", "outside").set("cliponaxis", Js::boolean(false))),
                          layout().set("xaxis", axis("Guide").set("type", "category")).set("yaxis", axis("Cells")).set("showlegend", Js::boolean(false)));
      a.items.push(item("guides", "Cells per guide", high_moi_ ? "Cells carrying each guide of this target. Co-carriers count for each guide." : "Cells whose guides all name this target; a cell with two of its guides counts for both.", &f, nullptr, {rel("run/tables/cells.tsv")}, 320, false, false));
    }
    const auto gp = gene_pos_.find(t);
    if (gp != gene_pos_.end() && own_genes.count(gp->second)) {
      const std::vector<float>& col = own_genes.at(gp->second);
      std::vector<std::string> xs, txt, colours;
      std::vector<double> ys;
      const auto bar = [&](const std::string& name, const std::vector<char>& in, const char* colour) {
        double sum = 0, det = 0, c = 0;
        for (size_t i = 0; i < n_; ++i)
          if (in[i]) {
            sum += col[i];
            det += col[i] > 0;
            ++c;
          }
        if (c == 0) return;
        xs.push_back(name + "<br>" + with_commas(c) + " cells");
        ys.push_back(sum / c);
        txt.push_back(fixed(100 * det / c, 0) + "% detected");
        colours.push_back(colour);
      };
      bar(high_moi_ ? "without target" : "non-targeting", nt, "#8a8984");
      for (const auto& g : guides) {
        std::vector<char> in(n_, 0);
        for (size_t i = 0; i < n_; ++i) in[i] = mine[i] && carries(i, g);
        bar(g, in, kHues[0]);
      }
      if (!mix_class_.empty())
        for (const auto& cls : {perturbed_, std::string("NP")}) {
          std::vector<char> in(n_, 0);
          for (size_t i = 0; i < n_; ++i) in[i] = mine[i] && mix_class_[i] == cls;
          bar(cls + " class", in, kHues[0]);
        }
      const Js f = figure(Js::arr().push(trace("bar").set("x", Js::strs(xs)).set("y", Js::nums(ys, 3)).set("marker", Js::obj().set("color", Js::strs(colours))).set("text", Js::strs(txt)).set("textposition", "outside").set("cliponaxis", Js::boolean(false)).set("hovertemplate", "%{x}<br>mean %{y:.3f}<br>%{text}<extra></extra>")),
                          layout().set("bargap", 0.3).set("xaxis", axis("").set("type", "category").set("tickangle", 0).set("tickfont", font(10.5, kInk2))).set("yaxis", axis("Mean normalized expression")).set("showlegend", Js::boolean(false)).set("margin", Js::obj().set("l", 60).set("r", 16).set("t", 24).set("b", 60)));
      a.items.push(item("own_gene", t + " expression", high_moi_ ? "Mean expression in cells without the target and in carriers of each guide." : "Mean normalized expression of the target gene in non-targeting cells, in the cells of each guide and in the two Mixscape classes. Each bar is labelled with the share of its cells in which the gene was detected.", &f, nullptr, {rel("run/analysis.h5mu")}, 360, false, false));
    }
    p.sections.push(a.js());
    // the tests of this target, one section per kind of table
    for (const auto& kind : {std::string("association"), std::string("effects")}) {
      Section b{kind, kind == "association" ? "Association tests" : "Differential tests of the perturbation stage",
                kind == "association" && normalisr_ ? "Normalisr uses cells without the target as controls. BH adjustment at " +
                    general(alpha_, 3) + " covers all discovery pairs passing pair QC." :
                kind == "association" && high_moi_ ? "Controls are all cells carrying none of this target's guides. Each family has its own BH adjustment." :
                kind == "association" ? "This target against every tested feature, with non-targeting cells as controls (BH at " + general(alpha_, 3) + " over all tested pairs of the modality)."
                                      : "This target's cells against the control cells, as the perturbation stage tested them (BH at 0.05 over the stage's tests of the modality).",
                false, Js::arr()};
      if (kind == "association" && !families_.empty())
        b.lead = "Each family has its own BH adjustment. Screened pairs count toward the total but have no final P value.";
      for (const auto& as : assoc_) {
        if (as.kind != kind) continue;
        std::vector<size_t> rows;
        for (size_t i = 0; i < as.target.size(); ++i)
          if (as.discovery[i] && as.target[i] == t) rows.push_back(i);
        if (as.kind == "association" && (as.modality == "sites" || (!families_.empty() && as.modality == "rna"))) {
          std::vector<std::vector<Js>> pairs;
          for (size_t i = 0; i < as.target.size(); ++i)
            if (as.target[i] == t) pairs.push_back({as.feature[i], as.discovery[i] ? general(as.p[i]) :
                                                   as.screened[i] ? "screened" : "not tested",
                                                   as.discovery[i] ? general(as.q[i]) : ""});
          const Js view = table_js({"Feature", "P", "Adjusted P"}, pairs);
          b.items.push(item("pairs_" + as.id, as.label, "All requested pairs for this target.", nullptr, &view, {as.source}));
        }
        if (rows.empty()) continue;
        std::vector<size_t> sig;
        for (size_t i : rows)
          if (as.hit(i)) sig.push_back(i);
        std::stable_sort(sig.begin(), sig.end(), [&](size_t u, size_t v) { return as.p[u] < as.p[v]; });
        const Js f = volcano(as, rows, 600, 2500, as.modality == "rna", 5);
        std::string heading = as.label;
        heading[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(heading[0])));
        // Screened pairs count in a named family's total; other runs keep the plain wording.
        const std::string note = families_.empty() && !normalisr_ && !high_moi_
            ? with_commas(static_cast<double>(rows.size())) + " tests; " + with_commas(static_cast<double>(sig.size())) + " pass."
            : with_commas(static_cast<double>(x.tests.at(as.id).first)) + " tests. " +
                  with_commas(static_cast<double>(sig.size())) + " pass at BH " + general(as.alpha, 3) + ".";
        b.items.push(item("volcano_" + as.id, heading, note, &f, nullptr, {as.source}, 0, false, false));
        if (!sig.empty()) {
          std::vector<std::vector<Js>> tr;
          for (size_t k = 0; k < sig.size() && k < 200; ++k) {
            const size_t i = sig[k];
            if (kind == "association") tr.push_back({as.feature[i], signed_fixed(std::isfinite(as.model[i]) ? as.model[i] : as.ratio[i]), fixed(as.se[i], 2), general(as.p[i]), general(as.q[i])});
            else tr.push_back({as.feature[i], signed_fixed(as.ratio[i]), general(as.p[i]), general(as.q[i])});
          }
          const Js tt = kind == "association" ? table_js({"Feature", normalisr_ ? "Coefficient in log2 units" : "log2 fold change", "SE", "P", "Adjusted P"}, tr) : table_js({"Feature", "Effect", "P", "Adjusted P"}, tr);
          b.items.push(item("response_" + as.id, "Responding features: " + as.label, "Features that pass, most significant first (at most 200 shown; the source table has all).", nullptr, &tt, {as.source}, 0, false, false));
        }
      }
      if (!b.items.empty_container()) p.sections.push(b.js());
    }
    // where the cells are
    Section c{"cells", "Where the cells are", high_moi_ ? "Cluster membership of cells with and without this target." : "Whether cells with this target sit in other clusters than non-targeting cells do, kept apart from the expression effects above.", false, Js::arr()};
    if (!joint_key_.empty()) {
      const Cat jc = categorical(m_.obs.find(joint_key_)->labels(), false);
      std::vector<double> ft(jc.levels.size(), 0), fn(jc.levels.size(), 0);
      double nm = 0, nn = 0;
      for (size_t i = 0; i < n_; ++i) {
        if (mine[i]) {
          ++ft[static_cast<size_t>(jc.codes[i])];
          ++nm;
        }
        if (nt[i]) {
          ++fn[static_cast<size_t>(jc.codes[i])];
          ++nn;
        }
      }
      for (auto& v : ft) v = 100 * v / std::max(nm, 1.0);
      for (auto& v : fn) v = 100 * v / std::max(nn, 1.0);
      Js data = Js::arr();
      data.push(trace("bar").set("name", t + " (" + with_commas(nm) + " cells)").set("x", Js::strs(jc.levels)).set("y", Js::nums(ft, 3)).set("marker", Js::obj().set("color", kHues[0])));
      data.push(trace("bar").set("name", std::string(high_moi_ ? "without target (" : "non-targeting (") + with_commas(nn) + " cells)").set("x", Js::strs(jc.levels)).set("y", Js::nums(fn, 3)).set("marker", Js::obj().set("color", kGrey)));
      const Js f = figure(data, layout().set("barmode", "group").set("bargap", 0.25).set("bargroupgap", 0.08).set("xaxis", axis("Joint cluster").set("type", "category")).set("yaxis", axis("Cells (%)")));
      c.items.push(item("composition", "Joint-cluster composition", high_moi_ ? "Share of cells with and without this target in each joint cluster." : "Share of this target's cells and of non-targeting cells in each joint cluster.", &f, nullptr, {rel("run/tables/cells.tsv")}, 340, false, false));
    }
    if (joint_xy_ && joint_xy_->rows == static_cast<int64_t>(n_)) {
      Js data = Js::arr();
      const size_t stride = std::max<size_t>(2, n_ / 5000);
      std::vector<double> x, y;
      for (size_t i = 0; i < n_; i += stride)
        if (!mine[i]) {
          x.push_back(joint_xy_->at(static_cast<int64_t>(i), 0));
          y.push_back(joint_xy_->at(static_cast<int64_t>(i), 1));
        }
      data.push(trace("scattergl").set("mode", "markers").set("name", "other cells (one in " + std::to_string(stride) + " drawn)").set("x", Js::nums(x)).set("y", Js::nums(y)).set("marker", marker(3, "#dddcd6")).set("hoverinfo", "skip"));
      const auto cls = [&](const std::string& name, int which, const char* colour) {
        std::vector<double> u, v;
        for (size_t i = 0; i < n_; ++i) {
          if (!mine[i]) continue;
          const bool kd = !mix_class_.empty() && mix_class_[i] == perturbed_, np = !mix_class_.empty() && mix_class_[i] == "NP";
          if ((which == 0 && kd) || (which == 1 && np) || (which == 2 && !kd && !np)) {
            u.push_back(joint_xy_->at(static_cast<int64_t>(i), 0));
            v.push_back(joint_xy_->at(static_cast<int64_t>(i), 1));
          }
        }
        if (!u.empty()) data.push(trace("scattergl").set("mode", "markers").set("name", name + " (" + with_commas(static_cast<double>(u.size())) + ")").set("x", Js::nums(u)).set("y", Js::nums(v)).set("marker", marker(5.5, colour)));
      };
      if (mix_class_.empty()) {
        cls(t, 2, kHues[0]);
      } else {
        cls(perturbed_ + " class", 0, kHues[0]);
        cls("NP class", 1, kHues[1]);
        cls("not classified", 2, kHues[2]);
      }
      const Js f = figure(data, layout().set("xaxis", Js::obj().set("visible", Js::boolean(false))).set("yaxis", Js::obj().set("visible", Js::boolean(false)).set("scaleanchor", "x")).set("margin", Js::obj().set("l", 6).set("r", 6).set("t", 30).set("b", 6)));
      c.items.push(item("umap", "On the joint UMAP", "Cells with this target on the joint embedding.", &f, nullptr, {rel("run/analysis.h5mu")}, 420, false, false));
    }
    if (!mix_class_.empty()) {
      Js data = Js::arr();
      for (int k = 0; k < 2; ++k) {
        const std::string name = k == 0 ? perturbed_ : "NP";
        std::vector<double> v;
        for (size_t i = 0; i < n_; ++i)
          if (mine[i] && mix_class_[i] == name && std::isfinite(mix_score_[i])) v.push_back(mix_score_[i]);
        if (!v.empty()) data.push(trace("histogram").set("name", name + " class (" + with_commas(static_cast<double>(v.size())) + ")").set("x", Js::nums(v, 3)).set("nbinsx", 40).set("marker", Js::obj().set("color", kHues[k])).set("opacity", 0.75));
      }
      if (!data.empty_container()) {
        const Js f = figure(data, layout().set("barmode", "overlay").set("xaxis", axis("Perturbation score")).set("yaxis", axis("Cells")));
        c.items.push(item("mixscape", "Mixscape perturbation score", "Each cell projected on this target's perturbation signature.", &f, nullptr, {rel("perturbation/tables/cells.tsv")}, 340, false, false));
      }
    }
    p.sections.push(c.js());
    return p.json();
  }

  // ---- methods and files
  void methods() {
    Section s{"methods", "Methods and files", "", false, Js::arr()};
    const Value* build = at(record_, {"build"});
    std::vector<std::vector<Js>> rows = {{"Executable", text(at(build, {"host", "executable"})) + " " + text(at(build, {"host", "version"}))},
                                         {"Source revision", text(at(build, {"source_revision"}))},
                                         {"Analysis library", text(at(build, {"library"})) + " " + text(at(build, {"version"}))},
                                         {"Compiler", text(at(build, {"compiler"}))},
                                         {"Threads", text(at(record_, {"threads"}))}};
    if (const Value* deps = at(build, {"dependencies"}))
      for (const auto& kv : deps->items()) rows.push_back({"Dependency: " + kv.first, text(&kv.second).substr(0, 90)});
    Js t = table_js({"Item", "Value"}, rows, {false, false});
    s.items.push(item("build", "Software", "", nullptr, &t, {rel("run/analysis.h5mu")}));
    if (const Value* opts = at(record_, {"params", "command_line_options"})) {
      rows.clear();
      for (const auto& kv : opts->items()) {
        const std::string v = text(&kv.second);
        rows.push_back({kv.first, starts_with(v, "/") ? fs::path(v).filename().string() : v});
      }
      t = table_js({"Option", "Value"}, rows, {false, false});
      s.items.push(item("settings", "Run-stage options as given", "Every other setting took its default; the run record lists all resolved values.", nullptr, &t, {rel("run/analysis.h5mu")}));
    }
    methods_ = s;
  }

  // ---- output
  std::string data_file(const std::string& name) const {
    const std::string p = std::string(MSA_DATA_DIR) + "/report/" + name;
    const auto in = open_text_input(p);
    if (!in) fail("report: missing data file " + p);
    std::ostringstream o;
    o << in->rdbuf();
    return o.str();
  }
  static std::string replace_all(std::string s, const std::string& from, const std::string& to) {
    for (size_t at = s.find(from); at != std::string::npos; at = s.find(from, at + to.size())) s.replace(at, from.size(), to);
    return s;
  }
  static std::string html_text(const std::string& s) {
    std::string out;
    for (char c : s) out += c == '&' ? "&amp;" : c == '<' ? "&lt;" : c == '>' ? "&gt;" : std::string(1, c);
    return out;
  }
  void write_page(const std::string& file, const std::string& tmpl, const std::string& title, const std::string& subtitle, const std::string& json, const std::string& assets, const std::string& back) {
    std::string h = replace_all(tmpl, "__TITLE__", html_text(title));
    h = replace_all(h, "__SUBTITLE__", html_text(subtitle));
    h = replace_all(h, "__BACK__", back);
    h = replace_all(h, "__PLOTLY_TAG__", "<script src=\"" + assets + "plotly-3.7.0.min.js\"></script>");
    const size_t at = h.find("__DATA__");
    if (at == std::string::npos) fail("report: the page template has no data slot");
    h.replace(at, 8, replace_all(json, "</", "<\\/"));
    std::ofstream o(file, std::ios::binary);
    o << h;
    if (!o) fail("report: cannot write " + file);
  }

  void write() {
    // The dataset page: embedding viewer and sections in reading order.
    if (has_embedding_) {
      page_.embedding = Js::obj().set("coords", embedding_coords_).set("panels", embedding_panels_).set("cat", cat_).set("num", cat_num_).set("labels", labels_).set("groups", embedding_groups_).set("default", embedding_default_)
                            .set("note", with_commas(static_cast<double>(n_)) + " kept cells" + (drawn_.size() < n_ ? "; " + with_commas(static_cast<double>(drawn_.size())) + " drawn" : "") + ". Cluster numbers are each modality's own.");
      page_.has_embedding = true;
      page_.sections.push(embedding_section_.js());
    }
    for (const auto& s : page_sections_after_embedding_) page_.sections.push(s);
    for (const auto& s : page_sections_last_) page_.sections.push(s);
    // Inventory: every source file of a figure.
    std::vector<std::vector<Js>> rows;
    std::string inventory = "file\tbytes\tsha256\n";
    // Target pages first, so that their sources are in the inventory of the dataset page.
    std::vector<std::string> pages;
    const std::string tmpl = data_file("template.html");
    if (!target_order_.empty() && !assoc_.empty()) {
      std::vector<int32_t> wanted;
      for (const auto& t : target_order_) {
        const auto it = gene_pos_.find(t);
        if (it != gene_pos_.end() && targets_[t].tested()) wanted.push_back(it->second);
      }
      const auto own = rna_ && rna_->has_x ? dense_columns(rna_->X, wanted) : std::unordered_map<int32_t, std::vector<float>>();
      make_dirs(join_path(out_, "targets"));
      for (const auto& t : target_order_) {
        if (t == "NT" || !targets_[t].tested()) continue;
        const std::string json = target_page(t, own);
        write_page(join_path(out_, "targets/" + safe_name(t) + ".html"), tmpl, t, title_ + " · target page", json, "../assets/", "<a href=\"../index.html\">← Dataset report</a>");
        pages.push_back(t);
      }
    }
    // The pages name the files; sizes and checksums are in inventory.tsv. An object or a record of another run of the
    // same data has other bytes (HDF5 object times, clocks), so the pages hold neither: equal results, equal pages.
    for (const auto& kv : sources_) {
      rows.push_back({kv.first});
      inventory += kv.first + "\t" + std::to_string(kv.second.first) + "\t" + kv.second.second + "\n";
    }
    const Js t = table_js({"File"}, rows, {false});
    methods_.items.push(item("inventory", "Source files of this report", "Every table, record and object a figure was drawn from. inventory.tsv, in the directory of this page, gives the size and SHA-256 of each.", nullptr, &t, {}, 0, true));
    page_.sections.push(methods_.js());
    write_page(join_path(out_, "index.html"), tmpl, page_.title, page_.subtitle, page_.json(), "assets/", "");
    {
      std::ofstream o(join_path(out_, "assets/plotly-3.7.0.min.js"), std::ios::binary);
      o << data_file("plotly-3.7.0.min.js");
      if (!o) fail("report: cannot write the plotly.js copy");
    }
    for (const auto& kv : figures_) {
      std::ofstream o(join_path(out_, "figures/" + safe_name(kv.first) + ".json"), std::ios::binary);
      o << kv.second << "\n";
    }
    {
      std::ofstream o(join_path(out_, "metrics.json"));
      o << metrics_.text() << "\n";
      std::ofstream i(join_path(out_, "inventory.tsv"));
      i << inventory;
    }
    Value& res = rec_.results();
    res["pages"] = static_cast<int64_t>(1 + pages.size());
    res["target_pages"] = pages;
    res["figures"] = static_cast<int64_t>(figures_.size());
    res["source_files"] = static_cast<int64_t>(sources_.size());
    res["cells"] = static_cast<int64_t>(n_);
    res["cells_drawn_on_embeddings"] = static_cast<int64_t>(drawn_.size());
    res["plotly_js"] = "plotly.js 3.7.0 (MIT), one copy under assets/";
    rec_.write_json(join_path(out_, "run_record.json"));
    log_info("report: " + std::to_string(1 + pages.size()) + " pages, " + std::to_string(figures_.size()) + " figures -> " + out_);
  }

  Args args_;
  RunRecord rec_;
  std::string analysis_, out_, base_, title_, knee_, solo_summary_, atac_barcodes_, guide_summary_, guide_sweep_;
  int64_t max_cells_ = 200000;
  double alpha_ = -1;
  bool normalisr_ = false, high_moi_ = false;
  std::string prior_warning_;
  int64_t held_hits_ = 0;
  std::vector<std::string> families_;
  std::map<std::string, std::set<std::string>> target_guides_;
  std::map<std::string, std::set<size_t>> carriers_;
  std::map<std::string, double> family_alpha_;
  MuData m_;
  const Value* record_ = nullptr;
  const Value* results_ = nullptr;
  const AnnData* rna_ = nullptr;
  const AnnData* atac_ = nullptr;
  const AnnData* protein_ = nullptr;
  const DenseMatrix* joint_xy_ = nullptr;
  Table cells_, before_, scored_;
  size_t n_ = 0;
  std::string joint_key_, perturbed_ = "KO";
  bool has_guides_ = false, has_embedding_ = false;
  std::vector<std::string> mix_class_;
  std::vector<double> mix_score_;
  std::vector<int> status_;
  std::vector<size_t> drawn_;
  std::vector<char> single_;
  std::unordered_map<std::string, int32_t> gene_pos_;
  std::map<std::string, std::pair<uint64_t, std::string>> sources_;
  std::map<std::string, std::string> figures_;
  std::map<std::string, Target> targets_;
  std::vector<std::string> target_order_;
  std::vector<Assoc> assoc_;
  Page page_;
  Js metrics_ = Js::obj(), cat_ = Js::obj(), cat_num_ = Js::obj(), labels_ = Js::obj(), embedding_groups_ = Js::arr(), embedding_coords_, embedding_panels_;
  std::string embedding_default_;
  Section embedding_section_, methods_;
  std::vector<Js> page_sections_after_embedding_, page_sections_last_;
};

}  // namespace

std::string report_usage() {
  return R"(multiomics-analyze report: interactive pages from the outputs of a finished analysis

  --analysis-dir DIR          The directory that holds the stages' outputs: run/ (required) and, when they
                              ran, regulatory/, perturbation/ and association/.
  --out-dir DIR               New or empty. Receives index.html, targets/, assets/, figures/, metrics.json,
                              inventory.tsv and run_record.json.
  --title TEXT                [name of the directory above --analysis-dir]
  --base-dir DIR              Paths of source files are shown relative to it [the directory above --analysis-dir].
  --rna-barcode-counts FILE   UMIs per barcode, one number per line (STARsolo UMIperCellSorted.txt): the RNA
                              barcode-rank plot.
  --rna-library-summary FILE  STARsolo Summary.csv: the RNA library table.
  --atac-barcode-metrics FILE A table with a column atac_fragments, one row per barcode: the ATAC barcode-rank plot.
  --guide-summary FILE        The guide caller's summary (JSON).   --guide-sweep FILE  its threshold sweep (TSV).
  --max-cells N [200000]      Cells drawn on the embeddings; above it a fixed stride of the cells is drawn.
  --alpha X                   The level of the association tests [the level recorded by the association stage, else 0.1].

Nothing is computed again from reads: every figure is drawn from a table, a record or an object the stages wrote,
and each of those files is listed in inventory.tsv with its size and SHA-256. The pages open offline; one pinned
copy of plotly.js (MIT) is written under assets/. Every figure has a button that saves it as PNG.
)";
}

void validate_report_options(const Args& args) {
  args.require("analysis-dir");
  args.require("out-dir");
  for (const char* k : {"title", "base-dir", "rna-barcode-counts", "rna-library-summary", "atac-barcode-metrics", "guide-summary", "guide-sweep"}) args.get(k, "");
  if (args.get_int("max-cells", 200000) < 1000) fail("--max-cells must be at least 1000");
  args.get_double("alpha", -1);
  const auto unused = args.unused();
  if (!unused.empty()) fail("unknown option: --" + unused.front());
}

int run_report(const Args& args) {
  Report r(args);
  const auto unused = args.unused();
  if (!unused.empty()) fail("unknown option: --" + unused.front());
  r.run();
  return 0;
}

}  // namespace msa
