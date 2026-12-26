// A Seurat object read from an .rds file into MuData (see include/msa/seurat_rds.hpp and src/rds.PROVENANCE.md).
//
// The layout of the object is the one R reports for it (slotNames, attributes, class): validation/seurat_rds/
// inspect_layouts.R prints it. Slots of an S4 object are attributes of the object in the file.
#include "msa/seurat_rds.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <unordered_map>

#include "msa/common.hpp"

namespace msa {

std::string seurat_modality_name(const std::string& assay) {
  if (assay == "ADT") return "protein";
  return to_lower(assay);
}

bool seurat_rds_skips(const std::string& attribute, const SeuratRdsOptions& options) {
  // Slots of Seurat, Assay, ChromatinAssay, SCTAssay and DimReduc objects that hold no cell-by-feature counts,
  // cell metadata, feature metadata or cell embeddings. The ranges of a ChromatinAssay are among them: the
  // coordinates are taken from its feature names, which hold the same numbers.
  static const std::set<std::string> skipped = {
      "scale.data", "graphs", "neighbors", "images", "misc", "commands", "tools", "feature.loadings",
      "feature.loadings.projected", "jackstraw", "stdev", "motifs", "fragments", "seqinfo", "annotation", "bias",
      "positionEnrichment", "links", "SCTModel.list", "ranges"};
  if (skipped.count(attribute)) return true;
  if (options.counts_only && attribute == "data") return true;  // the normalised values of an Assay
  if (!options.reductions && attribute == "reductions") return true;
  return false;
}

namespace {

std::string class_text(const RValue& v) {
  const std::vector<std::string> c = v.class_names();
  if (!c.empty()) {
    std::string out = c[0];
    for (size_t i = 1; i < c.size(); ++i) out += "/" + c[i];
    return out;
  }
  switch (v.type) {
    case RValue::Type::Null: return "NULL";
    case RValue::Type::Logical: return "logical";
    case RValue::Type::Integer: return "integer";
    case RValue::Type::Real: return "numeric";
    case RValue::Type::String: return "character";
    case RValue::Type::List: return "list";
    case RValue::Type::S4: return "S4 object";
    case RValue::Type::Symbol: return "symbol";
    case RValue::Type::Other: return v.other;
  }
  return "?";
}

RValue& slot(RValue& object, const std::string& name, const std::string& what) {
  RValue* s = object.attr(name);
  if (s == nullptr) fail(what + " has no '" + name + "' slot");
  return *s;
}

std::string text1(const RValue* v) {
  return v && v->type == RValue::Type::String && !v->strings.empty() && !v->string_na[0] ? v->strings[0] : std::string();
}

bool matrix_dims(const RValue& v, const char* attribute, int64_t* rows, int64_t* cols) {
  const RValue* d = v.attr(attribute);
  if (d == nullptr || d->type != RValue::Type::Integer || d->ints.size() != 2) return false;
  *rows = d->ints[0];
  *cols = d->ints[1];
  return *rows >= 0 && *cols >= 0;
}

// Names along one dimension (0: rows, 1: columns) of a matrix; empty if it has none.
std::vector<std::string> dim_names(const RValue& v, const char* attribute, int which) {
  const RValue* d = v.attr(attribute);
  if (d == nullptr || d->type != RValue::Type::List || d->items.size() != 2) return {};
  const RValue& n = *d->items[static_cast<size_t>(which)];
  if (n.type != RValue::Type::String) return {};
  if (n.skipped) fail("names of a matrix are held as text R had not yet made from numbers; convert them in R with as.character() and save again");
  return n.strings;
}

// A matrix of features x cells as R holds it, returned as cells x features. A dgCMatrix is compressed by column,
// that is by cell, so its three vectors are those of the result; an ordinary matrix is compressed here.
CsrMatrix matrix_from_r(RValue& m, const std::string& label, std::vector<std::string>* features, std::vector<std::string>* cells) {
  CsrMatrix out;
  int64_t n_features = 0, n_cells = 0;
  if (m.inherits("dgCMatrix")) {
    RValue& p = slot(m, "p", label);
    RValue& i = slot(m, "i", label);
    RValue& x = slot(m, "x", label);
    if (!matrix_dims(m, "Dim", &n_features, &n_cells) || p.type != RValue::Type::Integer || i.type != RValue::Type::Integer ||
        x.type != RValue::Type::Real || p.skipped || i.skipped || x.skipped)
      fail(label + ": unexpected layout of a dgCMatrix");
    if (static_cast<int64_t>(p.ints.size()) != n_cells + 1 || i.ints.size() != x.reals.size() || p.ints[0] != 0 ||
        static_cast<size_t>(p.ints.back()) != i.ints.size())
      fail(label + ": the vectors of the sparse matrix do not fit its dimensions");
    out.n_rows = n_cells;
    out.n_cols = n_features;
    out.indptr.assign(p.ints.begin(), p.ints.end());
    out.indices = std::move(i.ints);
    out.data.resize(x.reals.size());
    for (size_t k = 0; k < x.reals.size(); ++k) out.data[k] = static_cast<float>(x.reals[k]);
    std::vector<double>().swap(x.reals);
    std::vector<int32_t>().swap(p.ints);
    if (features) *features = dim_names(m, "Dimnames", 0);
    if (cells) *cells = dim_names(m, "Dimnames", 1);
  } else if ((m.type == RValue::Type::Real || m.type == RValue::Type::Integer || m.type == RValue::Type::Logical) &&
             !m.skipped && matrix_dims(m, "dim", &n_features, &n_cells)) {
    const bool real = m.type == RValue::Type::Real;
    if (static_cast<int64_t>(real ? m.reals.size() : m.ints.size()) != n_features * n_cells) fail(label + ": the matrix does not fit its dimensions");
    out.n_rows = n_cells;
    out.n_cols = n_features;
    out.indptr.assign(static_cast<size_t>(n_cells) + 1, 0);
    for (int64_t c = 0; c < n_cells; ++c) {
      for (int64_t f = 0; f < n_features; ++f) {
        const size_t k = static_cast<size_t>(f + c * n_features);
        const double value = real ? m.reals[k] : (m.ints[k] == kRNaInt ? std::nan("") : static_cast<double>(m.ints[k]));
        if (value != 0) {
          out.indices.push_back(static_cast<int32_t>(f));
          out.data.push_back(static_cast<float>(value));
        }
      }
      out.indptr[static_cast<size_t>(c) + 1] = static_cast<int64_t>(out.indices.size());
    }
    if (features) *features = dim_names(m, "dimnames", 0);
    if (cells) *cells = dim_names(m, "dimnames", 1);
  } else {
    fail(label + " is held as '" + class_text(m) + "'. A dgCMatrix or an ordinary matrix in memory is read; convert it in R (for "
         "example with as(x, \"CsparseMatrix\")) and save the object again");
  }
  out.validate(label);
  return out;
}

bool empty_matrix(const RValue* m) {
  if (m == nullptr || m->type == RValue::Type::Null) return true;
  int64_t r = 0, c = 0;
  if (matrix_dims(*m, "Dim", &r, &c) || matrix_dims(*m, "dim", &r, &c)) return r == 0 || c == 0;
  return m->length == 0 && m->type != RValue::Type::S4;
}

// A data.frame as a Frame. Columns R holds in a type the Frame cannot hold as it is are converted, or left out;
// `notes` says which. `text_as_categorical` gets the names of the columns that are text in R and are read as
// categorical because they have missing values: their categories are the distinct values, sorted, and are not the
// levels of a factor, so a reader that orders groups as R does must not take them for one.
Frame frame_from_r(const RValue& df, const std::string& label, const std::vector<std::string>* index, std::vector<std::string>* notes,
                   std::vector<std::string>* text_as_categorical = nullptr) {
  Frame out;
  if (df.type != RValue::Type::List) fail(label + " is not a data.frame");
  size_t rows = 0;
  if (index) {
    out.index = *index;
    rows = index->size();
  } else {
    const RValue* rn = df.attr("row.names");
    if (rn && rn->type == RValue::Type::String && !rn->skipped) {
      out.index = rn->strings;
    } else if (rn && rn->type == RValue::Type::Integer && rn->ints.size() == 2 && rn->ints[0] == kRNaInt) {
      // R's short form for row names 1..n: NA and n, or NA and -n
      for (int64_t i = 1; i <= std::abs(static_cast<int64_t>(rn->ints[1])); ++i) out.index.push_back(std::to_string(i));
    } else if (rn && rn->type == RValue::Type::Integer && !rn->skipped) {
      for (int32_t v : rn->ints) out.index.push_back(std::to_string(v));
    } else {
      fail(label + " has no row names that can be read");
    }
    rows = out.index.size();
  }
  const std::vector<std::string> names = df.names();
  for (size_t j = 0; j < df.items.size(); ++j) {
    const RValue& col = *df.items[j];
    const std::string name = j < names.size() ? names[j] : "V" + std::to_string(j + 1);
    const auto leave_out = [&](const std::string& why) {
      if (notes) notes->push_back(label + " column '" + name + "' not read: " + why);
    };
    if (col.skipped) {
      leave_out("text R had not yet made from numbers");
      continue;
    }
    if (col.attr("dim") != nullptr || static_cast<size_t>(col.length) != rows) {
      leave_out("not one value per row");
      continue;
    }
    Column c;
    c.name = name;
    const RValue* levels = col.attr("levels");
    if (col.inherits("factor") && (levels == nullptr || levels->type != RValue::Type::String || levels->skipped)) {
      leave_out("a factor whose levels are text R had not yet made from numbers");
      continue;
    }
    if (col.type == RValue::Type::Integer && levels && levels->type == RValue::Type::String && !levels->skipped) {
      c.type = Column::Type::Categorical;  // a factor: codes from 1, NA for missing
      c.categories = levels->strings;
      c.codes.resize(rows);
      for (size_t i = 0; i < rows; ++i) {
        const int32_t v = col.ints[i];
        if (v != kRNaInt && (v < 1 || static_cast<size_t>(v) > c.categories.size())) fail(label + " column '" + name + "': a factor code outside its levels");
        c.codes[i] = v == kRNaInt ? -1 : v - 1;
      }
    } else if (col.type == RValue::Type::Logical || col.type == RValue::Type::Integer) {
      const bool has_na = std::find(col.ints.begin(), col.ints.end(), kRNaInt) != col.ints.end();
      if (has_na) {
        c.type = Column::Type::Float64;
        c.f64.resize(rows);
        for (size_t i = 0; i < rows; ++i) c.f64[i] = col.ints[i] == kRNaInt ? std::nan("") : static_cast<double>(col.ints[i]);
        if (notes) notes->push_back(label + " column '" + name + "' has missing values: read as floating point with NaN");
      } else if (col.type == RValue::Type::Logical) {
        c.type = Column::Type::Bool;
        c.b.assign(col.ints.begin(), col.ints.end());
      } else {
        c.type = Column::Type::Int64;
        c.i64.assign(col.ints.begin(), col.ints.end());
      }
    } else if (col.type == RValue::Type::Real) {
      c.type = Column::Type::Float64;
      c.f64 = col.reals;
    } else if (col.type == RValue::Type::String) {
      const bool has_na = std::find(col.string_na.begin(), col.string_na.end(), uint8_t{1}) != col.string_na.end();
      if (has_na) {
        c.type = Column::Type::Categorical;  // the Frame's text columns have no missing value; a categorical has
        std::set<std::string> distinct;
        for (size_t i = 0; i < rows; ++i)
          if (!col.string_na[i]) distinct.insert(col.strings[i]);
        c.categories.assign(distinct.begin(), distinct.end());
        std::unordered_map<std::string, int32_t> code;
        for (size_t k = 0; k < c.categories.size(); ++k) code[c.categories[k]] = static_cast<int32_t>(k);
        c.codes.resize(rows);
        for (size_t i = 0; i < rows; ++i) c.codes[i] = col.string_na[i] ? -1 : code[col.strings[i]];
        if (notes) notes->push_back(label + " column '" + name + "' has missing values: read as categorical");
      } else {
        c.type = Column::Type::String;
        c.str = col.strings;
      }
    } else {
      leave_out("held as '" + class_text(col) + "'");
      continue;
    }
    if (out.find(name) != nullptr) {
      leave_out("a column of this name was already read");
      continue;
    }
    if (text_as_categorical && col.type == RValue::Type::String && c.type == Column::Type::Categorical) text_as_categorical->push_back(name);
    out.add(std::move(c));
  }
  return out;
}

// The logical matrix an Assay5 keeps for its cells and for its features: one row per name, one column per layer,
// TRUE where the layer holds the name. A layer's rows or columns are the names it holds, in the order of the rows
// here (checked against LayerData() in R; see the provenance file).
struct LogMap {
  std::vector<std::string> names, layers;
  std::vector<std::vector<int64_t>> members;  // per layer: rows it holds, increasing
  int layer(const std::string& name) const {
    for (size_t l = 0; l < layers.size(); ++l)
      if (layers[l] == name) return static_cast<int>(l);
    return -1;
  }
};

LogMap log_map(const RValue& v, const std::string& label) {
  LogMap out;
  int64_t rows = 0, cols = 0;
  if (v.type != RValue::Type::Logical || v.skipped || !matrix_dims(v, "dim", &rows, &cols) || static_cast<int64_t>(v.ints.size()) != rows * cols)
    fail(label + ": unexpected layout");
  out.names = dim_names(v, "dimnames", 0);
  out.layers = dim_names(v, "dimnames", 1);
  if (static_cast<int64_t>(out.names.size()) != rows || static_cast<int64_t>(out.layers.size()) != cols) fail(label + ": names missing");
  out.members.resize(static_cast<size_t>(cols));
  for (int64_t l = 0; l < cols; ++l)
    for (int64_t i = 0; i < rows; ++i)
      if (v.ints[static_cast<size_t>(i + l * rows)] == 1) out.members[static_cast<size_t>(l)].push_back(i);
  return out;
}

struct LayerPart {
  std::string name;
  CsrMatrix m;                          // the layer's cells x the layer's features
  const std::vector<int64_t>* cells;    // row of the assay for each row of m
  const std::vector<int64_t>* features; // column of the assay for each column of m
};

// One matrix over all cells and features of the assay from the layers that share a name ("counts", or "counts.a"
// and "counts.b" of a split assay). Every cell must be in exactly one of them (the caller has checked that each is
// in at least one); a feature a layer lacks is zero for that layer's cells.
CsrMatrix assemble(std::vector<LayerPart>& parts, int64_t n_cells, int64_t n_features, const std::string& label) {
  if (parts.size() == 1 && static_cast<int64_t>(parts[0].cells->size()) == n_cells && static_cast<int64_t>(parts[0].features->size()) == n_features)
    return std::move(parts[0].m);  // the usual case: one layer holding everything, already in order
  std::vector<int32_t> part_of(static_cast<size_t>(n_cells), -1);
  std::vector<int64_t> row_of(static_cast<size_t>(n_cells), -1);
  for (size_t k = 0; k < parts.size(); ++k) {
    for (size_t r = 0; r < parts[k].cells->size(); ++r) {
      const size_t cell = static_cast<size_t>((*parts[k].cells)[r]);
      if (part_of[cell] >= 0) fail(label + ": a cell is in both layer '" + parts[static_cast<size_t>(part_of[cell])].name + "' and layer '" + parts[k].name + "'");
      part_of[cell] = static_cast<int32_t>(k);
      row_of[cell] = static_cast<int64_t>(r);
    }
  }
  CsrMatrix out;
  out.n_rows = n_cells;
  out.n_cols = n_features;
  out.indptr.assign(static_cast<size_t>(n_cells) + 1, 0);
  for (int64_t c = 0; c < n_cells; ++c) {
    if (part_of[static_cast<size_t>(c)] < 0) fail(label + ": a cell of the assay is in none of its layers");
    const CsrMatrix& m = parts[static_cast<size_t>(part_of[static_cast<size_t>(c)])].m;
    const int64_t r = row_of[static_cast<size_t>(c)];
    out.indptr[static_cast<size_t>(c) + 1] = out.indptr[static_cast<size_t>(c)] + (m.indptr[static_cast<size_t>(r) + 1] - m.indptr[static_cast<size_t>(r)]);
  }
  out.indices.resize(static_cast<size_t>(out.indptr.back()));
  out.data.resize(out.indices.size());
  for (int64_t c = 0; c < n_cells; ++c) {
    const LayerPart& part = parts[static_cast<size_t>(part_of[static_cast<size_t>(c)])];
    const int64_t r = row_of[static_cast<size_t>(c)];
    size_t at = static_cast<size_t>(out.indptr[static_cast<size_t>(c)]);
    for (int64_t k = part.m.indptr[static_cast<size_t>(r)]; k < part.m.indptr[static_cast<size_t>(r) + 1]; ++k, ++at) {
      out.indices[at] = static_cast<int32_t>((*part.features)[static_cast<size_t>(part.m.indices[static_cast<size_t>(k)])]);
      out.data[at] = part.m.data[static_cast<size_t>(k)];
    }
  }
  out.validate(label);
  return out;
}

bool all_digits(const std::string& s) { return !s.empty() && s.size() <= 18 && std::all_of(s.begin(), s.end(), [](char c) { return c >= '0' && c <= '9'; }); }

// chrom:start-end or chrom-start-end for every name, the form Signac gives the features of a peak assay.
bool regions_from_names(const std::vector<std::string>& names, std::vector<std::string>* chrom, std::vector<int64_t>* start, std::vector<int64_t>* end) {
  chrom->clear();
  start->clear();
  end->clear();
  if (names.empty()) return false;
  for (const std::string& n : names) {
    const size_t d2 = n.rfind('-');
    if (d2 == std::string::npos || d2 == 0) return false;
    size_t d1 = n.rfind(':', d2 - 1);
    if (d1 == std::string::npos) d1 = n.rfind('-', d2 - 1);
    if (d1 == std::string::npos || d1 == 0) return false;
    const std::string s = n.substr(d1 + 1, d2 - d1 - 1), e = n.substr(d2 + 1);
    if (!all_digits(s) || !all_digits(e)) return false;
    chrom->push_back(n.substr(0, d1));
    start->push_back(std::stoll(s));
    end->push_back(std::stoll(e));
    if (start->back() > end->back()) return false;
  }
  return true;
}

// Region columns for an assay whose every feature name is a region. Signac names the features of a ChromatinAssay
// chrom-start-end whatever separators the input used, and the numbers are the start and end of its ranges.
void add_regions(AnnData& a, Value& rec) {
  std::vector<std::string> chrom;
  std::vector<int64_t> start, end;
  if (!regions_from_names(a.var.index, &chrom, &start, &end)) return;
  for (const char* name : {"chrom", "chromStart", "chromEnd"}) a.var.remove(name);
  a.var.add_str("chrom", chrom);
  a.var.add_i64("chromStart", start);
  a.var.add_i64("chromEnd", end);
  rec["regions"] = "feature names";
}

void add_feature_metadata(AnnData& a, const RValue* df, const std::string& label, std::vector<std::string>* notes) {
  if (df == nullptr || df->type != RValue::Type::List || df->items.empty()) return;
  if (static_cast<size_t>(df->items[0]->length) != a.var.index.size()) return;
  Frame f = frame_from_r(*df, label, &a.var.index, notes);
  for (auto& c : f.columns) a.var.add(std::move(c));
}

// An Assay5: a list of layers, and for cells and for features a map of which layer holds which.
AnnData read_assay5(RValue& assay, const std::string& label, const SeuratRdsOptions& options, Value& rec, std::vector<std::string>* notes) {
  RValue& layers = slot(assay, "layers", label);
  if (layers.type != RValue::Type::List) fail(label + ": unexpected layout of the layers");
  const std::vector<std::string> names = layers.names();
  const LogMap cells = log_map(slot(assay, "cells", label), label + " cells");
  const LogMap features = log_map(slot(assay, "features", label), label + " features");
  const int64_t n_cells = static_cast<int64_t>(cells.names.size()), n_features = static_cast<int64_t>(features.names.size());
  AnnData a;
  a.obs.index = cells.names;
  a.var.index = features.names;
  std::vector<std::string> read, not_read;
  std::set<size_t> used;
  for (const std::string base : {"counts", "data"}) {
    std::vector<size_t> which;
    for (size_t l = 0; l < names.size() && l < layers.items.size(); ++l)
      if (names[l] == base || starts_with(names[l], base + ".")) which.push_back(l);
    if (which.empty() || (base == "data" && options.counts_only)) continue;
    // A version 5 assay may hold a layer for some of its cells only (counts for all, normalised values for a few).
    // A modality has one matrix over all its cells, and a cell the layers do not hold has no values to put there:
    // zeros would say it was measured. Normalised values that cover only some cells are therefore not read, with a
    // note; counts that do are refused, because every later step counts on them.
    {
      std::vector<char> held(static_cast<size_t>(n_cells), 0);
      int64_t n_held = 0;
      for (size_t l : which) {
        const int lc = cells.layer(names[l]);
        if (lc < 0) fail(label + ": layer '" + names[l] + "' is not in the assay's maps of cells and features");
        for (int64_t c : cells.members[static_cast<size_t>(lc)])
          if (!held[static_cast<size_t>(c)]) {
            held[static_cast<size_t>(c)] = 1;
            ++n_held;
          }
      }
      if (n_held < n_cells) {
        const std::string cover = std::to_string(n_held) + " of the assay's " + std::to_string(n_cells) + " cells";
        if (base == "counts")
          fail(label + ": its counts layers hold " + cover + ". An assay whose counts cover only some of its cells is not read; "
               "subset the object to the cells that have counts, or read it without this assay (--assays, --rds-assays)");
        if (notes) notes->push_back(label + " normalised values not read: its data layers hold " + cover);
        continue;  // the layers stay in layers_not_read
      }
    }
    std::vector<LayerPart> parts;
    for (size_t l : which) {
      const int lc = cells.layer(names[l]), lf = features.layer(names[l]);
      if (lc < 0 || lf < 0) fail(label + ": layer '" + names[l] + "' is not in the assay's maps of cells and features");
      LayerPart part;
      part.name = names[l];
      part.m = matrix_from_r(*layers.items[l], label + " layer '" + names[l] + "'", nullptr, nullptr);
      part.cells = &cells.members[static_cast<size_t>(lc)];
      part.features = &features.members[static_cast<size_t>(lf)];
      if (part.m.n_rows != static_cast<int64_t>(part.cells->size()) || part.m.n_cols != static_cast<int64_t>(part.features->size()))
        fail(label + ": layer '" + names[l] + "' does not have the size its maps of cells and features give");
      parts.push_back(std::move(part));
      used.insert(l);
      read.push_back(names[l]);
    }
    CsrMatrix joined = assemble(parts, n_cells, n_features, label + " " + base);
    if (base == "counts") {
      a.layers.emplace_back("counts", std::move(joined));
    } else {
      a.X = std::move(joined);
      a.has_x = true;
    }
  }
  for (size_t l = 0; l < names.size(); ++l)
    if (!used.count(l)) not_read.push_back(names[l]);
  rec["layers_read"] = read;
  rec["layers_not_read"] = not_read;
  add_feature_metadata(a, assay.attr("meta.data"), label + " feature metadata", notes);
  add_regions(a, rec);
  return a;
}

// An Assay as Seurat held it before version 5, and the classes built on it (ChromatinAssay, SCTAssay): the slots
// counts and data, each a features x cells matrix with names.
AnnData read_assay3(RValue& assay, const std::string& label, const SeuratRdsOptions& options, Value& rec, std::vector<std::string>* notes) {
  AnnData a;
  std::vector<std::string> read;
  RValue* counts = assay.attr("counts");
  RValue* data = assay.attr("data");
  if (!empty_matrix(counts)) {
    a.layers.emplace_back("counts", matrix_from_r(*counts, label + " counts", &a.var.index, &a.obs.index));
    read.push_back("counts");
  }
  if (!options.counts_only && data != nullptr && !data->skipped && !empty_matrix(data)) {
    std::vector<std::string> f, c;
    a.X = matrix_from_r(*data, label + " data", &f, &c);
    a.has_x = true;
    read.push_back("data");
    if (a.layers.empty()) {
      a.var.index = std::move(f);
      a.obs.index = std::move(c);
    } else if (f != a.var.index || c != a.obs.index) {
      fail(label + ": counts and data do not have the same cells and features");
    }
  }
  if (read.empty()) fail(label + " holds neither counts nor data");
  const CsrMatrix& any = a.layers.empty() ? a.X : a.layers[0].second;
  if (static_cast<int64_t>(a.obs.index.size()) != any.n_rows || static_cast<int64_t>(a.var.index.size()) != any.n_cols)
    fail(label + ": the matrix has no cell or feature names");
  rec["layers_read"] = read;
  add_feature_metadata(a, assay.attr("meta.features"), label + " feature metadata", notes);
  const RValue* variable = assay.attr("var.features");
  if (variable && variable->type == RValue::Type::String && !variable->skipped && !variable->strings.empty()) {
    const std::set<std::string> chosen(variable->strings.begin(), variable->strings.end());
    std::vector<bool> flag(a.var.index.size());
    for (size_t j = 0; j < flag.size(); ++j) flag[j] = chosen.count(a.var.index[j]) > 0;
    a.var.remove("highly_variable");
    a.var.add_bool("highly_variable", flag);
  }
  add_regions(a, rec);
  return a;
}

std::string version_text(const RValue* v) {
  // a package_version: a list holding one integer vector
  if (v == nullptr || v->type != RValue::Type::List || v->items.empty() || v->items[0]->type != RValue::Type::Integer) return "";
  std::string out;
  for (int32_t part : v->items[0]->ints) out += (out.empty() ? "" : ".") + std::to_string(part);
  return out;
}

// Rows of an R matrix (cells x components, by column) for the given cells, in their order; false if a cell is missing.
bool embedding_rows(const RValue& e, const std::vector<std::string>& row_names, const std::vector<std::string>& cells, DenseMatrix* out) {
  int64_t rows = 0, cols = 0;
  if (!matrix_dims(e, "dim", &rows, &cols)) return false;
  std::unordered_map<std::string, int64_t> at;
  for (size_t i = 0; i < row_names.size(); ++i) at.emplace(row_names[i], static_cast<int64_t>(i));
  *out = DenseMatrix(static_cast<int64_t>(cells.size()), cols);
  for (size_t i = 0; i < cells.size(); ++i) {
    const auto it = at.find(cells[i]);
    if (it == at.end()) return false;
    for (int64_t k = 0; k < cols; ++k) out->at(static_cast<int64_t>(i), k) = e.reals[static_cast<size_t>(it->second + k * rows)];
  }
  return true;
}

}  // namespace

MuData seurat_to_mudata(RValue& object, const SeuratRdsOptions& options) {
  if (!object.inherits("Seurat")) {
    const std::string cls = class_text(object);
    fail("the object in the file is of class '" + cls + "', not a Seurat object" +
         (cls == "seurat" ? " of Seurat 3 or later; update it in R with UpdateSeuratObject() and save it again" : ""));
  }
  MuData out;
  Value rec = Value::dict();
  std::vector<std::string> notes;
  rec["seurat_version"] = version_text(object.attr("version"));
  rec["project"] = text1(object.attr("project.name"));
  rec["active_assay"] = text1(object.attr("active.assay"));

  // ---- cell metadata
  std::vector<std::string> text_as_categorical;
  out.obs = frame_from_r(slot(object, "meta.data", "the Seurat object"), "meta.data", nullptr, &notes, &text_as_categorical);
  rec["metadata_text_as_categorical"] = text_as_categorical;
  if (const RValue* ident = object.attr("active.ident")) {
    const RValue* levels = ident->attr("levels");
    const RValue* names = ident->attr("names");
    if (ident->type == RValue::Type::Integer && !ident->skipped && levels && levels->type == RValue::Type::String && !levels->skipped &&
        ident->ints.size() == out.obs.rows() && out.obs.find("active_ident") == nullptr) {
      std::vector<int64_t> row(out.obs.rows());
      bool ok = true;
      if (names && names->type == RValue::Type::String && !names->skipped && names->strings.size() == row.size()) {
        std::unordered_map<std::string, int64_t> at;
        for (size_t i = 0; i < names->strings.size(); ++i) at.emplace(names->strings[i], static_cast<int64_t>(i));
        for (size_t i = 0; i < row.size() && ok; ++i) {
          const auto it = at.find(out.obs.index[i]);
          ok = it != at.end();
          if (ok) row[i] = it->second;
        }
      } else {
        for (size_t i = 0; i < row.size(); ++i) row[i] = static_cast<int64_t>(i);
      }
      if (ok) {
        Column c;
        c.name = "active_ident";
        c.type = Column::Type::Categorical;
        c.categories = levels->strings;
        c.codes.resize(row.size());
        for (size_t i = 0; i < row.size(); ++i) {
          const int32_t v = ident->ints[static_cast<size_t>(row[i])];
          c.codes[i] = v == kRNaInt ? -1 : v - 1;
        }
        out.obs.add(std::move(c));
      } else {
        notes.push_back("active identities not read: their names are not the cells of meta.data");
      }
    } else if (out.obs.find("active_ident") == nullptr) {
      notes.push_back("active identities not read: not a factor with one value per cell and levels that are held");
    }
  }

  // ---- assays
  RValue& assays = slot(object, "assays", "the Seurat object");
  const std::vector<std::string> assay_names = assays.names();
  if (assays.type != RValue::Type::List || assay_names.size() != assays.items.size()) fail("unexpected layout of the assays of the Seurat object");
  for (const std::string& wanted : options.assays)
    if (std::find(assay_names.begin(), assay_names.end(), wanted) == assay_names.end()) {
      std::string have;
      for (const auto& n : assay_names) have += (have.empty() ? "" : ", ") + n;
      fail("the Seurat object has no assay '" + wanted + "'; it has: " + have);
    }
  std::vector<std::string> read_names;
  for (size_t k = 0; k < assay_names.size(); ++k) {
    const std::string& name = assay_names[k];
    if (!options.assays.empty() && std::find(options.assays.begin(), options.assays.end(), name) == options.assays.end()) continue;
    RValue& assay = *assays.items[k];
    const std::string label = "assay '" + name + "'";
    const std::string* given = find_named(options.modality_names, name);
    const std::string modality = given ? *given : seurat_modality_name(name);
    if (find_named(out.mods, modality) != nullptr) fail("two assays would both become modality '" + modality + "'; name one of them with an assay=modality pair");
    Value arec = Value::dict();
    arec["class"] = class_text(assay);
    arec["modality"] = modality;
    AnnData a;
    if (assay.attr("layers") != nullptr && assay.attr("cells") != nullptr) {
      a = read_assay5(assay, label, options, arec, &notes);
    } else if (assay.attr("counts") != nullptr || assay.attr("data") != nullptr) {
      a = read_assay3(assay, label, options, arec, &notes);
    } else {
      fail(label + " is of class '" + class_text(assay) + "', which is not read; choose the assays to read to leave it out");
    }
    arec["n_cells"] = a.n_obs();
    arec["n_features"] = a.n_vars();
    arec["counts"] = !a.layers.empty();
    arec["normalised"] = a.has_x;
    rec["assays"][name] = arec;
    read_names.push_back(name);
    out.mods.emplace_back(modality, std::move(a));
  }
  if (out.mods.empty()) fail("the Seurat object holds no assay");
  rec["assay_order"] = read_names;

  // ---- cell embeddings
  if (RValue* reductions = options.reductions ? object.attr("reductions") : nullptr) {
    const std::vector<std::string> names = reductions->names();
    for (size_t k = 0; reductions->type == RValue::Type::List && k < reductions->items.size() && k < names.size(); ++k) {
      RValue& reduction = *reductions->items[k];
      const RValue* e = reduction.attr("cell.embeddings");
      const std::string key = "X_" + names[k];
      std::string where = "not read: no cell embeddings";
      if (e && e->type == RValue::Type::Real && !e->skipped && e->attr("dim") != nullptr) {
        const std::vector<std::string> rows = dim_names(*e, "dimnames", 0);
        const std::string used = text1(reduction.attr("assay.used"));
        const std::string* given = find_named(options.modality_names, used);
        AnnData* mod = find_named(out.mods, given ? *given : seurat_modality_name(used));
        DenseMatrix m;
        if (embedding_rows(*e, rows, out.obs.index, &m)) {
          set_named(out.obsm, key, std::move(m));
          where = "obsm";
        } else if (mod && embedding_rows(*e, rows, mod->obs.index, &m)) {
          set_named(mod->obsm, key, std::move(m));
          where = "obsm of the modality of assay " + used;
        } else {
          where = "not read: its cells are neither those of the object nor those of its assay";
        }
      }
      rec["reductions"][names[k]] = where;
    }
  }
  rec["notes"] = notes;
  out.uns["seurat_rds"] = rec;
  return out;
}

MuData read_seurat_rds(const std::string& path, const SeuratRdsOptions& options) {
  RdsOptions ro;
  ro.skip_attribute = [&options](const std::string& name) { return seurat_rds_skips(name, options); };
  RdsInfo info;
  RPtr object = read_rds(path, ro, &info);
  MuData out = seurat_to_mudata(*object, options);
  Value& rec = out.uns["seurat_rds"];
  const size_t slash = path.find_last_of('/');
  rec["file"] = slash == std::string::npos ? path : path.substr(slash + 1);
  rec["r_version"] = r_version_text(info.writer_version);
  rec["serialization_version"] = info.format_version;
  rec["compression"] = info.compression;
  return out;
}

AnnData seurat_modality_alone(const MuData& m, const std::string& modality) {
  const AnnData* mod = find_named(m.mods, modality);
  if (mod == nullptr) {
    std::string have;
    for (const auto& kv : m.mods) have += (have.empty() ? "" : ", ") + kv.first;
    fail("no modality '" + modality + "'; there are: " + have);
  }
  AnnData out = *mod;
  std::unordered_map<std::string, int64_t> at;
  for (size_t i = 0; i < m.obs.index.size(); ++i) at.emplace(m.obs.index[i], static_cast<int64_t>(i));
  std::vector<int64_t> rows;
  for (const std::string& cell : out.obs.index) {
    const auto it = at.find(cell);
    if (it == at.end()) return out;  // a cell without metadata: the modality is returned as it is
    rows.push_back(it->second);
  }
  Frame obs = subset_frame(m.obs, rows);
  for (auto& c : obs.columns)
    if (out.obs.find(c.name) == nullptr) out.obs.add(std::move(c));
  for (const auto& kv : m.obsm) {
    if (find_named(out.obsm, kv.first) != nullptr) continue;
    DenseMatrix e(static_cast<int64_t>(rows.size()), kv.second.cols);
    for (size_t i = 0; i < rows.size(); ++i)
      for (int64_t k = 0; k < e.cols; ++k) e.at(static_cast<int64_t>(i), k) = kv.second.at(rows[i], k);
    out.obsm.emplace_back(kv.first, std::move(e));
  }
  if (const Value* rec = m.uns.find("seurat_rds")) out.uns["seurat_rds"] = *rec;
  return out;
}

}  // namespace msa
