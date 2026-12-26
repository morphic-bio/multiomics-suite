// The R serialization reader (rds.hpp) and the Seurat object reader built on it (seurat_rds.hpp), against files
// written by R and what R reports for the objects in them (seurat_rds_fixture.hpp).
#include <unistd.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <string>

#include "msa/common.hpp"
#include "msa/h5io.hpp"
#include "msa/rds.hpp"
#include "msa/seurat_rds.hpp"
#include "seurat_rds_fixture.hpp"
#include "test.hpp"

using namespace msa;
namespace fx = seurat_rds_fixture;

namespace {

// A file holding the given bytes, removed when the object goes away.
struct TempFile {
  std::string path;
  TempFile(const std::string& name, const unsigned char* bytes, unsigned long n) {
    const char* d = std::getenv("TMPDIR");
    path = std::string(d ? d : "/tmp") + "/msa_unit_rds_" + std::to_string(::getpid()) + "_" + name;
    std::ofstream out(path, std::ios::binary);
    out.write(reinterpret_cast<const char*>(bytes), static_cast<std::streamsize>(n));
  }
  ~TempFile() { std::remove(path.c_str()); }
};

std::string message_of(const std::function<void()>& f) {
  try {
    f();
  } catch (const std::exception& e) {
    return e.what();
  }
  return "";
}

bool contains(const std::string& s, const std::string& part) { return s.find(part) != std::string::npos; }

std::string g17(double v) {
  if (std::isnan(v)) return "NA";
  char buf[40];
  std::snprintf(buf, sizeof buf, "%.17g", v);
  return buf;
}

std::string dense_row(const CsrMatrix& m, int64_t row) {
  std::vector<float> v(static_cast<size_t>(m.n_cols), 0.0f);
  for (int64_t k = m.indptr[row]; k < m.indptr[row + 1]; ++k) v[static_cast<size_t>(m.indices[k])] = m.data[k];
  std::string out;
  for (float x : v) {
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.9g", static_cast<double>(x));
    out += std::string(" ") + buf;
  }
  return out;
}

// The text make_unit_fixture.R writes for the object from R's accessors, written here from the MuData.
std::string view_of(const MuData& m) {
  std::string out = "cells";
  for (const auto& c : m.obs.index) out += " " + c;
  out += "\n";
  for (const Column& c : m.obs.columns) {
    out += "obs " + c.name;
    switch (c.type) {
      case Column::Type::Categorical:
        out += " categorical";
        for (int32_t code : c.codes) out += " " + (code < 0 ? std::string("NA") : c.categories[static_cast<size_t>(code)]);
        out += " |";
        for (const auto& l : c.categories) out += " " + l;
        break;
      case Column::Type::String:
        out += " string";
        for (const auto& s : c.str) out += " " + s;
        break;
      case Column::Type::Bool:
        out += " bool";
        for (uint8_t b : c.b) out += b ? " TRUE" : " FALSE";
        break;
      case Column::Type::Int64:
        out += " int64";
        for (int64_t v : c.i64) out += " " + std::to_string(v);
        break;
      case Column::Type::Float64:
        out += " float64";
        for (double v : c.f64) out += " " + g17(v);
        break;
      default: out += " ?";
    }
    out += "\n";
  }
  for (const auto& kv : m.mods) {
    const AnnData& a = kv.second;
    out += "modality " + kv.first + "\n  cells";
    for (const auto& c : a.obs.index) out += " " + c;
    out += "\n  features";
    for (const auto& f : a.var.index) out += " " + f;
    out += "\n";
    if (const CsrMatrix* counts = find_named(a.layers, std::string("counts")))
      for (int64_t i = 0; i < counts->n_rows; ++i) out += "  counts " + a.obs.index[static_cast<size_t>(i)] + dense_row(*counts, i) + "\n";
    if (a.has_x)
      for (int64_t i = 0; i < a.X.n_rows; ++i) out += "  X " + a.obs.index[static_cast<size_t>(i)] + dense_row(a.X, i) + "\n";
    if (const Column* chrom = a.var.find("chrom")) {
      out += "  regions";
      for (size_t j = 0; j < chrom->str.size(); ++j)
        out += " " + chrom->str[j] + ":" + std::to_string(a.var.find("chromStart")->i64[j]) + ":" + std::to_string(a.var.find("chromEnd")->i64[j]);
      out += "\n";
    }
    if (const Column* variable = a.var.find("highly_variable")) {
      std::vector<std::string> names;
      for (size_t j = 0; j < variable->b.size(); ++j)
        if (variable->b[j]) names.push_back(a.var.index[j]);
      std::sort(names.begin(), names.end());
      out += "  variable";
      for (const auto& n : names) out += " " + n;
      out += "\n";
    }
  }
  for (const auto& kv : m.obsm)
    for (int64_t i = 0; i < kv.second.rows; ++i) {
      out += "obsm " + kv.first + " " + m.obs.index[static_cast<size_t>(i)];
      for (int64_t k = 0; k < kv.second.cols; ++k) out += " " + g17(kv.second.at(i, k));
      out += "\n";
    }
  return out;
}

}  // namespace

TEST(rds_values_as_r_reports_them) {
  TempFile f("values.rds", fx::values_gzip, fx::values_gzip_size);
  RdsInfo info;
  RPtr root = read_rds(f.path, {}, &info);
  CHECK_EQ(rds_dump(*root), std::string(fx::values_dump));
  CHECK_EQ(info.format_version, 3);
  CHECK_EQ(info.compression, std::string("gzip"));
  CHECK_EQ(info.encoding, std::string("UTF-8"));
  CHECK(info.writer_version >= 4 * 65536);
  // a few values directly: NA and NaN are told apart, sequences and text made from numbers are expanded
  CHECK_EQ(root->items[1]->ints[1], kRNaInt);
  CHECK(r_is_na(root->items[2]->reals[1]));
  CHECK(std::isnan(root->items[2]->reals[2]) && !r_is_na(root->items[2]->reals[2]));
  CHECK_EQ(root->items[4]->string_na[1], uint8_t{1});
  CHECK_EQ(root->items[5]->strings[0], std::string("caf\xc3\xa9"));  // Latin-1 in the file
  CHECK_EQ(root->items[10]->ints.size(), size_t{10});
  CHECK_EQ(root->items[12]->strings[11], std::string("12"));
  CHECK_EQ(root->items[13]->strings[2], std::string("1e+05"));
  CHECK_EQ(root->items[13]->strings[5], std::string("1200000"));
  CHECK(root->items[35]->skipped);  // text of 0.5 and 1.25: not reproduced, and said so
  CHECK_EQ(root->items[36]->strings[0], std::string("last"));
  CHECK(root->items[9]->inherits("factor"));
  CHECK_EQ(root->items[17]->get("y")->strings[2], std::string("c"));
}

TEST(rds_compressions_and_format_2) {
  struct Case {
    const char* compression;
    const unsigned char* bytes;
    unsigned long size;
  };
  const Case cases[] = {{"xz", fx::values_xz, fx::values_xz_size}, {"bzip2", fx::values_bzip2, fx::values_bzip2_size}, {"none", fx::values_plain, fx::values_plain_size}};
  for (const Case& c : cases) {
    TempFile f(std::string("values_") + c.compression + ".rds", c.bytes, c.size);
    if (!rds_reads(c.compression)) {
      CHECK(contains(message_of([&] { read_rds(f.path); }), c.compression));  // refused by name, not misread
      continue;
    }
    RdsInfo info;
    RPtr root = read_rds(f.path, {}, &info);
    CHECK_EQ(info.compression, std::string(c.compression));
    CHECK_EQ(rds_dump(*root), std::string(fx::values_dump));
  }
  TempFile v2("values_v2.rds", fx::values_v2, fx::values_v2_size);
  RdsInfo info;
  RPtr root = read_rds(v2.path, {}, &info);
  CHECK_EQ(info.format_version, 2);
  // Format 2 has no alternative representations: R wrote the text of 0.5 and 1.25 itself, so it is held here.
  CHECK(!root->items[35]->skipped);
  CHECK_EQ(root->items[35]->strings[0], std::string("0.5"));
  CHECK_EQ(root->items[35]->strings[1], std::string("1.25"));
  root->items[35]->strings.clear();
  root->items[35]->string_na.clear();
  root->items[35]->skipped = true;
  CHECK_EQ(rds_dump(*root), std::string(fx::values_dump));
}

TEST(rds_skip_attribute_keeps_structure) {
  TempFile f("values_skip.rds", fx::values_gzip, fx::values_gzip_size);
  RdsOptions opt;
  opt.skip_attribute = [](const std::string& name) { return name == "levels" || name == "x"; };
  RPtr root = read_rds(f.path, opt);
  const RValue& factor = *root->items[9];
  CHECK_EQ(factor.ints.size(), size_t{4});  // the factor's codes are kept
  CHECK(factor.attr("levels") != nullptr && factor.attr("levels")->skipped);
  CHECK_EQ(factor.attr("levels")->length, int64_t{2});
  const RValue& sparse = *root->items[31];  // the dgCMatrix: slot x read past, the others kept
  CHECK(sparse.attr("x")->skipped && sparse.attr("x")->reals.empty());
  CHECK_EQ(sparse.attr("x")->length, int64_t{3});
  CHECK_EQ(sparse.attr("i")->ints.size(), size_t{3});
  CHECK_EQ(root->items[36]->strings[0], std::string("last"));  // and the reader is still in step
}

TEST(rds_refuses_what_it_cannot_read) {
  std::vector<unsigned char> plain(fx::values_plain, fx::values_plain + fx::values_plain_size);
  {
    TempFile f("cut.rds", plain.data(), static_cast<unsigned long>(plain.size() - 9));
    CHECK(contains(message_of([&] { read_rds(f.path); }), "ends before"));
  }
  {
    std::vector<unsigned char> longer = plain;
    longer.push_back(0);
    TempFile f("longer.rds", longer.data(), static_cast<unsigned long>(longer.size()));
    CHECK(contains(message_of([&] { read_rds(f.path); }), "bytes remain"));
  }
  {
    const unsigned char rdata[] = {'R', 'D', 'X', '3', '\n', 'X', '\n', 0, 0, 0, 3};
    TempFile f("save.RData", rdata, sizeof rdata);
    CHECK(contains(message_of([&] { read_rds(f.path); }), "save()"));
  }
  {
    const unsigned char ascii[] = {'A', '\n', '3', '\n', '2', '6', '2', '9', '1', '3', '\n'};
    TempFile f("ascii.rds", ascii, sizeof ascii);
    CHECK(contains(message_of([&] { read_rds(f.path); }), "ascii"));
  }
  {
    const unsigned char other[] = {'h', 'e', 'l', 'l', 'o', ' ', 'w', 'o', 'r', 'l', 'd'};
    TempFile f("other.rds", other, sizeof other);
    CHECK(contains(message_of([&] { read_rds(f.path); }), "not an .rds file"));
  }
  {
    std::vector<unsigned char> bad = plain;  // an item type the reader does not know, where the first list element was
    const size_t header = 2 + 12 + 4 + 5;    // "X\n", three integers, the encoding's length and "UTF-8"
    bad[header + 8 + 3] = 0xf7;
    TempFile f("badtype.rds", bad.data(), static_cast<unsigned long>(bad.size()));
    CHECK(contains(message_of([&] { read_rds(f.path); }), "type 247"));
  }
  CHECK(contains(message_of([] { read_rds("/nonexistent/msa_unit.rds"); }), "cannot open"));
}

TEST(seurat_rds_object_as_r_reports_it) {
  TempFile f("seurat.rds", fx::seurat_gzip, fx::seurat_gzip_size);
  MuData m = read_seurat_rds(f.path);
  CHECK_EQ(view_of(m), std::string(fx::seurat_view));
  for (const auto& kv : m.mods) {
    find_named(kv.second.layers, std::string("counts"))->validate(kv.first + " counts");
    kv.second.X.validate(kv.first + " X");
  }
  const Value& rec = *m.uns.find("seurat_rds");
  CHECK_EQ(rec.find("project")->as_string(), std::string("fixture"));
  CHECK_EQ(rec.find("active_assay")->as_string(), std::string("RNA"));
  CHECK_EQ(rec.find("compression")->as_string(), std::string("gzip"));
  CHECK_EQ(rec.find("assay_order")->as_string_array().size(), size_t{3});
  const Value& rna = *rec.find("assays")->find("RNA");
  CHECK_EQ(rna.find("class")->as_string(), std::string("Assay5"));
  CHECK_EQ(rna.find("layers_read")->as_string_array().size(), size_t{4});  // counts.a, counts.b, data.a, data.b
  CHECK_EQ(rec.find("assays")->find("ATAC")->find("regions")->as_string(), std::string("feature names"));
  CHECK_EQ(rec.find("reductions")->find("pca")->as_string(), std::string("obsm"));
  CHECK_EQ(rec.find("notes")->as_string_array().size(), size_t{3});  // flag_na, n_na, sample_na
  // text with missing values is held as a categorical, and the record says that it is not a factor of the object
  CHECK(rec.find("metadata_text_as_categorical")->as_string_array() == std::vector<std::string>{"sample_na"});
}

// A version 5 assay may hold a layer for some of its cells only; each of these objects passes validObject() in R.
// Normalised values that cover some of the cells are left out with a note, and the counts are read as R reports
// them. Counts that cover some of the cells are refused, by number.
TEST(seurat_rds_layers_that_hold_some_cells) {
  const auto counts_view = [](const MuData& m) {
    const AnnData& a = *find_named(m.mods, std::string("rna"));
    const CsrMatrix& c = *find_named(a.layers, std::string("counts"));
    c.validate("counts");
    std::string out = "cells";
    for (const std::string& cell : a.obs.index) out += " " + cell;
    out += "\n";
    for (int64_t i = 0; i < c.n_rows; ++i) out += "counts " + a.obs.index[static_cast<size_t>(i)] + dense_row(c, i) + "\n";
    return out;
  };
  const auto has_note = [](const Value& rec, const std::string& part) {
    for (const std::string& note : rec.find("notes")->as_string_array())
      if (contains(note, part)) return true;
    return false;
  };
  {  // counts for four cells, normalised values for two
    TempFile f("partial_data.rds", fx::partial_data_gzip, fx::partial_data_gzip_size);
    const MuData m = read_seurat_rds(f.path);
    CHECK_EQ(counts_view(m), std::string(fx::partial_data_counts));
    CHECK(!find_named(m.mods, std::string("rna"))->has_x);
    const Value& rec = *m.uns.find("seurat_rds");
    const Value& assay = *rec.find("assays")->find("RNA");
    CHECK(assay.find("layers_read")->as_string_array() == std::vector<std::string>{"counts"});
    CHECK(assay.find("layers_not_read")->as_string_array() == std::vector<std::string>{"data"});
    CHECK(has_note(rec, "assay 'RNA' normalised values not read: its data layers hold 2 of the assay's 4 cells"));
    CHECK(rec.find("metadata_text_as_categorical")->as_string_array().empty());
    const std::string h5mu = f.path + ".h5mu";  // and the object converts
    write_h5mu(h5mu, m);
    const MuData back = read_h5mu(h5mu);
    std::remove(h5mu.c_str());
    CHECK_EQ(counts_view(back), std::string(fx::partial_data_counts));
    SeuratRdsOptions counts_only;  // the run stage reads counts only: the same counts, and nothing to note
    counts_only.counts_only = true;
    const MuData c = read_seurat_rds(f.path, counts_only);
    CHECK_EQ(counts_view(c), std::string(fx::partial_data_counts));
    CHECK(!has_note(*c.uns.find("seurat_rds"), "normalised values not read"));
  }
  {  // a split assay with one of its two layers normalised, as after normalising one sample
    TempFile f("split_one.rds", fx::split_one_normalised_gzip, fx::split_one_normalised_gzip_size);
    const MuData m = read_seurat_rds(f.path);
    CHECK_EQ(counts_view(m), std::string(fx::split_one_normalised_counts));
    CHECK(!find_named(m.mods, std::string("rna"))->has_x);
    const Value& rec = *m.uns.find("seurat_rds");
    const Value& assay = *rec.find("assays")->find("RNA");
    CHECK(assay.find("layers_read")->as_string_array() == (std::vector<std::string>{"counts.a", "counts.b"}));
    CHECK(assay.find("layers_not_read")->as_string_array() == std::vector<std::string>{"data.a"});
    CHECK(has_note(rec, "its data layers hold 2 of the assay's 4 cells"));
  }
  {  // counts for two of four cells
    TempFile f("partial_counts.rds", fx::partial_counts_gzip, fx::partial_counts_gzip_size);
    const std::string refused = message_of([&] { read_seurat_rds(f.path); });
    CHECK(contains(refused, "assay 'RNA': its counts layers hold 2 of the assay's 4 cells"));
    CHECK(contains(refused, "is not read"));
  }
}

TEST(seurat_rds_options) {
  TempFile f("seurat_opt.rds", fx::seurat_gzip, fx::seurat_gzip_size);
  const MuData all = read_seurat_rds(f.path);
  SeuratRdsOptions o;
  o.assays = {"ADT", "RNA"};
  o.modality_names = {{"RNA", "gex"}};
  o.counts_only = true;
  o.reductions = false;
  MuData m = read_seurat_rds(f.path, o);
  CHECK_EQ(m.mods.size(), size_t{2});
  CHECK_EQ(m.mods[0].first, std::string("gex"));  // in the object's order, not the order asked for
  CHECK_EQ(m.mods[1].first, std::string("protein"));
  CHECK(m.obsm.empty());
  for (size_t k = 0; k < m.mods.size(); ++k) {
    const AnnData& a = m.mods[k].second;
    const AnnData& full = *find_named(all.mods, k == 0 ? std::string("rna") : std::string("protein"));
    CHECK(!a.has_x);
    const CsrMatrix& c = *find_named(a.layers, std::string("counts"));
    const CsrMatrix& fc = *find_named(full.layers, std::string("counts"));
    CHECK(c.indptr == fc.indptr && c.indices == fc.indices && c.data == fc.data);
  }
  CHECK_EQ(m.obs.columns.size(), all.obs.columns.size());
  SeuratRdsOptions missing;
  missing.assays = {"SCT"};
  CHECK(contains(message_of([&] { read_seurat_rds(f.path, missing); }), "no assay 'SCT'; it has: RNA, ATAC, ADT"));
  SeuratRdsOptions clash;
  clash.modality_names = {{"RNA", "atac"}};
  CHECK(contains(message_of([&] { read_seurat_rds(f.path, clash); }), "both become modality 'atac'"));
  CHECK_EQ(seurat_modality_name("ADT"), std::string("protein"));
  CHECK_EQ(seurat_modality_name("peaks"), std::string("peaks"));
}

TEST(seurat_rds_written_and_read_back) {
  TempFile f("seurat_rt.rds", fx::seurat_gzip, fx::seurat_gzip_size);
  const MuData m = read_seurat_rds(f.path);
  const std::string h5mu = f.path + ".h5mu", h5ad = f.path + ".h5ad";
  write_h5mu(h5mu, m);
  MuData back = read_h5mu(h5mu);
  std::remove(h5mu.c_str());
  back.obsm.clear();  // embeddings are written in single precision; everything else comes back as it was
  MuData without = m;
  without.obsm.clear();
  CHECK_EQ(view_of(back), view_of(without));
  // one assay on its own, with the object's cell metadata
  const AnnData alone = seurat_modality_alone(m, "protein");
  CHECK_EQ(alone.obs.columns.size(), m.obs.columns.size());
  CHECK(alone.obs.find("celltype") != nullptr && find_named(alone.obsm, std::string("X_pca")) != nullptr);
  CHECK_EQ(find_named(alone.obsm, std::string("X_pca"))->rows, int64_t{6});
  write_h5ad(h5ad, alone);
  const AnnData alone_back = read_h5ad(h5ad);
  std::remove(h5ad.c_str());
  CHECK_EQ(alone_back.n_obs(), int64_t{6});
  CHECK_EQ(alone_back.n_vars(), int64_t{2});
  CHECK(contains(message_of([&] { seurat_modality_alone(m, "sct"); }), "no modality 'sct'; there are: rna, atac, protein"));
}

TEST(seurat_rds_other_objects_are_refused) {
  TempFile f("values_not_seurat.rds", fx::values_gzip, fx::values_gzip_size);
  CHECK(contains(message_of([&] { read_seurat_rds(f.path); }), "not a Seurat object"));
}
