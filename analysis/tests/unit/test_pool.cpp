// Pooling the packaged objects of several captures (msa/pool.hpp).
#include <cmath>

#include <cstdio>
#include <cstdlib>
#include <unistd.h>

#include "msa/common.hpp"
#include "msa/h5io.hpp"
#include "msa/pool.hpp"
#include "msa/sparse.hpp"
#include "test.hpp"

using namespace msa;

namespace {

bool fails(const std::function<void()>& fn, const std::string& fragment) {
  try {
    fn();
  } catch (const std::exception& error) {
    return std::string(error.what()).find(fragment) != std::string::npos;
  }
  return false;
}

// One capture's object: `cells` cells, RNA with two genes, a guide modality with `guides`.
MuData object(const std::vector<std::string>& cells, float base, const std::vector<std::string>& guides = {"g1", "g2"}) {
  MuData m;
  const int64_t n = static_cast<int64_t>(cells.size());
  m.obs.index = cells;
  std::vector<std::string> target;
  std::vector<double> score;
  std::vector<int64_t> count;
  for (int64_t i = 0; i < n; ++i) {
    target.push_back(i % 2 ? "NT" : "A");
    score.push_back(base + static_cast<double>(i));
    count.push_back(i);
  }
  m.obs.add_categorical("guide_target", target);
  m.obs.add_f64("score", score);
  m.obs.add_i64("guide_count", count);
  m.obs.add_str("barcode_raw", cells);
  AnnData rna;
  rna.obs.index = cells;
  rna.var.index = {"ENSG1", "ENSG2"};
  rna.var.add_str("gene_symbols", {"A", "B"});
  std::vector<Triplet> t;
  for (int64_t i = 0; i < n; ++i) t.push_back({i, static_cast<int32_t>(i % 2), base + static_cast<float>(i)});
  rna.layers.emplace_back("counts", csr_from_triplets(n, 2, t));
  rna.uns["rna_mex_source"] = "somewhere";
  m.mods.emplace_back("rna", std::move(rna));
  AnnData guide;
  guide.obs.index = cells;
  guide.obs.add_i64("guide_umis", count);
  guide.var.index = guides;
  std::vector<Triplet> g;
  for (int64_t i = 0; i < n; ++i) g.push_back({i, 0, 1.0f});
  guide.layers.emplace_back("counts", csr_from_triplets(n, static_cast<int64_t>(guides.size()), g));
  guide.X = csr_from_triplets(n, static_cast<int64_t>(guides.size()), g);
  guide.has_x = true;
  m.mods.emplace_back("guide", std::move(guide));
  return m;
}

}  // namespace

TEST(pool_concat_frames_types) {
  Frame a, b;
  a.index = {"x", "y"};
  b.index = {"z"};
  a.add_categorical("label", {"B", ""});
  b.add_categorical("label", {"A"});
  a.add_i64("n", {1, 2});
  b.add_f64("n", {2.5});
  a.add_str("mixed", {"p", "q"});
  b.add_bool("mixed", {true});
  a.add_bool("flag", {true, false});
  b.add_bool("flag", {true});
  a.add_f64("only_a", {1.0, 2.0});
  b.add_f64("only_b", {3.0});
  std::vector<std::string> left_out, as_text;
  const Frame f = concat_frames({&a, &b}, {"1_x", "1_y", "2_z"}, &left_out, &as_text);
  CHECK(f.index == (std::vector<std::string>{"1_x", "1_y", "2_z"}));
  // Categoricals are rebuilt over the union of labels, in natural order, missing kept missing.
  const Column* label = f.find("label");
  CHECK(label && label->type == Column::Type::Categorical);
  CHECK(label->categories == (std::vector<std::string>{"A", "B"}));
  CHECK(label->codes == (std::vector<int32_t>{1, -1, 0}));
  // Numeric types that differ become 64-bit floats; any other mix becomes text.
  const Column* n = f.find("n");
  CHECK(n && n->type == Column::Type::Float64 && n->f64 == (std::vector<double>{1.0, 2.0, 2.5}));
  const Column* mixed = f.find("mixed");
  CHECK(mixed && mixed->type == Column::Type::String && mixed->str == (std::vector<std::string>{"p", "q", "True"}));
  CHECK(as_text == (std::vector<std::string>{"mixed"}));
  const Column* flag = f.find("flag");
  CHECK(flag && flag->type == Column::Type::Bool && flag->b.size() == 3 && flag->b[1] == 0);
  // A column some frame lacks is left out and named.
  CHECK(f.find("only_a") == nullptr && f.find("only_b") == nullptr);
  CHECK(left_out == (std::vector<std::string>{"only_b", "only_a"}));
  CHECK(fails([&] { concat_frames({&a, &b}, {"1_x"}, nullptr, nullptr); }, "pooled index"));
}

TEST(pool_objects_stacks_captures) {
  std::vector<MuData> objects;
  objects.push_back(object({"AAA", "CCC", "GGG"}, 1.0f));
  objects.push_back(object({"AAA", "TTT"}, 10.0f));  // the same barcode in another capture
  // A per-capture peak modality with its own features is never pooled.
  for (int k = 0; k < 2; ++k) {
    AnnData atac;
    atac.obs.index = objects[k].obs.index;
    atac.var.index = {k == 0 ? "chr1:1-10" : "chr1:5-15"};
    atac.layers.emplace_back("counts", CsrMatrix());
    find_named(atac.layers, std::string("counts"))->n_rows = static_cast<int64_t>(objects[k].obs.index.size());
    find_named(atac.layers, std::string("counts"))->n_cols = 1;
    find_named(atac.layers, std::string("counts"))->indptr.assign(objects[k].obs.index.size() + 1, 0);
    objects[k].mods.emplace_back("atac", std::move(atac));
  }
  PoolOptions options;
  options.required_mods = {"rna", "protein"};
  options.skipped_mods = {"atac"};
  options.skipped_reason = "per-capture peaks";
  PooledObjects pooled = pool_objects({"L1", "L2"}, objects, options);
  CHECK(objects.empty());
  const MuData& m = pooled.mu;
  CHECK(m.obs.index == (std::vector<std::string>{"L1_AAA", "L1_CCC", "L1_GGG", "L2_AAA", "L2_TTT"}));
  CHECK(pooled.sample_of_cell == (std::vector<int32_t>{0, 0, 0, 1, 1}));
  CHECK(m.obs.find("capture")->labels() == (std::vector<std::string>{"L1", "L1", "L1", "L2", "L2"}));
  CHECK(m.obs.find("guide_target")->labels() == (std::vector<std::string>{"A", "NT", "A", "A", "NT"}));
  CHECK(m.obs.find("barcode_raw")->str == (std::vector<std::string>{"AAA", "CCC", "GGG", "AAA", "TTT"}));
  CHECK(m.obs.find("score")->f64 == (std::vector<double>{1, 2, 3, 10, 11}));
  CHECK_EQ(m.mods.size(), static_cast<size_t>(2));
  const AnnData* rna = find_named(m.mods, std::string("rna"));
  CHECK(rna && rna->obs.index == m.obs.index && rna->var.index == (std::vector<std::string>{"ENSG1", "ENSG2"}));
  const CsrMatrix& counts = rna->counts();
  counts.validate("pooled rna");
  CHECK_EQ(counts.n_rows, 5);
  CHECK(counts.data == (std::vector<float>{1, 2, 3, 10, 11}));
  CHECK(counts.indices == (std::vector<int32_t>{0, 1, 0, 0, 1}));
  CHECK(rna->uns.find("captures") && rna->uns.find("captures")->find("L2"));
  const AnnData* guide = find_named(m.mods, std::string("guide"));
  CHECK(guide && guide->has_x && guide->X.n_rows == 5 && guide->counts().n_rows == 5);
  CHECK(guide->obs.find("guide_umis")->i64 == (std::vector<int64_t>{0, 1, 2, 0, 1}));
  CHECK(pooled.record.find("modalities_pooled")->as_string_array() == (std::vector<std::string>{"rna", "guide"}));
  CHECK(pooled.record.find("modalities_left_out")->as_string_array() == (std::vector<std::string>{"atac"}));
  CHECK_EQ(pooled.record.find("modalities_left_out_reasons")->find("atac")->as_string(), std::string("per-capture peaks"));
  CHECK_EQ(pooled.record.find("n_cells")->as_int(), 5);
}

TEST(pool_objects_refusals_and_left_out) {
  PoolOptions options;
  options.required_mods = {"rna"};
  {
    // A carried modality whose features differ is left out; a required one stops the run.
    std::vector<MuData> objects;
    objects.push_back(object({"AAA"}, 1.0f));
    objects.push_back(object({"CCC"}, 2.0f, {"g1", "g3"}));
    const PooledObjects pooled = pool_objects({"a", "b"}, objects, options);
    CHECK(find_named(pooled.mu.mods, std::string("guide")) == nullptr);
    CHECK_EQ(pooled.record.find("modalities_left_out_reasons")->find("guide")->as_string(),
             std::string("features differ between objects"));
  }
  {
    std::vector<MuData> objects;
    objects.push_back(object({"AAA"}, 1.0f));
    objects.push_back(object({"CCC"}, 2.0f));
    find_named(objects[1].mods, std::string("rna"))->var.index[1] = "ENSG9";
    CHECK(fails([&] { pool_objects({"a", "b"}, objects, options); }, "modality rna: features differ"));
  }
  {
    std::vector<MuData> objects;
    objects.push_back(object({"AAA", "AAA"}, 1.0f));
    CHECK(fails([&] { pool_objects({"a"}, objects, options); }, "repeats in the object"));
  }
  {
    std::vector<MuData> objects;
    objects.push_back(object({"AAA"}, 1.0f));
    objects.push_back(object({"CCC"}, 2.0f));
    objects[1].obs.add_str("capture", {"x"});
    CHECK(fails([&] { pool_objects({"a", "b"}, objects, options); }, "already has an observation column"));
  }
  {
    std::vector<MuData> objects;
    objects.push_back(object({"AAA", "CCC"}, 1.0f));
    find_named(objects[0].mods, std::string("guide"))->obs.index = {"CCC", "AAA"};
    CHECK(fails([&] { pool_objects({"a"}, objects, options); }, "does not hold the object's cells"));
  }
  {
    // A modality only a later object has is named as left out.
    std::vector<MuData> objects;
    objects.push_back(object({"AAA"}, 1.0f));
    objects.push_back(object({"CCC"}, 2.0f));
    AnnData extra;
    extra.obs.index = {"CCC"};
    extra.var.index = {"h1"};
    objects[1].mods.emplace_back("hash", std::move(extra));
    const PooledObjects pooled = pool_objects({"a", "b"}, objects, options);
    CHECK(pooled.record.find("modalities_left_out")->as_string_array() == (std::vector<std::string>{"hash"}));
  }
}

TEST(pool_skipped_modality_is_not_read) {
  // A capture's own peak counts are not pooled; the reader leaves them on disk and keeps the name.
  std::vector<MuData> objects;
  objects.push_back(object({"AAA", "CCC"}, 1.0f));
  AnnData atac;
  atac.obs.index = {"AAA", "CCC"};
  atac.var.index = {"chr1:1-10"};
  atac.has_x = true;
  atac.X = csr_from_triplets(2, 1, {{0, 0, 3}});
  objects[0].mods.emplace_back("atac", std::move(atac));
  const char* dir = std::getenv("TMPDIR");
  const std::string path = std::string(dir ? dir : "/tmp") + "/msa_unit_" + std::to_string(::getpid()) + "_pool.h5mu";
  write_h5mu(path, objects[0]);
  H5ReadOptions options;
  options.skip_mods = {"atac"};
  MuData read = read_h5mu(path, options);
  std::remove(path.c_str());
  CHECK_EQ(read.mods.size(), static_cast<size_t>(3));
  const AnnData* skipped = find_named(read.mods, std::string("atac"));
  CHECK(skipped && skipped->obs.index.empty() && skipped->var.index.empty() && !skipped->has_x);
  CHECK(find_named(read.mods, std::string("rna"))->obs.index.size() == 2);
  std::vector<MuData> one;
  one.push_back(std::move(read));
  PoolOptions pool;
  pool.required_mods = {"rna"};
  pool.skipped_mods = {"atac"};
  pool.skipped_reason = "per-capture peaks";
  const PooledObjects pooled = pool_objects({"L1"}, one, pool);
  CHECK(pooled.record.find("modalities_left_out")->as_string_array() == (std::vector<std::string>{"atac"}));
  CHECK(find_named(pooled.mu.mods, std::string("atac")) == nullptr && find_named(pooled.mu.mods, std::string("guide")) != nullptr);
}

TEST(pool_never_drops_guides) {
  // High-MOI screens: a cell's guide list and guide counts are carried whole, or the run stops.
  PoolOptions options;
  options.required_mods = {"rna"};
  options.strict_mods = {"guide"};
  options.strict_obs_prefixes = {"guide_"};
  auto pair = [](void) {
    std::vector<MuData> objects;
    objects.push_back(object({"AAA", "CCC"}, 1.0f));
    objects.push_back(object({"GGG", "TTT"}, 2.0f));
    // Cells with several guides of different targets: the full list is a per-cell label.
    objects[0].obs.add_str("guide_call", {"g1|g2", ""});
    objects[1].obs.add_str("guide_call", {"g2", "g1|g2"});
    return objects;
  };
  {
    std::vector<MuData> objects = pair();
    const PooledObjects pooled = pool_objects({"a", "b"}, objects, options);
    CHECK(pooled.mu.obs.find("guide_call")->str == (std::vector<std::string>{"g1|g2", "", "g2", "g1|g2"}));
    CHECK(pooled.mu.obs.find("guide_count")->i64 == (std::vector<int64_t>{0, 1, 0, 1}));
    CHECK(find_named(pooled.mu.mods, std::string("guide"))->counts().n_rows == 4);
    CHECK(pooled.record.find("modalities_never_dropped")->as_string_array() == (std::vector<std::string>{"guide"}));
  }
  {
    std::vector<MuData> objects = pair();
    objects[1].obs.remove("guide_call");
    CHECK(fails([&] { pool_objects({"a", "b"}, objects, options); }, "'guide_call' is not in every capture's object"));
  }
  {
    std::vector<MuData> objects = pair();
    objects[0].obs.remove("guide_count");  // a column only a later object has
    CHECK(fails([&] { pool_objects({"a", "b"}, objects, options); }, "'guide_count' is not in every capture's object"));
  }
  {
    std::vector<MuData> objects = pair();
    objects[1] = object({"GGG", "TTT"}, 2.0f, {"g1", "g3"});
    objects[1].obs.add_str("guide_call", {"g1", "g3"});
    CHECK(fails([&] { pool_objects({"a", "b"}, objects, options); }, "modality guide: features differ"));
  }
  {
    std::vector<MuData> objects = pair();
    objects[1].mods.erase(objects[1].mods.begin() + 1);  // no guide modality in the second capture
    CHECK(fails([&] { pool_objects({"a", "b"}, objects, options); }, "modality guide: not present in every object"));
  }
  {
    std::vector<MuData> objects = pair();
    find_named(objects[1].mods, std::string("guide"))->obs.remove("guide_umis");
    CHECK(fails([&] { pool_objects({"a", "b"}, objects, options); }, "modality guide: the column 'guide_umis'"));
  }
  {
    std::vector<MuData> objects = pair();
    find_named(objects[1].mods, std::string("guide"))->layers.clear();
    CHECK(fails([&] { pool_objects({"a", "b"}, objects, options); }, "modality guide: the layer 'counts'"));
  }
}
