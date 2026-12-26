#include <cstdio>
#include <cstdlib>
#include <unistd.h>

#include "msa/common.hpp"
#include "msa/h5io.hpp"
#include "msa/sparse.hpp"
#include "msa/value.hpp"
#include "test.hpp"

using namespace msa;

namespace {
CsrMatrix small() {
  // 3 x 4:
  // [1 0 2 0]
  // [0 0 0 3]
  // [4 5 0 0]
  return csr_from_triplets(3, 4, {{0, 0, 1}, {0, 2, 2}, {1, 3, 3}, {2, 0, 4}, {2, 1, 5}});
}
std::string tmp_path(const std::string& name) {
  const char* d = std::getenv("TMPDIR");
  return std::string(d ? d : "/tmp") + "/msa_unit_" + std::to_string(::getpid()) + "_" + name;
}
}  // namespace

TEST(sparse_triplets_and_transpose) {
  CsrMatrix m = small();
  m.validate("small");
  CHECK_EQ(m.nnz(), 5);
  CsrMatrix t = transpose(m);
  t.validate("t");
  CHECK_EQ(t.n_rows, 4);
  CHECK_EQ(t.indptr[1], 2);  // column 0 has two entries
  CsrMatrix tt = transpose(t);
  CHECK(tt.indices == m.indices);
  CHECK(tt.data == m.data);
}

TEST(sparse_sums_and_select) {
  CsrMatrix m = small();
  auto rs = row_sums(m);
  CHECK_NEAR(rs[0], 3, 1e-12);
  CHECK_NEAR(rs[2], 9, 1e-12);
  auto cs = col_sums(m);
  CHECK_NEAR(cs[0], 5, 1e-12);
  CsrMatrix s = select_cols(m, {3, 0});
  s.validate("s");
  CHECK_EQ(s.n_cols, 2);
  CHECK_EQ(s.nnz(), 3);
  CsrMatrix r = select_rows(m, {2, 0});
  CHECK_NEAR(row_sums(r)[0], 9, 1e-12);
}

TEST(sparse_duplicates_summed) {
  CsrMatrix m = csr_from_triplets(1, 3, {{0, 1, 1}, {0, 1, 2}, {0, 0, 1}});
  CHECK_EQ(m.nnz(), 2);
  CHECK_NEAR(m.data[1], 3, 1e-6);
}

TEST(multiply_dense) {
  CsrMatrix m = small();
  DenseMatrix b(4, 2);
  for (int i = 0; i < 4; ++i) {
    b.at(i, 0) = i + 1;
    b.at(i, 1) = 1;
  }
  DenseMatrix p = multiply(m, b);
  CHECK_NEAR(p.at(0, 0), 1 * 1 + 2 * 3, 1e-12);
  CHECK_NEAR(p.at(2, 1), 9, 1e-12);
  DenseMatrix q = multiply_transposed(m, p);
  // q = m^T (m b)
  CHECK_EQ(q.rows, 4);
  CHECK_NEAR(q.at(3, 0), 3 * p.at(1, 0), 1e-9);
}

TEST(value_json) {
  Value v = Value::dict();
  v["a"] = 1;
  v["b"]["c"] = std::string("x\"y");
  v["d"] = std::vector<double>{1.5, 2.0};
  const std::string j = v.to_json(0);
  CHECK(j.find("\"a\": 1") != std::string::npos);
  CHECK(j.find("x\\\"y") != std::string::npos);
}

TEST(rng_deterministic) {
  Rng a(42), b(42);
  for (int i = 0; i < 10; ++i) CHECK_EQ(a.next(), b.next());
  CHECK(derive_seed(0, "leiden") != derive_seed(0, "umap"));
}

TEST(capture_doubletfinder_seed_table) {
  // The pooled R reference chain's seed-1 table uses this existing derivation.
  CHECK_EQ(derive_seed(1, "doubletfinder_DMSO1"), 59088371ULL);
  CHECK_EQ(derive_seed(1, "doubletfinder_DMSO2"), 1183152416ULL);
  CHECK_EQ(derive_seed(1, "doubletfinder_DASA1"), 153713598ULL);
  CHECK_EQ(derive_seed(1, "doubletfinder_DASA2"), 594610681ULL);
}

TEST(h5ad_roundtrip) {
  AnnData a;
  a.obs.index = {"c0", "c1", "c2"};
  a.var.index = {"g0", "g1", "g2", "g3"};
  a.obs.add_f64("n", {1.5, 2.5, 3.5});
  a.obs.add_bool("flag", {true, false, true});
  a.obs.add_categorical("cl", {"b", "a", "b"});
  a.var.add_str("gene_ids", {"E0", "E1", "E2", "E3"});
  a.has_x = true;
  a.X = small();
  a.layers.emplace_back("counts", small());
  DenseMatrix e(3, 2, 0.5);
  a.obsm.emplace_back("X_pca", e);
  a.obsp.emplace_back("connectivities", csr_from_triplets(3, 3, {{0, 1, 1}, {1, 0, 1}}));
  a.uns["analysis"]["seed"] = 7;
  a.uns["analysis"]["method"] = std::string("leiden");
  const std::string p = tmp_path("rt.h5ad");
  write_h5ad(p, a);
  AnnData b = read_h5ad(p);
  std::remove(p.c_str());
  CHECK(b.obs.index == a.obs.index);
  CHECK(b.var.index == a.var.index);
  CHECK_EQ(b.X.nnz(), 5);
  CHECK(b.X.indices == a.X.indices);
  CHECK(b.obs.find("flag")->b[1] == 0);
  CHECK(b.obs.find("cl")->categories.size() == 2);
  CHECK_EQ(b.obs.find("cl")->codes[0], 1);
  CHECK_NEAR(find_named(b.obsm, "X_pca")->at(2, 1), 0.5, 1e-7);
  CHECK_EQ(b.uns.find("analysis")->find("seed")->as_int(), 7);
  CHECK_EQ(b.uns.find("analysis")->find("method")->as_string(), std::string("leiden"));
}

TEST(h5ad_stored_types) {
  // A packaged counts table keeps the type of its values; the analysis reads float32.
  AnnData a;
  a.obs.index = {"c0", "c1", "c2"};
  a.var.index = {"g0", "g1", "g2", "g3"};
  a.obs.add_f32("total", {1.5f, 2.f, 0.25f});
  Column narrow;
  narrow.name = "n";
  narrow.type = Column::Type::Int32;
  narrow.i32 = {1, 2, 3};
  a.obs.add(narrow);
  a.has_x = true;
  a.X = small();
  for (const auto& kv : std::vector<std::pair<std::string, StoredType>>{
           {"spliced", StoredType::Int64}, {"narrow", StoredType::UInt16}, {"denoised", StoredType::Float64}}) {
    a.layers.emplace_back(kv.first, small());
    a.layers.back().second.stored = kv.second;
  }
  const std::string p = tmp_path("types.h5ad");
  write_h5ad(p, a);
  H5ReadOptions keep;
  keep.keep_stored_types = true;
  const AnnData kept = read_h5ad(p, keep);
  const AnnData plain = read_h5ad(p);
  std::remove(p.c_str());
  CHECK(kept.X.stored == StoredType::Float32);
  CHECK(find_named(kept.layers, "spliced")->stored == StoredType::Int64);
  CHECK(find_named(kept.layers, "narrow")->stored == StoredType::UInt16);
  CHECK(find_named(kept.layers, "denoised")->stored == StoredType::Float64);
  CHECK(find_named(kept.layers, "spliced")->data == small().data);
  CHECK(find_named(plain.layers, "spliced")->stored == StoredType::Float32);
  CHECK(find_named(plain.layers, "spliced")->data == small().data);
  // float32 and int32 columns keep their type too.
  CHECK(kept.obs.find("total")->type == Column::Type::Float32 && kept.obs.find("total")->f32[2] == 0.25f);
  CHECK(kept.obs.find("n")->type == Column::Type::Int32 && kept.obs.find("n")->i32[1] == 2);
  CHECK(plain.obs.find("total")->type == Column::Type::Float64);
  CHECK(plain.obs.find("n")->type == Column::Type::Int64);
  // Row selection, transposition and stacking keep the type; stacking mixed types gives float32.
  const AnnData sub = subset_obs(kept, {2, 0});
  CHECK(find_named(sub.layers, "spliced")->stored == StoredType::Int64);
  const CsrMatrix* s = find_named(kept.layers, "spliced");
  const CsrMatrix* n = find_named(kept.layers, "narrow");
  CHECK(transpose(*s).stored == StoredType::Int64);
  CHECK(select_cols(*s, {1, 0}).stored == StoredType::Int64);
  CHECK(vstack({s, s}).stored == StoredType::Int64);
  CHECK(hstack({s, n}).stored == StoredType::Float32);
  // A value the type cannot hold is refused when writing.
  AnnData bad = a;
  bad.layers[0].second.data[0] = 1.5f;
  bool refused = false;
  try {
    write_h5ad(tmp_path("bad_type.h5ad"), bad);
  } catch (const Error&) {
    refused = true;
  }
  std::remove(tmp_path("bad_type.h5ad").c_str());
  CHECK(refused);
}

TEST(stored_type_exactness) {
  CHECK(holds_exactly(StoredType::Int64, 16777216.0));
  CHECK(!holds_exactly(StoredType::Int64, 16777217.0));
  CHECK(!holds_exactly(StoredType::Int64, 1.5));
  CHECK(!holds_exactly(StoredType::UInt16, -1.0));
  CHECK(!holds_exactly(StoredType::UInt16, 65536.0));
  CHECK(holds_exactly(StoredType::Int8, -128.0));
  CHECK(!holds_exactly(StoredType::Int8, 128.0));
  CHECK(!holds_exactly(StoredType::Int32, std::nan("")));
  CHECK(holds_exactly(StoredType::Float64, 0.5));
  CHECK(!holds_exactly(StoredType::Float64, 0.1));
  CHECK(holds_exactly(StoredType::Float64, std::nan("")));
  CHECK_EQ(std::string(stored_type_name(StoredType::UInt16)), std::string("uint16"));
}

TEST(h5ad_misaligned_slot_is_refused) {
  // An obsm entry whose rows do not match obs makes the file unreadable by anndata; the writer
  // must refuse it (regression: an empty per-chromosome matrix on peak-count input).
  AnnData a;
  a.obs.index = {"c0", "c1", "c2"};
  a.var.index = {"g0"};
  a.obsm_sparse.emplace_back("fragments_per_chromosome", CsrMatrix());
  const std::string p = tmp_path("bad.h5ad");
  bool refused = false;
  try {
    write_h5ad(p, a);
  } catch (const Error&) {
    refused = true;
  }
  std::remove(p.c_str());
  CHECK(refused);
}

TEST(h5mu_roundtrip) {
  MuData m;
  AnnData r;
  r.obs.index = {"c0", "c1"};
  r.var.index = {"g0"};
  r.has_x = true;
  r.X = csr_from_triplets(2, 1, {{1, 0, 2}});
  AnnData t = r;
  t.var.index = {"p0"};
  m.mods.emplace_back("rna", r);
  m.mods.emplace_back("atac", t);
  m.obs.index = {"c0", "c1"};
  m.obsm.emplace_back("X_umap", DenseMatrix(2, 2, 1.0));
  const std::string p = tmp_path("rt.h5mu");
  write_h5mu(p, m);
  MuData b = read_h5mu(p);
  std::remove(p.c_str());
  CHECK_EQ(b.mods.size(), size_t(2));
  CHECK_EQ(b.mods[1].first, std::string("atac"));
  CHECK(b.mods[1].second.var.index[0] == "p0");
  CHECK_EQ(b.obsm.size(), size_t(1));
}
TEST(sha256_known_vectors) {
  // FIPS 180-4 examples, including a message spanning two blocks and a long message.
  CHECK_EQ(sha256_bytes(""), std::string("e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"));
  CHECK_EQ(sha256_bytes("abc"), std::string("ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"));
  CHECK_EQ(sha256_bytes("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"),
           std::string("248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"));
  CHECK_EQ(sha256_bytes(std::string(1000000, 'a')),
           std::string("cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0"));
  char path[] = "/tmp/msa_sha256_XXXXXX";
  int fd = mkstemp(path);
  CHECK(fd >= 0);
  std::string text(3 * 1024 * 1024 + 17, 'x');
  CHECK_EQ(write(fd, text.data(), text.size()), ssize_t(text.size()));
  close(fd);
  CHECK_EQ(sha256_file(path), sha256_bytes(text));
  std::remove(path);
}
