#include "test.hpp"

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>

#include "msa/numpy_random.hpp"
#include "msa/scanpy_rna.hpp"

extern "C" int openblas_get_num_threads();
extern "C" void openblas_set_num_threads(int);

// Small checks of the scanpy-style RNA chain. The comparisons with scanpy itself are in
// tests/python/test_scanpy_compat.py (reference files written by the packages).

namespace {
msa::CsrMatrix dense_to_csr(const std::vector<std::vector<float>>& rows) {
  std::vector<msa::Triplet> t;
  for (size_t i = 0; i < rows.size(); ++i)
    for (size_t j = 0; j < rows[i].size(); ++j)
      if (rows[i][j] != 0.0f) t.push_back({static_cast<int64_t>(i), static_cast<int32_t>(j), rows[i][j]});
  return msa::csr_from_triplets(static_cast<int64_t>(rows.size()), static_cast<int64_t>(rows[0].size()), t);
}
}  // namespace

TEST(scanpy_dense_pca_preserves_one_worker_values_and_caller_budget) {
  struct ThreadEnvironment {
    const bool had_limit = std::getenv("OPENBLAS_NUM_THREADS") != nullptr;
    const std::string old_limit = had_limit ? std::getenv("OPENBLAS_NUM_THREADS") : "";
    const int old_workers = openblas_get_num_threads();
    ThreadEnvironment() {
      setenv("OPENBLAS_NUM_THREADS", "4", 1);
      openblas_set_num_threads(4);
    }
    ~ThreadEnvironment() {
      openblas_set_num_threads(old_workers);
      if (had_limit) setenv("OPENBLAS_NUM_THREADS", old_limit.c_str(), 1);
      else unsetenv("OPENBLAS_NUM_THREADS");
    }
  } environment;
  // Large enough to exercise the backend's parallel eigensolver, with a
  // reproducible full-rank input. This fails against the previous library.
  msa::DenseMatrix x(769, 1025);
  uint64_t state = 0x1259a73d1ULL;
  for (double& v : x.values) {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    v = (static_cast<int>((state >> 32) & 1023) - 512) / 128.0;
  }
  const auto one = msa::scanpy::pca(x, 17, false, 1);
  CHECK_EQ(openblas_get_num_threads(), 4);
  const auto four = msa::scanpy::pca(x, 17, false, 4);
  CHECK_EQ(openblas_get_num_threads(), 4);
  const auto same_bits = [](const std::vector<double>& a, const std::vector<double>& b) {
    CHECK_EQ(a.size(), b.size());
    CHECK_EQ(std::memcmp(a.data(), b.data(), a.size() * sizeof(double)), 0);
  };
  same_bits(one.embedding.values, four.embedding.values);
  same_bits(one.components.values, four.components.values);
  same_bits(one.singular_values, four.singular_values);
  same_bits(one.variance, four.variance);
  same_bits(one.variance_ratio, four.variance_ratio);
  const auto stored = msa::scanpy::pca(x, 17, true, 4);
  for (size_t i = 0; i < one.embedding.values.size(); ++i)
    CHECK_EQ(stored.embedding.values[i], static_cast<double>(static_cast<float>(one.embedding.values[i])));
  CHECK_EQ(openblas_get_num_threads(), 4);
}

TEST(scanpy_numpy_argsort_order_of_equal_values) {
  // numpy.argsort of this array (numpy 1.26.4, no AVX-512): 25 items, so one partition step and
  // insertion sorts; equal values do not keep their input order.
  const std::vector<double> v = {3, 1, 2, 1, 3, 2, 2, 1, 0, 3, 1, 2, 0, 0, 3, 1, 2, 2, 1, 0, 3, 3, 1, 0, 2};
  const std::vector<int64_t> expected = {12, 19, 8, 23, 13, 1, 22, 3, 18, 7, 10, 15, 17, 16, 24, 11, 6, 5, 2, 9, 4, 20, 21, 14, 0};
  CHECK(msa::scanpy::numpy_argsort(v) == expected);
  // 16 items or fewer: an insertion sort, which keeps equal values in input order.
  const std::vector<double> small = {2, 1, 2, 1, 0, 2, 1, 0};
  CHECK(msa::scanpy::numpy_argsort(small) == std::vector<int64_t>({4, 7, 1, 3, 6, 0, 2, 5}));
  // NaN sorts last.
  const double nan = std::numeric_limits<double>::quiet_NaN();
  CHECK(msa::scanpy::numpy_argsort({nan, 1.0, nan, 0.0}) == std::vector<int64_t>({3, 1, 0, 2}));
}

TEST(scanpy_normalize_total_median_target) {
  // totals 2, 4, 0, 6: the median over all four cells is (2 + 4) / 2 = 3
  const msa::CsrMatrix counts = dense_to_csr({{1, 1, 0}, {0, 4, 0}, {0, 0, 0}, {1, 2, 3}});
  const auto r = msa::scanpy::normalize_total(counts);
  CHECK_EQ(r.target, 3.0f);
  CHECK_EQ(r.factor[0], 2.0f / 3.0f);
  CHECK_EQ(r.factor[2], 0.0f);
  CHECK_EQ(r.x.data[0], 1.0f / (2.0f / 3.0f));
  CHECK_EQ(r.x.data[2], 4.0f / (4.0f / 3.0f));
  // a given target
  const auto t = msa::scanpy::normalize_total(counts, 1e4);
  CHECK_EQ(t.target, 1e4f);
  CHECK_EQ(t.x.data[0], 1.0f / (2.0f / 1e4f));
  // an odd number of cells: the middle total
  const auto odd = msa::scanpy::normalize_total(dense_to_csr({{5, 0}, {1, 0}, {0, 2}}));
  CHECK_EQ(odd.target, 2.0f);
}

TEST(scanpy_mean_var_stripes) {
  // Values whose sum depends on the order of addition: 2^60 + 1 - 2^60 is 0 or 1 in double precision.
  const float big = 1152921504606846976.0f;  // 2^60
  const msa::CsrMatrix x = dense_to_csr({{big}, {1.0f}, {-big}, {1.0f}});
  const auto one = msa::scanpy::mean_var(x, 1);
  const auto two = msa::scanpy::mean_var(x, 2);
  CHECK_EQ(one.mean[0], 0.25);  // ((2^60 + 1) - 2^60) + 1 = 0 + 1
  CHECK_EQ(two.mean[0], 0.5);   // (2^60 - 2^60) + (1 + 1)
  // exact squares for integer counts, single-precision squares otherwise
  const msa::CsrMatrix c = dense_to_csr({{5000.0f}, {0.0f}});
  CHECK_EQ(msa::scanpy::mean_var(c, 1, false).var[0], (25000000.0 / 2 - 2500.0 * 2500.0) * 2.0);
  const msa::CsrMatrix f = dense_to_csr({{4097.0f}, {0.0f}});  // 4097^2 is not a single-precision number
  CHECK(msa::scanpy::mean_var(f, 1, true).var[0] != msa::scanpy::mean_var(f, 1, false).var[0]);
}

TEST(scanpy_seurat_flavour_single_gene_bins) {
  // Two cells, genes with means far apart: every occupied bin holds one gene, whose normalized
  // dispersion is then 1 (scanpy sets the bin's deviation to its mean and its mean to 0); genes
  // without variance have no dispersion.
  msa::CsrMatrix x = dense_to_csr({{0.5f, 2.0f, 0.0f}, {1.5f, 6.0f, 0.0f}});
  const auto h = msa::scanpy::highly_variable_genes_seurat(x);
  CHECK_EQ(h.dispersions_norm[0], 1.0);
  CHECK_EQ(h.dispersions_norm[1], 1.0);
  CHECK(std::isnan(h.dispersions[2]));
  CHECK(std::isnan(h.dispersions_norm[2]));
}

TEST(scanpy_pca_signs_and_variance) {
  // Points on a line plus a small orthogonal second direction: the first component is the line.
  msa::DenseMatrix x(6, 3);
  const double line[] = {-5, -3, -1, 1, 3, 5};
  const double wiggle[] = {0.1, -0.1, 0.0, 0.0, -0.1, 0.1};  // sums to 0 and is orthogonal to the line
  for (int i = 0; i < 6; ++i) {
    x.at(i, 0) = -2.0 * line[i];
    x.at(i, 1) = 1.0 * line[i];
    x.at(i, 2) = wiggle[i];
  }
  const auto p = msa::scanpy::pca(x, 2, false, 1);
  // The loading of largest absolute value is positive: the first gene's loading is -2/sqrt(5)
  // before the rule, so the component is flipped.
  CHECK_NEAR(p.components.at(0, 0), 2.0 / std::sqrt(5.0), 1e-12);
  CHECK_NEAR(p.components.at(1, 0), -1.0 / std::sqrt(5.0), 1e-12);
  CHECK_NEAR(p.embedding.at(0, 0), 5.0 * std::sqrt(5.0), 1e-12);
  CHECK_NEAR(p.variance[0], 5.0 * 70.0 / 5.0, 1e-10);  // sum of squares 70 * 5, n - 1 = 5
  CHECK_NEAR(p.variance_ratio[0] + p.variance_ratio[1], 1.0, 1e-12);
  const std::vector<double> start = msa::scanpy::arpack_start(0, 3);
  CHECK_EQ(start[0], 0x1.8fe1565f12a80p-4);  // RandomState(0).uniform(-1, 1, 3)
  CHECK_EQ(start[2], 0x1.a4eb35b744a58p-3);
}

TEST(scanpy_neighbors_exact_and_graph) {
  // Five cells on a line at 0, 1, 2, 4, 8: lists hold the cell itself first.
  const std::vector<float> x = {0, 1, 2, 4, 8};
  const auto nb = msa::scanpy::neighbors_exact(x, 5, 1, 3, 1);
  CHECK_EQ(nb.k, 3);
  CHECK(std::vector<int32_t>(nb.index.begin(), nb.index.begin() + 3) == std::vector<int32_t>({0, 1, 2}));
  CHECK(std::vector<int32_t>(nb.index.begin() + 12, nb.index.end()) == std::vector<int32_t>({4, 3, 2}));
  CHECK_EQ(nb.dist[0], 0.0);
  CHECK_EQ(nb.dist[13], 4.0);
  // more neighbours than cells: scanpy takes 1 + n / 2
  CHECK_EQ(msa::scanpy::neighbors_exact(x, 5, 1, 15, 1).k, 3);
  const msa::CsrMatrix g = msa::scanpy::connectivities(nb);
  CHECK_EQ(g.n_rows, int64_t{5});
  for (int64_t i = 0; i < 5; ++i)
    for (int64_t e = g.indptr[i]; e < g.indptr[i + 1]; ++e) {
      CHECK(g.indices[e] != i);
      CHECK(g.data[e] > 0.0f && g.data[e] <= 1.0f);
      // symmetric
      bool found = false;
      const int64_t j = g.indices[e];
      for (int64_t f = g.indptr[j]; f < g.indptr[j + 1]; ++f)
        if (g.indices[f] == i) found = g.data[f] == g.data[e];
      CHECK(found);
    }
  // each cell's nearest other cell has directed strength 1, so the union is 1 as well
  CHECK_EQ(g.data[g.indptr[0]], 1.0f);
  const msa::CsrMatrix d = msa::scanpy::distances(nb);
  CHECK_EQ(d.nnz(), int64_t{10});
}

TEST(scanpy_rank_genes_groups_rows) {
  // Two groups of three cells; gene 0 marks group 0, gene 1 group 1, gene 2 is absent.
  const msa::CsrMatrix x = dense_to_csr({{2.0f, 0.1f, 0}, {2.5f, 0.0f, 0}, {3.0f, 0.2f, 0}, {0.1f, 1.5f, 0}, {0.0f, 2.5f, 0}, {0.2f, 2.0f, 0}});
  const std::vector<int32_t> labels = {0, 0, 0, 1, 1, 1};
  for (const char* method : {"t-test", "wilcoxon"}) {
    msa::scanpy::RankGenesOptions o;
    o.method = method;
    const auto r = msa::scanpy::rank_genes_groups(x, labels, 2, o);
    CHECK_EQ(r.groups[0].gene[0], 0);
    CHECK_EQ(r.groups[0].gene[1], 2);  // score 0 between the marker and the anti-marker
    CHECK_EQ(r.groups[0].gene[2], 1);
    CHECK_EQ(r.groups[1].gene[0], 1);
    CHECK_EQ(r.groups[0].score[1], 0.0f);
    CHECK_EQ(r.groups[0].pval[1], 1.0);
    CHECK(r.groups[0].score[0] > 0 && r.groups[0].score[2] < 0);
    CHECK_EQ(r.groups[0].score[0], -r.groups[1].score[2]);
    CHECK(r.groups[0].logfoldchange[0] > 3.0f);
    CHECK(r.groups[0].pval_adj[0] >= r.groups[0].pval[0]);
  }
  msa::scanpy::RankGenesOptions w;
  w.method = "wilcoxon";
  // ranks of gene 0: group 0 holds ranks 4, 5, 6 of six cells: (15 - 10.5) / sqrt(3 * 3 * 7 / 12)
  CHECK_NEAR(msa::scanpy::rank_genes_groups(x, labels, 2, w).groups[0].score[0], 4.5 / std::sqrt(5.25), 1e-6);
}
