#include <algorithm>
#include <cmath>
#include <iostream>

#include "msa/numerics.hpp"

#include "msa/common.hpp"
#include "msa/graph.hpp"
#include "msa/normalize.hpp"
#include "msa/peaks.hpp"
#include "msa/reduce.hpp"
#include "loess_interpolated_fixture.hpp"
#include "seqlevel_order_fixture.hpp"
#include "msa/markers.hpp"
#include "mixture2_fixture.hpp"
#include "r_round3_fixture.hpp"
#include "test.hpp"

using namespace msa;

namespace {
// Cells from `k` Gaussian blobs in `d` dims (well separated).
DenseMatrix blobs(int k, int per, int d, uint64_t seed, std::vector<int32_t>* truth) {
  Rng rng(seed);
  DenseMatrix centers(k, d);
  for (auto& x : centers.values) x = 8.0 * rng.normal();
  DenseMatrix out(k * per, d);
  truth->clear();
  for (int c = 0; c < k; ++c)
    for (int i = 0; i < per; ++i) {
      truth->push_back(c);
      for (int j = 0; j < d; ++j) out.at(c * per + i, j) = centers.at(c, j) + rng.normal();
    }
  return out;
}

// A weighted planted-partition graph with overlapping groups: Leiden's result depends on the
// vertex order, and one round stops short of what a restart reaches.
CsrMatrix noisy_partition_graph(int n, int k, double p_in, double p_out, uint64_t seed) {
  Rng rng(seed);
  std::vector<Triplet> t;
  for (int i = 0; i < n; ++i)
    for (int j = i + 1; j < n; ++j)
      if (rng.uniform() < (i % k == j % k ? p_in : p_out)) {
        const float w = 0.2f + static_cast<float>(rng.uniform());
        t.push_back({i, j, w});
        t.push_back({j, i, w});
      }
  return csr_from_triplets(n, n, t);
}

uint64_t fnv1a(const std::vector<int32_t>& v) {
  uint64_t h = 1469598103934665603ULL;
  for (int32_t x : v) {
    h ^= static_cast<uint64_t>(static_cast<uint32_t>(x));
    h *= 1099511628211ULL;
  }
  return h;
}

CsrMatrix random_counts(int n, int p, uint64_t seed) {
  Rng rng(seed);
  std::vector<Triplet> t;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < p; ++j) {
      const double lam = 0.2 + 3.0 * ((i % 4) == (j % 4));
      // Poisson by inversion.
      double L = std::exp(-lam), pr = 1.0;
      int x = 0;
      do {
        ++x;
        pr *= rng.uniform();
      } while (pr > L);
      if (x - 1 > 0) t.push_back({i, j, static_cast<float>(x - 1)});
    }
  return csr_from_triplets(n, p, t);
}
}  // namespace

namespace {
double column_mean(const DenseMatrix& m, int64_t j) {
  double sum = 0; for (int64_t i = 0; i < m.rows; ++i) sum += m.at(i, j); return sum / m.rows;
}
void standardize_column(DenseMatrix& m, int64_t j) {
  const double mu = column_mean(m, j); double ss = 0;
  for (int64_t i = 0; i < m.rows; ++i) { m.at(i, j) -= mu; ss += m.at(i, j) * m.at(i, j); }
  const double sd = std::sqrt(ss / (m.rows - 1));
  if (sd > 0) for (int64_t i = 0; i < m.rows; ++i) m.at(i, j) /= sd;
}
}

TEST(pca_matches_direct_svd) {
  CsrMatrix x = random_counts(200, 40, 11);
  PcaOptions o;
  o.n_comps = 5;
  o.seed = 1;
  Embedding e = pca(x, o);
  // Dense reference: z-score columns, SVD.
  DenseMatrix m(200, 40);
  for (int64_t i = 0; i < 200; ++i)
    for (int64_t k = x.indptr[i]; k < x.indptr[i + 1]; ++k) m.at(i, x.indices[k]) = x.data[k];
  for (int j = 0; j < 40; ++j) {
    standardize_column(m, j);
  }
  const auto svd = numerics::svd(m);
  for (int c = 0; c < 5; ++c) CHECK_NEAR(e.singular_values[c], svd.D[c], 1e-6 * svd.D[0]);
  DenseMatrix ref(200, 5);
  for (int i = 0; i < 200; ++i)
    for (int c = 0; c < 5; ++c) ref.at(i, c) = svd.U.at(i, c);
  auto cosines = subspace_cosines(e.cells, ref);
  CHECK(cosines.back() > 0.999999);
}

TEST(pca_sparse_clip_matches_dense_reference) {
  // Counts with a few extreme values so that clipping at 3 sd changes the matrix.
  CsrMatrix x = random_counts(200, 30, 23);
  for (int64_t k = 0; k < x.nnz(); k += 97) x.data[k] *= 25.f;
  PcaOptions o;
  o.n_comps = 5;
  o.clip = 3.0;
  Embedding e = pca(x, o);
  CHECK(e.record.find("n_values_clipped") != nullptr);
  CHECK(e.record.find("n_values_clipped")->as_int() > 0);
  DenseMatrix m(200, 30);
  for (int64_t i = 0; i < 200; ++i)
    for (int64_t k = x.indptr[i]; k < x.indptr[i + 1]; ++k) m.at(i, x.indices[k]) = x.data[k];
  for (int j = 0; j < 30; ++j) {
    standardize_column(m, j);
    for (int64_t i = 0; i < m.rows; ++i) m.at(i, j) = std::clamp(m.at(i, j), -3.0, 3.0);
    const double mu = column_mean(m, j);
    for (int64_t i = 0; i < m.rows; ++i) m.at(i, j) -= mu;
  }
  const auto svd = numerics::svd(m);
  for (int c = 0; c < 5; ++c) CHECK_NEAR(e.singular_values[c], svd.D[c], 1e-5 * svd.D[0]);
}

TEST(pca_clip_path) {
  CsrMatrix x = random_counts(100, 30, 5);
  PcaOptions o;
  o.n_comps = 4;
  o.clip = 10.0;
  Embedding a = pca(x, o);
  o.clip = 0;
  Embedding b = pca(x, o);
  // No value exceeds 10 sd in this data, so both paths agree.
  auto cosines = subspace_cosines(a.cells, b.cells);
  CHECK(cosines.back() > 0.9999);
}

TEST(knn_exact_matches_bruteforce) {
  std::vector<int32_t> truth;
  DenseMatrix x = blobs(3, 40, 5, 3, &truth);
  KnnResult r = knn(x, 7, KnnMethod::Exact, 2);
  for (int64_t i = 0; i < x.rows; i += 17) {
    std::vector<std::pair<double, int>> d;
    for (int64_t j = 0; j < x.rows; ++j) {
      if (j == i) continue;
      double s = 0;
      for (int64_t c = 0; c < x.cols; ++c) s += (x.at(i, c) - x.at(j, c)) * (x.at(i, c) - x.at(j, c));
      d.emplace_back(std::sqrt(s), static_cast<int>(j));
    }
    std::sort(d.begin(), d.end());
    for (int j = 0; j < 7; ++j) CHECK_NEAR(r.dist[i * 7 + j], d[j].first, 1e-5);
  }
  KnnResult h = knn(x, 7, KnnMethod::Hnsw, 2);
  CHECK_EQ(h.k, 7);
}

TEST(graphs_symmetric) {
  std::vector<int32_t> truth;
  DenseMatrix x = blobs(3, 40, 5, 4, &truth);
  KnnResult r = knn(x, 10, KnnMethod::Exact, 2);
  for (GraphType t : {GraphType::Fuzzy, GraphType::Snn, GraphType::Knn}) {
    CsrMatrix g = build_graph(r, t, 2);
    g.validate("graph");
    CsrMatrix gt = transpose(g);
    CHECK(gt.indices == g.indices);
    for (size_t k = 0; k < g.data.size(); ++k) CHECK_NEAR(gt.data[k], g.data[k], 1e-6);
  }
}

TEST(leiden_recovers_blobs) {
  std::vector<int32_t> truth;
  DenseMatrix x = blobs(5, 60, 8, 9, &truth);
  KnnResult r = knn(x, 15, KnnMethod::Exact, 2);
  CsrMatrix g = fuzzy_graph(r, 2);
  // The default restarts until stable; one round (the default of earlier builds) recovers
  // well-separated blobs as well.
  ClusterResult c = leiden(g, 1.0, 0, false, 1);
  CHECK_EQ(c.n_clusters, 5);
  CHECK_NEAR(adjusted_rand_index(c.labels, truth), 1.0, 1e-12);
  ClusterResult c1 = leiden(g, 1.0, 0, false, 1, 1);
  CHECK_EQ(c1.n_clusters, 5);
  CHECK_NEAR(adjusted_rand_index(c1.labels, truth), 1.0, 1e-12);
  // Seeds change only the visiting order; well-separated blobs give the same partition.
  ClusterResult c2 = leiden(g, 1.0, 12345, false, 1);
  CHECK_NEAR(adjusted_rand_index(c.labels, c2.labels), 1.0, 1e-12);
  // Same seed, same result.
  ClusterResult c3 = leiden(g, 1.0, 0, false, 1);
  CHECK(c3.labels == c.labels);
  ClusterResult lv = louvain(g, 1.0, 0, false, 1);
  CHECK_NEAR(adjusted_rand_index(lv.labels, truth), 1.0, 1e-12);
  // Higher resolution never gives fewer clusters here.
  ClusterResult hi = leiden(g, 3.0, 0, false, 1);
  CHECK(hi.n_clusters >= 5);
}

TEST(leiden_community_zero_is_reachable) {
  // Regression test for the GVE-Leiden sentinel fix (third_party/gve_leiden/MODIFICATIONS.md).
  // In a search of 3,000 random planted-partition graphs this one gave modularity 0.3731 with
  // the upstream "community 0 = no move" sentinel and 0.3905 with the fix.
  Rng rng(1355);
  const int n = 20 + static_cast<int>(rng.below(60));
  const int k = 2 + static_cast<int>(rng.below(6));
  std::vector<Triplet> t;
  for (int i = 0; i < n; ++i)
    for (int j = i + 1; j < n; ++j) {
      const double p = (i % k == j % k) ? 0.35 : 0.06;
      if (rng.uniform() < p) {
        const float w = 0.2f + static_cast<float>(rng.uniform());
        t.push_back({i, j, w});
        t.push_back({j, i, w});
      }
    }
  CsrMatrix g = csr_from_triplets(n, n, t);
  // One round with the library's settings: the call the defect was found with, so that a restart
  // cannot hide it. The default is checked to be no worse.
  ClusterResult c = leiden(g, 1.0, 0, false, 1, 1);
  CHECK(c.quality > 0.39);
  CHECK(leiden(g, 1.0, 0, false, 1).quality >= c.quality);
}

TEST(leiden_restarts_until_stable_by_default) {
  CsrMatrix g = noisy_partition_graph(900, 12, 0.10, 0.012, 11);
  // One round (rounds = 1) is the call of builds before the restart. The constants are what the
  // library of those builds returned on this graph for seeds 0 to 3: modularity, cluster number
  // and a hash of the labels.
  const double q_one[] = {0.319568116640446, 0.329539796233974, 0.311100872246855, 0.316037398043141};
  const int k_one[] = {12, 12, 12, 11};
  const uint64_t h_one[] = {0x8b2a7bc797cd00bcULL, 0x0df7f58070d1a413ULL, 0x523f9c4c61bbe860ULL,
                            0x2eaff94d5834e16fULL};
  for (uint64_t seed = 0; seed < 4; ++seed) {
    ClusterResult one = leiden(g, 1.0, seed, false, 1, 1);
    CHECK_NEAR(one.quality, q_one[seed], 1e-12);
    CHECK_EQ(one.n_clusters, k_one[seed]);
    CHECK_EQ(fnv1a(one.labels), h_one[seed]);
    CHECK_EQ(one.record.find("rounds_mode")->as_string(), std::string("1"));
    CHECK_EQ(one.record.find("rounds")->as_int(), 1);
    CHECK_NEAR(one.record.find("settings")->find("tolerance")->as_float(), 1e-2, 0);
    CHECK_EQ(one.record.find("settings")->find("max_iterations")->as_int(), 20);
    // One round makes no vertex sweep and records none.
    CHECK(one.record.find("vertex_sweep") == nullptr);

    // The default: each call runs to convergence and restarts from the best partition so far
    // until a round brings no gain. Never below one round on the same graph and seed; here above.
    ClusterResult def = leiden(g, 1.0, seed, false, 1);
    CHECK(def.quality > one.quality + 0.01);
    CHECK_NEAR(def.quality, modularity(g, def.labels, 1.0), 0);
    CHECK_EQ(def.record.find("rounds_mode")->as_string(), std::string("until-stable"));
    CHECK_NEAR(def.record.find("settings")->find("tolerance")->as_float(), 0.0, 0);
    const auto& q = def.record.find("round_modularity")->as_float_array();
    const int64_t rounds = def.record.find("rounds")->as_int(), kept = def.record.find("round_kept")->as_int();
    CHECK(rounds >= 3);
    CHECK_EQ(static_cast<int64_t>(q.size()), rounds);
    CHECK_EQ(static_cast<int64_t>(def.record.find("round_n_clusters")->as_int_array().size()), rounds);
    // Every kept round raised modularity; the last round is the one that did not, and is dropped.
    CHECK_EQ(kept, rounds - 1);
    for (int64_t i = 1; i < kept; ++i) CHECK(q[i] > q[i - 1]);
    CHECK(!(q[rounds - 1] > q[kept - 1] + 1e-12));
    // The vertex sweep starts from the kept round; the result is never below that round.
    CHECK_NEAR(def.record.find("vertex_sweep")->find("modularity_before")->as_float(), q[kept - 1], 0);
    CHECK(def.quality >= q[kept - 1]);
    CHECK_EQ(def.record.find("n_clusters")->as_int(), static_cast<int64_t>(def.n_clusters));
    CHECK(!def.record.find("restart_cap_hit")->as_bool());
    CHECK(def.record.find("deterministic")->as_bool());
    // The one-round call is made as a floor and recorded; here the restarted result is above it.
    CHECK_NEAR(def.record.find("one_round_modularity")->as_float(), one.quality, 0);
    CHECK_EQ(def.record.find("one_round_n_clusters")->as_int(), static_cast<int64_t>(one.n_clusters));
    CHECK(!def.record.find("one_round_kept")->as_bool());

    // Same graph and seed, same labels: on a repeat, and at any thread count (the sequential path
    // takes no threads; the OpenMP thread count of the process is changed as well).
    CHECK(leiden(g, 1.0, seed, false, 1).labels == def.labels);
    const int before = num_threads();
    for (int threads : {1, 3, 8}) {
      set_num_threads(threads);
      CHECK(leiden(g, 1.0, seed, false, threads).labels == def.labels);
      CHECK(leiden(g, 1.0, seed, false, threads, 1).labels == one.labels);
    }
    set_num_threads(before);
  }
  // Only until-stable and 1 are defined.
  bool refused = false;
  try {
    leiden(g, 1.0, 0, false, 1, 2);
  } catch (const std::exception&) {
    refused = true;
  }
  CHECK(refused);
}

TEST(leiden_default_is_never_below_one_round) {
  // The default's first round is not the one-round call (its tolerance is 0). On this small graph
  // the one-round call scores higher than every restarted round: the default keeps its partition
  // and records that. The vertex sweep then starts from it, and here moves two vertices.
  CsrMatrix g = noisy_partition_graph(300, 4, 0.2, 0.05, 29);
  ClusterResult one = leiden(g, 1.0, 0, false, 1, 1);
  ClusterResult def = leiden(g, 1.0, 0, false, 1);
  const auto& q = def.record.find("round_modularity")->as_float_array();
  CHECK(one.quality > *std::max_element(q.begin(), q.end()));
  CHECK(def.record.find("one_round_kept")->as_bool());
  CHECK_EQ(def.record.find("round_kept")->as_int(), 0);
  CHECK_NEAR(def.record.find("one_round_modularity")->as_float(), one.quality, 0);
  const Value* sw = def.record.find("vertex_sweep");
  CHECK_NEAR(sw->find("modularity_before")->as_float(), one.quality, 0);
  CHECK(sw->find("kept")->as_bool());
  CHECK_EQ(sw->find("cells_moved")->as_int(), 2);
  CHECK(def.quality > one.quality);
  // Two of 300 vertices changed cluster (clusters are numbered by size, so labels are compared by ARI).
  const double ari = adjusted_rand_index(def.labels, one.labels);
  CHECK(ari < 1.0 && ari > 0.97);
  // Over small graphs and seeds, whichever partition is kept.
  for (uint64_t graph_seed = 1; graph_seed <= 20; ++graph_seed) {
    CsrMatrix h = noisy_partition_graph(100, 4, 0.2, 0.05, graph_seed);
    for (uint64_t seed = 0; seed < 4; ++seed)
      CHECK(leiden(h, 1.0, seed, false, 1).quality >= leiden(h, 1.0, seed, false, 1, 1).quality);
  }
}

TEST(leiden_vertex_sweep_is_never_below_the_rounds) {
  // After the rounds and the one-round floor the default makes one vertex-level sweep from the kept
  // partition and keeps the sweep's partition only when its modularity is higher. The constants are
  // what the build before the sweep returned as its default on this graph for seeds 0 to 3:
  // modularity and a hash of the labels. The sweep is kept for seed 0 and moves nothing for the others.
  CsrMatrix g = noisy_partition_graph(900, 12, 0.10, 0.012, 11);
  const double q_rounds[] = {0.353349432709084, 0.352035740464222, 0.352791293158368, 0.352859301579749};
  const uint64_t h_rounds[] = {0x05e2d111b5525e76ULL, 0xa1af0264ba0746caULL, 0x6388a8849b906803ULL,
                               0xd6cdbbbcc71c0aa1ULL};
  auto sweep_of = [](const ClusterResult& c) { return c.record.find("vertex_sweep"); };
  // The record agrees with the result, whichever partition was kept.
  auto consistent = [&](const CsrMatrix& graph, const ClusterResult& c) {
    const Value* sw = sweep_of(c);
    const double before = sw->find("modularity_before")->as_float(), after = sw->find("modularity_after")->as_float();
    const int64_t moved = sw->find("cells_moved")->as_int();
    CHECK(c.quality >= before);
    CHECK_NEAR(c.quality, modularity(graph, c.labels, 1.0), 0);
    CHECK(moved >= 0 && sw->find("iterations")->as_int() >= 0);
    if (sw->find("kept")->as_bool()) {
      CHECK(after > before + 1e-12 && moved > 0);
      CHECK_NEAR(c.quality, after, 0);
      CHECK_EQ(sw->find("n_clusters_after")->as_int(), static_cast<int64_t>(c.n_clusters));
    } else {
      CHECK_NEAR(c.quality, before, 0);
      CHECK_EQ(sw->find("n_clusters_before")->as_int(), static_cast<int64_t>(c.n_clusters));
    }
    // A vertex only joins a cluster that exists, so the sweep never adds one.
    CHECK(sw->find("n_clusters_after")->as_int() <= sw->find("n_clusters_before")->as_int());
  };
  for (uint64_t seed = 0; seed < 4; ++seed) {
    ClusterResult def = leiden(g, 1.0, seed, false, 1);
    const Value* sw = sweep_of(def);
    CHECK(sw != nullptr);
    consistent(g, def);
    // The sweep starts from the earlier default's partition and the result is never below it.
    CHECK_NEAR(sw->find("modularity_before")->as_float(), q_rounds[seed], 1e-12);
    CHECK(def.quality >= q_rounds[seed] - 1e-12);
    CHECK_EQ(sw->find("kept")->as_bool(), seed == 0);
    if (seed == 0) {
      CHECK_EQ(sw->find("cells_moved")->as_int(), 2);
      CHECK(def.quality > q_rounds[seed] + 1e-6);
      CHECK(fnv1a(def.labels) != h_rounds[seed]);
    } else {
      CHECK_EQ(sw->find("cells_moved")->as_int(), 0);
      CHECK_EQ(fnv1a(def.labels), h_rounds[seed]);
    }
    // Same graph and seed: the same labels and the same sweep on a repeat and at any thread count.
    const int before_threads = num_threads();
    for (int threads : {1, 3, 8}) {
      set_num_threads(threads);
      ClusterResult again = leiden(g, 1.0, seed, false, threads);
      CHECK(again.labels == def.labels);
      CHECK_NEAR(again.quality, def.quality, 0);
      CHECK_EQ(sweep_of(again)->find("kept")->as_bool(), sw->find("kept")->as_bool());
      CHECK_EQ(sweep_of(again)->find("cells_moved")->as_int(), sw->find("cells_moved")->as_int());
      CHECK_NEAR(sweep_of(again)->find("modularity_after")->as_float(), sw->find("modularity_after")->as_float(), 0);
    }
    set_num_threads(before_threads);
  }
  // Over small graphs and seeds the sweep is kept in some runs and not in others.
  int kept = 0, runs = 0;
  for (uint64_t graph_seed = 1; graph_seed <= 20; ++graph_seed) {
    CsrMatrix h = noisy_partition_graph(100, 4, 0.2, 0.05, graph_seed);
    for (uint64_t seed = 0; seed < 4; ++seed) {
      ClusterResult c = leiden(h, 1.0, seed, false, 1);
      consistent(h, c);
      kept += sweep_of(c)->find("kept")->as_bool();
      ++runs;
    }
  }
  CHECK(kept > 0 && kept < runs);
}

TEST(leiden_parallel_first_round_then_sequential_restarts) {
  // --cluster-parallel: the first round is the OpenMP call (not deterministic); the restarts are
  // sequential. Whatever the first round returns, the kept partition is never below it.
  CsrMatrix g = noisy_partition_graph(900, 12, 0.10, 0.012, 11);
  ClusterResult p = leiden(g, 1.0, 0, true, 2);
  const auto& q = p.record.find("round_modularity")->as_float_array();
  CHECK(p.quality >= q[0]);
  CHECK_NEAR(p.quality, modularity(g, p.labels, 1.0), 0);
  CHECK(!p.record.find("deterministic")->as_bool());
  CHECK(p.record.find("settings")->find("first_round") != nullptr);
  // The vertex sweep is made on this path as well, sequentially, from whatever the rounds kept.
  const Value* sw = p.record.find("vertex_sweep");
  CHECK(sw != nullptr);
  CHECK(sw->find("modularity_before")->as_float() >= q[0]);
  CHECK(p.quality >= sw->find("modularity_before")->as_float());
  CHECK_NEAR(p.quality, sw->find(sw->find("kept")->as_bool() ? "modularity_after" : "modularity_before")->as_float(), 0);
  ClusterResult p1 = leiden(g, 1.0, 0, true, 2, 1);
  CHECK_EQ(p1.record.find("rounds")->as_int(), 1);
  CHECK(p1.record.find("vertex_sweep") == nullptr);
}

TEST(kmeans_recovers_blobs) {
  std::vector<int32_t> truth;
  DenseMatrix x = blobs(4, 50, 6, 21, &truth);
  ClusterResult c = kmeans(x, 4, 1, 2);
  CHECK_NEAR(adjusted_rand_index(c.labels, truth), 1.0, 1e-12);
}

TEST(ari_nmi_known_values) {
  std::vector<int32_t> a = {0, 0, 0, 1, 1, 1}, b = {1, 1, 1, 0, 0, 0}, c = {0, 0, 1, 1, 2, 2};
  CHECK_NEAR(adjusted_rand_index(a, b), 1.0, 1e-12);
  CHECK_NEAR(normalized_mutual_information(a, b), 1.0, 1e-12);
  // sklearn: adjusted_rand_score([0,0,0,1,1,1],[0,0,1,1,2,2]) = 0.24242424...
  CHECK_NEAR(adjusted_rand_index(a, c), 0.2424242424, 1e-8);
}

TEST(loess_recovers_quadratic) {
  std::vector<double> x, y;
  for (int i = 0; i < 300; ++i) {
    x.push_back(i / 30.0);
    y.push_back(1.0 + 0.5 * x.back() - 0.1 * x.back() * x.back());
  }
  auto f = loess_fit(x, y, 0.3);
  for (int i = 0; i < 300; i += 13) CHECK_NEAR(f[i], y[i], 1e-8);
}

TEST(loess_interpolated_equals_r_on_constructed_points) {
  // The values R's loess returns (default surface) for points with a run of equal x centred on the
  // median of the first cell. Upper, the default, is R's cut; Lower is the other side of the run.
  const auto& x = loess_interpolated_fixture::x();
  const auto& y = loess_interpolated_fixture::y();
  const auto& want = loess_interpolated_fixture::fitted();
  CHECK_EQ(x.size(), static_cast<size_t>(161));
  const auto upper = loess_fit_interpolated(x, y, 0.3);
  const auto lower = loess_fit_interpolated(x, y, 0.3, LoessRunTie::Lower);
  double worst_upper = 0, worst_lower = 0;
  for (size_t i = 0; i < x.size(); ++i) {
    worst_upper = std::max(worst_upper, std::fabs(upper[i] - want[i]));
    worst_lower = std::max(worst_lower, std::fabs(lower[i] - want[i]));
  }
  CHECK(worst_upper < 1e-11);
  CHECK(worst_lower > 1e-4);
  // The order of the input does not matter, and a smooth curve is recovered between the cuts.
  std::vector<double> xr(x.rbegin(), x.rend()), yr(y.rbegin(), y.rend());
  const auto reversed = loess_fit_interpolated(xr, yr, 0.3);
  for (size_t i = 0; i < x.size(); ++i) CHECK_NEAR(reversed[x.size() - 1 - i], upper[i], 1e-12);
  std::vector<double> xs, ys;
  for (int i = 0; i < 300; ++i) {
    xs.push_back(i / 30.0);
    ys.push_back(1.0 + 0.5 * xs.back() - 0.1 * xs.back() * xs.back());
  }
  const auto smooth = loess_fit_interpolated(xs, ys, 0.3);
  for (int i = 0; i < 300; i += 13) CHECK_NEAR(smooth[i], ys[i], 1e-8);
}

TEST(hvg_vst_seurat_selection_rules) {
  // Counts with two genes that have no counts and two genes with the same counts in other cells.
  CsrMatrix base = random_counts(300, 60, 7);
  std::vector<Triplet> t;
  for (int64_t i = 0; i < base.n_rows; ++i)
    for (int64_t k = base.indptr[i]; k < base.indptr[i + 1]; ++k) {
      const int32_t j = base.indices[k];
      if (j == 5 || j == 40 || j == 33) continue;  // genes 5 and 40: no counts; gene 33 is written below
      t.push_back({i, j, base.data[k] * (j % 7 == 0 ? 6.f : 1.f)});
      if (j == 12) t.push_back({base.n_rows - 1 - i, 33, base.data[k]});  // gene 12's counts, cells reversed
    }
  CsrMatrix x = csr_from_triplets(base.n_rows, base.n_cols, t);
  const HvgResult all = hvg_vst_seurat(x, 60);
  // Genes without counts are never selected, however many are asked for.
  CHECK_EQ(all.selected.size(), static_cast<size_t>(58));
  CHECK_EQ(all.rank[5], static_cast<int64_t>(-1));
  CHECK_EQ(all.rank[40], static_cast<int64_t>(-1));
  for (size_t i = 0; i < all.selected.size(); ++i) {
    CHECK_EQ(all.rank[all.selected[i]], static_cast<int64_t>(i));
    if (i > 0) CHECK(all.variance_standardized[all.selected[i - 1]] >= all.variance_standardized[all.selected[i]]);
  }
  // The same counts in other cells: the same mean, variance and, to rounding, standardized variance.
  CHECK_NEAR(all.mean[33], all.mean[12], 1e-15);
  CHECK_NEAR(all.variance_expected[33], all.variance_expected[12], 1e-12);
  CHECK_NEAR(all.variance_standardized[33], all.variance_standardized[12], 1e-10);
  // A shorter list is the head of the longer one.
  const HvgResult top = hvg_vst_seurat(x, 10);
  CHECK_EQ(top.selected.size(), static_cast<size_t>(10));
  for (size_t i = 0; i < 10; ++i) CHECK_EQ(top.selected[i], all.selected[i]);
  // Means and variances are those of the direct selection; only the fit differs.
  const HvgResult direct = hvg_vst(x, 10);
  for (int64_t j = 0; j < x.n_cols; ++j) {
    CHECK_NEAR(all.mean[j], direct.mean[j], 1e-12);
    CHECK_NEAR(all.variance[j], direct.variance[j], 1e-9 * (1 + direct.variance[j]));
  }
}

TEST(pca_clip_without_recentring_matches_dense_reference) {
  // Seurat's order: z-score, clip, decompose as clipped. Sparse path (clip 10) and dense path (clip 3).
  for (double clip : {10.0, 3.0}) {
    CsrMatrix x = random_counts(200, 30, 23);
    for (int64_t k = 0; k < x.nnz(); k += 97) x.data[k] *= (clip > 5 ? 400.f : 25.f);
    if (clip < 5) {  // a gene whose mean is more than `clip` sd above zero sends pca() down the dense path
      std::vector<Triplet> t;
      for (int64_t i = 0; i < x.n_rows; ++i) {
        for (int64_t k = x.indptr[i]; k < x.indptr[i + 1]; ++k)
          if (x.indices[k] != 0) t.push_back({i, x.indices[k], x.data[k]});
        t.push_back({i, 0, i % 20 == 0 ? 21.f : 20.f});
      }
      x = csr_from_triplets(x.n_rows, x.n_cols, t);
    }
    PcaOptions o;
    o.n_comps = 5;
    o.clip = clip;
    o.clip_recenter = false;
    Embedding e = pca(x, o);
    CHECK(e.record.find("center_after_clip") != nullptr);
    CHECK_EQ(e.record.find("scaling")->as_string().find("sparse") != std::string::npos, clip > 5);
    DenseMatrix m(200, 30);
    for (int64_t i = 0; i < 200; ++i)
      for (int64_t k = x.indptr[i]; k < x.indptr[i + 1]; ++k) m.at(i, x.indices[k]) = x.data[k];
    DenseMatrix centred_again = m;
    double largest_mean = 0;
    for (int j = 0; j < 30; ++j) {
      standardize_column(m, j);
      for (int64_t i = 0; i < m.rows; ++i) m.at(i, j) = std::clamp(m.at(i, j), -clip, clip);
      const double mu = column_mean(m, j);
      largest_mean = std::max(largest_mean, std::fabs(mu));
      for (int64_t i = 0; i < m.rows; ++i) centred_again.at(i, j) = m.at(i, j) - mu;
    }
    CHECK(largest_mean > 1e-3);  // the clip leaves means that are not zero
    const auto svd = numerics::svd(m), svd2 = numerics::svd(centred_again);
    for (int c = 0; c < 5; ++c) CHECK_NEAR(e.singular_values[c], svd.D[c], 1e-5 * svd.D[0]);
    DenseMatrix ref(200, 5);
    for (int i = 0; i < 200; ++i)
      for (int c = 0; c < 5; ++c) ref.at(i, c) = svd.U.at(i, c);
    CHECK(subspace_cosines(e.cells, ref).back() > 0.99999);
    // A matrix that is not centred again gives coordinates whose means are not zero: those of the
    // reference, component by component. The default centres again and its coordinates have mean zero.
    o.clip_recenter = true;
    Embedding d = pca(x, o);
    CHECK(d.record.find("center_after_clip") == nullptr);
    for (int c = 0; c < 5; ++c) CHECK_NEAR(d.singular_values[c], svd2.D[c], 1e-5 * svd2.D[0]);
    double largest_shift = 0;
    for (int c = 0; c < 5; ++c) {
      double got = 0, want = 0, centred = 0;
      for (int i = 0; i < 200; ++i) {
        got += e.cells.at(i, c) / 200;
        want += svd.U.at(i, c) * svd.D[c] / 200;
        centred += d.cells.at(i, c) / 200;
      }
      CHECK_NEAR(std::fabs(got), std::fabs(want), 1e-4);
      CHECK_NEAR(centred, 0.0, 1e-9);
      largest_shift = std::max(largest_shift, std::fabs(want));
    }
    CHECK(largest_shift > 1e-3);
  }
}

TEST(tfidf_by_hand) {
  // 2 cells x 3 peaks: [1 0 3; 2 2 0]
  CsrMatrix m = csr_from_triplets(2, 3, {{0, 0, 1}, {0, 2, 3}, {1, 0, 2}, {1, 1, 2}});
  CsrMatrix t = tfidf(m, TfIdf::LogTfIdf, 1e4);
  // cell 0, peak 0: tf = 1/4, idf = 2/3 -> log1p(1/4 * 2/3 * 1e4)
  CHECK_NEAR(t.data[0], std::log1p(0.25 * (2.0 / 3.0) * 1e4), 1e-3);
  CsrMatrix u = tfidf(m, TfIdf::LogTfLogIdf, 1e4);
  CHECK_NEAR(u.data[0], std::log1p(0.25 * 1e4) * std::log1p(2.0 / 3.0), 1e-4);
  CsrMatrix l = shifted_log(m, 1e4);
  CHECK_NEAR(l.data[1], std::log1p(3.0 / 4.0 * 1e4), 1e-4);
}

TEST(lsi_working_dimension_is_an_option) {
  // 240 cells x 300 features of noise: the singular values after the first are close, so an iterative
  // decomposition that stops at its tolerance depends on its working dimension.
  CsrMatrix x = tfidf(random_counts(240, 300, 23), TfIdf::LogTfIdf, 1e4);
  std::vector<double> depth(240, 100.0);
  DenseMatrix m(240, 300);
  for (int64_t i = 0; i < 240; ++i)
    for (int64_t k = x.indptr[i]; k < x.indptr[i + 1]; ++k) m.at(i, x.indices[k]) = x.data[k];
  const auto svd = numerics::svd(m);
  LsiOptions o;
  o.n_comps = 8;
  o.seed = 5;
  o.depth_cor_max = 2.0;  // keep every component
  o.standardize = false;
  LsiResult standard = lsi(x, depth, o);
  CHECK(standard.embedding.record.find("extra_work") == nullptr);  // the record of earlier builds
  o.extra_work = 2 * o.n_comps;  // Signac's RunSVD: irlba.work = n * 3
  LsiResult wide = lsi(x, depth, o);
  CHECK_EQ(wide.embedding.record.find("extra_work")->as_int(), 16);
  CHECK_EQ(wide.embedding.cells.cols, 8);
  auto worst = [&](const LsiResult& r) {  // largest difference from the full decomposition, any component
    double w = 0;
    for (int c = 0; c < 8; ++c) {
      double dot = 0;
      for (int i = 0; i < 240; ++i) dot += r.embedding.cells.at(i, c) * svd.U.at(i, c);
      const double sign = dot < 0 ? -1.0 : 1.0;
      for (int i = 0; i < 240; ++i)
        w = std::max(w, std::fabs(sign * r.embedding.cells.at(i, c) / svd.D[c] - svd.U.at(i, c)));
    }
    return w;
  };
  for (int c = 0; c < 8; ++c) CHECK_NEAR(wide.embedding.singular_values[c], svd.D[c], 1e-6 * svd.D[0]);
  CHECK(worst(wide) <= worst(standard));
  CHECK(worst(wide) < 1e-4);
  // The option is the working dimension only: the same call twice is the same result.
  LsiResult again = lsi(x, depth, o);
  CHECK(again.embedding.cells.values == wide.embedding.cells.values);
}

namespace {
std::vector<std::string> words(const std::string& text) {
  std::vector<std::string> out;
  size_t i = 0;
  while (i < text.size()) {
    const size_t j = text.find(' ', i);
    out.push_back(text.substr(i, j == std::string::npos ? std::string::npos : j - i));
    if (j == std::string::npos) break;
    i = j + 1;
  }
  return out;
}
}  // namespace

TEST(sequence_names_rank_as_r_ranks_them) {
  // Each set, given in reverse and in byte order, sorts into the order R wrote.
  for (const auto& set : seqlevel_order_fixture::sets) {
    const std::vector<std::string> expected = words(set.ordered);
    std::vector<std::string> a(expected.rbegin(), expected.rend()), b = expected;
    std::sort(b.begin(), b.end());
    for (auto* names : {&a, &b}) {
      std::sort(names->begin(), names->end(), sequence_name_before);
      CHECK(*names == expected);
    }
    for (size_t i = 0; i + 1 < expected.size(); ++i) {
      CHECK(sequence_name_before(expected[i], expected[i + 1]));
      CHECK(!sequence_name_before(expected[i + 1], expected[i]));
    }
  }
}

TEST(signac_sequence_positions_follow_the_groups) {
  // Two groups of calls combined as CallPeaks combines them: the sequences of the group whose
  // cell comes first, in R's order, then the sequences only the other group has.
  const std::vector<std::string> first = words(seqlevel_order_fixture::first_group),
                                 second = words(seqlevel_order_fixture::second_group),
                                 rows = words(seqlevel_order_fixture::combined_rows);
  ChromSizes chroms;
  for (const char* name : {"chr1", "chr10", "chr2", "chrM", "chrX", "chrY", "GL000001.1", "GL000008.2", "KI270442.1", "chr7"})
    chroms.add(name, 1000);
  std::vector<GroupPeaks> groups(3);
  auto calls = [&](GroupPeaks& g, const std::vector<std::string>& names) {
    for (const auto& n : names) {
      NarrowPeak pk;
      pk.chrom = chroms.find(n);
      pk.start = 10;
      pk.end = 20;
      g.peaks.push_back(pk);
    }
  };
  calls(groups[2], first);   // group 2 is the group of the first cell
  calls(groups[0], second);  // group 1 has no call
  const std::vector<int32_t> group_of_cell = {-1, 2, 2, 0, 1, 0, 2};
  const auto position = signac_sequence_positions(groups, group_of_cell, chroms);
  CHECK_EQ(position.size(), chroms.size());
  std::vector<std::string> ordered(rows.size());
  int with_call = 0;
  for (size_t c = 0; c < chroms.size(); ++c)
    if (position[c] >= 0) {
      ++with_call;
      CHECK(position[c] < static_cast<int32_t>(rows.size()));
      ordered[position[c]] = chroms.names[c];
    }
  CHECK_EQ(with_call, static_cast<int>(rows.size()));
  CHECK(ordered == rows);
  CHECK_EQ(position[chroms.find("chr7")], -1);
  // The other group first: its sequences lead.
  const auto swapped = signac_sequence_positions(groups, {0, 2}, chroms);
  CHECK_EQ(swapped[chroms.find("chr1")], 0);
  CHECK(swapped[chroms.find("chr10")] > swapped[chroms.find("KI270442.1")]);
  // R's order(decreasing = TRUE) keeps equal values in their order, which std::stable_sort does.
  const std::vector<double> v = {5, 7, 5, 7, 5, 1};
  std::vector<int> order = {0, 1, 2, 3, 4, 5};
  std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return v[a] > v[b]; });
  for (int i = 0; i < 6; ++i) CHECK_EQ(order[i] + 1, seqlevel_order_fixture::decreasing_order_of_5_7_5_7_5_1[i]);
}

TEST(lsi_start_vector_is_an_option) {
  CsrMatrix x = tfidf(random_counts(240, 300, 23), TfIdf::LogTfIdf, 1e4);
  std::vector<double> depth(240, 100.0);
  LsiOptions o;
  o.n_comps = 8;
  o.seed = 5;
  o.depth_cor_max = 2.0;
  o.standardize = false;
  o.extra_work = 16;
  LsiResult standard = lsi(x, depth, o);
  CHECK(standard.embedding.record.find("start_vector") == nullptr);  // the record of earlier builds
  Rng rng(99);
  o.start.assign(300, 0.0);
  for (auto& value : o.start) value = rng.normal();
  LsiResult given = lsi(x, depth, o);
  CHECK_EQ(given.embedding.record.find("start_vector")->as_string(), std::string("given"));
  // With a start vector the seed of the library's generator is not read.
  o.seed = 6;
  LsiResult other_seed = lsi(x, depth, o);
  CHECK(other_seed.embedding.cells.values == given.embedding.cells.values);
  CHECK(given.embedding.cells.values != standard.embedding.cells.values);
  for (int c = 0; c < 8; ++c)
    CHECK_NEAR(given.embedding.singular_values[c], standard.embedding.singular_values[c], 1e-6 * standard.embedding.singular_values[0]);
  // One value per feature is needed.
  o.start.pop_back();
  bool threw = false;
  try {
    lsi(x, depth, o);
  } catch (const Error&) {
    threw = true;
  }
  CHECK(threw);
}

TEST(lsi_reads_double_precision_values_when_given) {
  const CsrMatrix counts = random_counts(240, 300, 23);
  const CsrMatrix x = tfidf(counts, TfIdf::LogTfIdf, 1e4);
  // Every column: the values of tfidf() before rounding, entry for entry.
  std::vector<int64_t> all(300);
  for (int j = 0; j < 300; ++j) all[j] = j;
  const std::vector<double> exact = tfidf_values(counts, TfIdf::LogTfIdf, 1e4, all);
  CHECK_EQ(static_cast<int64_t>(exact.size()), x.nnz());
  double largest = 0;
  for (int64_t k = 0; k < x.nnz(); ++k) {
    CHECK_EQ(static_cast<float>(exact[k]), x.data[k]);
    largest = std::max(largest, std::fabs(exact[k] - x.data[k]));
  }
  CHECK(largest > 0 && largest < 1e-6);  // rounding to single precision moved the values
  // A subset of the columns: the entries of select_cols, in its order.
  const std::vector<int64_t> some = {3, 17, 18, 120, 299};
  const CsrMatrix xs = select_cols(x, some);
  const std::vector<double> exact_some = tfidf_values(counts, TfIdf::LogTfIdf, 1e4, some);
  CHECK_EQ(static_cast<int64_t>(exact_some.size()), xs.nnz());
  for (int64_t k = 0; k < xs.nnz(); ++k) CHECK_EQ(static_cast<float>(exact_some[k]), xs.data[k]);
  // The decomposition of the double values against a full decomposition of them.
  DenseMatrix m(240, 300);
  for (int64_t i = 0; i < 240; ++i)
    for (int64_t k = x.indptr[i]; k < x.indptr[i + 1]; ++k) m.at(i, x.indices[k]) = exact[k];
  const auto svd = numerics::svd(m);
  std::vector<double> depth(240, 100.0);
  LsiOptions o;
  o.n_comps = 4;
  o.seed = 5;
  o.depth_cor_max = 2.0;
  o.standardize = false;
  o.extra_work = 40;
  const LsiResult single = lsi(x, depth, o);
  CHECK(single.embedding.record.find("values_precision") == nullptr);  // the record of earlier builds
  o.values = &exact;
  const LsiResult in_double = lsi(x, depth, o);
  CHECK_EQ(in_double.embedding.record.find("values_precision")->as_string(), std::string("double"));
  CHECK(in_double.embedding.cells.values != single.embedding.cells.values);
  // The singular values of the exact matrix are met more closely from the double values than
  // from the rounded ones.
  double error_double = 0, error_single = 0;
  for (int c = 0; c < 4; ++c) {
    error_double = std::max(error_double, std::fabs(in_double.embedding.singular_values[c] - svd.D[c]));
    error_single = std::max(error_single, std::fabs(single.embedding.singular_values[c] - svd.D[c]));
  }
  CHECK(error_double < error_single);
  CHECK(error_double < 1e-7 * svd.D[0]);
  // One value per stored entry is needed.
  std::vector<double> short_values(exact.begin(), exact.end() - 1);
  o.values = &short_values;
  bool threw = false;
  try {
    lsi(x, depth, o);
  } catch (const Error&) {
    threw = true;
  }
  CHECK(threw);
}

TEST(lsi_components_by_position) {
  CsrMatrix x = tfidf(random_counts(240, 300, 23), TfIdf::LogTfIdf, 1e4);
  // Depth that the first component follows: the row sums of the matrix.
  std::vector<double> depth = row_sums(random_counts(240, 300, 23));
  LsiOptions o;
  o.n_comps = 8;
  o.seed = 5;
  LsiResult by_rule = lsi(x, depth, o);
  CHECK(by_rule.embedding.record.find("kept_by") == nullptr);  // the record of earlier builds
  o.drop_first = 1;  // dims = 2:n
  LsiResult by_position = lsi(x, depth, o);
  CHECK_EQ(by_position.kept.size(), 7u);
  for (int c = 0; c < 7; ++c) CHECK_EQ(by_position.kept[c], c + 1);
  CHECK(by_position.embedding.record.find("kept_by")->as_string().find("after the first 1") != std::string::npos);
  CHECK(by_position.depth_correlation == by_rule.depth_correlation);  // recorded, not used
  // A component kept under both is the same column.
  for (size_t a = 0; a < by_rule.kept.size(); ++a)
    for (size_t b = 0; b < by_position.kept.size(); ++b)
      if (by_rule.kept[a] == by_position.kept[b])
        for (int i = 0; i < 240; ++i)
          CHECK_EQ(by_rule.embedding.cells.at(i, static_cast<int64_t>(a)), by_position.embedding.cells.at(i, static_cast<int64_t>(b)));
  o.drop_first = 0;
  CHECK_EQ(lsi(x, depth, o).kept.size(), 8u);
  o.drop_first = 3;
  const LsiResult three = lsi(x, depth, o);
  CHECK_EQ(three.kept.size(), 5u);
  CHECK_EQ(three.kept[0], 3);
  CHECK_EQ(three.embedding.cells.cols, 5);
}

TEST(spectral_runs) {
  CsrMatrix x = random_counts(150, 60, 17);
  SpectralOptions o;
  o.n_comps = 5;
  Embedding e = spectral(x, o);
  CHECK(e.cells.cols > 0);
  CHECK(e.singular_values[0] >= e.singular_values.back());
}

#include "msa/doublets_batch.hpp"
#include "msa/wnn.hpp"

TEST(scrublet_threshold_and_score) {
  // Scrublet's formula: q = (n+1)/(k+2), rho = 0.1, r = 2.
  const double q = (5 + 1.0) / (20 + 2.0);
  CHECK_NEAR(scrublet_score(5, 20, 0.1, 2.0), q * 0.1 / 2.0 / (1 - 0.1 - q * (1 - 0.1 - 0.05)), 1e-12);
  Rng rng(3);
  std::vector<double> v;
  for (int i = 0; i < 2000; ++i) v.push_back(0.1 + 0.03 * rng.normal());
  for (int i = 0; i < 1000; ++i) v.push_back(0.6 + 0.05 * rng.normal());
  const double t = threshold_minimum(v);
  CHECK(t > 0.2 && t < 0.5);
}

TEST(harmony_removes_shift) {
  // Two cell types x two batches; batch 1 shifted along a fixed direction.
  std::vector<int32_t> truth;
  DenseMatrix x = blobs(2, 200, 10, 31, &truth);
  std::vector<int32_t> batch(x.rows);
  Rng rng(7);
  for (int64_t i = 0; i < x.rows; ++i) {
    batch[i] = static_cast<int32_t>(rng.below(2));
    if (batch[i] == 1)
      for (int64_t j = 0; j < x.cols; ++j) x.at(i, j) += (j == 0 ? 6.0 : 0.0);
  }
  auto batch_gap = [&](const DenseMatrix& m) {
    // Mean difference between batches along dim 0 within cell type 0.
    double s[2] = {0, 0}, c[2] = {0, 0};
    for (int64_t i = 0; i < m.rows; ++i)
      if (truth[i] == 0) {
        s[batch[i]] += m.at(i, 0);
        c[batch[i]] += 1;
      }
    return std::fabs(s[1] / c[1] - s[0] / c[0]);
  };
  HarmonyOptions o;
  o.n_clusters = 10;
  HarmonyResult h = harmony(x, batch, o);
  CHECK(batch_gap(x) > 5.0);
  CHECK(batch_gap(h.corrected) < 1.0);
  // Cell types stay separable.
  KnnResult r = knn(h.corrected, 15, KnnMethod::Exact, 2);
  ClusterResult c = leiden(fuzzy_graph(r, 2), 0.3, 0, false, 1);
  CHECK(adjusted_rand_index(c.labels, truth) > 0.95);
}

TEST(wnn_weights_favour_informative_modality) {
  // Modality A separates 3 groups; modality B is noise. Weights should favour A.
  std::vector<int32_t> truth;
  DenseMatrix a = blobs(3, 80, 6, 41, &truth);
  Rng rng(9);
  DenseMatrix b(a.rows, 6);
  for (auto& v : b.values) v = rng.normal();
  WnnOptions o;
  o.k = 15;
  o.k_range = 50;
  WnnResult w = wnn({&a, &b}, {"A", "B"}, o);
  double ma = 0;
  for (double v : w.weights[0]) ma += v;
  ma /= a.rows;
  CHECK(ma > 0.6);
  ClusterResult c = leiden(w.graph, 1.0, 0, false, 1);
  CHECK(adjusted_rand_index(c.labels, truth) > 0.95);
}

TEST(snn_graph_with_and_without_self_matches_bruteforce) {
  std::vector<int32_t> truth;
  DenseMatrix x = blobs(3, 30, 5, 17, &truth);
  const int k = 8;
  KnnResult r = knn(x, k, KnnMethod::Exact, 1);
  for (bool self : {true, false}) {
    CsrMatrix g = snn_graph(r, 1.0 / 15.0, self);
    g.validate("snn");
    const int size = k + (self ? 1 : 0);
    int64_t edges = 0;
    for (int64_t i = 0; i < x.rows; ++i)
      for (int64_t j = 0; j < x.rows; ++j) {
        if (i == j) continue;
        std::vector<int32_t> a(r.index.begin() + i * k, r.index.begin() + (i + 1) * k);
        std::vector<int32_t> b(r.index.begin() + j * k, r.index.begin() + (j + 1) * k);
        if (self) {
          a.push_back(static_cast<int32_t>(i));
          b.push_back(static_cast<int32_t>(j));
        }
        int shared = 0;
        for (int32_t v : a) shared += std::count(b.begin(), b.end(), v) > 0;
        const double jac = static_cast<double>(shared) / (2.0 * size - shared);
        double stored = 0;
        for (int64_t e = g.indptr[i]; e < g.indptr[i + 1]; ++e)
          if (g.indices[e] == j) stored = g.data[e];
        if (jac >= 1.0 / 15.0) {
          CHECK_NEAR(stored, jac, 1e-6);
          ++edges;
        } else {
          CHECK_EQ(stored, 0.0);
        }
      }
    CHECK_EQ(edges, g.nnz());
  }
  // The default is the set with the cell itself.
  CHECK(snn_graph(r, 1.0 / 15.0).data == snn_graph(r, 1.0 / 15.0, true).data);
}

TEST(clustering_graph_options) {
  // Two triangles joined by one edge, weights 0.5 inside and 0.25 between.
  std::vector<Triplet> t;
  auto edge = [&](int a, int b, float w) {
    t.push_back({a, b, w});
    t.push_back({b, a, w});
  };
  for (int base : {0, 3}) {
    edge(base, base + 1, 0.5f);
    edge(base, base + 2, 0.5f);
    edge(base + 1, base + 2, 0.5f);
  }
  edge(2, 3, 0.25f);
  CsrMatrix g = csr_from_triplets(6, 6, t);
  ClusterGraphOptions none, unit, loops, both;
  unit.unit_weights = true;
  loops.self_loops = true;
  both.unit_weights = both.self_loops = true;
  CHECK(clustering_graph(g, none).data == g.data);
  CsrMatrix u = clustering_graph(g, unit);
  CHECK(u.indices == g.indices);
  for (float w : u.data) CHECK_EQ(w, 1.f);
  CsrMatrix b = clustering_graph(g, both);
  b.validate("unit weights and self-loops");
  CHECK_EQ(b.nnz(), g.nnz() + 6);
  for (int64_t i = 0; i < 6; ++i) {
    bool diagonal = false;
    for (int64_t e = b.indptr[i]; e < b.indptr[i + 1]; ++e) {
      CHECK_EQ(b.data[e], 1.f);
      diagonal = diagonal || b.indices[e] == i;
    }
    CHECK(diagonal);
  }
  CsrMatrix l = clustering_graph(g, loops);
  CHECK_EQ(l.nnz(), g.nnz() + 6);
  // Modularity of the two triangles with every edge 1 and a self-edge of 1 per vertex: twice the
  // total weight is 14 + 6, each triangle holds 6 + 3 of it inside and has degree sum 7 + 3.
  const std::vector<int32_t> two = {0, 0, 0, 1, 1, 1};
  CHECK_NEAR(modularity(b, two, 1.0), 2 * (9.0 / 20 - 0.25), 1e-12);
  CHECK_NEAR(modularity(u, two, 1.0), 2 * (6.0 / 14 - 0.25), 1e-12);
  // The clustering reports the objective of the graph it read, and unit weights give the labels
  // of the same graph with every weight set to 1 by hand.
  std::vector<int32_t> truth;
  DenseMatrix x = blobs(4, 50, 6, 23, &truth);
  KnnResult r = knn(x, 14, KnnMethod::Exact, 1);
  CsrMatrix s = snn_graph(r, 1.0 / 15.0);
  CsrMatrix ones = s;
  for (auto& w : ones.data) w = 1.f;
  for (uint64_t seed : {0ull, 7ull}) {
    ClusterResult a = leiden(s, 1.0, seed, false, 1, kLeidenUntilStable, unit);
    CHECK(a.labels == leiden(ones, 1.0, seed, false, 1).labels);
    CHECK_NEAR(a.quality, modularity(ones, a.labels, 1.0), 1e-12);
    ClusterResult c = leiden(s, 1.0, seed, false, 1, kLeidenUntilStable, both);
    CHECK_NEAR(c.quality, modularity(clustering_graph(s, both), c.labels, 1.0), 1e-12);
    CHECK_NEAR(adjusted_rand_index(c.labels, truth), 1.0, 1e-12);
    CHECK_EQ(c.record.find("edge_weights")->as_string(), "unit");
    CHECK(c.record.find("self_loops")->as_bool());
    // Without options the call and its record are those of earlier builds.
    ClusterResult d = leiden(s, 1.0, seed, false, 1, kLeidenUntilStable, none);
    CHECK(d.labels == leiden(s, 1.0, seed, false, 1).labels);
    CHECK(d.record.find("edge_weights") == nullptr);
    ClusterResult lv = louvain(s, 1.0, seed, false, 1, both);
    CHECK_NEAR(lv.quality, modularity(clustering_graph(s, both), lv.labels, 1.0), 1e-12);
  }
}

TEST(group_singletons_joins_one_cell_clusters) {
  // Cells 0-2 and 3-5 are two clusters; cell 6 is alone with a stronger mean weight to the
  // second; cell 7 has no edge and goes to the larger cluster once 6 has joined.
  std::vector<Triplet> t;
  auto edge = [&](int a, int b, float w) {
    t.push_back({a, b, w});
    t.push_back({b, a, w});
  };
  for (int base : {0, 3}) {
    edge(base, base + 1, 1.f);
    edge(base, base + 2, 1.f);
    edge(base + 1, base + 2, 1.f);
  }
  edge(6, 0, 0.5f);
  edge(6, 3, 0.4f);
  edge(6, 4, 0.4f);
  CsrMatrix g = csr_from_triplets(8, 8, t);
  std::vector<int32_t> labels = {0, 0, 0, 1, 1, 1, 2, 3};
  int k = 0;
  CHECK_EQ(group_singletons(g, labels, &k), 2);
  CHECK_EQ(k, 2);
  CHECK_EQ(labels[6], labels[3]);  // 0.8 / 3 against 0.5 / 3
  CHECK_EQ(labels[7], labels[3]);  // no edge: the larger cluster, now four cells
  CHECK(labels[0] != labels[3]);
  CHECK_EQ(labels[3], 0);          // renumbered by size
  std::vector<int32_t> none = {0, 0, 0, 1, 1, 1, 1, 1};
  CHECK_EQ(group_singletons(g, none, &k), 0);
  CHECK_EQ(k, 2);
}

TEST(group_singletons_draws_as_r) {
  // What Seurat 5.3.0's GroupSingletons returns for the same graphs and labels; the expected values were
  // written by validation/graph_cluster_compat/export_group_singletons_reference.R.
  // 14 cells in four clusters that first appear in the order c, a, d, b (labels 2, 0, 3, 1), four cells alone.
  std::vector<Triplet> t;
  auto edge = [&](int a, int b, float w) {
    t.push_back({a, b, w});
    t.push_back({b, a, w});
  };
  edge(15, 0, 0.5f);   // cell 15: 1.0 to c, which has four cells once cell 14 has joined it ...
  edge(15, 1, 0.5f);
  edge(15, 9, 0.5f);   // ... and 1.25 to the five cells of b: 0.25 and 0.25
  edge(15, 10, 0.5f);
  edge(15, 11, 0.25f);
  edge(16, 9, 0.5f);   // cell 16: 0.1 to b, 0.0625 to a
  edge(16, 3, 0.25f);
  const CsrMatrix g = csr_from_triplets(18, 18, t);
  const std::vector<int32_t> start = {2, 2, 2, 0, 0, 0, 0, 3, 3, 1, 1, 1, 1, 1, 4, 5, 6, 7};
  std::vector<int32_t> labels = start;
  int k = 0, tied = 0;
  CHECK_EQ(group_singletons(g, labels, &k, SingletonTies::RDraw, &tied), 4);
  CHECK_EQ(k, 4);
  CHECK_EQ(tied, 3);                  // cells 14 and 17 (no edge: four clusters) and cell 15 (two clusters)
  CHECK_EQ(labels[14], labels[0]);    // R: c, the first of the four in order of appearance
  CHECK_EQ(labels[15], labels[0]);    // R: c, tied with the larger b
  CHECK_EQ(labels[16], labels[9]);    // R: b
  CHECK_EQ(labels[17], labels[0]);    // R: c
  CHECK(labels[0] != labels[9] && labels[3] != labels[7]);
  // The default rule gives a tie to the largest cluster: b for the two cells without edges. Cell 15 then has
  // no tie (1.0 / 3 to c against 1.25 / 6 to b).
  labels = start;
  CHECK_EQ(group_singletons(g, labels, &k), 4);
  CHECK_EQ(labels[14], labels[9]);
  CHECK_EQ(labels[15], labels[0]);
  CHECK_EQ(labels[17], labels[9]);
  // The draw: of n tied clusters R takes the first for n = 1 to 8 and the ninth for n = 9 to 16
  // (set.seed(1); sample(candidates, 1)). Here the clusters appear in another order than their labels.
  const int pick[16] = {1, 1, 1, 1, 1, 1, 1, 1, 9, 9, 9, 9, 9, 9, 9, 9};
  for (int n = 1; n <= 16; ++n) {
    std::vector<int32_t> l;
    for (int c = 0; c < n; ++c) {
      const int32_t label = (c * 7 + 3) % n;  // a permutation of 0..n-1 for n not a multiple of 7
      l.push_back(n == 7 || n == 14 ? c : label);
      l.push_back(n == 7 || n == 14 ? c : label);
    }
    const int32_t wanted_cell = 2 * (pick[n - 1] - 1);  // a cell of the cluster R draws
    l.push_back(n);                                     // one more cell, alone, without edges
    const CsrMatrix empty = csr_from_triplets(2 * n + 1, 2 * n + 1, {});
    CHECK_EQ(group_singletons(empty, l, &k, SingletonTies::RDraw, &tied), 1);
    CHECK_EQ(k, n);
    CHECK_EQ(tied, n > 1 ? 1 : 0);
    CHECK_EQ(l[2 * n], l[wanted_cell]);
  }
  // Nine clusters in the order g4 g1 g7 g2 g9 g3 g8 g5 g6: R joins the cell without edges to g6.
  std::vector<int32_t> nine;
  for (int32_t c : {4, 1, 7, 2, 9, 3, 8, 5, 6}) {
    nine.push_back(c);
    nine.push_back(c);
  }
  nine.push_back(0);
  CHECK_EQ(group_singletons(csr_from_triplets(19, 19, {}), nine, &k, SingletonTies::RDraw), 1);
  CHECK_EQ(nine[18], nine[16]);
}

TEST(wnn_options_against_the_default_path) {
  // With the cell counted in k and k_range raised by one, the same cells predict and the same
  // candidates enter as in the default path, so the weights and the first k weighted neighbours
  // are the default's (the default reads single-precision distances).
  std::vector<int32_t> truth;
  std::vector<int32_t> same_groups;
  DenseMatrix a = blobs(3, 60, 6, 41, &truth);
  DenseMatrix b = blobs(3, 60, 4, 43, &same_groups);
  WnnOptions o;
  o.k = 10;
  o.k_range = 40;
  WnnResult native = wnn({&a, &b}, {"A", "B"}, o);
  WnnOptions c = o;
  c.k = 11;
  c.k_range = 41;
  c.k_counts_self = true;
  CHECK(!c.native());
  WnnResult w = wnn({&a, &b}, {"A", "B"}, c);
  CHECK_EQ(w.knn.k, 11);
  int64_t same = 0;
  for (int64_t i = 0; i < a.rows; ++i) {
    for (size_t m = 0; m < 2; ++m) CHECK_NEAR(w.weights[m][i], native.weights[m][i], 1e-4);
    bool row = true;
    for (int j = 0; j < 10; ++j) row = row && w.knn.index[i * 11 + j] == native.knn.index[i * 10 + j];
    same += row;
  }
  CHECK(same >= a.rows - 2);
  // Pairwise scores equal the mean-cross rule for two modalities unless a score passes 200.
  WnnOptions p = c;
  p.scores = WnnScores::Pairwise;
  WnnResult wp = wnn({&a, &b}, {"A", "B"}, p);
  for (int64_t i = 0; i < a.rows; ++i) CHECK_NEAR(wp.weights[0][i] + wp.weights[1][i], 1.0, 1e-12);
  // Shared-neighbour joint graph: Jaccard index of the weighted neighbour lists without the cell.
  WnnOptions s = c;
  s.graph = WnnGraph::Snn;
  WnnResult ws = wnn({&a, &b}, {"A", "B"}, s);
  CHECK(ws.knn.index == w.knn.index);
  CsrMatrix expected = snn_graph(ws.knn, 1.0 / 15.0, false);
  CHECK(ws.graph.indices == expected.indices);
  CHECK(ws.graph.data == expected.data);
  // Bandwidth from the cells with the lowest non-zero Jaccard index: three modalities, weights sum to 1.
  WnnOptions f = s;
  f.bandwidth = WnnBandwidth::SnnFar;
  f.scores = WnnScores::Pairwise;
  DenseMatrix d = blobs(3, 60, 5, 47, &same_groups);
  WnnResult w3 = wnn({&a, &b, &d}, {"A", "B", "D"}, f);
  for (int64_t i = 0; i < a.rows; ++i) {
    CHECK_NEAR(w3.weights[0][i] + w3.weights[1][i] + w3.weights[2][i], 1.0, 1e-12);
    for (size_t m = 0; m < 3; ++m) CHECK(w3.width[m][i] > 0);
  }
  ClusterGraphOptions both;
  both.unit_weights = both.self_loops = true;
  ClusterResult cl = leiden(w3.graph, 1.0, 0, false, 1, kLeidenUntilStable, both);
  CHECK(adjusted_rand_index(cl.labels, truth) > 0.95);
}

TEST(exact_neighbours_rank_before_rounding_output_distances) {
  // Distances vanish when cast to float, but ranking must use the original
  // binary64 distances, with input order breaking an exact tie.
  DenseMatrix x;
  x.rows = 4; x.cols = 1; x.values = {0, 1e-150, 2e-150, 4e-150};
  const auto result = knn(x, 3, KnnMethod::Exact, 1);
  CHECK_EQ(result.index[3], 0);
  CHECK_EQ(result.index[4], 2);
  CHECK_EQ(result.index[5], 3);
  CHECK_EQ(result.index[6], 1);
  CHECK_EQ(result.index[7], 0);
  CHECK_EQ(result.index[8], 3);
  for (float distance : result.dist) CHECK_EQ(distance, 0.f);
}

TEST(annoy_lists_hold_the_cell_and_do_not_depend_on_threads) {
  std::vector<int32_t> truth;
  DenseMatrix x = blobs(4, 150, 7, 61, &truth);
  const int k = 15;
  AnnoyOptions o;
  AnnoyLists one = annoy_lists(x, k, o, 1);
  AnnoyLists four = annoy_lists(x, k, o, 4);
  CHECK(one.index == four.index);
  CHECK(one.dist == four.dist);
  CHECK_EQ(one.n_trees, 50);
  CHECK_EQ(one.search_k, static_cast<int64_t>(k) * 50);  // 0 is Annoy's default: items x trees
  AnnoyOptions explicit_k = o;
  explicit_k.search_k = static_cast<int64_t>(k) * 50;
  CHECK(annoy_lists(x, k, explicit_k, 2).index == one.index);
  // A second index over the same rows is the same index: the seed is Annoy's fixed default.
  CHECK(annoy_lists(x, k, o, 2).index == one.index);
  int64_t in_exact = 0;
  KnnResult exact = knn(x, k - 1, KnnMethod::Exact, 1);
  for (int64_t i = 0; i < x.rows; ++i) {
    // The cell itself comes first at distance 0; distances rise; each is the single-precision
    // distance between the rows rounded to single precision.
    CHECK_EQ(one.index[i * k], static_cast<int32_t>(i));
    CHECK(one.dist[i * k] == 0.f);
    std::vector<int32_t> seen;
    for (int j = 0; j < k; ++j) {
      const int32_t c = one.index[i * k + j];
      CHECK(std::find(seen.begin(), seen.end(), c) == seen.end());
      seen.push_back(c);
      if (j > 0) CHECK(one.dist[i * k + j] >= one.dist[i * k + j - 1]);
      float s = 0.f;
      for (int64_t d = 0; d < x.cols; ++d) {
        const float t = static_cast<float>(x.at(i, d)) - static_cast<float>(x.at(c, d));
        volatile float square = t * t;  // rounded before it is added, as in Annoy's build
        s += square;
      }
      CHECK(one.dist[i * k + j] == std::sqrt(s));
      if (j > 0)
        for (int e = 0; e < k - 1; ++e) in_exact += exact.index[i * (k - 1) + e] == c;
    }
  }
  CHECK(in_exact > 0.95 * static_cast<double>(x.rows * (k - 1)));
  // More trees or a wider search are other lists; the generic search takes the cell out.
  AnnoyOptions wide = o;
  wide.search_k = 20000;
  AnnoyLists all = annoy_lists(x, k, wide, 2);
  for (int64_t i = 0; i < x.rows; ++i)
    for (int j = 1; j < k; ++j) CHECK_EQ(all.index[i * k + j], exact.index[i * (k - 1) + j - 1]);
  KnnResult r = knn(x, k - 1, KnnMethod::Annoy, 3, 100000, o);
  CHECK_EQ(r.k, k - 1);
  for (int64_t i = 0; i < x.rows; ++i)
    for (int j = 0; j < k - 1; ++j) {
      CHECK_EQ(r.index[i * (k - 1) + j], one.index[i * k + j + 1]);
      CHECK(r.dist[i * (k - 1) + j] == one.dist[i * k + j + 1]);
    }
  CHECK_EQ(static_cast<int>(parse_knn_method("annoy")), static_cast<int>(KnnMethod::Annoy));
  // A search that cannot return the items asked for fails instead of returning short lists.
  AnnoyOptions narrow;
  narrow.n_trees = 1;
  narrow.search_k = 1;
  bool failed = false;
  try {
    annoy_lists(x, 100, narrow, 1);
  } catch (const std::exception&) {
    failed = true;
  }
  CHECK(failed);
}

TEST(annoy_identical_rows_come_in_cell_order) {
  // Equal distances are returned in cell order, so of identical rows the earlier cell is first
  // in the lists of both, and the later cell is not first in its own list.
  std::vector<int32_t> truth;
  DenseMatrix x = blobs(2, 100, 5, 67, &truth);
  for (int64_t d = 0; d < x.cols; ++d) {
    x.at(10, d) = x.at(9, d);
    x.at(150, d) = x.at(9, d);
  }
  const int k = 6;
  AnnoyLists l = annoy_lists(x, k, AnnoyOptions(), 1);
  for (int64_t i : {9, 10, 150}) {
    CHECK_EQ(l.index[i * k], 9);
    CHECK_EQ(l.index[i * k + 1], 10);
    CHECK_EQ(l.index[i * k + 2], 150);
    for (int j = 0; j < 3; ++j) CHECK(l.dist[i * k + j] == 0.f);
  }
  // The generic search takes the cell itself out wherever it is.
  KnnResult r = knn(x, k - 1, KnnMethod::Annoy, 1);
  CHECK_EQ(r.index[10 * (k - 1)], 9);
  CHECK_EQ(r.index[10 * (k - 1) + 1], 150);
  CHECK_EQ(r.index[9 * (k - 1)], 10);
  for (int64_t i = 0; i < x.rows; ++i)
    for (int j = 0; j < k - 1; ++j) CHECK(r.index[i * (k - 1) + j] != i);
}

TEST(projection_forest_handles_small_roots_and_degenerate_splits) {
  // A root leaf is a graph node, even for one cell. With a fully collected
  // constant cloud, every distance ties and the original input order wins.
  for (int n : {1, 3, 9}) {
    DenseMatrix x;
    x.rows = n; x.cols = 1; x.values.assign(n, 2.5);
    AnnoyOptions options;
    options.search_k = n * options.n_trees;
    const auto result = annoy_lists(x, n, options, 1);
    for (int row = 0; row < n; ++row) for (int j = 0; j < n; ++j) {
      CHECK_EQ(result.index[row * n + j], j);
      CHECK_EQ(result.dist[row * n + j], 0.f);
    }
  }
}

TEST(wnn_annoy_makes_two_searches) {
  // With annoy and Seurat's conventions the joint analysis searches each modality twice, for k
  // and for k_range items, and leaves the first item of each list out. The second search is not
  // the first one extended: it collects more items from the trees.
  std::vector<int32_t> truth, other;
  DenseMatrix a = blobs(3, 200, 6, 71, &truth);
  DenseMatrix b = blobs(3, 200, 4, 73, &other);
  WnnOptions o;
  o.k = 10;
  o.k_range = 60;
  o.l2_normalize = false;  // so that the lists can be recomputed here on the same rows
  o.knn_method = KnnMethod::Annoy;
  o.bandwidth = WnnBandwidth::SnnFar;
  o.scores = WnnScores::Pairwise;
  o.graph = WnnGraph::Snn;
  o.k_counts_self = true;
  o.keep_lists = true;
  o.threads = 1;
  WnnResult w = wnn({&a, &b}, {"A", "B"}, o);
  const DenseMatrix* x[2] = {&a, &b};
  for (size_t m = 0; m < 2; ++m) {
    AnnoyLists p = annoy_lists(*x[m], 10, o.annoy, 1);
    AnnoyLists c = annoy_lists(*x[m], 60, o.annoy, 1);
    CHECK(w.predicting_lists[m] == p.index);
    CHECK(w.candidate_lists[m] == c.index);
    for (int64_t i = 0; i < a.rows; ++i) CHECK(w.nearest[m][i] == static_cast<double>(p.dist[i * 10 + 1]));
  }
  CHECK_EQ(w.record["predicting_cells"].as_int(), 9);
  CHECK_EQ(w.record["candidates_per_modality"].as_int(), 59);
  WnnOptions t = o;
  t.threads = 4;
  WnnResult w4 = wnn({&a, &b}, {"A", "B"}, t);
  CHECK(w4.knn.index == w.knn.index);
  CHECK(w4.predicting_lists == w.predicting_lists);
  for (int64_t i = 0; i < a.rows; ++i) {
    CHECK_NEAR(w.weights[0][i] + w.weights[1][i], 1.0, 1e-12);
    CHECK_NEAR(w4.weights[0][i], w.weights[0][i], 1e-12);
    for (int j = 0; j < 10; ++j) CHECK(w.knn.index[i * 10 + j] != i);
  }
  // Without the cell counted in k, one more item is asked for in each search.
  WnnOptions u = o;
  u.k_counts_self = false;
  WnnResult wu = wnn({&a, &b}, {"A", "B"}, u);
  CHECK(wu.predicting_lists[0] == annoy_lists(a, 11, o.annoy, 1).index);
  CHECK(wu.candidate_lists[0] == annoy_lists(a, 61, o.annoy, 1).index);
  // The default joint options with annoy: one search per modality through the generic call.
  WnnOptions d;
  d.k = 10;
  d.k_range = 60;
  d.knn_method = KnnMethod::Annoy;
  CHECK(d.native());
  WnnResult wd = wnn({&a, &b}, {"A", "B"}, d);
  CHECK_EQ(wd.knn.k, 10);
  for (int64_t i = 0; i < a.rows; ++i) CHECK_NEAR(wd.weights[0][i] + wd.weights[1][i], 1.0, 1e-12);
}

#include "msa/markers.hpp"

TEST(wilcoxon_matches_bruteforce) {
  // 60 cells x 5 features with ties and zeros; 3 groups.
  Rng rng(5);
  std::vector<Triplet> t;
  std::vector<int32_t> groups(60);
  for (int i = 0; i < 60; ++i) {
    groups[i] = i % 3;
    for (int j = 0; j < 5; ++j) {
      if (rng.uniform() < 0.5) continue;
      const double v = std::floor((j == groups[i] ? 3.0 : 1.0) + 2.0 * rng.uniform());
      t.push_back({i, j, static_cast<float>(v)});
    }
  }
  CsrMatrix x = csr_from_triplets(60, 5, t);
  MarkerOptions o;
  o.top = 0;
  MarkerResult r = wilcoxon_markers(x, groups, 3, o);
  // Brute force for group 0, feature 0.
  std::vector<double> v(60, 0.0);
  for (int64_t i = 0; i < 60; ++i)
    for (int64_t k = x.indptr[i]; k < x.indptr[i + 1]; ++k)
      if (x.indices[k] == 0) v[i] = x.data[k];
  std::vector<std::pair<double, int>> s;
  for (int i = 0; i < 60; ++i) s.emplace_back(v[i], i);
  std::sort(s.begin(), s.end());
  std::vector<double> rank(60);
  double ties = 0;
  for (size_t i = 0; i < s.size();) {
    size_t e = i;
    while (e < s.size() && s[e].first == s[i].first) ++e;
    const double tc = e - i;
    for (size_t q = i; q < e; ++q) rank[s[q].second] = (i + 1 + e) / 2.0;
    ties += tc * tc * tc - tc;
    i = e;
  }
  double R = 0;
  for (int i = 0; i < 60; ++i)
    if (groups[i] == 0) R += rank[i];
  const double n1 = 20, n2 = 40, n = 60;
  const double U = R - n1 * (n1 + 1) / 2;
  const double z = (U - n1 * n2 / 2) / std::sqrt(n1 * n2 / 12 * ((n + 1) - ties / (n * (n - 1))));
  bool found = false;
  for (const auto& row : r.rows)
    if (row.group == 0 && row.feature == 0) {
      CHECK_NEAR(row.z, z, 1e-9);
      found = true;
    }
  CHECK(found);
}

TEST(mixture2_first_mean_is_mclusts) {
  // 40 cells of constructed protein values: the mean of the first mixture component as mclust::Mclust(x, G = 2)
  // reports it, and the model it takes (validation/protein_compat/export_dsb_reference.R wrote the fixture).
  int exact = 0, same_model = 0;
  double worst = 0;
  for (int c = 0; c < mixture2_fixture::n_cases; ++c) {
    const std::vector<double> x(mixture2_fixture::values[c], mixture2_fixture::values[c] + mixture2_fixture::n_values);
    bool ok = false, unequal = false;
    const double m = mixture2_first_mean(x, &ok, &unequal);
    CHECK(ok);
    const double d = std::fabs(m - mixture2_fixture::mclust_mean[c]);
    exact += d < 1e-9;
    worst = std::max(worst, d);
    same_model += unequal == mixture2_fixture::mclust_unequal[c];
  }
  std::cout << "    mixture2_first_mean: " << exact << " of " << mixture2_fixture::n_cases << " equal to 1e-9, largest difference "
            << worst << "\n";
  CHECK_EQ(same_model, mixture2_fixture::n_cases);
  CHECK_EQ(exact, mixture2_fixture::n_cases);
  // Without two values, or with one value repeated, there is no fit.
  bool ok = true;
  CHECK(std::isnan(mixture2_first_mean({1.0}, &ok)));
  CHECK(!ok);
  ok = true;
  mixture2_first_mean(std::vector<double>(20, 2.5), &ok);
  CHECK(!ok);
}

TEST(r_round3_is_rs_round) {
  // Every fraction k / n that is a half in the third decimal, for five denominators: up or down as R's
  // round(k / n, 3) goes (validation/marker_compat/export_seurat_reference.R wrote the fixture).
  int64_t checked = 0, up = 0;
  for (const auto& h : r_round3_fixture::halves) {
    size_t at = 0;
    for (int k = 1; k < h.n; ++k) {
      const int64_t q = static_cast<int64_t>(k) * 2000;
      if (q % h.n != 0 || (q / h.n) % 2 != 1) continue;
      const double x = static_cast<double>(k) / h.n, r = r_round3(x);
      CHECK(h.up[at] == '0' || h.up[at] == '1');
      CHECK_EQ(r > x, h.up[at] == '1');
      CHECK(std::fabs(r - x) < 0.00051);
      up += r > x;
      ++at;
      ++checked;
    }
    CHECK_EQ(h.up[at], '\0');
  }
  CHECK_EQ(checked, 4200);
  CHECK(up > 1000 && up < 3200);  // some up, some down: neither "half up" nor "half down"
  // Away from the halves the result is the nearest multiple of 0.001.
  for (int n = 1; n <= 300; ++n)
    for (int k = 0; k <= n; ++k) {
      if ((static_cast<int64_t>(k) * 2000) % n == 0 && ((static_cast<int64_t>(k) * 2000) / n) % 2 == 1) continue;
      const double nearest = std::floor((2000.0 * k + n) / (2.0 * n)) / 1000.0;  // floor(1000 k / n + 1/2) / 1000
      CHECK_NEAR(r_round3(static_cast<double>(k) / n), nearest, 1e-12);
    }
  // Seurat's case: 99 of 2,000 cells is 0.0495 and passes a minimum of 0.05 after rounding.
  CHECK(r_round3(99.0 / 2000.0) >= 0.05);
  CHECK(99.0 / 2000.0 < 0.05);
}

TEST(gmm_threshold_splits_two_modes) {
  Rng rng(8);
  std::vector<double> v;
  for (int i = 0; i < 3000; ++i) v.push_back(0.05 + 0.02 * rng.normal());
  for (int i = 0; i < 1000; ++i) v.push_back(0.5 + 0.1 * rng.normal());
  Gmm2 g = fit_gmm2(v);
  const int h = g.high();
  CHECK_NEAR(g.mean[h], 0.5, 0.02);
  CHECK_NEAR(g.mean[1 - h], 0.05, 0.01);
  CHECK(g.posterior_high(0.4) > 0.5);
  CHECK(g.posterior_high(0.1) < 0.5);
}

TEST(vstack_rows) {
  CsrMatrix a = csr_from_triplets(2, 3, {{0, 1, 1}, {1, 2, 2}});
  CsrMatrix b = csr_from_triplets(1, 3, {{0, 0, 3}});
  CsrMatrix c = vstack({&a, &b});
  c.validate("vstack");
  CHECK_EQ(c.n_rows, 3);
  CHECK_EQ(c.indptr[3], 3);
  CHECK_NEAR(c.data[2], 3, 0);
}

// ---- UMAP with fewer CPUs than threads ---------------------------------------
#include <chrono>
#ifdef __linux__
#include <sched.h>
#endif

namespace {
// Limits the calling thread, and the threads it starts, to the first `n` CPUs it may run on.
// The earlier CPU set is restored on destruction. `active` is false where this is not possible.
struct CpuLimit {
  bool active = false;
#ifdef __linux__
  cpu_set_t before;
  explicit CpuLimit(int n) {
    if (sched_getaffinity(0, sizeof(before), &before) != 0) return;
    cpu_set_t few;
    CPU_ZERO(&few);
    int kept = 0;
    for (int c = 0; c < CPU_SETSIZE && kept < n; ++c)
      if (CPU_ISSET(c, &before)) {
        CPU_SET(c, &few);
        ++kept;
      }
    active = kept > 0 && sched_setaffinity(0, sizeof(few), &few) == 0;
  }
  ~CpuLimit() {
    if (active) sched_setaffinity(0, sizeof(before), &before);
  }
#else
  explicit CpuLimit(int) {}
#endif
};

double seconds_since(std::chrono::steady_clock::time_point t0) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}
}  // namespace

// The layout optimization hands observations to threads that wait for work. Eight threads on
// two CPUs must give the one-thread layout in a time of the same order: waiting threads that
// keep their CPUs until the scheduler removes them make this take minutes.
TEST(umap_finishes_with_fewer_cpus_than_threads) {
  std::vector<int32_t> truth;
  DenseMatrix x = blobs(6, 50, 10, 11, &truth);
  KnnResult nn = knn(x, 15, KnnMethod::Exact, 1);
  UmapOptions o;
  o.seed = 5;
  o.n_epochs = 20;
  o.threads = 1;
  auto t0 = std::chrono::steady_clock::now();
  DenseMatrix one = umap(nn, o);
  const double t_one = seconds_since(t0);
  o.threads = 8;
  DenseMatrix many;
  double t_many = 0;
  bool limited = false;
  {
    CpuLimit limit(2);
    limited = limit.active;
    t0 = std::chrono::steady_clock::now();
    many = umap(nn, o);
    t_many = seconds_since(t0);
  }
  CHECK_EQ(many.values.size(), one.values.size());
  CHECK(many.values == one.values);
  if (limited) CHECK(t_many < 1.0 + 20.0 * t_one);
}
