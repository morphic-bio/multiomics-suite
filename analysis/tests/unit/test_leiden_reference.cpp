// The second Leiden engine: the translated networkanalysis algorithm against partitions of the Java program.
#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <vector>

#include "msa/community.hpp"
#include "leiden_reference_fixtures.hpp"
#include "msa/common.hpp"
#include "msa/graph.hpp"
#include "test.hpp"

using namespace msa;

namespace {
// Labels renumbered in order of first appearance: equal for equal partitions.
template <class V>
std::vector<int> canonical(const V& labels) {
  std::map<long, int> id;
  std::vector<int> out;
  for (auto l : labels) out.push_back(id.emplace(static_cast<long>(l), static_cast<int>(id.size())).first->second);
  return out;
}

CsrMatrix fixture_graph(const leiden_fixture::Graph& g) {
  std::vector<Triplet> t;
  for (const auto& e : g.edges) {
    t.push_back({e.i, e.j, e.w});
    t.push_back({e.j, e.i, e.w});
  }
  return csr_from_triplets(g.n, g.n, t);
}

CsrMatrix planted(int n, int k, double p_in, double p_out, uint64_t seed) {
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
}  // namespace

TEST(leiden_reference_generator_is_java_util_random) {
  const int bounds[] = {10, 1 << 20, 1000003, 2147483647, 3, 1};
  for (const auto& row : leiden_fixture::random_rows()) {
    msa::community::JavaRandom r(row.seed);
    for (int k = 0; k < 12; ++k) CHECK_EQ(r.nextInt(bounds[k % 6]), row.ints[k]);
    for (int k = 0; k < 3; ++k) CHECK(r.nextDouble() == row.doubles[k]);
  }
  // The Java program's permutation: every position swapped with one drawn from all positions.
  msa::community::JavaRandom a(5), b(5);
  std::vector<int> p = a.generateRandomPermutation(9), q(9);
  for (int i = 0; i < 9; ++i) q[i] = i;
  for (int i = 0; i < 9; ++i) std::swap(q[i], q[b.nextInt(9)]);
  CHECK(p == q);
  CHECK_NEAR(msa::community::fastExp(1.0), std::pow(1.0 + 1.0 / 256.0, 256.0), 1e-12);
  CHECK(msa::community::fastExp(-300.0) == 0.0);
}

TEST(leiden_reference_returns_the_java_programs_partitions) {
  // Every graph, both objectives, seeds 1 to 3, after 1, 2 and 10 iterations: the cluster of every vertex.
  int runs = 0;
  for (const auto& g : leiden_fixture::graphs()) {
    const CsrMatrix m = fixture_graph(g);
    for (const auto& run : g.runs) {
      ClusterGraphOptions go;
      go.self_loops = run.self_loops;
      LeidenReferenceOptions eo;
      eo.generator = LeidenGenerator::Java;
      eo.iterations = run.iterations;
      const ClusterResult c = leiden_reference(m, 1.0, static_cast<uint64_t>(run.seed), go, eo);
      if (canonical(c.labels) != canonical(run.clusters))
        throw msatest::Failure{std::string("partition differs from the Java program: ") + g.name +
                               (run.self_loops ? " self-edges" : "") + " seed " + std::to_string(run.seed) +
                               " iterations " + std::to_string(run.iterations)};
      CHECK_EQ(c.record.find("iterations")->as_int(), run.iterations);
      CHECK_EQ(c.record.find("generator")->as_string(), std::string("java.util.Random"));
      ++runs;
    }
  }
  CHECK_EQ(runs, 7 * 2 * 3 * 3);
  // Counting every edge 1 on a weighted graph is the unweighted graph.
  const auto& all = leiden_fixture::graphs();
  auto by_name = [&](const std::string& name) {
    return *std::find_if(all.begin(), all.end(), [&](const auto& g) { return name == g.name; });
  };
  const auto& weighted = by_name("ring_of_cliques_weighted");
  const auto& plain = by_name("ring_of_cliques");
  ClusterGraphOptions unit;
  unit.unit_weights = true;
  unit.self_loops = true;
  LeidenReferenceOptions eo;
  eo.generator = LeidenGenerator::Java;
  for (const auto& run : plain.runs)
    if (run.self_loops && run.iterations == 10)
      CHECK(canonical(leiden_reference(fixture_graph(weighted), 1.0, run.seed, unit, eo).labels) == canonical(run.clusters));
}

TEST(leiden_reference_engine_record_and_edges) {
  const CsrMatrix g = planted(600, 8, 0.12, 0.012, 3);
  const ClusterResult a = leiden_reference(g, 1.0, 7);
  CHECK(leiden_reference(g, 1.0, 7).labels == a.labels);  // one seed, one result
  CHECK_EQ(a.record.find("engine")->as_string(), std::string("reference"));
  CHECK_EQ(a.record.find("generator")->as_string(), std::string("mt19937"));
  CHECK_EQ(a.record.find("iterations")->as_int(), 10);
  CHECK_NEAR(a.record.find("randomness")->as_float(), 0.01, 0);
  CHECK(a.record.find("deterministic")->as_bool());
  CHECK_NEAR(a.quality, modularity(g, a.labels, 1.0), 0);
  CHECK(a.record.find("edge_weights") == nullptr);
  // The generator reads the low 32 bits of the seed.
  CHECK(leiden_reference(g, 1.0, 7 + (1ULL << 32)).labels == a.labels);
  // The objective is the other engine's: both end near the same modularity on a graph with clear groups.
  const ClusterResult gve = leiden(g, 1.0, 7, false, 1);
  CHECK(std::fabs(a.quality - gve.quality) < 0.02);
  CHECK(adjusted_rand_index(a.labels, gve.labels) > 0.8);
  // Higher resolution, more clusters; the cluster options are recorded.
  ClusterGraphOptions go;
  go.unit_weights = true;
  go.self_loops = true;
  const ClusterResult u = leiden_reference(g, 1.0, 7, go);
  CHECK_EQ(u.record.find("edge_weights")->as_string(), std::string("unit"));
  CHECK(u.record.find("self_loops")->as_bool());
  CHECK_NEAR(u.quality, modularity(clustering_graph(g, go), u.labels, 1.0), 0);
  CHECK(leiden_reference(g, 4.0, 7).n_clusters > a.n_clusters);
  // A graph without edges: every vertex alone. One vertex: one cluster.
  const ClusterResult none = leiden_reference(CsrMatrix::zeros(5, 5), 1.0, 1);
  CHECK_EQ(none.n_clusters, 5);
  CHECK_EQ(leiden_reference(CsrMatrix::zeros(1, 1), 1.0, 1).n_clusters, 1);
  // A vertex without edges beside a triangle stays alone, with and without self-edges.
  std::vector<Triplet> t = {{0, 1, 1.f}, {1, 0, 1.f}, {1, 2, 1.f}, {2, 1, 1.f}, {0, 2, 1.f}, {2, 0, 1.f}};
  const CsrMatrix tri = csr_from_triplets(4, 4, t);
  CHECK_EQ(leiden_reference(tri, 1.0, 1).n_clusters, 2);
  CHECK_EQ(leiden_reference(tri, 1.0, 1, go).n_clusters, 2);
  // Stored edges of weight zero are not part of the objective: the partition is that of the graph without them.
  {
    const CsrMatrix base = planted(200, 4, 0.15, 0.02, 9);
    std::vector<Triplet> z;
    for (int64_t i = 0; i < base.n_rows; ++i)
      for (int64_t e = base.indptr[i]; e < base.indptr[i + 1]; ++e) z.push_back({i, base.indices[e], base.data[e]});
    Rng rng(4);
    for (int k = 0; k < 400; ++k) {
      const int i = static_cast<int>(rng.below(200)), j = static_cast<int>(rng.below(200));
      bool present = i == j;
      for (int64_t e = base.indptr[i]; e < base.indptr[i + 1]; ++e) present = present || base.indices[e] == j;
      if (present) continue;
      z.push_back({i, j, 0.f});
      z.push_back({j, i, 0.f});
    }
    const CsrMatrix with_zeros = csr_from_triplets(200, 200, z);
    CHECK(with_zeros.nnz() > base.nnz());
    for (uint64_t seed = 1; seed <= 3; ++seed)
      CHECK(leiden_reference(with_zeros, 1.0, seed).labels == leiden_reference(base, 1.0, seed).labels);
    std::vector<Triplet> neg = {{0, 1, -1.f}, {1, 0, -1.f}};
    bool refused = false;
    try {
      leiden_reference(csr_from_triplets(2, 2, neg), 1.0, 1);
    } catch (const std::exception&) {
      refused = true;
    }
    CHECK(refused);
  }
  for (int bad = 0; bad < 2; ++bad) {
    LeidenReferenceOptions eo;
    if (bad == 0) eo.iterations = 0;
    else eo.randomness = 0;
    bool refused = false;
    try {
      leiden_reference(g, 1.0, 1, ClusterGraphOptions(), eo);
    } catch (const std::exception&) {
      refused = true;
    }
    CHECK(refused);
  }
}
