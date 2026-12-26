// The engines `leidenalg` and `igraph` against labels returned by the Python packages (leidenalg 0.12.0 and
// igraph 1.0.0 through scanpy 1.11.5 and SnapATAC2 2.8.0; validation/leiden_python).
#include <cstring>
#include <string>
#include <vector>

#include "leiden_python_fixtures.hpp"
#include "msa/common.hpp"
#include "msa/graph.hpp"
#include "test.hpp"

using namespace msa;

namespace {
CsrMatrix matrix_of(const leiden_python_fixture::Graph& g) {
  std::vector<Triplet> t;
  for (const auto& e : g.entries) t.push_back({e.i, e.j, e.value});
  return csr_from_triplets(g.n, g.n, t);
}
template <class F>
bool refused(F f) {
  try {
    f();
  } catch (const std::exception&) {
    return true;
  }
  return false;
}
}  // namespace

TEST(leiden_leidenalg_returns_scanpys_labels) {
  // sc.tl.leiden() at its defaults: every label, cluster numbers included, for the same seed (0 among them).
  int runs = 0, same = 0;
  for (const auto& g : leiden_python_fixture::graphs()) {
    if (!g.symmetric) continue;
    const CsrMatrix m = matrix_of(g);
    for (const auto& run : g.runs) {
      if (std::strcmp(run.target, "leidenalg") != 0) continue;
      LeidenReferenceOptions eo;
      eo.scheme = LeidenScheme::Leidenalg;
      eo.iterations = run.iterations;
      const ClusterResult c = leiden_reference(m, run.resolution, static_cast<uint64_t>(run.seed), ClusterGraphOptions(), eo);
      ++runs;
      const bool equal = std::vector<int>(c.labels.begin(), c.labels.end()) == run.labels;
      if (!equal)
        throw msatest::Failure{"labels differ from leidenalg's: " + std::string(g.name) + " resolution " + std::to_string(run.resolution) +
                               " iterations " + std::to_string(run.iterations) + " seed " + std::to_string(run.seed)};
      same += equal;
      CHECK_EQ(c.record.find("engine")->as_string(), std::string("leidenalg"));
      CHECK(c.record.find("randomness") == nullptr);
      if (run.iterations > 0) CHECK_EQ(c.record.find("iterations")->as_int(), run.iterations);
    }
  }
  CHECK_EQ(runs, 55);
  CHECK_EQ(same, 55);
}

TEST(leiden_igraph_returns_scanpys_and_snapatac2s_labels) {
  int runs_scanpy = 0, runs_snap = 0, minus_one = 0;
  for (const auto& g : leiden_python_fixture::graphs()) {
    const CsrMatrix m = matrix_of(g);
    for (const auto& run : g.runs) {
      LeidenIgraphOptions io;
      io.iterations = run.iterations;
      if (std::strcmp(run.target, "igraph") == 0) {
        // sc.tl.leiden(flavor="igraph"): the stored weights, scanpy's generator object, igraph's cluster numbers
        io.unit_weights = false;
        io.generator = IgraphGenerator::ScanpyRandomState;
        io.number_by_size = false;
        ++runs_scanpy;
      } else if (std::strcmp(run.target, "snapatac2") == 0) {
        // snap.tl.leiden(): no weights, Python's random module, labels by size, -1 under 5 cells
        io.min_cluster_size = 5;
        ++runs_snap;
      } else {
        continue;
      }
      const ClusterResult c = leiden_igraph(m, run.resolution, static_cast<uint64_t>(run.seed), io);
      if (std::vector<int>(c.labels.begin(), c.labels.end()) != run.labels)
        throw msatest::Failure{"labels differ from igraph's through " + std::string(run.target) + ": " + std::string(g.name) + " resolution " +
                               std::to_string(run.resolution) + " iterations " + std::to_string(run.iterations) + " seed " + std::to_string(run.seed)};
      for (int l : run.labels) minus_one += l < 0;
      CHECK_EQ(c.record.find("engine")->as_string(), std::string("igraph"));
      if (run.iterations > 0) CHECK_EQ(c.record.find("iterations")->as_int(), run.iterations);
    }
  }
  CHECK_EQ(runs_scanpy, 55);
  CHECK_EQ(runs_snap, 66);
  CHECK(minus_one > 0);  // the fixture has clusters under 5 cells
}

TEST(leiden_python_engine_options) {
  const auto& graphs = leiden_python_fixture::graphs();
  const CsrMatrix g = matrix_of(graphs[3]);
  LeidenReferenceOptions eo;
  eo.scheme = LeidenScheme::Leidenalg;
  eo.iterations = -1;
  const ClusterResult a = leiden_reference(g, 1.0, 7, ClusterGraphOptions(), eo);
  CHECK(leiden_reference(g, 1.0, 7, ClusterGraphOptions(), eo).labels == a.labels);
  CHECK(leiden_reference(g, 1.0, 7 + (1ULL << 32), ClusterGraphOptions(), eo).labels == a.labels);  // low 32 bits of the seed
  CHECK(a.record.find("iterations")->as_int() >= 1);
  CHECK_NEAR(a.quality, modularity(g, a.labels, 1.0), 0);
  // labels are by decreasing size
  std::vector<int> size(a.n_clusters, 0);
  for (int32_t l : a.labels) size[l]++;
  for (int c = 1; c < a.n_clusters; ++c) CHECK(size[c - 1] >= size[c]);
  // no self-edges; the other schemes still need a positive number of iterations
  ClusterGraphOptions loops;
  loops.self_loops = true;
  CHECK(refused([&] { leiden_reference(g, 1.0, 1, loops, eo); }));
  LeidenReferenceOptions package;
  package.iterations = -1;
  CHECK(refused([&] { leiden_reference(g, 1.0, 1, ClusterGraphOptions(), package); }));
  CHECK_EQ(leiden_reference(CsrMatrix::zeros(4, 4), 1.0, 1, ClusterGraphOptions(), eo).n_clusters, 4);

  LeidenIgraphOptions io;
  const ClusterResult b = leiden_igraph(g, 1.0, 7, io);
  CHECK(leiden_igraph(g, 1.0, 7, io).labels == b.labels);
  CHECK_EQ(b.record.find("edges")->as_int(), g.nnz());  // one edge per stored entry
  // every pair is stored twice: counting each entry 1 is the stored graph with unit weights
  LeidenIgraphOptions unit = io, weighted = io;
  weighted.unit_weights = false;
  CsrMatrix ones = g;
  for (auto& v : ones.data) v = 1.f;
  CHECK(leiden_igraph(ones, 1.0, 7, weighted).labels == b.labels);
  // an entry of zero is no edge
  std::vector<Triplet> t;
  for (const auto& e : graphs[3].entries) t.push_back({e.i, e.j, e.value});
  t.push_back({0, 59, 0.f});
  CHECK(leiden_igraph(csr_from_triplets(60, 60, t), 1.0, 7, io).labels == b.labels);
  LeidenIgraphOptions bad = io;
  bad.iterations = 0;
  CHECK(refused([&] { leiden_igraph(g, 1.0, 1, bad); }));
  bad = io;
  bad.generator = IgraphGenerator::ScanpyRandomState;
  CHECK(refused([&] { leiden_igraph(g, 1.0, 1ULL << 32, bad); }));
  bad = io;
  bad.number_by_size = false;
  bad.min_cluster_size = 5;
  CHECK(refused([&] { leiden_igraph(g, 1.0, 1, bad); }));
  std::vector<Triplet> diag = {{0, 1, 1.f}, {1, 0, 1.f}, {1, 1, 1.f}};
  CHECK(refused([&] { leiden_igraph(csr_from_triplets(2, 2, diag), 1.0, 1, io); }));
  const ClusterResult none = leiden_igraph(CsrMatrix::zeros(5, 5), 1.0, 1, io);
  CHECK_EQ(none.n_clusters, 5);
  LeidenIgraphOptions small = io;
  small.min_cluster_size = 5;
  const ClusterResult all_small = leiden_igraph(CsrMatrix::zeros(5, 5), 1.0, 1, small);
  CHECK_EQ(all_small.n_clusters, 0);
  for (int32_t l : all_small.labels) CHECK_EQ(l, -1);
}
