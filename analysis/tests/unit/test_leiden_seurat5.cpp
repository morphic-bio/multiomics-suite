// --leiden-engine seurat5 against partitions returned by Seurat 5.3.0's Leiden call (leidenbase 0.1.35).
#include <map>
#include <set>
#include <string>
#include <vector>

#include "leiden_seurat5_fixtures.hpp"
#include "msa/common.hpp"
#include "msa/graph.hpp"
#include "test.hpp"

using namespace msa;

namespace {
template <class V>
std::vector<int> canonical(const V& labels) {
  std::map<long, int> id;
  std::vector<int> out;
  for (auto l : labels) out.push_back(id.emplace(static_cast<long>(l), static_cast<int>(id.size())).first->second);
  return out;
}
}  // namespace

TEST(leiden_seurat5_returns_the_librarys_partitions) {
  // Six small graphs, resolutions 0.5, 1 and 2, seeds 1 to 5, handed over as Seurat does (every edge 1, one
  // self-edge per vertex). The partition is the library's in every run but one, where two moves tie exactly on a
  // graph this small (see src/leiden_seurat5.PROVENANCE.md); that run is named here so that a change shows.
  const std::set<std::string> known_difference = {"planted_200 2 4"};
  ClusterGraphOptions go;
  go.unit_weights = true;
  go.self_loops = true;
  LeidenReferenceOptions eo;
  eo.scheme = LeidenScheme::Seurat5;
  int same = 0, runs = 0, same_labels = 0;
  for (const auto& g : leiden_seurat5_fixture::graphs()) {
    std::vector<Triplet> t;
    for (const auto& e : g.edges) {
      t.push_back({e.i, e.j, 1.f});
      t.push_back({e.j, e.i, 1.f});
    }
    const CsrMatrix m = csr_from_triplets(g.n, g.n, t);
    for (const auto& run : g.runs) {
      const ClusterResult c = leiden_reference(m, run.resolution, static_cast<uint64_t>(run.seed), go, eo);
      ++runs;
      const bool equal = canonical(c.labels) == canonical(run.labels);
      std::string key = std::string(g.name) + " " + std::to_string(run.resolution);
      key = key.substr(0, key.find_last_not_of('0') + 1);
      if (!key.empty() && key.back() == '.') key.pop_back();
      key += " " + std::to_string(run.seed);
      if (equal != (known_difference.count(key) == 0))
        throw msatest::Failure{"partition " + std::string(equal ? "now equals" : "differs from") + " the library's: " + key};
      same += equal;
      // The library numbers clusters from 1 by decreasing size; the suite from 0. Equal where sizes differ.
      bool labels_equal = equal;
      for (size_t i = 0; labels_equal && i < c.labels.size(); ++i) labels_equal = c.labels[i] + 1 == run.labels[i];
      same_labels += labels_equal;
      CHECK_EQ(c.record.find("engine")->as_string(), std::string("seurat5"));
      CHECK(c.record.find("randomness") == nullptr);
    }
  }
  CHECK_EQ(runs, 90);
  CHECK_EQ(same, 89);
  CHECK(same_labels >= 40);  // the small graphs have many clusters of equal size, whose order is the library's own
}

TEST(leiden_seurat5_engine_options) {
  std::vector<Triplet> t;
  Rng rng(3);
  for (int i = 0; i < 300; ++i)
    for (int j = i + 1; j < 300; ++j)
      if (rng.uniform() < (i % 5 == j % 5 ? 0.2 : 0.01)) {
        t.push_back({i, j, 1.f});
        t.push_back({j, i, 1.f});
      }
  const CsrMatrix g = csr_from_triplets(300, 300, t);
  LeidenReferenceOptions eo;
  eo.scheme = LeidenScheme::Seurat5;
  const ClusterResult a = leiden_reference(g, 1.0, 3, ClusterGraphOptions(), eo);
  CHECK(leiden_reference(g, 1.0, 3, ClusterGraphOptions(), eo).labels == a.labels);
  CHECK_EQ(a.record.find("iterations")->as_int(), 10);
  CHECK_EQ(a.record.find("generator")->as_string(), std::string("mt19937"));
  CHECK_NEAR(a.quality, modularity(g, a.labels, 1.0), 0);
  // The package's scheme is another engine: it is not asked for the same labels, only for the same objective.
  const ClusterResult b = leiden_reference(g, 1.0, 3);
  CHECK(std::fabs(a.quality - b.quality) < 0.03);
  // The scheme takes the MT19937 generator only.
  eo.generator = LeidenGenerator::Java;
  bool refused = false;
  try {
    leiden_reference(g, 1.0, 3, ClusterGraphOptions(), eo);
  } catch (const std::exception&) {
    refused = true;
  }
  CHECK(refused);
  CHECK_EQ(leiden_reference(CsrMatrix::zeros(4, 4), 1.0, 1, ClusterGraphOptions(), LeidenReferenceOptions{10, 0.01, LeidenGenerator::Mt19937, LeidenScheme::Seurat5}).n_clusters, 4);
}
