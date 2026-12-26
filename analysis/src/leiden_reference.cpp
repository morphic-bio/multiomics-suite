// Leiden through the translated networkanalysis algorithm (the suite community kernels, MIT; see
// THIRD_PARTY_LICENSES.md and licenses/CWTS-networkanalysis-MIT.txt). This translation unit is compiled without
// floating-point contraction, as the Java program evaluates its expressions.
#include <algorithm>
#include <cstdint>
#include <memory>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "leiden_igraph10.hpp"
#include "leiden_leidenalg012.hpp"
#include "community_leiden.hpp"
#include "leiden_seurat5.hpp"

#include "msa/common.hpp"
#include "msa/graph.hpp"

namespace msa {

namespace {

// MT19937 with its standard seeding. An integer below `bound` is floor(draw * bound / 2^32); a permutation is a
// Fisher-Yates shuffle from the last position down (position i is swapped with one drawn from 0..i); a number in
// [0, 1) is draw / 2^32.
class Mt19937Source : public msa::community::RandomSource {
 public:
  explicit Mt19937Source(uint32_t seed) : g_(seed) {}
  int nextInt(int bound) override {
    return static_cast<int>((static_cast<uint64_t>(g_()) * static_cast<uint64_t>(bound)) >> 32);
  }
  double nextDouble() override { return g_() * (1.0 / 4294967296.0); }
  void permuteRandomly(std::vector<int>& elements) override {
    for (int i = static_cast<int>(elements.size()) - 1; i > 0; --i) std::swap(elements[i], elements[nextInt(i + 1)]);
  }

 private:
  std::mt19937 g_;
};

}  // namespace

ClusterResult leiden_reference(const CsrMatrix& input, double resolution, uint64_t seed, const ClusterGraphOptions& go,
                               const LeidenReferenceOptions& eo) {
  if (input.n_rows != input.n_cols) fail("leiden: graph must be square");
  const bool leidenalg = eo.scheme == LeidenScheme::Leidenalg;
  if (eo.iterations <= 0 && !leidenalg) fail("leiden: the reference engine needs a positive number of iterations");
  if (leidenalg && go.self_loops) fail("leiden: the leidenalg engine takes no self-edges (scanpy's graph has none)");
  if (!(eo.randomness > 0)) fail("leiden: the randomness of the reference engine must be positive");
  const bool seurat5 = eo.scheme == LeidenScheme::Seurat5;
  if (seurat5 && eo.generator != LeidenGenerator::Mt19937) fail("leiden: the seurat5 engine takes the MT19937 generator");
  if (input.n_rows > 2147483647LL) fail("leiden: the reference engine takes up to 2^31 - 1 vertices");
  CsrMatrix changed;
  if (go.modified()) changed = clustering_graph(input, go);
  const CsrMatrix& graph = go.modified() ? changed : input;
  const int n = static_cast<int>(graph.n_rows);
  // The network: neighbours in increasing order without the vertex itself; the weight of a vertex is the weight
  // of its edges, a kept self-edge counted once (as modularity() counts it). A stored diagonal is read only when
  // the options ask for self-edges, as in leiden(). Edges of weight zero are not part of the network.
  msa::community::Network network;
  network.nNodes = n;
  network.firstNeighborIndices.assign(static_cast<size_t>(n) + 1, 0);
  network.nodeWeights.assign(n, 0.0);
  network.neighbors.reserve(static_cast<size_t>(graph.nnz()));
  network.edgeWeights.reserve(static_cast<size_t>(graph.nnz()));
  std::vector<std::pair<int32_t, float>> row;
  double total = 0;
  for (int i = 0; i < n; ++i) {
    row.clear();
    double self = 0;
    for (int64_t e = graph.indptr[i]; e < graph.indptr[i + 1]; ++e) {
      if (graph.indices[e] == i) {
        if (go.self_loops) self += graph.data[e];
        continue;
      }
      // The algorithm takes positive weights (the Java program tests an accumulated weight against zero to see
      // whether a cluster was met before). An edge of weight zero does not enter the objective and is left out.
      if (!(graph.data[e] >= 0)) fail("leiden: the reference engine needs edge weights that are not negative");
      if (graph.data[e] == 0) continue;
      row.emplace_back(graph.indices[e], graph.data[e]);
    }
    std::stable_sort(row.begin(), row.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    double sum = 0;
    for (const auto& kv : row) {
      network.neighbors.push_back(kv.first);
      network.edgeWeights.push_back(static_cast<double>(kv.second));
      sum += static_cast<double>(kv.second);
    }
    network.firstNeighborIndices[i + 1] = static_cast<int64_t>(network.neighbors.size());
    network.nodeWeights[i] = sum + self;
    network.totalEdgeWeightSelfLinks += self;
    total += network.nodeWeights[i];
  }
  network.nEdges = static_cast<int64_t>(network.neighbors.size());
  Timer t;
  msa::community::Clustering clustering(n);
  int iterations = 0;
  if (n > 0 && total > 0) {
    // Modularity with resolution is the Constant Potts Model on vertex weights with the resolution divided by
    // the total vertex weight (the Java program's own rule for its modularity option).
    const double resolution2 = resolution / total;
    std::unique_ptr<msa::community::RandomSource> random;
    if (eo.generator == LeidenGenerator::Java) random = std::make_unique<msa::community::JavaRandom>(static_cast<int64_t>(seed));
    else random = std::make_unique<Mt19937Source>(static_cast<uint32_t>(seed));
    if (leidenalg) {
      leidenalg012::Generator generator(seed);
      iterations = leidenalg012::improve_clustering(network, clustering, resolution, total, eo.iterations, generator);
    } else {
      iterations = seurat5 ? seurat5_leiden::improve_clustering(network, clustering, resolution2, eo.iterations, *random)
                           : msa::community::leidenImproveClustering(network, clustering, resolution2, eo.randomness, eo.iterations, *random);
    }
  }
  const double secs = t.seconds();
  ClusterResult r;
  r.labels.assign(clustering.clusters.begin(), clustering.clusters.end());
  // The leidenalg engine numbers its clusters as the library does (by decreasing size, its own order among equals).
  r.n_clusters = leidenalg ? clustering.nClusters : relabel_by_size(r.labels);
  r.quality = modularity(graph, r.labels, resolution);
  r.record["method"] = leidenalg ? "leiden (networkanalysis 1.3.0 primitives with the rules observed for leidenalg 0.12.0 as scanpy 1.11.5 calls it)"
                       : seurat5 ? "leiden (networkanalysis 1.3.0 primitives with the iteration rules observed for Seurat 5.3.0's Leiden call)"
                                 : "leiden (networkanalysis 1.3.0 Leiden algorithm, translated from Java)";
  r.record["engine"] = leidenalg ? "leidenalg" : seurat5 ? "seurat5" : "reference";
  r.record["objective"] = go.unit_weights ? "modularity with resolution (RB configuration model), every edge counted 1"
                                          : "modularity with resolution (RB configuration model), weighted";
  if (go.modified()) {
    r.record["edge_weights"] = go.unit_weights ? "unit" : "graph";
    r.record["self_loops"] = go.self_loops;
  }
  r.record["resolution"] = resolution;
  r.record["seed"] = static_cast<int64_t>(seed);
  r.record["generator"] = leidenalg ? "mt19937" : eo.generator == LeidenGenerator::Java ? "java.util.Random" : "mt19937";
  r.record["seed_role"] = leidenalg ? "seed of MT19937, low 32 bits, 0 replaced by 4357 (vertex orders and the draws of the refinement)"
                          : eo.generator == LeidenGenerator::Java
                              ? "seed of java.util.Random (vertex orders and the draws of the refinement)"
                              : "seed of MT19937, low 32 bits (vertex orders and the draws of the refinement)";
  r.record["parallel"] = false;
  r.record["deterministic"] = true;
  r.record["iterations"] = static_cast<int64_t>(iterations);
  if (!seurat5 && !leidenalg) r.record["randomness"] = eo.randomness;
  r.record["n_clusters"] = static_cast<int64_t>(r.n_clusters);
  r.record["modularity"] = r.quality;
  r.record["seconds"] = secs;
  return r;
}

ClusterResult leiden_igraph(const CsrMatrix& input, double resolution, uint64_t seed, const LeidenIgraphOptions& o) {
  if (input.n_rows != input.n_cols) fail("leiden: graph must be square");
  if (o.iterations == 0) fail("leiden: the igraph engine needs a number of iterations that is not zero");
  if (!(o.beta > 0)) fail("leiden: the beta of the igraph engine must be positive");
  if (input.n_rows > 2147483647LL) fail("leiden: the igraph engine takes up to 2^31 - 1 vertices");
  if (o.generator == IgraphGenerator::ScanpyRandomState && seed > 0xffffffffULL)
    fail("leiden: numpy's RandomState takes a seed below 2^32");
  if (o.min_cluster_size > 0 && !o.number_by_size) fail("leiden: the label -1 for small clusters needs labels numbered by size");
  const int n = static_cast<int>(input.n_rows);
  // One undirected edge per stored entry that is not zero (the callers read the matrix through nonzero());
  // parallel edges add up; neighbours in increasing order.
  std::vector<std::vector<std::pair<int32_t, double>>> rows(n);
  for (int i = 0; i < n; ++i)
    for (int64_t e = input.indptr[i]; e < input.indptr[i + 1]; ++e) {
      const int32_t j = input.indices[e];
      if (input.data[e] == 0) continue;
      if (!(input.data[e] > 0)) fail("leiden: the igraph engine needs entries that are not negative");
      if (j == i) fail("leiden: the igraph engine takes no stored diagonal entry (a self-edge was not checked)");
      const double w = o.unit_weights ? 1.0 : static_cast<double>(input.data[e]);
      rows[i].emplace_back(j, w);
      rows[j].emplace_back(static_cast<int32_t>(i), w);
    }
  msa::community::Network network;
  network.nNodes = n;
  network.firstNeighborIndices.assign(static_cast<size_t>(n) + 1, 0);
  network.nodeWeights.assign(n, 0.0);
  double total = 0;
  int64_t edges = 0;
  for (int i = 0; i < n; ++i) {
    auto& row = rows[i];
    edges += static_cast<int64_t>(row.size());
    std::stable_sort(row.begin(), row.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    double sum = 0;
    for (size_t k = 0; k < row.size();) {
      double w = 0;
      size_t m = k;
      for (; m < row.size() && row[m].first == row[k].first; ++m) w += row[m].second;
      network.neighbors.push_back(row[k].first);
      network.edgeWeights.push_back(w);
      sum += w;
      k = m;
    }
    network.firstNeighborIndices[i + 1] = static_cast<int64_t>(network.neighbors.size());
    network.nodeWeights[i] = sum;
    total += sum;
    std::vector<std::pair<int32_t, double>>().swap(row);
  }
  network.nEdges = static_cast<int64_t>(network.neighbors.size());
  Timer t;
  msa::community::Clustering clustering(n);
  int iterations = 0;
  if (n > 0) {
    // igraph divides the resolution by the total weight; without edges nothing can be merged, but the numbers
    // are still drawn.
    const double resolution2 = total > 0 ? resolution / total : resolution;
    std::unique_ptr<igraph10::WordSource> source;
    if (o.generator == IgraphGenerator::PythonRandom) source = std::make_unique<igraph10::PythonRandom>(seed);
    else source = std::make_unique<igraph10::ScanpyRandomState>(static_cast<uint32_t>(seed));
    igraph10::Generator random(*source);
    iterations = igraph10::improve_clustering(network, clustering, resolution2, o.beta, o.iterations, random);
  }
  const double secs = t.seconds();
  ClusterResult r;
  r.labels.assign(clustering.clusters.begin(), clustering.clusters.end());
  r.n_clusters = clustering.nClusters;
  // modularity with resolution of the partition on the graph as read (parallel edges added up)
  {
    std::vector<double> in(static_cast<size_t>(r.n_clusters), 0.0), tot(static_cast<size_t>(r.n_clusters), 0.0);
    for (int i = 0; i < n; ++i) {
      tot[r.labels[i]] += network.nodeWeights[i];
      for (int64_t k = network.firstNeighborIndices[i]; k < network.firstNeighborIndices[i + 1]; ++k)
        if (r.labels[network.neighbors[k]] == r.labels[i]) in[r.labels[i]] += network.edgeWeights[k];
    }
    double q = 0;
    if (total > 0)
      for (int c = 0; c < r.n_clusters; ++c) q += in[c] / total - resolution * (tot[c] / total) * (tot[c] / total);
    r.quality = q;
  }
  int64_t small_cells = 0;
  if (o.number_by_size) {
    r.n_clusters = relabel_by_size(r.labels);  // decreasing size, equal sizes by first cell: Counter.most_common()
    if (o.min_cluster_size > 0) {
      std::vector<int64_t> size(static_cast<size_t>(r.n_clusters), 0);
      for (int32_t l : r.labels) size[l]++;
      int kept = 0;
      while (kept < r.n_clusters && size[kept] >= o.min_cluster_size) ++kept;
      for (auto& l : r.labels)
        if (l >= kept) {
          l = -1;
          ++small_cells;
        }
      r.n_clusters = kept;
    }
  }
  r.record["method"] = "leiden (networkanalysis 1.3.0 primitives with the rules observed for igraph 1.0.0's community_leiden)";
  r.record["engine"] = "igraph";
  r.record["objective"] = o.unit_weights ? "modularity with resolution, one edge of weight 1 per stored entry"
                                         : "modularity with resolution, one edge per stored entry with its weight";
  r.record["edges"] = edges / 2;
  r.record["resolution"] = resolution;
  r.record["beta"] = o.beta;
  r.record["seed"] = static_cast<int64_t>(seed);
  r.record["generator"] = o.generator == IgraphGenerator::PythonRandom
                              ? "mt19937 as Python's random module seeds and reads it"
                              : "mt19937 as numpy's RandomState seeds it, read as scanpy's wrapper reads it";
  r.record["seed_role"] = "seed of the generator object igraph draws from (vertex orders and the draws of the refinement)";
  r.record["labels"] = o.number_by_size ? "by decreasing size, equal sizes by first cell" : "as igraph numbers them";
  if (o.min_cluster_size > 0) {
    r.record["min_cluster_size"] = static_cast<int64_t>(o.min_cluster_size);
    r.record["cells_in_small_clusters"] = small_cells;
  }
  r.record["parallel"] = false;
  r.record["deterministic"] = true;
  r.record["iterations"] = static_cast<int64_t>(iterations);
  r.record["iterations_asked"] = static_cast<int64_t>(o.iterations);
  r.record["n_clusters"] = static_cast<int64_t>(r.n_clusters);
  r.record["modularity"] = r.quality;
  r.record["seconds"] = secs;
  return r;
}

}  // namespace msa
