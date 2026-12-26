// Nearest neighbours, neighbour graphs, clustering and UMAP.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "msa/sparse.hpp"
#include "msa/value.hpp"

namespace msa {

// ---- kNN ------------------------------------------------------------------
enum class KnnMethod { Exact, Hnsw, Auto, Annoy };
KnnMethod parse_knn_method(const std::string& s);

struct KnnResult {
  int64_t n = 0;
  int k = 0;
  std::vector<int32_t> index;  // n x k, row-major, self excluded, nearest first
  std::vector<float> dist;     // Euclidean distances
  std::string method;
};

// Annoy-compatible suite forest (spotify/annoy v1.17.3 algorithm, as bundled by RcppAnnoy 0.0.22):
// random-projection trees over the rows in single precision. search_k is the number of items a
// query collects from the trees before it ranks them; 0 is Annoy's own default, the number of
// items asked for times the number of trees.
struct AnnoyOptions {
  int n_trees = 50;      // Seurat's n.trees
  int64_t search_k = 0;  // 0: items asked for x trees (Annoy's search_k = -1)
};
// The lists as Annoy returns them for every row of x queried against the index of x: k items per
// row, nearest first, equal distances in item order. The row's own cell is one of the items (the
// first, unless an identical row comes before it). Distances are single precision, computed by
// Annoy from the single-precision rows.
struct AnnoyLists {
  int64_t n = 0;
  int k = 0;
  std::vector<int32_t> index;  // n x k
  std::vector<float> dist;     // n x k
  int n_trees = 0;
  int64_t search_k = 0;        // the value used
  std::string method;
};
// The index is built as Seurat's AnnoyBuildIndex builds it: Euclidean metric, items added in row
// order, Annoy's default seed, n_trees trees, on one thread. Queries are by vector and run on
// `threads` threads; each query reads the finished index only, so the lists do not depend on the
// number of threads. Fails if a query returns fewer than k items.
AnnoyLists annoy_lists(const DenseMatrix& x, int k, const AnnoyOptions& options, int threads);

// Exact: own Euclidean vantage-point tree. Hnsw: attributed static Euclidean hierarchy.
// Auto: exact up to `auto_exact_max` cells. Annoy: approximate; the search asks for k + 1 items
// and the cell itself is taken out of its list (the last item, if the cell is not among them),
// so k + 1 is Seurat's k.param.
KnnResult knn(const DenseMatrix& x, int k, KnnMethod method, int threads, int64_t auto_exact_max = 100000,
              const AnnoyOptions& annoy = AnnoyOptions());
KnnResult knn_subset(const KnnResult& full, int k);  // first k neighbours

// ---- Graphs ---------------------------------------------------------------
enum class GraphType { Fuzzy, Snn, Knn };
GraphType parse_graph_type(const std::string& s);
std::string graph_type_name(GraphType g);

// UMAP fuzzy simplicial set (local connectivity 1, set-union mix ratio 1), symmetric; the
// weights scanpy stores as `connectivities`.
CsrMatrix fuzzy_graph(const KnnResult& knn, int threads);
// Shared-nearest-neighbour graph (Jaccard of neighbour sets; edges < prune dropped). The sets hold
// the cell itself by default (Seurat's FindNeighbors); with include_self false they are the listed
// neighbours only (Seurat's wsnn, built from weighted neighbour lists that leave the cell out).
CsrMatrix snn_graph(const KnnResult& knn, double prune, bool include_self = true);
// Unweighted symmetrized kNN graph.
CsrMatrix knn_graph(const KnnResult& knn);
// kNN distances as a sparse matrix (scanpy's `distances`).
CsrMatrix knn_distance_matrix(const KnnResult& knn);
CsrMatrix build_graph(const KnnResult& knn, GraphType type, int threads);

// ---- Clustering -----------------------------------------------------------
struct ClusterResult {
  std::vector<int32_t> labels;  // 0 = largest cluster
  int n_clusters = 0;
  double quality = 0.0;         // modularity with resolution (graph methods) or WCSS (k-means)
  Value record;
};

// Leiden (GVE-Leiden, vendored with local fixes) on a symmetric weighted graph, maximizing
// modularity with resolution (RB configuration). The seed permutes the vertex visiting order.
// rounds: kLeidenUntilStable runs each call to convergence and restarts from the result until
// modularity stops improving, keeping the best partition, and never returns less modularity than
// one round; it ends with one vertex-level sweep from the kept partition, kept only when it raises
// modularity. 1 is one call with the library's default settings (the labels of builds before the
// restart) and makes no sweep.
constexpr int kLeidenUntilStable = 0;
// What the community detection reads from the graph. Defaults: the stored weights, no self-edges.
// unit_weights: every edge counts 1. self_loops: each vertex also has one edge of weight 1 to
// itself, which adds 1 to its degree and to twice the total weight of the null model (the
// diagonal of Seurat's SNN matrix, as its Leiden call reads it).
struct ClusterGraphOptions {
  bool unit_weights = false;
  bool self_loops = false;
  bool modified() const { return unit_weights || self_loops; }
};
// The graph the clustering optimizes on under `options` (the input itself when nothing is set).
CsrMatrix clustering_graph(const CsrMatrix& graph, const ClusterGraphOptions& options);
ClusterResult leiden(const CsrMatrix& graph, double resolution, uint64_t seed, bool parallel, int threads,
                     int rounds = kLeidenUntilStable, const ClusterGraphOptions& options = ClusterGraphOptions());
ClusterResult louvain(const CsrMatrix& graph, double resolution, uint64_t seed, bool parallel, int threads,
                      const ClusterGraphOptions& options = ClusterGraphOptions());
// A second Leiden engine: the Leiden algorithm of the networkanalysis package of the algorithm's authors
// (CWTS, Leiden University; Java, MIT), translated to C++ (the suite community kernels). Fast local moving
// from a queue in random order, randomised refinement inside each cluster, aggregation on the refinement with
// the non-refined partition as the start of the next level; `iterations` iterations, each from the previous
// result. Same objective as leiden(): modularity with resolution on the graph `options` selects. Sequential and
// deterministic for a seed.
// Generator Mt19937: MT19937 seeded with the low 32 bits of the seed, an integer below b as floor(draw * b / 2^32),
// a permutation by a Fisher-Yates shuffle from the last position down. Java: java.util.Random and the Java
// program's own permutation, which reproduces that program's partitions for its seed.
enum class LeidenGenerator { Mt19937, Java };
// Package: the iteration scheme of the networkanalysis package (--leiden-engine reference). Seurat5: the
// package's primitives with six rules found from the documentation of the library Seurat 5 calls and by running
// it (src/leiden_seurat5.hpp and its provenance record); for a seed it returns the partition Seurat 5.3.0's
// Leiden call returns on the same graph when every edge counts 1 and each vertex has a self-edge. It takes the
// Mt19937 generator and does not read `randomness`.
// Leidenalg: the package's primitives with the rules found by running leidenalg 0.12.0 (src/leiden_leidenalg012.hpp
// and src/leiden_python.PROVENANCE.md); for a seed it returns the partition and the cluster numbers that scanpy
// 1.11.5's sc.tl.leiden() returns at its defaults on the same weighted graph. It has its own generator (MT19937, a
// seed of 0 replaced by 4357), does not read `generator` or `randomness`, takes no self-edges, and reads
// `iterations` <= 0 as "until an iteration moves no vertex" (scanpy's n_iterations = -1).
enum class LeidenScheme { Package, Seurat5, Leidenalg };
struct LeidenReferenceOptions {
  int iterations = 10;       // > 0; the Java program's default and Seurat's n.iter (Leidenalg: also <= 0)
  double randomness = 0.01;  // of the refinement; the Java program's default
  LeidenGenerator generator = LeidenGenerator::Mt19937;
  LeidenScheme scheme = LeidenScheme::Package;
};
ClusterResult leiden_reference(const CsrMatrix& graph, double resolution, uint64_t seed,
                               const ClusterGraphOptions& options = ClusterGraphOptions(),
                               const LeidenReferenceOptions& engine = LeidenReferenceOptions());
// The Leiden call of igraph 1.0.0 (Graph.community_leiden, objective "modularity") as the Python packages make
// it: the package's primitives with the rules found by running igraph (src/leiden_igraph10.hpp and
// src/leiden_python.PROVENANCE.md). `entries` is the matrix the caller hands over, which need not be symmetric:
// every stored entry that is not zero is one undirected edge, so a pair stored in both triangles is joined by two
// edges and counts twice. A stored diagonal entry is refused. The defaults are SnapATAC2 2.8.0's snap.tl.leiden()
// at its defaults on the matrix of snap.pp.knn, short of the label -1 for small clusters; scanpy 1.11.5's
// sc.tl.leiden(flavor="igraph", n_iterations=2) is iterations 2, unit_weights false, generator ScanpyRandomState,
// number_by_size false, on obsp['connectivities'].
enum class IgraphGenerator {
  PythonRandom,       // Python's random module after random.seed(seed) (what SnapATAC2 gives igraph)
  ScanpyRandomState,  // scanpy's wrapper of numpy.random.RandomState(seed); the seed must be below 2^32
};
struct LeidenIgraphOptions {
  int iterations = -1;          // not 0; negative: until an iteration in which no vertex was moved
  double beta = 0.01;           // randomness of the refinement (igraph's default; both callers leave it)
  bool unit_weights = true;     // every edge counts 1 (snap.tl.leiden(weighted=False)); false: the stored values
  IgraphGenerator generator = IgraphGenerator::PythonRandom;
  bool number_by_size = true;   // labels by decreasing size, equal sizes by first cell (snap.tl.leiden); false:
                                // the numbers igraph returns, which scanpy keeps
  int min_cluster_size = 0;     // > 0, with number_by_size: clusters under this many cells get the label -1
                                // (snap.tl.leiden: 5) and are not counted in n_clusters
};
ClusterResult leiden_igraph(const CsrMatrix& entries, double resolution, uint64_t seed,
                            const LeidenIgraphOptions& options = LeidenIgraphOptions());
// What a one-cell cluster joins when several clusters have the same highest mean weight.
//   Largest: the largest of the tied clusters (the first by label among equally large ones).
//   RDraw:   the one Seurat's GroupSingletons draws: the tied clusters stand in the order in which
//            the clusters first appear among the cells, and R's sample() picks one right after
//            set.seed(1), which GroupSingletons calls before every draw.
enum class SingletonTies { Largest, RDraw };
// Each cluster of one cell is joined to the cluster with the highest mean weight of `graph` between
// the cell and the cluster's cells, among the clusters that had more than one cell (Seurat's
// GroupSingletons). A tie, which includes a cell without edges, is settled by `ties`. Cells are
// taken in order. Labels are renumbered by size. Returns the number of cells moved; *n_tied, when
// given, receives the number of them that had tied clusters.
int group_singletons(const CsrMatrix& graph, std::vector<int32_t>& labels, int* n_clusters = nullptr,
                     SingletonTies ties = SingletonTies::Largest, int* n_tied = nullptr);
// k-means (k-means++ initialization, Hartigan-Wong refinement), best of n_init seeded starts.
ClusterResult kmeans(const DenseMatrix& x, int k, uint64_t seed, int threads, int n_init = 10);

// Relabel so that 0 is the largest cluster; returns the number of clusters.
int relabel_by_size(std::vector<int32_t>& labels);

double modularity(const CsrMatrix& graph, const std::vector<int32_t>& labels, double resolution);
double adjusted_rand_index(const std::vector<int32_t>& a, const std::vector<int32_t>& b);
double normalized_mutual_information(const std::vector<int32_t>& a, const std::vector<int32_t>& b);

// ---- UMAP -----------------------------------------------------------------
struct UmapOptions {
  int n_components = 2;
  double min_dist = 0.5;
  double spread = 1.0;
  int n_epochs = -1;  // -1: 200 + 300 * min(1, 10000 / cells), rounded up
  uint64_t seed = 0;
  int threads = 1;
};
DenseMatrix umap(const KnnResult& knn, const UmapOptions& opt, Value* record = nullptr);

}  // namespace msa
