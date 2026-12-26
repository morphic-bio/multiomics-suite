#include "msa/graph.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <unordered_map>

#include "kmeans_refinement.hpp"
#include "exact_neighbors.hpp"
#include "knn_hnsw.hpp"
#include "msa/common.hpp"
#include "msa/doubletfinder_rng.hpp"
#include "msa/numerics.hpp"
#include "msa/random.hpp"
#include "umap_graph.hpp"
#include "umap_parallel.hpp"
#include <random>

namespace msa {

KnnMethod parse_knn_method(const std::string& s) {
  if (s == "exact") return KnnMethod::Exact;
  if (s == "hnsw") return KnnMethod::Hnsw;
  if (s == "auto") return KnnMethod::Auto;
  if (s == "annoy") return KnnMethod::Annoy;
  fail("unknown kNN method: " + s + " (exact|hnsw|annoy|auto)");
}

namespace {
// Annoy's lists of k + 1 items with the cell itself taken out: the k other cells, nearest first.
// A cell that is not in its own list (k + 1 identical cells come before it) loses the last item.
KnnResult knn_annoy(const DenseMatrix& x, int k, const AnnoyOptions& options, int threads) {
  const AnnoyLists a = annoy_lists(x, k + 1, options, threads);
  KnnResult r;
  r.n = a.n;
  r.k = k;
  r.method = a.method;
  r.index.resize(r.n * r.k);
  r.dist.resize(r.n * r.k);
  for (int64_t i = 0; i < r.n; ++i) {
    int out = 0;
    for (int j = 0; j < a.k && out < k; ++j) {
      if (a.index[i * a.k + j] == i) continue;
      r.index[i * k + out] = a.index[i * a.k + j];
      r.dist[i * k + out] = a.dist[i * a.k + j];
      ++out;
    }
  }
  return r;
}
}  // namespace

KnnResult knn(const DenseMatrix& x, int k, KnnMethod method, int threads, int64_t auto_exact_max,
              const AnnoyOptions& annoy) {
  KnnResult r;
  r.n = x.rows;
  r.k = static_cast<int>(std::min<int64_t>(k, std::max<int64_t>(1, x.rows - 1)));
  if (method == KnnMethod::Auto) method = x.rows <= auto_exact_max ? KnnMethod::Exact : KnnMethod::Hnsw;
  if (method == KnnMethod::Annoy) return knn_annoy(x, r.k, annoy, threads);
  if (method == KnnMethod::Hnsw) return knn_hnsw(x, r.k, threads);
  exact_neighbors::Tree index(static_cast<int>(x.rows), static_cast<int>(x.cols), x.values.data());
  r.method = "exact (vantage-point tree)";
  r.index.resize(r.n * r.k);
  r.dist.resize(r.n * r.k);
#pragma omp parallel for num_threads(std::max(1, threads)) schedule(static)
  for (int64_t i = 0; i < r.n; ++i) {
    const auto row = index.query(static_cast<int>(i), r.k);
    for (int j = 0; j < r.k; ++j) {
      r.index[i * r.k + j] = row[j].first;
      r.dist[i * r.k + j] = static_cast<float>(row[j].second);
    }
  }
  return r;
}

KnnResult knn_subset(const KnnResult& full, int k) {
  KnnResult r;
  r.n = full.n;
  r.k = std::min(k, full.k);
  r.method = full.method;
  r.index.resize(r.n * r.k);
  r.dist.resize(r.n * r.k);
  for (int64_t i = 0; i < r.n; ++i)
    for (int j = 0; j < r.k; ++j) {
      r.index[i * r.k + j] = full.index[i * full.k + j];
      r.dist[i * r.k + j] = full.dist[i * full.k + j];
    }
  return r;
}

GraphType parse_graph_type(const std::string& s) {
  if (s == "fuzzy") return GraphType::Fuzzy;
  if (s == "snn") return GraphType::Snn;
  if (s == "knn") return GraphType::Knn;
  fail("unknown graph type: " + s + " (fuzzy|snn|knn)");
}

std::string graph_type_name(GraphType g) {
  switch (g) {
    case GraphType::Fuzzy: return "fuzzy";
    case GraphType::Snn: return "snn";
    case GraphType::Knn: return "knn";
  }
  return "";
}

namespace {
CsrMatrix from_adjacency_lists(int64_t n, std::vector<std::vector<std::pair<int32_t, float>>>& adj) {
  CsrMatrix m;
  m.n_rows = m.n_cols = n;
  m.indptr.assign(n + 1, 0);
  for (int64_t i = 0; i < n; ++i) {
    std::sort(adj[i].begin(), adj[i].end());
    m.indptr[i + 1] = m.indptr[i] + static_cast<int64_t>(adj[i].size());
  }
  m.indices.reserve(m.indptr.back());
  m.data.reserve(m.indptr.back());
  for (int64_t i = 0; i < n; ++i)
    for (const auto& e : adj[i]) {
      m.indices.push_back(e.first);
      m.data.push_back(e.second);
    }
  return m;
}
}  // namespace

CsrMatrix fuzzy_graph(const KnnResult& knn, int threads) {
  layout::Neighbors nl(knn.n);
  for (int64_t i = 0; i < knn.n; ++i) {
    nl[i].reserve(knn.k);
    for (int j = 0; j < knn.k; ++j) nl[i].emplace_back(knn.index[i * knn.k + j], knn.dist[i * knn.k + j]);
  }
  layout::SimilarityOptions o;
  o.num_threads = std::max(1, threads);
  layout::similarities(nl, o);
  layout::combine(nl, 1.0);
  std::vector<std::vector<std::pair<int32_t, float>>> adj(knn.n);
  for (int64_t i = 0; i < knn.n; ++i)
    for (const auto& e : nl[i])
      if (e.first != i && e.second > 0) adj[i].emplace_back(e.first, static_cast<float>(e.second));
  return from_adjacency_lists(knn.n, adj);
}

CsrMatrix snn_graph(const KnnResult& knn, double prune, bool include_self) {
  const int64_t n = knn.n;
  // Neighbour sets include the cell itself (as Seurat's FindNeighbors) unless include_self is off.
  const int k = knn.k + (include_self ? 1 : 0);
  std::vector<std::vector<int32_t>> sets(n);
  for (int64_t i = 0; i < n; ++i) {
    if (include_self) sets[i].push_back(static_cast<int32_t>(i));
    for (int j = 0; j < knn.k; ++j) sets[i].push_back(knn.index[i * knn.k + j]);
    std::sort(sets[i].begin(), sets[i].end());
  }
  // Candidate pairs: i with every cell sharing at least one neighbour, found through the
  // inverted lists (cells that list m as a neighbour).
  std::vector<std::vector<int32_t>> inv(n);
  for (int64_t i = 0; i < n; ++i)
    for (int32_t m : sets[i]) inv[m].push_back(static_cast<int32_t>(i));
  std::vector<std::vector<std::pair<int32_t, float>>> adj(n);
#pragma omp parallel
  {
    std::vector<int32_t> shared(n, 0);
    std::vector<int32_t> touched;
#pragma omp for schedule(dynamic, 256)
    for (int64_t i = 0; i < n; ++i) {
      touched.clear();
      for (int32_t m : sets[i])
        for (int32_t j : inv[m]) {
          if (shared[j]++ == 0) touched.push_back(j);
        }
      for (int32_t j : touched) {
        if (j != i) {
          const double s = shared[j];
          const double jac = s / (2.0 * k - s);
          if (jac >= prune) adj[i].emplace_back(j, static_cast<float>(jac));
        }
        shared[j] = 0;
      }
    }
  }
  return from_adjacency_lists(n, adj);
}

CsrMatrix knn_graph(const KnnResult& knn) {
  std::vector<std::vector<std::pair<int32_t, float>>> adj(knn.n);
  for (int64_t i = 0; i < knn.n; ++i)
    for (int j = 0; j < knn.k; ++j) {
      const int32_t t = knn.index[i * knn.k + j];
      adj[i].emplace_back(t, 1.f);
      adj[t].emplace_back(static_cast<int32_t>(i), 1.f);
    }
  for (auto& a : adj) {
    std::sort(a.begin(), a.end());
    a.erase(std::unique(a.begin(), a.end(), [](const auto& x, const auto& y) { return x.first == y.first; }), a.end());
  }
  return from_adjacency_lists(knn.n, adj);
}

CsrMatrix knn_distance_matrix(const KnnResult& knn) {
  std::vector<std::vector<std::pair<int32_t, float>>> adj(knn.n);
  for (int64_t i = 0; i < knn.n; ++i)
    for (int j = 0; j < knn.k; ++j) adj[i].emplace_back(knn.index[i * knn.k + j], knn.dist[i * knn.k + j]);
  return from_adjacency_lists(knn.n, adj);
}

CsrMatrix build_graph(const KnnResult& knn, GraphType type, int threads) {
  switch (type) {
    case GraphType::Fuzzy: return fuzzy_graph(knn, threads);
    case GraphType::Snn: return snn_graph(knn, 1.0 / 15.0);
    case GraphType::Knn: return knn_graph(knn);
  }
  return CsrMatrix();
}

// ---------------------------------------------------------------------------
double modularity(const CsrMatrix& g, const std::vector<int32_t>& labels, double resolution) {
  int32_t k = 0;
  for (int32_t l : labels) k = std::max(k, l + 1);
  std::vector<double> in(k, 0.0), tot(k, 0.0);
  double two_m = 0;
  for (int64_t i = 0; i < g.n_rows; ++i)
    for (int64_t e = g.indptr[i]; e < g.indptr[i + 1]; ++e) {
      const double w = g.data[e];
      two_m += w;
      tot[labels[i]] += w;
      if (labels[g.indices[e]] == labels[i]) in[labels[i]] += w;
    }
  if (two_m <= 0) return 0.0;
  double q = 0;
  for (int32_t c = 0; c < k; ++c) q += in[c] / two_m - resolution * (tot[c] / two_m) * (tot[c] / two_m);
  return q;
}

CsrMatrix clustering_graph(const CsrMatrix& graph, const ClusterGraphOptions& options) {
  if (!options.modified()) return graph;
  const int64_t n = graph.n_rows;
  CsrMatrix m;
  m.n_rows = m.n_cols = n;
  m.indptr.assign(n + 1, 0);
  m.indices.reserve(graph.nnz() + (options.self_loops ? n : 0));
  m.data.reserve(graph.nnz() + (options.self_loops ? n : 0));
  for (int64_t i = 0; i < n; ++i) {
    bool placed = !options.self_loops;
    for (int64_t e = graph.indptr[i]; e < graph.indptr[i + 1]; ++e) {
      const int32_t j = graph.indices[e];
      if (j == i) continue;  // a stored diagonal is replaced by the option's own
      if (!placed && j > i) {
        m.indices.push_back(static_cast<int32_t>(i));
        m.data.push_back(1.f);
        placed = true;
      }
      m.indices.push_back(j);
      m.data.push_back(options.unit_weights ? 1.f : graph.data[e]);
    }
    if (!placed) {
      m.indices.push_back(static_cast<int32_t>(i));
      m.data.push_back(1.f);
    }
    m.indptr[i + 1] = static_cast<int64_t>(m.indices.size());
  }
  return m;
}

int group_singletons(const CsrMatrix& graph, std::vector<int32_t>& labels, int* n_clusters, SingletonTies ties,
                     int* n_tied) {
  std::map<int32_t, int64_t> size;
  for (int32_t l : labels) size[l]++;
  // The clusters in the order of their first cell: the order of R's unique(ids).
  std::vector<int32_t> appearance;
  if (ties == SingletonTies::RDraw) {
    std::set<int32_t> seen;
    for (int32_t l : labels)
      if (size[l] > 1 && seen.insert(l).second) appearance.push_back(l);
  }
  int tied_cells = 0;
  std::vector<int64_t> single;
  for (size_t i = 0; i < labels.size(); ++i)
    if (size[labels[i]] == 1) single.push_back(static_cast<int64_t>(i));
  // Targets are the clusters that had more than one cell before any move. A cell that has been
  // moved counts in its new cluster for the cells that follow, in the weights and in the size.
  std::map<int32_t, int64_t> target;
  for (const auto& kv : size)
    if (kv.second > 1) target[kv.first] = kv.second;
  int moved = 0;
  if (!target.empty()) {
    for (int64_t i : single) {
      std::map<int32_t, double> w;
      for (int64_t e = graph.indptr[i]; e < graph.indptr[i + 1]; ++e) {
        const int32_t j = graph.indices[e];
        if (j != i && target.count(labels[j])) w[labels[j]] += graph.data[e];
      }
      int32_t best = -1;
      double best_mean = -1;
      int64_t best_size = -1;
      if (ties == SingletonTies::RDraw) {
        // which(connectivity == max(connectivity)) over the clusters in order of first appearance, then
        // set.seed(1); sample(tied, 1).
        std::vector<int32_t> tied;
        for (int32_t c : appearance) {
          auto it = w.find(c);
          const double mean = it == w.end() ? 0.0 : it->second / static_cast<double>(target[c]);
          if (mean > best_mean) {
            best_mean = mean;
            tied.clear();
          }
          if (mean == best_mean) tied.push_back(c);
        }
        tied_cells += tied.size() > 1;
        DoubletFinderRng draw(1);
        best = tied[draw.below(tied.size())];
      } else {
        for (const auto& kv : target) {
          auto it = w.find(kv.first);
          const double mean = it == w.end() ? 0.0 : it->second / static_cast<double>(kv.second);
          if (mean > best_mean || (mean == best_mean && kv.second > best_size)) {
            best = kv.first;
            best_mean = mean;
            best_size = kv.second;
          }
        }
      }
      labels[i] = best;
      target[best]++;
      ++moved;
    }
  }
  const int k = relabel_by_size(labels);
  if (n_clusters) *n_clusters = k;
  if (n_tied) *n_tied = tied_cells;
  return moved;
}

// Relabel so that 0 is the largest cluster (ties by first appearance).
int relabel_by_size(std::vector<int32_t>& labels) {
  std::map<int32_t, int64_t> size, first;
  for (size_t i = 0; i < labels.size(); ++i) {
    size[labels[i]]++;
    if (!first.count(labels[i])) first[labels[i]] = static_cast<int64_t>(i);
  }
  std::vector<int32_t> ids;
  for (const auto& kv : size) ids.push_back(kv.first);
  std::sort(ids.begin(), ids.end(), [&](int32_t a, int32_t b) {
    return size[a] != size[b] ? size[a] > size[b] : first[a] < first[b];
  });
  std::map<int32_t, int32_t> to;
  for (size_t i = 0; i < ids.size(); ++i) to[ids[i]] = static_cast<int32_t>(i);
  for (auto& l : labels) l = to[l];
  return static_cast<int>(ids.size());
}

namespace {
double comb2(double x) { return x * (x - 1) / 2; }
}  // namespace

double adjusted_rand_index(const std::vector<int32_t>& a, const std::vector<int32_t>& b) {
  std::map<std::pair<int32_t, int32_t>, double> nij;
  std::map<int32_t, double> ai, bj;
  const size_t n = a.size();
  for (size_t i = 0; i < n; ++i) {
    nij[{a[i], b[i]}] += 1;
    ai[a[i]] += 1;
    bj[b[i]] += 1;
  }
  double s = 0, sa = 0, sb = 0;
  for (const auto& kv : nij) s += comb2(kv.second);
  for (const auto& kv : ai) sa += comb2(kv.second);
  for (const auto& kv : bj) sb += comb2(kv.second);
  const double expected = sa * sb / comb2(static_cast<double>(n));
  const double maxv = 0.5 * (sa + sb);
  return maxv - expected == 0 ? 1.0 : (s - expected) / (maxv - expected);
}

double normalized_mutual_information(const std::vector<int32_t>& a, const std::vector<int32_t>& b) {
  std::map<std::pair<int32_t, int32_t>, double> nij;
  std::map<int32_t, double> ai, bj;
  const double n = static_cast<double>(a.size());
  for (size_t i = 0; i < a.size(); ++i) {
    nij[{a[i], b[i]}] += 1;
    ai[a[i]] += 1;
    bj[b[i]] += 1;
  }
  double mi = 0, ha = 0, hb = 0;
  for (const auto& kv : nij) {
    const double p = kv.second / n;
    mi += p * std::log(p / ((ai[kv.first.first] / n) * (bj[kv.first.second] / n)));
  }
  for (const auto& kv : ai) ha -= (kv.second / n) * std::log(kv.second / n);
  for (const auto& kv : bj) hb -= (kv.second / n) * std::log(kv.second / n);
  // Arithmetic-mean normalization (scikit-learn's default).
  return (ha + hb) > 0 ? 2.0 * mi / (ha + hb) : 1.0;
}

ClusterResult kmeans(const DenseMatrix& x, int k, uint64_t seed, int threads, int n_init) {
  const centroids::Points points{static_cast<int>(x.rows), static_cast<std::size_t>(x.cols), x.values.data()};
  ClusterResult best;
  double best_wcss = std::numeric_limits<double>::infinity();
  int best_start = -1, best_iter = 0, best_status = 0;
  for (int s = 0; s < std::max(1, n_init); ++s) {
    const auto res = centroids::compute(points, k, derive_seed(seed, "kmeans-start-" + std::to_string(s)), std::max(1, threads));
    double wcss = 0;
    for (int64_t i = 0; i < x.rows; ++i) {
      const double* c = res.centers.data() + static_cast<size_t>(res.clusters[i]) * x.cols;
      for (int64_t j = 0; j < x.cols; ++j) wcss += (x.at(i, j) - c[j]) * (x.at(i, j) - c[j]);
    }
    if (wcss < best_wcss) {
      best_wcss = wcss;
      best.labels.assign(res.clusters.begin(), res.clusters.end());
      best_start = s;
      best_iter = res.details.iterations;
      best_status = res.details.status;
    }
  }
  best.n_clusters = relabel_by_size(best.labels);
  best.quality = best_wcss;
  best.record["method"] = "k-means (k-means++ init, Hartigan-Wong refinement, best of n_init starts by WCSS)";
  best.record["k"] = static_cast<int64_t>(k);
  best.record["n_init"] = static_cast<int64_t>(n_init);
  best.record["seed"] = static_cast<int64_t>(seed);
  best.record["best_start"] = static_cast<int64_t>(best_start);
  best.record["iterations"] = static_cast<int64_t>(best_iter);
  best.record["status"] = static_cast<int64_t>(best_status);
  best.record["wcss"] = best_wcss;
  return best;
}

// ---------------------------------------------------------------------------
namespace {
// The nontrivial leading vectors of I + D^-1/2 W D^-1/2 are the bottom
// nonzero eigenvectors of the normalized graph Laplacian. Disconnected graphs
// retain the initializer's random fallback. Arithmetic uses double graph weights.
bool umap_spectral_start(const layout::Neighbors& graph, DenseMatrix& embedding) {
  const int64_t n = graph.size(), k = embedding.cols;
  if (n <= k + 1) return false;
  std::vector<double> degree(n, 0.0), inverse(n);
  std::vector<uint8_t> seen(n, 0); std::vector<int64_t> todo{0}; seen[0] = 1;
  for (size_t at = 0; at < todo.size(); ++at) {
    const auto i = todo[at];
    for (const auto& [j, weight] : graph[i]) if (weight > 0 && !seen[j]) { seen[j] = 1; todo.push_back(j); }
  }
  if (todo.size() != static_cast<size_t>(n)) return false;
  for (int64_t i = 0; i < n; ++i) {
    for (const auto& [j, weight] : graph[i]) degree[i] += weight;
    if (!(degree[i] > 0)) return false;
    inverse[i] = 1.0 / std::sqrt(degree[i]);
  }
  numerics::Operator op; op.rows = op.cols = n;
  op.apply = [&](const double* x, double* y) {
    for (int64_t i = 0; i < n; ++i) {
      double sum = 0;
      for (const auto& [j, weight] : graph[i]) sum += weight * inverse[j] * x[j];
      y[i] = x[i] + inverse[i] * sum;
    }
  };
  op.transpose = op.apply;
  numerics::SvdOptions options; options.seed = std::mt19937_64::default_seed;
  const auto vectors = numerics::truncated_svd(op, k + 1, options);
  if (!vectors.converged) return false;
  double maximum = 0;
  for (int64_t c = 0; c < k; ++c) {
    int64_t largest = 0;
    for (int64_t i = 1; i < n; ++i)
      if (std::fabs(vectors.U.at(i, c + 1)) > std::fabs(vectors.U.at(largest, c + 1))) largest = i;
    const double sign = vectors.U.at(largest, c + 1) < 0 ? -1.0 : 1.0;
    for (int64_t i = 0; i < n; ++i) {
      const double x = sign * vectors.U.at(i, c + 1);
      embedding.at(i, c) = x; maximum = std::max(maximum, std::fabs(x));
    }
  }
  if (!(maximum > 0)) return false;
  for (double& x : embedding.values) x *= 10.0 / maximum;
  return true;
}
}

DenseMatrix umap(const KnnResult& knn, const UmapOptions& opt, Value* record) {
  layout::Neighbors nl(knn.n);
  for (int64_t i = 0; i < knn.n; ++i) {
    nl[i].reserve(knn.k);
    for (int j = 0; j < knn.k; ++j) nl[i].emplace_back(knn.index[i * knn.k + j], knn.dist[i * knn.k + j]);
  }
  layout::SimilarityOptions similarities;
  similarities.num_threads = std::max(1, opt.threads);
  layout::similarities(nl, similarities);
  layout::combine(nl, 1.0);
  const int epochs = opt.n_epochs > 0 ? opt.n_epochs
      : static_cast<int>(std::ceil(200.0 + 300.0 * std::min(1.0, 10000.0 / knn.n)));
  DenseMatrix out(knn.n, opt.n_components);
  const bool spectral = umap_spectral_start(nl, out);
  if (!spectral) {
    std::mt19937_64 rng(opt.seed);
    // Preserve the public initializer's affine arithmetic as well as its RNG.
    for (double& x : out.values) x = random::standard_uniform(rng) * 20.0 - 10.0;
  }
  auto setup = layout::make_epochs(nl, epochs, 5.0);
  const auto ab = layout::curve_parameters(opt.spread, opt.min_dist);
  std::mt19937_64 rng(opt.seed + 1);
  if (opt.threads > 1)
    layout::optimize_parallel(static_cast<size_t>(opt.n_components), out.values.data(), setup,
        ab.first, ab.second, 1.0, 1.0, rng, epochs, opt.threads);
  else
    layout::optimize(static_cast<size_t>(opt.n_components), out.values.data(), setup,
        ab.first, ab.second, 1.0, 1.0, rng, epochs);
  if (record) {
    (*record)["method"] = "umap (umappp)";
    (*record)["min_dist"] = opt.min_dist;
    (*record)["spread"] = opt.spread;
    (*record)["n_epochs"] = static_cast<int64_t>(epochs);
    (*record)["n_neighbors"] = static_cast<int64_t>(knn.k);
    (*record)["seed"] = static_cast<int64_t>(opt.seed);
    (*record)["threads"] = static_cast<int64_t>(opt.threads);
    (*record)["initialization"] = spectral ? "spectral (suite-owned)" : "random (disconnected or failed spectrum)";
  }
  return out;
}

}  // namespace msa
