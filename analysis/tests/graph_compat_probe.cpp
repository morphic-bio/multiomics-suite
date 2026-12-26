// Validation-only entry point: neighbours, graph, clustering and joint graph on supplied embeddings
// or on a supplied graph, so that these steps can be compared with another tool on identical input.
//   msa_graph_compat_probe key=value ...
//   mode=cluster  out=DIR n=CELLS emb=NAME:FILE:COLS   (float64, row-major)
//   mode=wnn      out=DIR n=CELLS emb=NAME:FILE:COLS emb=NAME:FILE:COLS [emb=...]
//   mode=graph    out=DIR n=CELLS edges=FILE           (i<TAB>j<TAB>w, 0-based, each pair once or twice)
//                 [labels=FILE]  one label per cell: its modularity under the options is recorded
//   mode=entries  out=DIR n=CELLS edges=FILE           (i<TAB>j<TAB>w, 0-based: the stored entries of a matrix as a
//                 caller hands it to igraph, nothing mirrored) the igraph engine only: seeds=.. resolution=..
//                 weights=unit|graph [graph] iterations=N [-1] beta=0.01 igraph_generator=python|numpy [python]
//                 number=size|library [size] min_cluster=N [0]
//   mode=lists    out=DIR n=CELLS emb=NAME:FILE:COLS [emb=...] items=N
//                 annoy's lists of N items per cell as returned (the cell itself included):
//                 lists_NAME_idx.bin (int32) and lists_NAME_dist.bin (float64), row-major
// Options (defaults are the suite's): k=15 knn=exact graph=fuzzy weights=graph loops=no
//   knn=exact|hnsw|annoy trees=50 search_k=0 (annoy: trees and items collected per query; 0: items x trees)
//   rounds=until-stable resolution=1 seeds=0 singletons=keep threads=1
//   starts=1 (measurement only: of N vertex orders per seed, seeds 1000*seed+i, keep the highest modularity)
//   engine=gve|reference|seurat5|leidenalg (reference: the translated networkanalysis Leiden; seurat5: its
//   primitives with the rules of Seurat 5's Leiden call; leidenalg: with the rules of leidenalg 0.12.0 as scanpy
//   calls it, labels numbered as the library numbers them; all seeded with the seed itself)
//   iterations=N (reference engines; default 10, leidenalg -1: until an iteration moves no vertex)
//   generator=mt19937|java (reference engine only)
//   wnn_k=20 wnn_krange=200 bandwidth=knn-mean scores=mean-cross wgraph=fuzzy kself=no
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "msa/common.hpp"
#include "msa/graph.hpp"
#include "msa/wnn.hpp"

namespace {
std::vector<std::string> split(const std::string& s, char sep) {
  std::vector<std::string> out;
  std::stringstream ss(s);
  std::string item;
  while (std::getline(ss, item, sep)) out.push_back(item);
  return out;
}

msa::DenseMatrix read_embedding(const std::string& path, int64_t n, int64_t cols) {
  msa::DenseMatrix x(n, cols);
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("cannot open " + path);
  in.read(reinterpret_cast<char*>(x.values.data()), static_cast<std::streamsize>(x.values.size() * sizeof(double)));
  if (in.gcount() != static_cast<std::streamsize>(x.values.size() * sizeof(double))) throw std::runtime_error("short read: " + path);
  return x;
}

void write_graph(const std::filesystem::path& path, const msa::CsrMatrix& g) {
  std::ofstream f(path);
  f << std::setprecision(9);
  for (int64_t i = 0; i < g.n_rows; ++i)
    for (int64_t e = g.indptr[i]; e < g.indptr[i + 1]; ++e)
      if (g.indices[e] >= i) f << i << '\t' << g.indices[e] << '\t' << g.data[e] << '\n';
}

void write_index(const std::filesystem::path& path, const std::vector<int32_t>& index) {
  std::ofstream f(path, std::ios::binary);
  f.write(reinterpret_cast<const char*>(index.data()), static_cast<std::streamsize>(index.size() * sizeof(int32_t)));
}
void write_index(const std::filesystem::path& path, const msa::KnnResult& r) { write_index(path, r.index); }
}  // namespace

int main(int argc, char** argv) {
  try {
    std::map<std::string, std::string> a = {{"k", "15"}, {"knn", "exact"}, {"graph", "fuzzy"}, {"weights", "graph"},
        {"loops", "no"}, {"rounds", "until-stable"}, {"resolution", "1"}, {"seeds", "0"}, {"singletons", "keep"}, {"ties", "largest"},
        {"threads", "1"}, {"starts", "1"}, {"engine", "gve"}, {"generator", "mt19937"}, {"wnn_k", "20"}, {"wnn_krange", "200"}, {"bandwidth", "knn-mean"}, {"scores", "mean-cross"},
        {"wgraph", "fuzzy"}, {"kself", "no"}, {"trees", "50"}, {"search_k", "0"}};
    std::vector<std::string> embs;
    for (int i = 1; i < argc; ++i) {
      const std::string s = argv[i];
      const auto eq = s.find('=');
      if (eq == std::string::npos) throw std::runtime_error("expected key=value: " + s);
      if (s.substr(0, eq) == "emb") embs.push_back(s.substr(eq + 1));
      else a[s.substr(0, eq)] = s.substr(eq + 1);
    }
    for (const char* need : {"mode", "out", "n"})
      if (!a.count(need)) throw std::runtime_error(std::string("missing ") + need);
    const std::string mode = a["mode"];
    const std::filesystem::path out(a["out"]);
    if (!std::filesystem::create_directory(out)) throw std::runtime_error("output must be a new directory");
    const int64_t n = std::stoll(a["n"]);
    const int threads = std::stoi(a["threads"]);
    msa::set_num_threads(threads);
    msa::ClusterGraphOptions go;
    go.unit_weights = a["weights"] == "unit";
    go.self_loops = a["loops"] == "yes";
    const int rounds = a["rounds"] == "1" ? 1 : msa::kLeidenUntilStable;
    const double resolution = std::stod(a["resolution"]);
    msa::AnnoyOptions annoy;
    annoy.n_trees = std::stoi(a["trees"]);
    annoy.search_k = std::stoll(a["search_k"]);
    std::vector<std::string> names;
    std::vector<msa::DenseMatrix> X;
    for (const auto& e : embs) {
      const auto p = split(e, ':');
      if (p.size() != 3) throw std::runtime_error("emb=NAME:FILE:COLS");
      names.push_back(p[0]);
      X.push_back(read_embedding(p[1], n, std::stoll(p[2])));
    }
    msa::CsrMatrix g;
    msa::Value meta = msa::Value::dict();
    for (const auto& kv : a) meta["options"][kv.first] = kv.second;
    if (mode == "cluster") {
      if (X.size() != 1) throw std::runtime_error("mode=cluster takes one emb");
      const msa::KnnResult nn = msa::knn(X[0], std::stoi(a["k"]), msa::parse_knn_method(a["knn"]), threads, 100000, annoy);
      g = msa::build_graph(nn, msa::parse_graph_type(a["graph"]), threads);
      write_index(out / "knn_idx.bin", nn);
      meta["knn_k"] = static_cast<int64_t>(nn.k);
      meta["knn_method"] = nn.method;
    } else if (mode == "wnn") {
      if (X.size() < 2) throw std::runtime_error("mode=wnn takes two or more emb");
      msa::WnnOptions wo;
      wo.k = std::stoi(a["wnn_k"]);
      wo.k_range = std::stoi(a["wnn_krange"]);
      wo.threads = threads;
      wo.knn_method = msa::parse_knn_method(a["knn"]);
      wo.annoy = annoy;
      wo.keep_lists = true;
      wo.bandwidth = msa::parse_wnn_bandwidth(a["bandwidth"]);
      wo.scores = msa::parse_wnn_scores(a["scores"]);
      wo.graph = msa::parse_wnn_graph(a["wgraph"]);
      wo.k_counts_self = a["kself"] == "yes";
      std::vector<const msa::DenseMatrix*> ptr;
      for (const auto& x : X) ptr.push_back(&x);
      msa::WnnResult w = msa::wnn(ptr, names, wo);
      g = w.graph;
      write_index(out / "wnn_idx.bin", w.knn);
      for (size_t m = 0; m < w.predicting_lists.size(); ++m) {
        write_index(out / ("lists_" + names[m] + "_pred.bin"), w.predicting_lists[m]);
        write_index(out / ("lists_" + names[m] + "_cand.bin"), w.candidate_lists[m]);
      }
      std::ofstream f(out / "weights.tsv");
      f << std::setprecision(17);
      const bool trace = !w.width.empty();
      for (size_t m = 0; m < names.size(); ++m) {
        f << (m ? "\t" : "") << names[m] << "_weight";
        if (trace) f << '\t' << names[m] << "_nearest\t" << names[m] << "_width";
      }
      f << '\n';
      for (int64_t i = 0; i < n; ++i) {
        for (size_t m = 0; m < names.size(); ++m) {
          f << (m ? "\t" : "") << w.weights[m][i];
          if (trace) f << '\t' << w.nearest[m][i] << '\t' << w.width[m][i];
        }
        f << '\n';
      }
      meta["wnn"] = w.record;
    } else if (mode == "lists") {
      if (X.empty() || !a.count("items")) throw std::runtime_error("mode=lists takes emb and items");
      for (size_t m = 0; m < X.size(); ++m) {
        const msa::AnnoyLists l = msa::annoy_lists(X[m], std::stoi(a["items"]), annoy, threads);
        write_index(out / ("lists_" + names[m] + "_idx.bin"), l.index);
        const std::vector<double> d(l.dist.begin(), l.dist.end());
        std::ofstream f(out / ("lists_" + names[m] + "_dist.bin"), std::ios::binary);
        f.write(reinterpret_cast<const char*>(d.data()), static_cast<std::streamsize>(d.size() * sizeof(double)));
        meta["lists"][names[m]] = l.method;
      }
      std::ofstream(out / "record.json") << meta.to_json() << '\n';
      return 0;
    } else if (mode == "entries") {
      // The matrix as a caller hands it to igraph: every line one stored entry, nothing mirrored.
      std::ifstream in(a["edges"]);
      if (!in) throw std::runtime_error("cannot open edges");
      std::vector<msa::Triplet> trip;
      int64_t i;
      int32_t j;
      double w;
      while (in >> i >> j >> w) trip.push_back({i, j, static_cast<float>(w)});
      const msa::CsrMatrix entries = msa::csr_from_triplets(n, n, std::move(trip));
      msa::LeidenIgraphOptions io;
      if (a.count("iterations")) io.iterations = std::stoi(a["iterations"]);
      if (a.count("beta")) io.beta = std::stod(a["beta"]);
      io.unit_weights = a["weights"] == "unit";
      const std::string gen = a.count("igraph_generator") ? a["igraph_generator"] : "python";
      if (gen == "numpy") io.generator = msa::IgraphGenerator::ScanpyRandomState;
      else if (gen != "python") throw std::runtime_error("igraph_generator must be python or numpy");
      io.number_by_size = !a.count("number") || a["number"] == "size";
      if (a.count("min_cluster")) io.min_cluster_size = std::stoi(a["min_cluster"]);
      std::vector<std::vector<int32_t>> labels;
      const std::vector<std::string> seeds = split(a["seeds"], ',');
      msa::Value runs = msa::Value::dict();
      for (const auto& s : seeds) {
        const msa::ClusterResult c = msa::leiden_igraph(entries, resolution, std::stoull(s), io);
        runs["s" + s] = c.record;
        labels.push_back(c.labels);
      }
      meta["runs"] = runs;
      std::ofstream(out / "record.json") << meta.to_json() << '\n';
      std::ofstream f(out / "labels.tsv");
      for (size_t s = 0; s < seeds.size(); ++s) f << (s ? "\t" : "") << "s" << seeds[s];
      f << '\n';
      for (int64_t v = 0; v < n; ++v) {
        for (size_t s = 0; s < seeds.size(); ++s) f << (s ? "\t" : "") << labels[s][v];
        f << '\n';
      }
      return 0;
    } else if (mode == "graph") {
      std::ifstream in(a["edges"]);
      if (!in) throw std::runtime_error("cannot open edges");
      std::map<std::pair<int64_t, int32_t>, float> edge;
      int64_t i;
      int32_t j;
      double w;
      while (in >> i >> j >> w) {
        if (i == j) continue;
        edge[{i, j}] = static_cast<float>(w);
        edge[{j, static_cast<int32_t>(i)}] = static_cast<float>(w);
      }
      std::vector<msa::Triplet> trip;
      for (const auto& kv : edge) trip.push_back({kv.first.first, kv.first.second, kv.second});
      g = msa::csr_from_triplets(n, n, std::move(trip));
    } else {
      throw std::runtime_error("mode must be cluster, wnn, lists, graph or entries");
    }
    write_graph(out / "graph.tsv", g);
    meta["graph_edges"] = g.nnz() / 2;
    if (a.count("labels")) {
      std::ifstream in(a["labels"]);
      std::vector<int32_t> supplied;
      int32_t l;
      while (in >> l) supplied.push_back(l);
      if (static_cast<int64_t>(supplied.size()) != n) throw std::runtime_error("labels: one per cell");
      meta["supplied_labels_modularity"] = msa::modularity(msa::clustering_graph(g, go), supplied, resolution);
    }
    std::vector<std::vector<int32_t>> labels;
    std::vector<std::string> seeds = split(a["seeds"], ',');
    msa::Value runs = msa::Value::dict();
    for (const auto& s : seeds) {
      msa::LeidenReferenceOptions eo;
      if (a["generator"] == "java") eo.generator = msa::LeidenGenerator::Java;
      else if (a["generator"] != "mt19937") throw std::runtime_error("generator must be mt19937 or java");
      if (a["engine"] != "gve" && a["engine"] != "reference" && a["engine"] != "seurat5" && a["engine"] != "leidenalg")
        throw std::runtime_error("engine must be gve, reference, seurat5 or leidenalg");
      const bool reference = a["engine"] != "gve";
      if (a["engine"] == "seurat5") eo.scheme = msa::LeidenScheme::Seurat5;
      if (a["engine"] == "leidenalg") {
        eo.scheme = msa::LeidenScheme::Leidenalg;
        eo.iterations = -1;  // scanpy's n_iterations
      }
      if (a.count("iterations")) eo.iterations = std::stoi(a["iterations"]);
      msa::ClusterResult c = reference ? msa::leiden_reference(g, resolution, std::stoull(s), go, eo)
                                       : msa::leiden(g, resolution, std::stoull(s), false, threads, rounds, go);
      for (int extra = 1; !reference && extra < std::stoi(a["starts"]); ++extra) {
        msa::ClusterResult d = msa::leiden(g, resolution, 1000 * std::stoull(s) + extra, false, threads, rounds, go);
        if (d.quality > c.quality) c = d;
      }
      msa::Value rec = c.record;
      if (a["singletons"] == "merge") {
        int kk = 0;
        int tied = 0;
        const bool r_draw = a["ties"] == "r";
        if (!r_draw && a["ties"] != "largest") throw std::runtime_error("ties must be largest or r");
        rec["singletons_merged"] = static_cast<int64_t>(msa::group_singletons(
            g, c.labels, &kk, r_draw ? msa::SingletonTies::RDraw : msa::SingletonTies::Largest, &tied));
        if (r_draw) rec["singletons_with_tied_clusters"] = static_cast<int64_t>(tied);
        rec["n_clusters_after_singletons"] = static_cast<int64_t>(kk);
      }
      int64_t single = 0;
      std::map<int32_t, int64_t> size;
      for (int32_t l : c.labels) size[l]++;
      for (const auto& kv : size) single += kv.second == 1;
      rec["clusters_of_one_cell"] = single;
      runs["s" + s] = rec;
      labels.push_back(c.labels);
    }
    meta["runs"] = runs;
    std::ofstream(out / "record.json") << meta.to_json() << '\n';
    std::ofstream f(out / "labels.tsv");
    for (size_t s = 0; s < seeds.size(); ++s) f << (s ? "\t" : "") << "s" << seeds[s];
    f << '\n';
    for (int64_t i = 0; i < n; ++i) {
      for (size_t s = 0; s < seeds.size(); ++s) f << (s ? "\t" : "") << labels[s][i];
      f << '\n';
    }
  } catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
