// Validation-only entry point for the scanpy-style RNA chain: runs the library's routines on
// exported inputs and writes each stage's output as raw little-endian arrays, so that every step
// can be compared with scanpy on identical input (tests/python/test_scanpy_compat.py,
// validation/scanpy_compat).
//   msa_scanpy_compat_probe mode=MODE out=DIR key=value ...
//   mode=rng      seed=S n=N                     numpy RandomState(S) and the three-word generator
//   mode=argsort  in=FILE.f64                    numpy's default argsort of the values
//   mode=meanvar  x=FILE.h5ad [stripes=1] [squares=single|exact]   per-gene mean, variance and scale's std of X
//   mode=chain    counts=FILE.h5ad [target=0] [stripes=1] [squares=single|exact] [hvg=default|top|v3] [ntop=2000]
//                 [scale=yes|no] [comps=50] [neighbors=15] [seed=0] [threads=1] [upto=all|hvg|scale|pca] [suite=yes]
//                 normalize_total, log1p, highly_variable_genes, scale, pca, neighbors, graph
//   mode=neighbors emb=FILE.f32 n=CELLS d=DIMS [neighbors=15] [threads=1] [search=exact|pynndescent]
//                 [seed=0]  the lists and the graph from a supplied single-precision embedding;
//                 also the suite's own fuzzy graph (--graph fuzzy) on the same lists
//   mode=graph    idx=FILE.i32 dist=FILE.f64 n=CELLS k=ITEMS   the graph from supplied lists (cell itself first)
//   mode=markers  counts=FILE.h5ad labels=FILE.i32 groups=G [target=0] [stripes=1] [method=t-test|wilcoxon]
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "msa/common.hpp"
#include "msa/graph.hpp"
#include "msa/h5io.hpp"
#include "msa/markers.hpp"
#include "msa/normalize.hpp"
#include "msa/numpy_random.hpp"
#include "msa/pynndescent.hpp"
#include "msa/scanpy_rna.hpp"
#include "msa/value.hpp"

namespace {
namespace fs = std::filesystem;

template <typename T>
void write_array(const fs::path& path, const std::vector<T>& v) {
  std::ofstream f(path, std::ios::binary);
  if (!f) throw std::runtime_error("cannot write " + path.string());
  f.write(reinterpret_cast<const char*>(v.data()), static_cast<std::streamsize>(v.size() * sizeof(T)));
}

template <typename T>
std::vector<T> read_array(const std::string& path, int64_t expected = -1) {
  std::ifstream f(path, std::ios::binary | std::ios::ate);
  if (!f) throw std::runtime_error("cannot open " + path);
  const std::streamsize bytes = f.tellg();
  f.seekg(0);
  std::vector<T> v(static_cast<size_t>(bytes) / sizeof(T));
  f.read(reinterpret_cast<char*>(v.data()), bytes);
  if (expected >= 0 && static_cast<int64_t>(v.size()) != expected)
    throw std::runtime_error("unexpected size of " + path);
  return v;
}

void write_csr(const fs::path& dir, const std::string& name, const msa::CsrMatrix& m) {
  write_array(dir / (name + "_indptr.i64"), m.indptr);
  write_array(dir / (name + "_indices.i32"), m.indices);
  write_array(dir / (name + "_data.f32"), m.data);
}

void write_neighbors(const fs::path& dir, const std::string& name, const msa::scanpy::Neighbors& nb) {
  write_array(dir / (name + "_idx.i32"), nb.index);
  write_array(dir / (name + "_dist.f64"), nb.dist);
}

std::string get(const std::map<std::string, std::string>& a, const std::string& key, const std::string& fallback) {
  const auto it = a.find(key);
  return it == a.end() ? fallback : it->second;
}

std::vector<int64_t> selected(const std::vector<uint8_t>& mask) {
  std::vector<int64_t> v;
  for (size_t i = 0; i < mask.size(); ++i)
    if (mask[i]) v.push_back(static_cast<int64_t>(i));
  return v;
}
}  // namespace

int main(int argc, char** argv) {
  try {
    std::map<std::string, std::string> a;
    for (int i = 1; i < argc; ++i) {
      const std::string s(argv[i]);
      const size_t eq = s.find('=');
      if (eq == std::string::npos) throw std::runtime_error("arguments are key=value: " + s);
      a[s.substr(0, eq)] = s.substr(eq + 1);
    }
    const std::string mode = get(a, "mode", "");
    const fs::path out(get(a, "out", ""));
    if (mode.empty() || out.empty()) throw std::runtime_error("mode= and out= are required");
    fs::create_directories(out);
    msa::set_log_level(0);
    const int threads = std::stoi(get(a, "threads", "1"));
    const int stripes = std::stoi(get(a, "stripes", "1"));
    msa::Value record = msa::Value::dict();
    record["mode"] = mode;

    if (mode == "rng") {
      const uint32_t seed = static_cast<uint32_t>(std::stoull(get(a, "seed", "0")));
      const int64_t n = std::stoll(get(a, "n", "1000"));
      {
        msa::NumpyRandomState rs(seed);
        std::vector<uint32_t> v(n);
        for (auto& x : v) x = rs.next_uint32();
        write_array(out / "uint32.u32", v);
      }
      {
        msa::NumpyRandomState rs(seed);
        std::vector<double> v(n);
        for (auto& x : v) x = rs.random_sample();
        write_array(out / "random_sample.f64", v);
      }
      {
        msa::NumpyRandomState rs(seed);
        std::vector<double> v(n);
        for (auto& x : v) x = rs.uniform(-1.0, 1.0);
        write_array(out / "uniform_m1_1.f64", v);
        write_array(out / "arpack_start.f64", msa::scanpy::arpack_start(seed, n));
      }
      {
        msa::NumpyRandomState rs(seed);
        std::vector<double> v(n);
        for (auto& x : v) x = rs.uniform(2.5, 17.25);
        write_array(out / "uniform_2p5_17p25.f64", v);
      }
      const std::vector<std::pair<int64_t, int64_t>> ranges = {
          {0, 1}, {0, 2}, {0, 17}, {0, 256}, {0, 65537}, {-2147483647LL, 2147483646LL}, {0, 4294967296LL},
          {0, 4294967297LL}, {-5, 5000000000LL}, {0, 9007199254740993LL}};
      for (size_t r = 0; r < ranges.size(); ++r) {
        msa::NumpyRandomState rs(seed);
        std::vector<int64_t> v(n);
        for (auto& x : v) x = rs.randint(ranges[r].first, ranges[r].second);
        write_array(out / ("randint_" + std::to_string(r) + ".i64"), v);
      }
      {
        msa::NumpyRandomState rs(seed);
        std::vector<double> v(n);
        for (auto& x : v) x = rs.standard_normal();
        write_array(out / "standard_normal.f64", v);
      }
      {
        msa::NumpyRandomState rs(seed);
        std::vector<double> v(n);
        for (auto& x : v) x = rs.normal(1.5, 0.25);
        write_array(out / "normal_1p5_0p25.f64", v);
      }
      {
        msa::NumpyRandomState rs(seed);
        write_array(out / "permutation.i64", rs.permutation(n));
        // a second call continues the stream
        write_array(out / "permutation_second.i64", rs.permutation(n));
      }
      {
        msa::NumpyRandomState rs(seed);
        write_array(out / "choice_replace.i64", rs.choice(n, n, true));
      }
      {
        msa::NumpyRandomState rs(seed);
        write_array(out / "choice_no_replace.i64", rs.choice(n, n / 2, false));
      }
      {
        // mixed calls on one stream: normal, uniform, randint, normal (the kept normal survives)
        msa::NumpyRandomState rs(seed);
        std::vector<double> v;
        for (int64_t i = 0; i < n; ++i) {
          v.push_back(rs.standard_normal());
          v.push_back(rs.uniform(0.0, 1.0));
          v.push_back(static_cast<double>(rs.randint(0, 1000)));
        }
        write_array(out / "mixed.f64", v);
      }
      {
        msa::NumpyRandomState rs(seed);
        msa::TauRandState t = msa::tau_state_from(rs);
        std::vector<int64_t> state = {t.s[0], t.s[1], t.s[2]};
        write_array(out / "tau_state.i64", state);
        std::vector<int32_t> ints(n);
        for (auto& x : ints) x = msa::tau_rand_int(t);
        write_array(out / "tau_rand_int.i32", ints);
        std::vector<float> floats(n);
        for (auto& x : floats) x = msa::tau_rand(t);
        write_array(out / "tau_rand.f32", floats);
        std::vector<int64_t> after = {t.s[0], t.s[1], t.s[2]};
        write_array(out / "tau_state_after.i64", after);
      }
    } else if (mode == "meanvar") {
      // Per-gene mean, variance and scale parameters of the matrix as it is (X of the h5ad).
      const auto data = msa::read_h5ad(get(a, "x", ""));
      const auto mv = msa::scanpy::mean_var(data.X, stripes, get(a, "squares", "single") == "single");
      const auto sc = msa::scanpy::scale_parameters(data.X, stripes);
      write_array(out / "mean.f64", mv.mean);
      write_array(out / "var.f64", mv.var);
      write_array(out / "scale_std.f64", sc.std);
    } else if (mode == "argsort") {
      const std::vector<double> v = read_array<double>(get(a, "in", ""));
      write_array(out / "argsort.i64", msa::scanpy::numpy_argsort(v));
    } else if (mode == "chain") {
      const auto data = msa::read_h5ad(get(a, "counts", ""));
      const msa::CsrMatrix& counts = data.counts();
      const int64_t n = counts.n_rows, g = counts.n_cols;
      record["n_cells"] = n;
      record["n_genes"] = g;
      const bool squares_single = get(a, "squares", "single") == "single";
      const std::string upto = get(a, "upto", "all");

      msa::scanpy::HvgSeuratV3Options v3o;
      v3o.stripes = stripes;
      v3o.squares_single = squares_single;
      v3o.n_top_genes = std::stoll(get(a, "ntop", "2000"));
      const auto v3 = msa::scanpy::highly_variable_genes_seurat_v3(counts, v3o);
      write_array(out / "hvg_v3_means.f64", v3.means);
      write_array(out / "hvg_v3_variances.f64", v3.variances);
      write_array(out / "hvg_v3_variances_norm.f64", v3.variances_norm);
      write_array(out / "hvg_v3_rank.f64", v3.rank);
      write_array(out / "hvg_v3_highly_variable.u8", v3.highly_variable);

      auto norm = msa::scanpy::normalize_total(counts, std::stod(get(a, "target", "0")));
      record["target"] = static_cast<double>(norm.target);
      write_array(out / "norm_data.f32", norm.x.data);
      write_array(out / "norm_factor.f32", norm.factor);
      msa::scanpy::log1p_inplace(norm.x);
      const msa::CsrMatrix& lognorm = norm.x;
      write_array(out / "log_data.f32", lognorm.data);
      if (get(a, "suite", "no") == "yes") {
        // The suite's own routines on the same counts, to measure how far its existing options are
        // from scanpy's rules: the shifted logarithm (--rna-norm shifted-log, target 10,000) and
        // the two "vst" selections (--rna-hvg vst with --rna-hvg-fit direct and interpolated).
        write_array(out / "suite_shifted_log_10k.f32", msa::shifted_log(counts, 1e4).data);
        const int64_t ntop = std::stoll(get(a, "ntop", "2000"));
        const auto direct = msa::hvg_vst(counts, ntop);
        const auto interpolated = msa::hvg_vst_seurat(counts, ntop);
        write_array(out / "suite_vst_direct_rank.i64", direct.rank);
        write_array(out / "suite_vst_interpolated_rank.i64", interpolated.rank);
        write_array(out / "suite_vst_interpolated_standardized.f64", interpolated.variance_standardized);
      }

      msa::scanpy::HvgSeuratOptions ho;
      ho.stripes = stripes;
      const auto hvg_default = msa::scanpy::highly_variable_genes_seurat(lognorm, ho);
      ho.n_top_genes = std::stoll(get(a, "ntop", "2000"));
      const auto hvg_top = msa::scanpy::highly_variable_genes_seurat(lognorm, ho);
      for (const auto* h : {&hvg_default, &hvg_top}) {
        const std::string tag = h == &hvg_default ? "hvg_default" : "hvg_top";
        write_array(out / (tag + "_means.f64"), h->means);
        write_array(out / (tag + "_dispersions.f64"), h->dispersions);
        write_array(out / (tag + "_dispersions_norm.f64"), h->dispersions_norm);
        write_array(out / (tag + "_highly_variable.u8"), h->highly_variable);
      }
      record["hvg_default_n"] = hvg_default.n_selected;
      record["hvg_top_n"] = hvg_top.n_selected;
      if (upto != "hvg") {
        const std::string which = get(a, "hvg", "default");
        const std::vector<int64_t> genes =
            selected(which == "default" ? hvg_default.highly_variable
                                        : which == "top" ? hvg_top.highly_variable : v3.highly_variable);
        const bool with_scale = get(a, "scale", "yes") == "yes";
        msa::DenseMatrix x;
        if (with_scale) {
          const auto scale = msa::scanpy::scale_parameters(lognorm, stripes);
          write_array(out / "scale_mean.f64", scale.mean);
          write_array(out / "scale_std.f64", scale.std);
          x = msa::scanpy::scaled_columns(lognorm, scale, genes);
          write_array(out / "scaled_hvg.f64", x.values);
        } else {
          x = msa::scanpy::dense_columns(lognorm, genes);
        }
        if (upto != "scale") {
          const int comps = std::stoi(get(a, "comps", "50"));
          const auto p = msa::scanpy::pca(x, comps, true, threads);
          x = msa::DenseMatrix();
          write_array(out / "pca.f64", p.embedding.values);
          write_array(out / "pca_components.f64", p.components.values);
          write_array(out / "pca_variance.f64", p.variance);
          write_array(out / "pca_variance_ratio.f64", p.variance_ratio);
          if (upto != "pca") {
            std::vector<float> emb(p.embedding.values.size());
            for (size_t i = 0; i < emb.size(); ++i) emb[i] = static_cast<float>(p.embedding.values[i]);
            // As scanpy's neighbors(): exact below 8,192 cells, pynndescent with the seed from there.
            const int k = std::stoi(get(a, "neighbors", "15"));
            msa::scanpy::Neighbors nb;
            if (n < msa::scanpy::kApproximateFrom) {
              nb = msa::scanpy::neighbors_exact(emb, n, comps, k, threads);
            } else {
              msa::PynndescentOptions po = msa::pynndescent_scanpy_defaults(n);
              po.seed = static_cast<uint32_t>(std::stoull(get(a, "seed", "0")));
              nb = msa::pynndescent_neighbors(emb, n, comps, k, po);
            }
            record["neighbor_method"] = nb.method;
            write_neighbors(out, "nn", nb);
            write_csr(out, "conn", msa::scanpy::connectivities(nb));
            record["neighbors"] = nb.k;
          }
        }
      }
    } else if (mode == "neighbors") {
      const int64_t n = std::stoll(get(a, "n", "0"));
      const int d = std::stoi(get(a, "d", "50"));
      const std::vector<float> emb = read_array<float>(get(a, "emb", ""), n * d);
      const int k = std::stoi(get(a, "neighbors", "15"));
      const std::string search = get(a, "search", "exact");
      msa::scanpy::Neighbors nb;
      if (search == "exact") {
        nb = msa::scanpy::neighbors_exact(emb, n, d, k, threads);
      } else {
        msa::PynndescentOptions po = msa::pynndescent_scanpy_defaults(n);
        po.seed = static_cast<uint32_t>(std::stoull(get(a, "seed", "0")));
        if (a.count("trees")) po.n_trees = std::stoi(a["trees"]);
        if (a.count("iters")) po.n_iters = std::stoi(a["iters"]);
        if (a.count("descent_threads")) po.descent_threads = std::stoi(a["descent_threads"]);
        msa::PynndescentTrace trace;
        nb = msa::pynndescent_neighbors(emb, n, d, k, po, a.count("trace") ? &trace : nullptr);
        if (a.count("trace")) {
          write_array(out / "trace_leaf_array.i32", trace.leaf_array);
          write_array(out / "trace_init_idx.i32", trace.init_index);
          write_array(out / "trace_init_dist.f32", trace.init_dist);
          record["leaf_rows"] = trace.leaf_rows;
          record["leaf_cols"] = trace.leaf_cols;
          record["iterations"] = trace.iterations;
          record["random_fills"] = trace.random_fills;
        }
        record["n_trees"] = po.n_trees;
        record["n_iters"] = po.n_iters;
      }
      record["method"] = nb.method;
      write_neighbors(out, "nn", nb);
      write_csr(out, "conn", msa::scanpy::connectivities(nb));
      // The suite's own graph on the same lists (--graph fuzzy): the lists without the cell itself.
      msa::KnnResult own;
      own.n = n;
      own.k = nb.k - 1;
      own.index.resize(n * own.k);
      own.dist.resize(n * own.k);
      bool complete = true;  // lists with missing items (-1) are not given to the suite's graph
      for (int64_t i = 0; i < n; ++i) {
        int kept = 0;
        for (int j = 0; j < nb.k && kept < own.k; ++j) {
          if (nb.index[i * nb.k + j] == i) continue;  // the cell itself, wherever it stands
          if (nb.index[i * nb.k + j] < 0) complete = false;
          own.index[i * own.k + kept] = nb.index[i * nb.k + j];
          own.dist[i * own.k + kept] = static_cast<float>(nb.dist[i * nb.k + j]);
          ++kept;
        }
        if (kept < own.k) complete = false;
      }
      if (complete) write_csr(out, "suite_fuzzy", msa::fuzzy_graph(own, threads));
      if (complete && get(a, "suite", "no") == "yes") {
        // The suite's exact search (--knn-method exact) for the same number of other cells.
        msa::DenseMatrix dense(n, d);
        for (size_t e = 0; e < emb.size(); ++e) dense.values[e] = static_cast<double>(emb[e]);
        const msa::KnnResult exact = msa::knn(dense, nb.k - 1, msa::KnnMethod::Exact, threads);
        write_array(out / "suite_knn_idx.i32", exact.index);
        write_array(out / "suite_knn_dist.f32", exact.dist);
      }
    } else if (mode == "graph") {
      msa::scanpy::Neighbors nb;
      nb.n = std::stoll(get(a, "n", "0"));
      nb.k = std::stoi(get(a, "k", "15"));
      nb.index = read_array<int32_t>(get(a, "idx", ""), nb.n * nb.k);
      nb.dist = read_array<double>(get(a, "dist", ""), nb.n * nb.k);
      write_csr(out, "conn", msa::scanpy::connectivities(nb));
    } else if (mode == "markers") {
      const auto data = msa::read_h5ad(get(a, "counts", ""));
      auto norm = msa::scanpy::normalize_total(data.counts(), std::stod(get(a, "target", "0")));
      msa::scanpy::log1p_inplace(norm.x);
      const std::vector<int32_t> labels = read_array<int32_t>(get(a, "labels", ""), norm.x.n_rows);
      msa::scanpy::RankGenesOptions ro;
      ro.method = get(a, "method", "t-test");
      ro.stripes = stripes;
      const int groups = std::stoi(get(a, "groups", "0"));
      const auto r = msa::scanpy::rank_genes_groups(norm.x, labels, groups, ro);
      std::vector<int32_t> gene;
      std::vector<float> score, lfc;
      std::vector<double> pval, padj;
      for (const auto& grp : r.groups) {
        gene.insert(gene.end(), grp.gene.begin(), grp.gene.end());
        score.insert(score.end(), grp.score.begin(), grp.score.end());
        lfc.insert(lfc.end(), grp.logfoldchange.begin(), grp.logfoldchange.end());
        pval.insert(pval.end(), grp.pval.begin(), grp.pval.end());
        padj.insert(padj.end(), grp.pval_adj.begin(), grp.pval_adj.end());
      }
      write_array(out / "markers_gene.i32", gene);
      write_array(out / "markers_scores.f32", score);
      write_array(out / "markers_logfoldchanges.f32", lfc);
      write_array(out / "markers_pvals.f64", pval);
      write_array(out / "markers_pvals_adj.f64", padj);
      if (get(a, "suite", "no") == "yes") {
        // The suite's own marker test (--markers wilcoxon) without tie correction, every gene kept.
        msa::MarkerOptions mo;
        mo.top = 0;
        mo.tie_correct = get(a, "suite_ties", "no") == "yes";
        mo.continuity_correct = false;
        mo.threads = threads;
        const auto own = msa::wilcoxon_markers(norm.x, labels, groups, mo);
        const int64_t g = norm.x.n_cols;
        std::vector<double> z(static_cast<size_t>(groups) * g, 0.0), fc(z.size(), 0.0), p(z.size(), 1.0), q(z.size(), 1.0);
        for (const auto& row : own.rows) {
          const size_t at = static_cast<size_t>(row.group) * g + row.feature;
          z[at] = row.z;
          fc[at] = row.logfc;
          p[at] = row.pval;
          q[at] = row.padj;
        }
        write_array(out / "suite_wilcoxon_z.f64", z);
        write_array(out / "suite_wilcoxon_logfc.f64", fc);
        write_array(out / "suite_wilcoxon_pval.f64", p);
        write_array(out / "suite_wilcoxon_padj.f64", q);
      }
    } else {
      throw std::runtime_error("unknown mode: " + mode);
    }
    std::ofstream(out / "record.json") << record.to_json() << '\n';
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "scanpy_compat_probe: " << e.what() << '\n';
    return 1;
  }
}
