#include "msa/build_info.hpp"

#include <H5public.h>
#include <htslib/hts.h>
#include <zlib.h>
#include <boost/version.hpp>

#include <cmath>

#include "msa/common.hpp"
#include "msa/embedded_data.hpp"
#include "msa/numerics.hpp"
#include "msa/rds.hpp"

#ifndef MSA_GIT_REVISION
#define MSA_GIT_REVISION "unknown"
#endif
#ifndef MSA_RAPIDMACS_REVISION
#define MSA_RAPIDMACS_REVISION "unknown"
#endif
#ifndef MSA_VERSION
#define MSA_VERSION "0.0.0"
#endif
#ifndef MSA_SOURCE_MODE
#define MSA_SOURCE_MODE "unknown"
#endif
#ifndef MSA_RAPIDMACS_LINKAGE
#define MSA_RAPIDMACS_LINKAGE "unknown"
#endif

namespace msa {

std::string library_version() { return MSA_VERSION; }

Value build_info() {
  Value v = Value::dict();
  v["library"] = "libmsanalysis";
  v["version"] = MSA_VERSION;
  v["source_revision"] = MSA_GIT_REVISION;
  v["compiler"] = std::string("gcc ") + __VERSION__;
  v["source_resolution"] = MSA_SOURCE_MODE;
#ifdef MSA_EMBEDDED_DATA
  // Reference data compiled into the executable (MSA_EMBED_DATA).
  v["data"]["location"] = "embedded";
  v["data"]["files"] = static_cast<int64_t>(embedded_files().size());
  v["data"]["sha256"] = embedded_data_digest();
#endif
#ifdef MSA_HOST_EXECUTABLE
  // The executable this library is linked into (the composed Multiomics build).
  v["host"]["executable"] = MSA_HOST_EXECUTABLE;
  v["host"]["version"] = MSA_HOST_VERSION;
  v["host"]["input_digest"] = MSA_HOST_INPUT_DIGEST;
#endif
  // Build this separately: Value dictionaries use a vector, so inserting a
  // sibling into v could invalidate a reference to its dependencies child.
  Value d = Value::dict();
  d["rapidmacs"] = std::string("revision ") + MSA_RAPIDMACS_REVISION;
  d["rapidmacs_linkage"] = MSA_RAPIDMACS_LINKAGE;
#ifdef MSA_WITH_XGBOOST
  d["xgboost"] = std::string("1.7.6 revision ") + MSA_XGBOOST_REVISION;
#else
  d["xgboost"] = "disabled at build time";
#endif
#ifdef MSA_WITH_RAPIDGLM
  d["rapidglm"] = std::string("revision ") + MSA_RAPIDGLM_REVISION;
  d["rapidglm_contract"] = "20261122 revision 2, RapidGLM " MSA_RAPIDGLM_TAG;
#else
  d["rapidglm"] = "disabled at build time";
#endif
  unsigned maj = 0, min = 0, rel = 0;
  H5get_libversion(&maj, &min, &rel);
  d["hdf5"] = std::to_string(maj) + "." + std::to_string(min) + "." + std::to_string(rel);
  d["zlib"] = zlibVersion();
  d["boost"] = BOOST_LIB_VERSION;
  d["htslib"] = hts_version();
  d["rds_input"] = rds_compression_support();
  d["suite_numerics"] = "OpenBLAS dense kernels; ordered sparse traversal; restarted Golub-Kahan; pinned LAPACK";
  v["dependencies"] = std::move(d);
  // Compatibility algorithms retain their provenance after their libraries
  // have been replaced by suite source. Keep those references distinct from
  // the libraries used by this build.
  Value origins = Value::dict();
#ifdef MSA_WITH_RAPIDGLM
  origins["normalisr"] = "RNA DE implementation based on Normalisr 1.0.0, licenses/Normalisr-BSD-3-Clause.txt";
#endif
  origins["gve_leiden"] = "suite implementation; reference f741a40; licenses/removed-gve-leiden-f741a40/";
  origins["umappp"] = "suite implementation; reference v3.3.2; licenses/removed-umappp-3.3.2/";
  origins["knncolle"] = "retired v3.1.2 interface; licenses/removed-knncolle-3.1.2/";
  origins["knncolle_hnsw"] = "retired v0.3.2 interface; licenses/removed-knncolle-hnsw-0.3.2/";
  origins["hnswlib"] = "suite implementation; reference v0.9.0; licenses/removed-hnswlib-0.9.0/";
  origins["annoy"] = "suite implementation; reference v1.17.3; licenses/removed-annoy-1.17.3/";
  origins["kmeans"] = "suite implementation; reference v4.0.7; licenses/removed-kmeans-4.0.7/";
  v["implementation_origins"] = std::move(origins);
  v["numerical_backend"] = numerics::backend_record(num_threads());
  return v;
}

MuData make_synthetic_mudata(int64_t n_cells, int64_t n_genes, int64_t n_peaks, uint64_t seed) {
  Rng rng(seed);
  std::vector<std::string> cells(n_cells);
  for (int64_t i = 0; i < n_cells; ++i) cells[i] = "CELL" + std::to_string(i) + "-1";
  std::vector<int32_t> group(n_cells);
  for (int64_t i = 0; i < n_cells; ++i) group[i] = static_cast<int32_t>(i % 3);

  auto make_counts = [&](int64_t n_feat, double density) {
    std::vector<Triplet> t;
    for (int64_t i = 0; i < n_cells; ++i) {
      for (int64_t j = 0; j < n_feat; ++j) {
        const double p = density * (1.0 + (j % 3 == group[i] ? 2.0 : 0.0));
        if (rng.uniform() < p) t.push_back({i, static_cast<int32_t>(j), static_cast<float>(1 + rng.below(5))});
      }
    }
    return csr_from_triplets(n_cells, n_feat, std::move(t));
  };

  MuData m;
  AnnData rna;
  rna.obs.index = cells;
  for (int64_t j = 0; j < n_genes; ++j) rna.var.index.push_back("GENE" + std::to_string(j));
  std::vector<std::string> ids;
  for (int64_t j = 0; j < n_genes; ++j) ids.push_back("ENSG" + std::to_string(100000 + j));
  rna.var.add_str("gene_ids", ids);
  rna.var.add_str("feature_types", std::vector<std::string>(n_genes, "Gene Expression"));
  rna.layers.emplace_back("counts", make_counts(n_genes, 0.1));
  rna.has_x = true;
  rna.X = rna.layers[0].second;
  for (auto& x : rna.X.data) x = static_cast<float>(std::log1p(x));
  std::vector<double> total(n_cells);
  std::vector<int64_t> ngenes(n_cells);
  std::vector<bool> keep(n_cells);
  for (int64_t i = 0; i < n_cells; ++i) {
    total[i] = 0;
    for (int64_t k = rna.layers[0].second.indptr[i]; k < rna.layers[0].second.indptr[i + 1]; ++k)
      total[i] += rna.layers[0].second.data[k];
    ngenes[i] = rna.layers[0].second.indptr[i + 1] - rna.layers[0].second.indptr[i];
    keep[i] = i % 5 != 0;
  }
  rna.obs.add_f64("total_counts", total);
  rna.obs.add_i64("n_genes", ngenes);
  rna.obs.add_bool("pass_qc", keep);
  std::vector<std::string> labels(n_cells);
  for (int64_t i = 0; i < n_cells; ++i) labels[i] = "type_" + std::to_string(group[i]);
  rna.obs.add_categorical("cell_type", labels);
  DenseMatrix pca(n_cells, 5);
  for (auto& x : pca.values) x = rng.normal();
  rna.obsm.emplace_back("X_pca", pca);
  DenseMatrix load(n_genes, 5);
  for (auto& x : load.values) x = rng.normal();
  rna.varm.emplace_back("PCs", load);
  std::vector<Triplet> conn;
  for (int64_t i = 0; i + 1 < n_cells; ++i) {
    conn.push_back({i, static_cast<int32_t>(i + 1), 0.5f});
    conn.push_back({i + 1, static_cast<int32_t>(i), 0.5f});
  }
  rna.obsp.emplace_back("connectivities", csr_from_triplets(n_cells, n_cells, conn));
  rna.uns["analysis"]["rna_norm"]["method"] = "shifted-log";
  rna.uns["analysis"]["rna_norm"]["target_sum"] = 10000.0;
  rna.uns["analysis"]["seed"] = int64_t(0);

  AnnData atac;
  atac.obs.index = cells;
  std::vector<std::string> chrom, names;
  std::vector<int64_t> start, end;
  for (int64_t j = 0; j < n_peaks; ++j) {
    chrom.push_back(j < n_peaks / 2 ? "chr1" : "chr2");
    start.push_back(10000 + 1000 * j);
    end.push_back(10000 + 1000 * j + 501);
    names.push_back(chrom.back() + ":" + std::to_string(start.back()) + "-" + std::to_string(end.back()));
  }
  atac.var.index = names;
  atac.var.add_str("chrom", chrom);
  atac.var.add_i64("chromStart", start);
  atac.var.add_i64("chromEnd", end);
  atac.layers.emplace_back("counts", make_counts(n_peaks, 0.05));
  atac.has_x = true;
  atac.X = atac.layers[0].second;
  std::vector<double> tsse(n_cells);
  for (auto& x : tsse) x = 5 + 10 * rng.uniform();
  atac.obs.add_f64("tsse", tsse);
  atac.uns["analysis"]["atac_norm"]["method"] = "tfidf-log";

  m.mods.emplace_back("rna", rna);
  m.mods.emplace_back("atac", atac);
  m.obs.index = cells;
  m.obs.add_categorical_codes("leiden", group);
  DenseMatrix umap(n_cells, 2);
  for (auto& x : umap.values) x = rng.normal();
  m.obsm.emplace_back("X_umap", umap);
  m.uns["analysis"]["build"] = build_info();
  return m;
}

}  // namespace msa
