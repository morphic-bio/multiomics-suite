"""Check run --rna-compat scanpy, --cluster-compat scanpy and --marker-compat scanpy and the single
options behind them (--rna-target-sum median, --rna-norm-arith, --rna-gene-min-cells, --rna-hvg
seurat|seurat-v3, --rna-pca-scale, --rna-pca-solver, --rna-embedding-precision, --knn-method scanpy,
--graph-fuzzy-arith, --markers t-test, --marker-tie-correct, --marker-fold-change scanpy,
--marker-order).

The reference files in scanpy_compat/ are those of test_scanpy_compat.py: what scanpy 1.11.5
returns for the constructed counts of scanpy_compat_inputs.py (250 cells, 300 genes, four groups)
with every function at its defaults, except n_comps=10 (and n_top_genes=60 where a number of genes
is given). validation/scanpy_compat/make_reference.py wrote them. Here the same values are read
from the output of the run stage.

Bit for bit (SHA-256 of the arrays in digests.tsv): the log-normalized matrix, the variable-gene
statistics and selection of both flavours, scale's mean and deviation, the marker rows, scores and
fold changes of both tests. To rounding: the embedding, P values. The neighbour lists follow the
run's own embedding, which differs from scanpy's in the last place of a few values, so nearly
every list is scanpy's.
"""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parent))
import scanpy_compat_inputs as inputs  # noqa: E402

exe, out = sys.argv[1], Path(sys.argv[2])
ref = Path(__file__).resolve().parent / "scanpy_compat"
out.mkdir(parents=True, exist_ok=False)
digests = dict(line.split("\t") for line in (ref / "digests.tsv").read_text().splitlines())
N, G, K = inputs.N_CELLS, inputs.N_GENES, inputs.N_NEIGHBORS

counts, group = inputs.counts()
cells = [f"cell{i}" for i in range(N)]
genes = [f"gene{j}" for j in range(G)]
ad.AnnData(counts, obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=genes)).write_h5ad(out / "counts.h5ad")
(out / "groups.tsv").write_text("".join(f"{c}\t{g}\n" for c, g in zip(cells, group)))
base = [exe, "run", "--input-h5ad", out / "counts.h5ad", "--cell-filter", "none", "--doublets", "none", "--umap", "no",
        "--threads", "2", "--marker-groups", f"file:{out / 'groups.tsv'}"]
values = ["--rna-compat", "scanpy", "--cluster-compat", "scanpy", "--marker-compat", "scanpy"]
# the constructed matrix is not filtered, and its 300 genes need fewer than 50 components
small = ["--rna-gene-min-cells", "0", "--rna-n-pcs", inputs.N_COMPS]


def digest(array):
    return hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


def same(key, array):
    assert digest(array) == digests[key], f"{key}: the run stage's values are not the package's"


def csr(g):
    m = sparse.csr_matrix((g["data"][()], g["indices"][()], g["indptr"][()]), shape=tuple(g.attrs["shape"]))
    m.sort_indices()
    return m


def run(name, extra, ok=True):
    p = subprocess.run([str(a) for a in base + extra + ["--out-dir", out / name]], capture_output=True, text=True)
    assert (p.returncode == 0) == ok, (name, p.stderr[-2000:])
    if not ok:
        return p.stderr
    record = json.loads((out / name / "run_record.json").read_text())
    r = {"record": record, "resolved": record["params"]["resolved"], "results": record["results"]}
    with h5py.File(out / name / "analysis.h5mu", "r") as f:
        m = f["mod/rna"]
        r["genes"] = [g.decode() for g in m["var"][m["var"].attrs["_index"]][()]]
        r["x"] = csr(m["X"])
        r["var"] = {k: m["var"][k][()] for k in m["var"] if isinstance(m["var"][k], h5py.Dataset) and k != m["var"].attrs["_index"]}
        if "obsm" in m and "X_pca" in m["obsm"]:
            r["pca"] = m["obsm/X_pca"][()]
        if "obsp" in m and "connectivities" in m["obsp"]:
            r["connectivities"] = csr(m["obsp/connectivities"])
            r["distances"] = csr(m["obsp/distances"])
    table = out / name / "tables" / "markers_rna.tsv"
    if table.is_file():
        r["markers"] = pd.read_csv(table, sep="\t", dtype={"group": str}, float_precision="round_trip")
    return r


def neighbour_sets(dist):
    assert np.all(np.diff(dist.indptr) == K - 1), "every cell has n_neighbors - 1 other cells"
    return [frozenset(dist.indices[dist.indptr[i]:dist.indptr[i + 1]].tolist()) for i in range(dist.shape[0])]


def check_markers(table, method):
    tag = method.replace("-", "")
    want = pd.read_csv(ref / "markers.tsv", sep="\t", float_precision="round_trip")
    want = want[want["method"] == method]
    assert list(table["group"]) == [str(g) for g in want["group"]], "groups in order"
    got_gene = np.array([int(f[4:]) for f in table["feature"]], dtype=np.int32)
    same(f"markers_{tag}_gene", got_gene)
    same(f"markers_{tag}_scores", table["z"].to_numpy(np.float64).astype(np.float32))
    same(f"markers_{tag}_logfoldchanges", table["logfc"].to_numpy(np.float64).astype(np.float32))
    for col_mine, col in (("pval", "pval"), ("padj", "pval_adj")):
        a, b = table[col_mine].to_numpy(np.float64), np.array([float(v) for v in want[col]])
        assert np.allclose(a, b, rtol=1e-10, atol=1e-300), (method, col, np.max(np.abs(a - b)))
    assert np.array_equal(table["rank"].to_numpy(), np.tile(np.arange(1, G + 1), inputs.N_GROUPS))
    assert np.all((table["pct_in"] >= 0) & (table["pct_in"] <= 1) & (table["pct_out"] >= 0) & (table["pct_out"] <= 1))


reference_genes = pd.read_csv(ref / "genes.tsv", sep="\t", float_precision="round_trip")
pca_ref = pd.read_csv(ref / "pca.tsv", sep="\t", float_precision="round_trip")
emb0 = np.stack([np.array([float(v) for v in pca_ref[f"seed0_pc{k + 1}"]]) for k in range(inputs.N_COMPS)], axis=1)
emb3 = np.stack([np.array([float(v) for v in pca_ref[f"seed3_pc{k + 1}"]]) for k in range(inputs.N_COMPS)], axis=1)


def embedding_table(name, seed):
    table = pd.read_csv(ref / name, sep="\t", float_precision="round_trip")
    return np.stack([np.array([float(v) for v in table[f"seed{seed}_pc{k + 1}"]]) for k in range(inputs.N_COMPS)], axis=1)


def reference_lists(name):
    """Each cell's 14 other cells as scanpy stores them, nearest first, and as sets."""
    order = np.loadtxt(ref / name, dtype=np.int64, delimiter="\t")
    return order, [frozenset(row.tolist()) for row in order]


scanpy_order, scanpy_lists = reference_lists("neighbors.tsv")

# ---- Defaults: none of the new entries in the record, the tables as before -------------------------
default = run("default", [])
new_keys = ("rna_norm_arith", "rna_gene_min_cells", "rna_sum_stripes", "rna_pca_scale", "rna_pca_solver",
            "rna_embedding_precision", "graph_fuzzy_arith", "knn_method_rule", "pynndescent_trees", "marker_tie_correct",
            "marker_order", "rna_compat", "cluster_compat", "marker_compat")
for key in new_keys:
    assert key not in default["resolved"], key
assert default["resolved"]["rna_target_sum"] == 10000 and default["resolved"]["knn_method"] == "auto"
for key in ("normalize_target", "gene_filter"):
    assert key not in default["results"]["rna"], key
assert "scanpy_search" not in default["results"]["rna"]["neighbors"] and "graph_arithmetic" not in default["results"]["rna"]["neighbors"]
assert digest(default["x"].data.astype(np.float32)) != digests["log_data"]          # the suite's own target and arithmetic
assert list(default["markers"].columns) == ["group", "feature", "rank", "z", "logfc", "pct_in", "pct_out", "mean_in", "mean_out", "pval", "padj"]

# ---- The three values: scanpy's chain at its defaults -----------------------------------------------
compat = run("compat", values + small + ["--seed", "0"])
res = compat["resolved"]
assert res["rna_compat"] == "scanpy" and res["cluster_compat"] == "scanpy" and res["marker_compat"] == "scanpy"
assert res["rna_target_sum"] == "median" and res["rna_norm_arith"] == "scanpy" and res["rna_hvg"] == "seurat" and res["rna_n_hvg"] == 0
assert res["rna_pca_solver"] == "exact" and res["rna_pca_scale"] is False and res["rna_pca_clip"] == 0 and res["rna_embedding_precision"] == "single"
assert res["knn_method"] == "scanpy" and res["knn_k"] == 14 and res["graph"] == "fuzzy" and res["graph_fuzzy_arith"] == "umap-learn"
assert res["markers"] == "t-test" and res["marker_tie_correct"] is False and res["marker_fold_change"] == "scanpy"
assert res["marker_order"] == "numpy" and res["marker_top"] == 0
assert "scanpy 1.11.5" in res["rna_compat_reference"] and "scanpy 1.11.5" in res["cluster_compat_reference"]
assert "rank_genes_groups" in res["marker_compat_reference"]
assert any("filter_genes" in s for s in res["rna_compat_not_reproduced"])          # the filter was switched off here
assert res["leiden_engine"] == "leidenalg" and "leidenalg 0.12.0" in res["cluster_compat_reference"]   # leiden() at its defaults
assert not any(s.startswith("clustering:") for s in res["cluster_compat_not_reproduced"])
assert any("AVX-512" in s for s in res["cluster_compat_not_reproduced"])
assert compat["genes"] == genes
# normalize_total and log1p: bit for bit, the structure that of the counts
assert np.array_equal(compat["x"].indices, counts.indices) and np.array_equal(compat["x"].indptr, counts.indptr)
same("log_data", compat["x"].data.astype(np.float32))
# highly_variable_genes(flavor="seurat") by its cut-offs
for col in ("means", "dispersions", "dispersions_norm"):
    same(f"seurat_default_{col}", compat["var"][col].astype(np.float64))
same("seurat_default_highly_variable", compat["var"]["highly_variable"].astype(np.uint8))
assert int(compat["var"]["highly_variable"].sum()) == int(digests["n_hvg_default"]) == compat["results"]["rna"]["hvg"]["n_selected"]
# pca without scale (the tutorial's route): scanpy decomposes the sparse single-precision matrix in single precision
# and its embedding moves with the seed; the yardstick is scanpy's own embedding for another seed
assert "mean" not in compat["var"] and "std" not in compat["var"]
assert compat["results"]["rna"]["pca"]["method"].startswith("exact") and compat["results"]["rna"]["pca"]["scaled"] is False
assert compat["results"]["rna"]["pca"]["n_comps"] == inputs.N_COMPS and compat["pca"].dtype == np.float32
ns0, ns3 = embedding_table("pca_noscale.tsv", 0), embedding_table("pca_noscale.tsv", 3)
emb_ns = compat["pca"].astype(np.float64)
assert np.all((emb_ns * ns0).sum(axis=0) > 0), "pca without scale: a component has the other sign"
between_ns, mine_ns = np.abs(ns3 - ns0).max(), np.abs(emb_ns - ns0).max()
assert mine_ns <= max(4 * between_ns, 1e-5 * np.abs(ns0).max()), ("pca without scale", mine_ns, between_ns)
nb = compat["results"]["rna"]["neighbors"]
assert nb["k"] == K - 1 and nb["knn_method"].startswith("exact") and "umap-learn" in nb["graph_arithmetic"]
assert nb["scanpy_search"]["n_neighbors"] == K and nb["scanpy_search"]["search"].startswith("exact")
share_ns = np.mean([a == b for a, b in zip(neighbour_sets(compat["distances"]), reference_lists("neighbors_noscale.tsv")[1])])
assert share_ns > 0.97, ("neighbour lists without scale", share_ns)
conn = compat["connectivities"]
assert (conn != conn.T).nnz == 0 and conn.diagonal().sum() == 0
# clusters: leiden() as scanpy calls it (the labels are checked in test_scanpy_leiden_run.py)
assert compat["results"]["rna"]["clusters"]["n_clusters"] >= 2 and compat["results"]["rna"]["clusters"]["engine"] == "leidenalg"
# rank_genes_groups, t-test: rows, scores and fold changes bit for bit
check_markers(compat["markers"], "t-test")
assert compat["results"]["markers"]["rna"]["method"].startswith("Welch")

# ---- The tutorial's calls as explicit options beside the values ------------------------------------
top = run("top", values + small + ["--rna-n-hvg", inputs.N_TOP, "--markers", "wilcoxon"])
for col in ("means", "dispersions", "dispersions_norm"):
    same(f"seurat_top_{col}", top["var"][col].astype(np.float64))
same("seurat_top_highly_variable", top["var"]["highly_variable"].astype(np.uint8))
assert any("n_top_genes" in s or "--rna-n-hvg" in s for s in top["resolved"]["rna_compat_not_reproduced"])
check_markers(top["markers"], "wilcoxon")
assert any("wilcoxon" in s for s in top["resolved"]["marker_compat_not_reproduced"])

# ---- scale() at its defaults beside the values: the matrix is dense double precision and the results are scanpy's ----
scaled = run("scaled", values + small + ["--rna-pca-scale", "yes", "--seed", "0", "--markers", "none"])
assert any("--rna-pca-scale yes" in s for s in scaled["resolved"]["rna_compat_not_reproduced"])
same("log_data", scaled["x"].data.astype(np.float32))
same("scale_mean", scaled["var"]["mean"].astype(np.float64))
same("scale_std", scaled["var"]["std"].astype(np.float64))
# pca: to rounding; the yardstick is scanpy's own embedding for another seed
emb = scaled["pca"].astype(np.float64)
assert scaled["pca"].dtype == np.float32 and emb.shape == emb0.shape
assert np.all((emb * emb0).sum(axis=0) > 0), "pca: a component has the other sign"
between, mine = np.abs(emb3 - emb0).max(), np.abs(emb - emb0).max()
assert mine <= max(8 * between, 2e-5), ("pca", mine, between)
assert scaled["results"]["rna"]["pca"]["scaled"] is True and scaled["results"]["rna"]["pca"]["clip"] == 0
assert np.abs(emb - emb_ns).max() > 1e-3                                           # another decomposition than the value's
# neighbours and graph from the run's own embedding
lists = neighbour_sets(scaled["distances"])
share = np.mean([a == b for a, b in zip(lists, scanpy_lists)])
assert share > 0.97, ("neighbour lists", share)
graph_is_scanpys = False
if share == 1.0:
    # the distances in scanpy's list order; when every one is scanpy's, so is the graph, bit for bit
    d = scaled["distances"]
    in_order = np.array([[d[i, j] for j in row] for i, row in enumerate(scanpy_order)], dtype=np.float32)
    if digest(in_order) == digests["neighbors_distance"]:
        sconn = scaled["connectivities"]
        same("connectivities_indptr", sconn.indptr.astype(np.int64))
        same("connectivities_indices", sconn.indices.astype(np.int32))
        same("connectivities_data", sconn.data.astype(np.float32))
        graph_is_scanpys = True

# ---- scale(max_value = 3): values above 3 become 3 (and below -3, -3), the columns are centred again -----------------
run_reference = dict(line.split("\t") for line in (ref / "run_reference.tsv").read_text().splitlines())
assert float(run_reference["clip"]) == 3.0 and int(run_reference["clip_values_at_upper"]) > 0
clip = run("clip", values + small + ["--rna-pca-scale", "yes", "--rna-pca-clip", "3", "--seed", "0", "--markers", "none"])
assert clip["results"]["rna"]["pca"]["clip"] == 3 and "clipped at +/-3" in clip["results"]["rna"]["pca_input"]
c0, c3 = embedding_table("pca_clip.tsv", 0), embedding_table("pca_clip.tsv", 3)
emb_clip = clip["pca"].astype(np.float64)
assert np.all((emb_clip * c0).sum(axis=0) > 0), "pca after the clip: a component has the other sign"
between_clip, mine_clip = np.abs(c3 - c0).max(), np.abs(emb_clip - c0).max()
assert mine_clip <= max(8 * between_clip, 2e-5), ("pca after the clip", mine_clip, between_clip)
assert np.abs(emb_clip - emb).max() > 1e-3                                         # the clip changed the matrix
share_clip = np.mean([a == b for a, b in zip(neighbour_sets(clip["distances"]), reference_lists("neighbors_clip.tsv")[1])])
assert share_clip > 0.97, ("neighbour lists after the clip", share_clip)
same("scale_mean", clip["var"]["mean"].astype(np.float64))

# ---- flavor="seurat_v3" on the counts --------------------------------------------------------------
v3 = run("v3", values + small + ["--rna-hvg", "seurat-v3", "--rna-n-hvg", inputs.N_TOP, "--markers", "none"])
same("v3_means", v3["var"]["means"].astype(np.float64))
same("v3_variances", v3["var"]["variances"].astype(np.float64))
same("v3_highly_variable", v3["var"]["highly_variable"].astype(np.uint8))
want_rank = np.array([float(v) for v in reference_genes["v3_highly_variable_rank"]])
got_rank = v3["var"]["highly_variable_rank"].astype(np.float64)
assert np.array_equal(got_rank >= 0, ~np.isnan(want_rank)) and np.array_equal(got_rank[got_rank >= 0], want_rank[~np.isnan(want_rank)])
v3_default = run("v3_default", values + small + ["--rna-hvg", "seurat-v3", "--markers", "none", "--rna-reduction", "none"])
assert v3_default["resolved"]["rna_n_hvg"] == 2000                                  # the flavour's own number

# ---- The gene filter ---------------------------------------------------------------------------------
detected = np.asarray((counts > 0).sum(axis=0)).ravel()
filtered = run("filter", values + ["--rna-n-pcs", inputs.N_COMPS, "--markers", "none"])
assert filtered["resolved"]["rna_gene_min_cells"] == 3
assert filtered["genes"] == [gname for gname, d in zip(genes, detected) if d >= 3]
gf = filtered["results"]["rna"]["gene_filter"]
assert gf["n_genes_input"] == G and gf["n_genes_kept"] == int((detected >= 3).sum()) < G and gf["n_cells"] == N
assert not any("gene filter: the tutorial's call" in s for s in filtered["resolved"]["rna_compat_not_reproduced"])
ten = run("filter10", ["--rna-gene-min-cells", "10", "--markers", "none", "--cluster", "none", "--rna-n-pcs", inputs.N_COMPS])
assert ten["genes"] == [gname for gname, d in zip(genes, detected) if d >= 10]

# ---- Single options on this command's own chain -----------------------------------------------------
# the median target with this command's own arithmetic: scanpy's values to the last place of single precision
median = run("median", ["--rna-target-sum", "median", "--markers", "none", "--cluster", "none", "--rna-n-pcs", inputs.N_COMPS])
assert median["resolved"]["rna_target_sum"] == "median"
assert np.allclose(median["x"].data, compat["x"].data, rtol=3e-7, atol=0)
assert abs(median["results"]["rna"]["normalize_target"] - compat["results"]["rna"]["normalize_target"]) < 1e-9
arith = run("arith", ["--rna-norm-arith", "scanpy", "--markers", "none", "--cluster", "none", "--rna-n-pcs", inputs.N_COMPS])
assert np.allclose(arith["x"].data, default["x"].data, rtol=3e-7, atol=0) and arith["results"]["rna"]["normalize_target"] == 10000
# umap-learn's arithmetic on this command's own lists: the same edges, weights within single precision
own_graph = run("graph", ["--graph-fuzzy-arith", "umap-learn", "--markers", "none", "--rna-n-pcs", inputs.N_COMPS, "--knn-k", K - 1])
plain_graph = run("graph_plain", ["--markers", "none", "--rna-n-pcs", inputs.N_COMPS, "--knn-k", K - 1])
a, b = own_graph["connectivities"], plain_graph["connectivities"]
assert np.array_equal(a.indptr, b.indptr) and np.array_equal(a.indices, b.indices)
assert 0 < np.abs(a.data - b.data).max() < 1e-5
# scanpy's search on this command's own embedding, with this command's graph
search = run("search", ["--knn-method", "scanpy", "--knn-k", K - 1, "--markers", "none", "--rna-n-pcs", inputs.N_COMPS,
                         "--rna-embedding-precision", "single"])
assert neighbour_sets(search["distances"]) == neighbour_sets(run("search_exact", ["--knn-method", "exact", "--knn-k", K - 1,
                                                              "--markers", "none", "--rna-n-pcs", inputs.N_COMPS])["distances"])
assert search["results"]["rna"]["pca"]["embedding_precision"] == "single"
# single statistics in this command's table: the t-test with this command's fold change and order
ttest = run("ttest", ["--markers", "t-test", "--marker-top", "0", "--cluster", "none", "--rna-n-pcs", inputs.N_COMPS])
t, d = ttest["markers"], default["markers"]
assert len(t) == G * inputs.N_GROUPS and ttest["resolved"]["marker_order"] == "z"
for grp in map(str, range(inputs.N_GROUPS)):
    z = t.loc[t["group"] == grp, "z"].to_numpy()
    assert np.all(np.diff(z) <= 0), "rows by decreasing z"
merged = d.merge(t, on=["group", "feature"], suffixes=("_w", "_t"))
assert len(merged) == len(d) and np.allclose(merged["logfc_w"], merged["logfc_t"], rtol=1e-5, atol=1e-9)
assert np.allclose(merged["pct_in_w"], merged["pct_in_t"]) and not np.allclose(merged["z_w"], merged["z_t"])
fold = run("fold", ["--marker-fold-change", "scanpy", "--marker-top", "0", "--cluster", "none", "--rna-n-pcs", inputs.N_COMPS])
f2 = fold["markers"].merge(run("all", ["--marker-top", "0", "--cluster", "none", "--rna-n-pcs", inputs.N_COMPS])["markers"],
                           on=["group", "feature"], suffixes=("_s", "_w"))
assert np.allclose(f2["z_s"], f2["z_w"], rtol=1e-5) and np.allclose(f2["pval_s"], f2["pval_w"], rtol=1e-5, atol=1e-300)
assert not np.allclose(f2["logfc_s"], f2["logfc_w"], equal_nan=True)

# ---- Options that do not combine ---------------------------------------------------------------------
assert "--rna-pca-scale yes" in run("bad_clip", values + ["--rna-pca-clip", "10"], ok=False)   # the value does not scale
assert "--marker-order numpy" in run("bad_order", ["--marker-order", "numpy"], ok=False)
assert "row rules" in run("bad_rows", ["--markers", "t-test", "--marker-min-pct", "0.1"], ok=False)
assert "--knn-method scanpy" in run("bad_trees", ["--pynndescent-trees", "8"], ok=False)
assert "must be none, seurat5 or scanpy" in run("bad_value", ["--rna-compat", "scanpy2"], ok=False)

print("scanpy_run: all checks passed; without scale: pca run-to-scanpy", mine_ns, "scanpy between seeds", between_ns,
      "lists equal to scanpy's", share_ns, "; with scale: pca", mine, "between seeds", between, "lists", share,
      "graph bit for bit", graph_is_scanpys, "; with a clip: pca", mine_clip, "between seeds", between_clip, "lists", share_clip)
