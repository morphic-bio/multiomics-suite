"""One run stage with the scanpy values (clusters by --leiden-engine leidenalg or igraph, markers on the run's OWN
clusters) against one run of the Python reference chain, for the same seed.

Upstream of the clusters: the log-normalized matrix, the variable
genes, the embedding, the neighbour lists and distances, the graph. Then
  clusters   the run's labels against the chain's, cell by cell (numbers included), as partitions, and by ARI;
             the run's labels against scanpy's own call on the RUN's graph for the same seed (the engine in place);
             scanpy's call on the graph the chain exported against the chain's labels (a check of this script);
             with --call igraph2: the reference labels are scanpy's leiden(flavor="igraph", n_iterations=2) on the
             graph the chain exported (the chain itself ran the default call)
  markers    the run's table on its own clusters against the chain's rank_genes_groups table by its RNA clusters:
             rows, order, scores, fold changes, P values (only meaningful group by group where the cells of a group are
             the same; otherwise the groups are matched and the overlap of the leading genes is reported)
leidenalg and igraph are reached through scanpy's function only.
usage: compare_leiden_run.py SUITE_RUN_DIR REFERENCE_RUN_DIR SEED OUT.json [--call leidenalg|igraph2] [--no-scale]
"""
import hashlib
import json
import sys
import warnings
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score

warnings.simplefilter("ignore")
suite, ref, seed, out_path = Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]), Path(sys.argv[4])
call = sys.argv[sys.argv.index("--call") + 1] if "--call" in sys.argv else "leidenalg"
EXP = ref / "export"
res = {"suite_run": str(suite), "reference_run": str(ref), "seed": seed, "call": call,
       "versions": {m.__name__: m.__version__ for m in (sc, ad, np, __import__("leidenalg"), __import__("igraph"))}}
record = json.loads((ref / "reference" / "record.json").read_text())
run_record = json.loads((suite / "run_record.json").read_text())
res["suite_options"] = run_record["params"]["command_line_options"]
assert int(run_record["params"]["resolved"]["seed"]) == seed, "the run's seed is not the comparison's"
assert int(json.loads((ref / "config.json").read_text()).get("seed", seed)) == seed, "the reference run's seed is not the comparison's"


def sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        a = np.ascontiguousarray(a)
        h.update(str(a.dtype).encode())
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def csr_sha(m):
    m = sp.csr_matrix(m)
    m.sort_indices()
    return sha(m.indptr.astype(np.int64), m.indices.astype(np.int64), m.data.astype(np.float64))


def read_csr(g):
    return sp.csr_matrix((g["data"][()], g["indices"][()], g["indptr"][()]), shape=tuple(g.attrs["shape"]))


def frame_index(g):
    return [x.decode() if isinstance(x, bytes) else x for x in g[g.attrs["_index"]][()]]


def column(g, name):
    c = g[name]
    if isinstance(c, h5py.Group):
        cats = [x.decode() if isinstance(x, bytes) else x for x in c["categories"][()]]
        return np.array([cats[k] if k >= 0 else "" for k in c["codes"][()]])
    return c[()]


def compare(a, b):
    a, b = np.asarray(a), np.asarray(b)
    both_nan = np.isnan(a.astype(float)) & np.isnan(b.astype(float))
    differ = (a != b) & ~both_nan
    d = {"values": int(a.size), "values_that_differ": int(differ.sum())}
    if differ.any():
        delta = np.abs(a.astype(float) - b.astype(float))[differ]
        d["largest_absolute_difference"] = float(np.nanmax(delta))
        scale = np.maximum(np.abs(b.astype(float))[differ], 1e-300)
        d["largest_relative_difference"] = float(np.nanmax(delta / scale))
    d["identical"] = not differ.any()
    return d


with h5py.File(suite / "analysis.h5mu", "r") as f:
    m = f["mod/rna"]
    cells = frame_index(m["obs"])
    genes = frame_index(m["var"])
    x = read_csr(m["X"])
    var = {k: column(m["var"], k) for k in m["var"] if k != m["var"].attrs["_index"]}
    pca = m["obsm/X_pca"][()]
    conn = read_csr(m["obsp/connectivities"])
    dist = read_csr(m["obsp/distances"])
    obs = {k: column(m["obs"], k) for k in m["obs"] if k != m["obs"].attrs["_index"]}
res["cells"] = len(cells)
res["genes"] = len(genes)
ref_cells = (EXP / "01_doublets_qc/cells_kept.txt").read_text().split()
ref_genes = (EXP / "02_rna/genes_after_filter.txt").read_text().split()
res["same_cells_in_order"] = cells == ref_cells
res["same_genes_in_order"] = genes == ref_genes
assert res["same_cells_in_order"] and res["same_genes_in_order"], "the run is not on the reference's kept cells and genes"
n = len(cells)

# ---- normalization, variable genes ---------------------------------------------------------------------------------
res["normalization"] = {"identical": csr_sha(x) == record.get("rna_normalized_sha256"), "stored_values": int(x.nnz)}
ref_hvg = (EXP / "02_rna/hvg_ordered.txt").read_text().split()
suite_hvg = [g for g, k in zip(genes, np.asarray(var["highly_variable"]).astype(bool)) if k]
res["variable_genes"] = {"suite_selected": len(suite_hvg), "reference_selected": len(ref_hvg), "identical": suite_hvg == ref_hvg}

# ---- embedding -----------------------------------------------------------------------------------------------------
emb = pd.read_csv(EXP / "02_rna/pca_embedding.tsv", sep="\t", float_precision="round_trip")
assert list(emb["barcode"]) == cells
ref_pca = emb.drop(columns="barcode").to_numpy(np.float64).astype(np.float32)
pe = {"suite_shape": list(pca.shape), "reference_shape": list(ref_pca.shape)}
if pca.shape == ref_pca.shape:
    signs = np.sign((pca.astype(np.float64) * ref_pca.astype(np.float64)).sum(axis=0))
    pe["components_with_the_same_sign"] = int((signs > 0).sum())
    pe.update(compare(pca.astype(np.float32), ref_pca))
    pe["largest_coordinate"] = float(np.abs(ref_pca).max())
res["embedding"] = pe

# ---- neighbour lists, distances --------------------------------------------------------------------------------------
ref_idx = np.loadtxt(EXP / "02_rna/rna_nn_lists_ordered.tsv", dtype=np.int64, delimiter="\t")
ref_dist = pd.read_csv(EXP / "02_rna/rna_nn_lists_ordered_dist.tsv", sep="\t", header=None, float_precision="round_trip").to_numpy(np.float64).astype(np.float32)
counts = np.diff(dist.indptr)
nn = {"suite_items_per_cell": [int(counts.min()), int(counts.max())], "reference_items_per_cell": int(ref_idx.shape[1])}
if counts.min() == counts.max() == ref_idx.shape[1]:
    k = int(counts.max())
    si = np.empty((n, k), dtype=np.int64)
    sd = np.empty((n, k), dtype=np.float32)
    for i in range(n):
        cols = dist.indices[dist.indptr[i]:dist.indptr[i + 1]]
        vals = dist.data[dist.indptr[i]:dist.indptr[i + 1]].astype(np.float32)
        o = np.lexsort((cols, vals))   # the chain's export order: by distance, then by cell index
        si[i], sd[i] = cols[o], vals[o]
    same_list = (si == ref_idx).all(axis=1)
    same_set = np.array([set(a) == set(b) for a, b in zip(si, ref_idx)])
    nn["cells"] = n
    nn["cells_with_the_same_list_in_order"] = int(same_list.sum())
    nn["cells_with_the_same_set"] = int(same_set.sum())
    nn["neighbours_not_shared"] = int(sum(len(set(a) - set(b)) for a, b in zip(si, ref_idx)))
    # the cells whose 14 neighbours are not the chain's: the cell, the neighbour only here, the neighbour only there,
    # and the two distances that changed places (the chain's distance of its 14th and of the first cell left out is
    # not exported; the suite's distances to both are given where it lists them)
    nn["cells_with_another_set"] = [
        {"cell": int(i), "only_in_suite": sorted(int(v) for v in set(si[i]) - set(ref_idx[i])),
         "only_in_reference": sorted(int(v) for v in set(ref_idx[i]) - set(si[i])),
         "suite_last_distance": float(sd[i, -1]), "reference_last_distance": float(ref_dist[i, -1])}
        for i in np.flatnonzero(~same_set)[:20]]
    # where only the order differs: the size of the gap between the two distances that changed places
    swapped = np.flatnonzero(~same_list & same_set)
    nn["cells_with_the_same_set_in_another_order"] = int(len(swapped))
    if len(swapped):
        gaps = []
        for i in swapped:
            j = int(np.flatnonzero(si[i] != ref_idx[i])[0])
            gaps.append(abs(float(ref_dist[i, j + 1]) - float(ref_dist[i, j])))
        nn["reference_gap_between_the_swapped_distances_max"] = float(max(gaps))
    nn["distances"] = compare(sd, ref_dist)
    nn["identical"] = bool(same_list.all() and nn["distances"]["identical"])
res["neighbours"] = nn

# ---- graph -----------------------------------------------------------------------------------------------------------
g = pd.read_csv(EXP / "02_rna/rna_connectivities_graph.tsv", sep="\t", float_precision="round_trip")
ref_graph = sp.csr_matrix((g["weight"].to_numpy(np.float64).astype(np.float32), (g["i"].to_numpy(), g["j"].to_numpy())), shape=(n, n))
ref_graph.sort_indices()
sg = sp.csr_matrix(conn, dtype=np.float32)
sg.sort_indices()
sg.eliminate_zeros()
gr = {"suite_entries": int(sg.nnz), "reference_entries": int(ref_graph.nnz)}
same_structure = sg.nnz == ref_graph.nnz and np.array_equal(sg.indptr, ref_graph.indptr) and np.array_equal(sg.indices, ref_graph.indices)
gr["same_entries"] = bool(same_structure)
if same_structure:
    gr["weights"] = compare(sg.data, ref_graph.data)
    gr["identical"] = gr["weights"]["identical"]
else:
    a = set(zip(*sg.nonzero()))
    b = set(zip(*ref_graph.nonzero()))
    gr["entries_in_common"] = len(a & b)
    gr["entries_only_in_suite"] = len(a - b)
    gr["entries_only_in_reference"] = len(b - a)
    gr["pairs_only_in_suite"] = [[int(i), int(j), float(sg[i, j])] for i, j in sorted(a - b) if i < j][:20]
    gr["pairs_only_in_reference"] = [[int(i), int(j), float(ref_graph[i, j])] for i, j in sorted(b - a) if i < j][:20]
    both = sorted(a & b)
    wa = np.array([sg[i, j] for i, j in both], dtype=np.float32)
    wb = np.array([ref_graph[i, j] for i, j in both], dtype=np.float32)
    gr["weights_of_common_entries"] = compare(wa, wb)
    gr["identical"] = False
res["graph"] = gr


# ---- clusters --------------------------------------------------------------------------------------------------------
def scanpy_labels(adjacency):
    """scanpy's own call on a graph, for the seed of the comparison."""
    a = ad.AnnData(X=sp.csr_matrix((adjacency.shape[0], 1), dtype=np.float32))
    kw = {"flavor": "igraph", "n_iterations": 2} if call == "igraph2" else {}
    sc.tl.leiden(a, adjacency=adjacency, random_state=seed, key_added="k", **kw)
    return a.obs["k"].astype(str).to_numpy()


def partition_report(mine, theirs):
    mine, theirs = np.asarray(mine).astype(str), np.asarray(theirs).astype(str)
    um, im = np.unique(mine, return_inverse=True)
    ut, it = np.unique(theirs, return_inverse=True)
    table = np.zeros((len(um), len(ut)), dtype=np.int64)
    np.add.at(table, (im, it), 1)
    r, c = linear_sum_assignment(-table)
    matched = int(table[r, c].sum())
    return {"clusters_a": int(len(um)), "clusters_b": int(len(ut)),
            "labels_identical_cell_by_cell": bool(np.array_equal(mine, theirs)),
            "cells_with_another_label": int((mine != theirs).sum()),
            "same_partition": bool(matched == len(mine) and len(um) == len(ut)),
            "cells_in_another_cluster_under_best_matching": int(len(mine) - matched),
            "adjusted_rand_index": float(adjusted_rand_score(theirs, mine))}, {um[i]: ut[j] for i, j in zip(r, c)}


cl = pd.read_csv(EXP / "02_rna/rna_clusters.tsv", sep="\t", dtype=str)
assert list(cl["barcode"]) == cells
chain_labels = cl["cluster"].to_numpy()
mine = np.asarray(obs["leiden"]).astype(str)
clusters = {"suite_record": {k: v for k, v in run_record["results"]["rna"]["clusters"].items()
                             if k in ("method", "engine", "call", "resolution", "seed", "seed_role", "iterations", "iterations_asked", "n_clusters", "modularity", "labels")}}
# a check of this script: scanpy's default call on the graph the chain exported gives the chain's own labels
if call == "leidenalg":
    on_ref = scanpy_labels(sp.csr_matrix(ref_graph))
    clusters["scanpy_on_exported_graph_vs_chain"], _ = partition_report(on_ref, chain_labels)
    reference_labels, reference_name = chain_labels, "the chain's RNA clusters (sc.tl.leiden(random_state=seed))"
else:
    reference_labels = scanpy_labels(sp.csr_matrix(ref_graph))
    reference_name = 'sc.tl.leiden(flavor="igraph", n_iterations=2, random_state=seed) run here on the graph the chain exported'
    clusters["chain_default_call_vs_this_call"], _ = partition_report(chain_labels, reference_labels)
clusters["reference_labels"] = reference_name
clusters["suite_vs_reference"], matching = partition_report(mine, reference_labels)
# the engine in place: scanpy's call on the run's own graph, same seed
own = scanpy_labels(sp.csr_matrix(conn))
clusters["suite_vs_scanpy_on_the_runs_own_graph"], _ = partition_report(mine, own)
res["clusters"] = clusters

# ---- markers: the run's table on its own clusters against the chain's table by its clusters ----------------------------
mt = suite / "tables" / "markers_rna.tsv"
theirs_path = EXP / "08_markers/rna_markers_by_leiden.tsv"
if mt.is_file() and theirs_path.is_file() and call == "leidenalg":
    groups_source = run_record["results"].get("markers", {}).get("groups", "")
    table = pd.read_csv(mt, sep="\t", dtype={"group": str}, float_precision="round_trip")
    theirs = pd.read_csv(theirs_path, sep="\t", dtype={"group": str}, float_precision="round_trip")
    mk = {"groups_source": groups_source, "suite_rows": int(len(table)), "reference_rows": int(len(theirs)),
          "groups_suite": int(table["group"].nunique()), "groups_reference": int(theirs["group"].nunique())}
    same_cells = {gname: bool(np.array_equal(mine == gname, chain_labels == gname)) for gname in sorted(set(mine), key=int)}
    mk["groups_with_the_chains_cells_under_the_same_number"] = int(sum(same_cells.values()))
    rows_same_order, score_diff, lfc_diff, p_text, p_under, n_rows, p_rel, padj_text, padj_rel = True, 0, 0, 0, 0, 0, 0.0, 0, 0.0
    tg = {grp: t for grp, t in theirs.groupby("group", sort=False)}
    for grp, same in same_cells.items():
        if not same or grp not in tg:
            continue
        s, t = table[table["group"] == grp], tg[grp]
        if len(s) != len(t):
            rows_same_order = False
            continue
        n_rows += len(t)
        if not np.array_equal(s["feature"].to_numpy(), t["feature"].to_numpy()):
            rows_same_order = False
            s = s.set_index("feature").loc[t["feature"]].reset_index()
        sz, tz = s["z"].to_numpy(np.float64).astype(np.float32), t["scores"].to_numpy(np.float64).astype(np.float32)
        sl, tl = s["logfc"].to_numpy(np.float64).astype(np.float32), t["logfoldchanges"].to_numpy(np.float64).astype(np.float32)
        score_diff += int(((sz != tz) & ~(np.isnan(sz) & np.isnan(tz))).sum())
        lfc_diff += int(((sl != tl) & ~(np.isnan(sl) & np.isnan(tl))).sum())
        for col_s, col_t, name in (("pval", "pvals", "p"), ("padj", "pvals_adj", "padj")):
            a, b = s[col_s].to_numpy(np.float64), t[col_t].to_numpy(np.float64)
            text_same = np.array([("%.9g" % u) == ("%.9g" % v) for u, v in zip(a, b)])
            rel = np.abs(a - b) / np.maximum(np.abs(b), 1e-300)
            rel[a == b] = 0
            rel[b == 0] = 0
            if name == "p":
                p_text += int((~text_same).sum())
                p_under += int(((~text_same) & (b == 0) & (a < 2.2250738585072014e-308)).sum())
                p_rel = max(p_rel, float(np.nanmax(rel)))
            else:
                padj_text += int((~text_same).sum())
                padj_rel = max(padj_rel, float(np.nanmax(rel)))
    mk.update({"rows_compared_(groups_with_the_same_cells)": n_rows, "rows_in_the_reference_order": bool(rows_same_order),
               "scores_that_differ": score_diff, "fold_changes_that_differ": lfc_diff,
               "p_values_not_equal_at_nine_digits": p_text, "of_which_reference_0_and_suite_subnormal": p_under,
               "p_largest_relative_difference": p_rel, "padj_not_equal_at_nine_digits": padj_text,
               "padj_largest_relative_difference": padj_rel})
    mk["whole_table_compared"] = bool(n_rows == len(theirs) == len(table))
    mk["identical_rows_scores_fold_changes"] = bool(mk["whole_table_compared"] and rows_same_order and score_diff == 0 and lfc_diff == 0)
    if not mk["whole_table_compared"]:
        # groups whose cells differ: matched groups, the overlap of the 50 leading genes and the correlation of the scores
        overlap, corr = [], []
        for gname, tname in matching.items():
            if same_cells.get(gname) or tname not in tg:
                continue
            s, t = table[table["group"] == gname], tg[tname]
            if len(s) == 0:
                continue
            overlap.append(len(set(s["feature"].head(50)) & set(t["feature"].head(50))) / 50)
            j = s.set_index("feature")["z"].reindex(t["feature"]).to_numpy(np.float64)
            ok = ~np.isnan(j)
            corr.append(float(np.corrcoef(j[ok], t["scores"].to_numpy(np.float64)[ok])[0, 1]))
        mk["matched_groups_with_other_cells"] = len(overlap)
        if overlap:
            mk["leading_50_genes_shared_min_mean"] = [float(min(overlap)), float(np.mean(overlap))]
            mk["score_correlation_min_mean"] = [float(min(corr)), float(np.mean(corr))]
    res["markers"] = mk

out_path.write_text(json.dumps(res, indent=1) + "\n")
print(json.dumps({"out": str(out_path), "seed": seed, "call": call,
                  "upstream_identical": {k: res[k].get("identical") for k in ("normalization", "variable_genes", "embedding", "neighbours", "graph")},
                  "embedding": {k: res["embedding"].get(k) for k in ("values_that_differ", "largest_absolute_difference")},
                  "neighbours": {k: res["neighbours"].get(k) for k in ("cells_with_the_same_list_in_order", "cells_with_the_same_set", "cells")},
                  "graph": {k: v for k, v in res["graph"].items() if k != "weights"} | ({"weights_that_differ": res["graph"]["weights"]["values_that_differ"]} if "weights" in res["graph"] else {}),
                  "clusters": {k: v for k, v in clusters.items() if k != "suite_record"},
                  "markers": res.get("markers")}, indent=1))
