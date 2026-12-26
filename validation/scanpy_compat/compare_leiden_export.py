"""One run stage with the scanpy values on the counts of an export against scanpy's own files for the same seed (an
export of export_scanpy_rna.py and the labels of export_scanpy_leiden_labels.py on that seed's own
graph): the embedding, the graph, and the clusters cell by cell; then scanpy's call on the RUN's graph, same seed.
usage: compare_leiden_export.py SUITE_RUN_DIR EXPORT_DIR SEED OUT.json [--call leidenalg|igraph2]
"""
import json
import sys
import warnings
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import scanpy as sc
import scipy.sparse as sp
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score

warnings.simplefilter("ignore")
suite, e, seed, out_path = Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]), Path(sys.argv[4])
call = sys.argv[sys.argv.index("--call") + 1] if "--call" in sys.argv else "leidenalg"
run_record = json.loads((suite / "run_record.json").read_text())
assert int(run_record["params"]["resolved"]["seed"]) == seed
res = {"suite_run": str(suite), "export": str(e), "seed": seed, "call": call,
       "versions": {m.__name__: m.__version__ for m in (sc, ad, np, __import__("leidenalg"), __import__("igraph"))},
       "suite_options": run_record["params"]["command_line_options"]}


def read_csr(g):
    m = sp.csr_matrix((g["data"][()], g["indices"][()], g["indptr"][()]), shape=tuple(g.attrs["shape"]))
    m.sort_indices()
    return m


with h5py.File(suite / "analysis.h5mu", "r") as f:
    m = f["mod/rna"]
    pca = m["obsm/X_pca"][()]
    conn = read_csr(m["obsp/connectivities"])
    c = m["obs/leiden"]
    cats = [x.decode() if isinstance(x, bytes) else x for x in c["categories"][()]]
    mine = np.array([cats[k] for k in c["codes"][()]])
n = conn.shape[0]
res["cells"] = int(n)
ref_pca = np.load(e / f"pca_seed{seed}.npy")
d = pca.astype(np.float32) != ref_pca.astype(np.float32)
res["embedding"] = {"values": int(d.size), "values_that_differ": int(d.sum()),
                    "largest_absolute_difference": float(np.abs(pca.astype(np.float64) - ref_pca.astype(np.float64)).max())}
ref_graph = sp.csr_matrix((np.load(e / f"connectivities_data_seed{seed}.npy"), np.load(e / f"connectivities_indices_seed{seed}.npy"),
                           np.load(e / f"connectivities_indptr_seed{seed}.npy")), shape=(n, n))
ref_graph.sort_indices()
sg = sp.csr_matrix(conn, dtype=np.float32)
gr = {"suite_entries": int(sg.nnz), "reference_entries": int(ref_graph.nnz)}
same = sg.nnz == ref_graph.nnz and np.array_equal(sg.indptr, ref_graph.indptr) and np.array_equal(sg.indices, ref_graph.indices)
gr["same_entries"] = bool(same)
if same:
    diff = sg.data != ref_graph.data.astype(np.float32)
    gr["weights_that_differ"] = int(diff.sum())
    gr["largest_weight_difference"] = float(np.abs(sg.data.astype(np.float64) - ref_graph.data.astype(np.float64)).max())
    gr["identical"] = not diff.any()
else:
    a, b = set(zip(*sg.nonzero())), set(zip(*ref_graph.nonzero()))
    gr.update({"entries_in_common": len(a & b), "entries_only_in_suite": len(a - b), "entries_only_in_reference": len(b - a), "identical": False})
res["graph"] = gr


def scanpy_labels(adjacency):
    a = ad.AnnData(X=sp.csr_matrix((adjacency.shape[0], 1), dtype=np.float32))
    kw = {"flavor": "igraph", "n_iterations": 2} if call == "igraph2" else {}
    sc.tl.leiden(a, adjacency=adjacency, random_state=seed, key_added="k", **kw)
    return a.obs["k"].astype(str).to_numpy()


def partition_report(x, y):
    x, y = np.asarray(x).astype(str), np.asarray(y).astype(str)
    ux, ix = np.unique(x, return_inverse=True)
    uy, iy = np.unique(y, return_inverse=True)
    table = np.zeros((len(ux), len(uy)), dtype=np.int64)
    np.add.at(table, (ix, iy), 1)
    r, c2 = linear_sum_assignment(-table)
    matched = int(table[r, c2].sum())
    return {"clusters_a": int(len(ux)), "clusters_b": int(len(uy)), "labels_identical_cell_by_cell": bool(np.array_equal(x, y)),
            "cells_with_another_label": int((x != y).sum()), "same_partition": bool(matched == len(x) and len(ux) == len(uy)),
            "cells_in_another_cluster_under_best_matching": int(len(x) - matched), "adjusted_rand_index": float(adjusted_rand_score(y, x))}


theirs = np.load(e / f"leiden_{call}_seed{seed}.npy", allow_pickle=True)
res["clusters"] = {
    "suite_record": {k: v for k, v in run_record["results"]["rna"]["clusters"].items() if k in ("engine", "call", "seed", "iterations", "n_clusters", "modularity")},
    "suite_vs_scanpy_on_scanpys_own_graph": partition_report(mine, theirs),
    "suite_vs_scanpy_on_the_runs_own_graph": partition_report(mine, scanpy_labels(sp.csr_matrix(conn))),
}
res["neighbours_record"] = run_record["results"]["rna"]["neighbors"].get("scanpy_search")
out_path.write_text(json.dumps(res, indent=1) + "\n")
print(json.dumps({k: res[k] for k in ("seed", "call", "cells", "embedding", "graph", "clusters")}, indent=1))
