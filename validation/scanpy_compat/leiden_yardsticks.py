"""Yardsticks for the PBMC comparison without scale, from scanpy run here on graphs (leidenalg and igraph only through
sc.tl.leiden):
  1. scanpy against itself, two seeds on one graph: on the graph each reference run exported, sc.tl.leiden with
     random_state 1 to 5, all pairs, for the default call and for the tutorial's call
  2. which part of the difference between the run's graph and the chain's graph changes the labels: scanpy's call,
     the run's seed, on (a) the chain's graph, (b) the run's graph, (c) the chain's entries with the run's weights
     where both have the entry, (d) the run's entries with the chain's weights where both have the entry
usage: leiden_yardsticks.py REFERENCE_SET_DIR RUNS_DIR TAG OUT.json SEED [SEED...]
"""
import itertools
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
from sklearn.metrics import adjusted_rand_score

warnings.simplefilter("ignore")
ref_root, runs, tag, out = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], Path(sys.argv[4])
seeds = [int(s) for s in sys.argv[5:]]
CALLS = {"leidenalg": {}, "igraph2": {"flavor": "igraph", "n_iterations": 2}}


def labels(adjacency, seed, call):
    a = ad.AnnData(X=sp.csr_matrix((adjacency.shape[0], 1), dtype=np.float32))
    sc.tl.leiden(a, adjacency=sp.csr_matrix(adjacency), random_state=seed, key_added="k", **CALLS[call])
    return a.obs["k"].astype(str).to_numpy()


def moved(x, y):
    from scipy.optimize import linear_sum_assignment
    ux, ix = np.unique(x, return_inverse=True)
    uy, iy = np.unique(y, return_inverse=True)
    t = np.zeros((len(ux), len(uy)), dtype=np.int64)
    np.add.at(t, (ix, iy), 1)
    r, c = linear_sum_assignment(-t)
    return int(len(x) - t[r, c].sum())


res = {"versions": {m.__name__: m.__version__ for m in (sc, __import__("leidenalg"), __import__("igraph"))}, "between_seeds_on_one_graph": {}, "parts": {}}
for seed in seeds:
    exp = ref_root / f"seed{seed}" / "export"
    n = len((exp / "01_doublets_qc/cells_kept.txt").read_text().split())
    g = pd.read_csv(exp / "02_rna/rna_connectivities_graph.tsv", sep="\t", float_precision="round_trip")
    ref = sp.csr_matrix((g["weight"].to_numpy(np.float64).astype(np.float32), (g["i"].to_numpy(), g["j"].to_numpy())), shape=(n, n))
    ref.sort_indices()
    for call in CALLS:
        own = {s: labels(ref, s, call) for s in (1, 2, 3, 4, 5)}
        ari = [adjusted_rand_score(own[s], own[t]) for s, t in itertools.combinations(own, 2)]
        mv = [moved(own[s], own[t]) for s, t in itertools.combinations(own, 2)]
        res["between_seeds_on_one_graph"][f"graph_of_seed{seed}_{call}"] = {
            "pairs": len(ari), "pairs_with_the_same_partition": int(sum(m == 0 for m in mv)), "ari_min": float(min(ari)),
            "ari_mean": float(np.mean(ari)), "ari_max": float(max(ari)), "cells_in_another_cluster_min_max": [int(min(mv)), int(max(mv))]}
        run = runs / (f"seed{seed}_{tag}" if call == "leidenalg" else f"seed{seed}_{tag}_igraph2")
        if not (run / "analysis.h5mu").is_file():
            continue
        with h5py.File(run / "analysis.h5mu", "r") as f:
            c = f["mod/rna/obsp/connectivities"]
            mine = sp.csr_matrix((c["data"][()], c["indices"][()], c["indptr"][()]), shape=(n, n)).astype(np.float32)
        mine.sort_indices()
        both = ref.astype(bool).multiply(mine.astype(bool)).tocsr()
        # (c) the chain's entries, the run's weights where both have the entry
        c_graph = (ref - ref.multiply(both) + mine.multiply(both)).tocsr()
        # (d) the run's entries, the chain's weights where both have the entry
        d_graph = (mine - mine.multiply(both) + ref.multiply(both)).tocsr()
        la, lb, lc, ld = labels(ref, seed, call), labels(mine, seed, call), labels(c_graph, seed, call), labels(d_graph, seed, call)
        res["parts"][f"seed{seed}_{call}"] = {
            "entries_chain": int(ref.nnz), "entries_run": int(mine.nnz), "entries_in_both": int(both.nnz),
            "weights_that_differ_in_common_entries": int((ref.multiply(both) != mine.multiply(both)).nnz),
            "run_graph_vs_chain_graph_cells_in_another_cluster": moved(lb, la),
            "chain_entries_run_weights_vs_chain_graph": moved(lc, la), "chain_entries_run_weights_vs_run_graph": moved(lc, lb),
            "run_entries_chain_weights_vs_chain_graph": moved(ld, la), "run_entries_chain_weights_vs_run_graph": moved(ld, lb)}
out.write_text(json.dumps(res, indent=1) + "\n")
print(json.dumps(res, indent=1))
