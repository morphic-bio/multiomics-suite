#!/usr/bin/env python3
"""Reference files of the test scanpy_leiden_run: the labels the Python packages write on the graph of
scanpy's own chain with scale() on the constructed counts of
analysis/tests/python/scanpy_compat_inputs.py (normalize_total, log1p, highly_variable_genes,
scale, pca(n_comps=10, random_state=0), neighbors(n_neighbors=15, random_state=0); the graph whose
digests digests.tsv holds as connectivities_*).

  leiden_run_labels.tsv     one row per cell, one column per call and seed; the labels as the
                            packages return them (SnapATAC2: -1 for a cluster under min_cluster_size)
  leiden_run_reference.tsv  the calls, the number of clusters of each column, the versions

The calls, each with random_state = the seed of the column:
  leidenalg        sc.tl.leiden(a)                                       seeds 0 to 3
  leidenalg_res2   sc.tl.leiden(a, resolution=2)                         seed 1
  leidenalg_iter2  sc.tl.leiden(a, n_iterations=2)                       seed 1
  leidenalg_unit   sc.tl.leiden(a, use_weights=False)                    seed 1
  igraph2          sc.tl.leiden(a, flavor="igraph", n_iterations=2)      seeds 0 to 3 (the tutorial's call)
  igraph           sc.tl.leiden(a, flavor="igraph")                      seeds 0 and 1
  igraph2_unit     sc.tl.leiden(a, flavor="igraph", n_iterations=2, use_weights=False)   seed 1
  snap             snap.tl.leiden(connectivities, min_cluster_size=M)    seeds 0 to 3, on the same matrix
                   (SnapATAC2's own input is the neighbour matrix of snap.pp.knn; the function takes any
                   sparse matrix and reads its stored entries as edges without weights)
leidenalg and igraph are reached through scanpy's and SnapATAC2's functions only.

  NUMBA_NUM_THREADS=1 python make_reference_leiden_run.py ../../analysis/tests/python/scanpy_compat
"""
import hashlib
import json
import os
import sys
import warnings
from importlib import metadata

import numpy as np
import pandas as pd

SNAP_MIN_CLUSTER = 40  # above the smallest clusters of this graph, so that some cells get the label -1


def digest(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def main():
    out = sys.argv[1]
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "analysis", "tests", "python"))
    import scanpy_compat_inputs as inputs
    import anndata as ad
    import scanpy as sc
    import snapatac2 as snap

    warnings.simplefilter("ignore")
    counts, _ = inputs.counts()
    n, g = counts.shape
    a = ad.AnnData(X=counts.copy(), obs=pd.DataFrame(index=[f"cell{i}" for i in range(n)]),
                   var=pd.DataFrame(index=[f"gene{j}" for j in range(g)]))
    sc.pp.normalize_total(a)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a)
    sc.pp.scale(a)
    sc.pp.pca(a, n_comps=inputs.N_COMPS, random_state=0)
    sc.pp.neighbors(a, n_neighbors=inputs.N_NEIGHBORS, random_state=0)
    conn = a.obsp["connectivities"].tocsr().copy()
    conn.sort_indices()
    # the graph is the one the other reference files of this directory were written from
    digests = dict(line.split("\t") for line in open(os.path.join(out, "digests.tsv")).read().splitlines())
    assert digest(conn.indptr.astype(np.int64)) == digests["connectivities_indptr"]
    assert digest(conn.indices.astype(np.int32)) == digests["connectivities_indices"]
    assert digest(conn.data.astype(np.float32)) == digests["connectivities_data"]

    columns, calls = {}, {}

    def scanpy_call(name, seeds, text, **kw):
        for seed in seeds:
            sc.tl.leiden(a, random_state=seed, key_added="k", **kw)
            columns[f"{name}_s{seed}"] = a.obs["k"].astype(str).to_numpy()
        calls[name] = text

    scanpy_call("leidenalg", (0, 1, 2, 3), "sc.tl.leiden(a)")
    scanpy_call("leidenalg_res2", (1,), "sc.tl.leiden(a, resolution=2)", resolution=2)
    scanpy_call("leidenalg_iter2", (1,), "sc.tl.leiden(a, n_iterations=2)", n_iterations=2)
    scanpy_call("leidenalg_unit", (1,), "sc.tl.leiden(a, use_weights=False)", use_weights=False)
    scanpy_call("igraph2", (0, 1, 2, 3), 'sc.tl.leiden(a, flavor="igraph", n_iterations=2)', flavor="igraph", n_iterations=2)
    scanpy_call("igraph", (0, 1), 'sc.tl.leiden(a, flavor="igraph")', flavor="igraph")
    scanpy_call("igraph2_unit", (1,), 'sc.tl.leiden(a, flavor="igraph", n_iterations=2, use_weights=False)', flavor="igraph",
                n_iterations=2, use_weights=False)
    for seed in (0, 1, 2, 3):
        columns[f"snap_s{seed}"] = np.asarray(snap.tl.leiden(conn, random_state=seed, min_cluster_size=SNAP_MIN_CLUSTER, inplace=False)).astype(str)
    calls["snap"] = f"snap.tl.leiden(connectivities, min_cluster_size={SNAP_MIN_CLUSTER}, inplace=False)"
    assert any((v == "-1").any() for k, v in columns.items() if k.startswith("snap_")), "no cluster under the smallest size"

    pd.DataFrame(columns).to_csv(os.path.join(out, "leiden_run_labels.tsv"), sep="\t", index=False)
    record = {"cells": n, "graph_entries": int(conn.nnz), "snap_min_cluster_size": SNAP_MIN_CLUSTER}
    with open(os.path.join(out, "leiden_run_reference.tsv"), "w") as f:
        for key, value in record.items():
            f.write(f"{key}\t{value}\n")
        for name, text in calls.items():
            f.write(f"call:{name}\t{text}\n")
        for name, labels in columns.items():
            f.write(f"clusters:{name}\t{len(set(labels) - {'-1'})}\n")
            if name.startswith("snap_"):
                f.write(f"cells_without_label:{name}\t{int((labels == '-1').sum())}\n")
        for pkg in ("scanpy", "snapatac2", "leidenalg", "igraph", "anndata", "numpy", "scipy", "scikit-learn", "umap-learn"):
            f.write(f"version:{pkg}\t{metadata.version(pkg)}\n")
    record["clusters"] = {k: len(set(v) - {"-1"}) for k, v in columns.items()}
    record["distinct_partitions_leidenalg"] = len({tuple(columns[f"leidenalg_s{s}"]) for s in (0, 1, 2, 3)})
    record["distinct_partitions_igraph2"] = len({tuple(columns[f"igraph2_s{s}"]) for s in (0, 1, 2, 3)})
    print(json.dumps(record))


if __name__ == "__main__":
    sys.exit(main())
