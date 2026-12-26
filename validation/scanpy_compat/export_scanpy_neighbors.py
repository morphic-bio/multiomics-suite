#!/usr/bin/env python3
"""Reference files for scanpy's neighbors() on a given embedding, for several seeds, with the
intermediate states of pynndescent when the search is approximate.

  export_scanpy_neighbors.py --out DIR (--emb FILE.npy | --synthetic N,D,SEED) [--seeds 0,1,2,3,4,5] [--n-jobs N]
      [--n-neighbors 15] [--skip-trace]

Writes, per seed S: distances_*_seedS.npy and connectivities_*_seedS.npy (the matrices scanpy
stores), and for 8,192 cells or more leaf_array_seedS.npy (the forest's leaves),
nnd_idx_seedS.npy / nnd_dist_seedS.npy (pynndescent's lists of n_neighbors + 1 items) from a
direct call of pynndescent with the arguments scanpy passes. The embedding is written as
pca_seedS.npy and embedding.f32 so that the comparison script and the probe read the same file.
"""
import argparse
import json
import os
import sys
import warnings

import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--emb")
    ap.add_argument("--synthetic")
    ap.add_argument("--seeds", default="0,1,2,3,4,5")
    ap.add_argument("--n-neighbors", type=int, default=15)
    ap.add_argument("--skip-trace", action="store_true")
    ap.add_argument("--n-jobs", type=int, default=0, help="scanpy.settings.n_jobs (0: leave at its default, 1)")
    args = ap.parse_args()
    warnings.simplefilter("ignore")
    import anndata as ad
    import numba
    import scanpy as sc

    if args.n_jobs > 0:
        sc.settings.n_jobs = args.n_jobs
    os.makedirs(args.out, exist_ok=True)
    if args.emb:
        x = np.ascontiguousarray(np.load(args.emb), dtype=np.float32)
    else:
        n, d, seed = (int(v) for v in args.synthetic.split(","))
        rs = np.random.RandomState(seed)
        centres = rs.normal(scale=6.0, size=(12, d))
        which = rs.randint(0, 12, n)
        x = (centres[which] + rs.normal(size=(n, d)) * rs.uniform(0.5, 2.0, size=(n, 1))).astype(np.float32)
    n, d = x.shape
    x.tofile(os.path.join(args.out, "embedding.f32"))
    seeds = [int(s) for s in args.seeds.split(",") if s != ""]
    record = {"n_cells": int(n), "n_genes": 0, "dims": int(d), "seeds": seeds, "n_neighbors": args.n_neighbors,
              "numba_threads": int(numba.get_num_threads()), "scanpy_n_jobs": int(sc.settings.n_jobs),
              "approximate": bool(n >= 8192)}
    for seed in seeds:
        np.save(os.path.join(args.out, f"pca_seed{seed}.npy"), x)
        a = ad.AnnData(X=np.zeros((n, 1), dtype=np.float32))
        a.obsm["X_emb"] = x
        sc.pp.neighbors(a, n_neighbors=args.n_neighbors, use_rep="X_emb", random_state=seed)
        for name, m in (("distances", a.obsp["distances"]), ("connectivities", a.obsp["connectivities"])):
            np.save(os.path.join(args.out, f"{name}_indptr_seed{seed}.npy"), m.indptr.astype(np.int64))
            np.save(os.path.join(args.out, f"{name}_indices_seed{seed}.npy"), m.indices.astype(np.int32))
            np.save(os.path.join(args.out, f"{name}_data_seed{seed}.npy"), m.data)
        record["distances_dtype"] = str(a.obsp["distances"].dtype)
        record["distances_rows"] = sorted(int(v) for v in np.unique(np.diff(a.obsp["distances"].indptr)))
        if n >= 8192 and not args.skip_trace:
            from pynndescent import NNDescent
            from pynndescent.rp_trees import rptree_leaf_array
            n_trees = min(64, 5 + round(n ** 0.5 / 20.0))
            n_iters = max(5, round(np.log2(n)))
            record["n_trees"] = int(n_trees)
            record["n_iters"] = int(n_iters)
            index = NNDescent(x, metric="euclidean", metric_kwds={}, n_neighbors=args.n_neighbors + 1, n_trees=n_trees,
                              n_iters=n_iters, random_state=seed, n_jobs=sc.settings.n_jobs, low_memory=True)
            np.save(os.path.join(args.out, f"leaf_array_seed{seed}.npy"), rptree_leaf_array(index._rp_forest).astype(np.int32))
            idx, dist = index.neighbor_graph
            np.save(os.path.join(args.out, f"nnd_idx_seed{seed}.npy"), idx.astype(np.int32))
            np.save(os.path.join(args.out, f"nnd_dist_seed{seed}.npy"), dist)
    with open(os.path.join(args.out, "record.json"), "w") as f:
        json.dump(record, f, indent=1)
    print(json.dumps(record))


if __name__ == "__main__":
    sys.exit(main())
