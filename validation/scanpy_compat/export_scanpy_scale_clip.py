#!/usr/bin/env python3
"""Reference files for scale with a clip: scanpy's normalize_total, log1p, highly_variable_genes
(defaults), scale(max_value=CLIP), pca(random_state=seed) and neighbors(random_state=seed) on the
counts of an .h5ad, written with the file names of export_scanpy_rna.py so that the same comparison
reads them (scale(max_value=10) is the call of scanpy's legacy tutorial).

  export_scanpy_scale_clip.py --out DIR --h5ad FILE [--clip 10] [--seeds 1,2] [--n-comps N] [--n-neighbors 15]
"""
import argparse
import json
import os
import sys
import warnings

import numpy as np
import scipy.sparse as sp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--clip", type=float, default=10.0)
    ap.add_argument("--seeds", default="1,2")
    ap.add_argument("--n-comps", type=int, default=0, help="0: pca's default")
    ap.add_argument("--n-neighbors", type=int, default=15)
    args = ap.parse_args()
    import anndata as ad
    import numba
    import scanpy as sc

    warnings.simplefilter("ignore")
    os.makedirs(args.out, exist_ok=True)
    a = ad.read_h5ad(args.h5ad)
    counts = sp.csr_matrix(a.X).astype(np.float32)
    counts.sort_indices()
    b = ad.AnnData(X=counts, obs=a.obs[[]].copy(), var=a.var[[]].copy())
    sc.pp.normalize_total(b)
    sc.pp.log1p(b)
    np.save(os.path.join(args.out, "log_data.npy"), b.X.data)
    sc.pp.highly_variable_genes(b)
    hv = b.var["highly_variable"].to_numpy()
    np.save(os.path.join(args.out, "hvg_default_highly_variable.npy"), hv.astype(np.uint8))
    sc.pp.scale(b, max_value=args.clip)
    scaled = np.asarray(b.X[:, hv])
    record = {"n_cells": int(b.n_obs), "n_genes": int(b.n_vars), "clip": args.clip, "numba_threads": int(numba.get_num_threads()),
              "scanpy_n_jobs": int(sc.settings.n_jobs), "hvg_default_n": int(hv.sum()),
              "scaled_values_of_variable_genes": int(scaled.size), "values_at_the_upper_clip": int((scaled == args.clip).sum()),
              "values_at_the_lower_clip": int((scaled == -args.clip).sum()), "scaled_dtype": str(b.X.dtype),
              "seeds": [int(s) for s in args.seeds.split(",")],
              "versions": {m.__name__: m.__version__ for m in (sc, ad, np, numba, __import__("scipy"), __import__("sklearn"))}}
    del scaled
    for seed in record["seeds"]:
        c = b.copy()
        sc.pp.pca(c, random_state=seed, **({"n_comps": args.n_comps} if args.n_comps else {}))
        np.save(os.path.join(args.out, f"pca_seed{seed}.npy"), c.obsm["X_pca"])
        sc.pp.neighbors(c, n_neighbors=args.n_neighbors, random_state=seed)
        for name, m in (("distances", c.obsp["distances"]), ("connectivities", c.obsp["connectivities"])):
            np.save(os.path.join(args.out, f"{name}_indptr_seed{seed}.npy"), m.indptr.astype(np.int64))
            np.save(os.path.join(args.out, f"{name}_indices_seed{seed}.npy"), m.indices.astype(np.int32))
            np.save(os.path.join(args.out, f"{name}_data_seed{seed}.npy"), m.data)
    with open(os.path.join(args.out, "record.json"), "w") as f:
        json.dump(record, f, indent=1)
    print(json.dumps(record))


if __name__ == "__main__":
    sys.exit(main())
