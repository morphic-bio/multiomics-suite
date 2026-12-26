#!/usr/bin/env python3
"""Reference files for the scanpy-style RNA chain: each step of scanpy at its defaults, written
so that the suite's library can be compared step by step on identical inputs.

  export_scanpy_rna.py --out DIR (--h5mu FILE [--mod rna] | --matrix-h5 FILE | --h5ad FILE)
      [--cells FILE] [--seeds 0,1,2,3,4,5] [--counts-dtype float32|int64] [--no-scale-chain]
      [--skip-markers] [--neighbor-input FILE]

The chain (every argument at the function's default unless named):
  normalize_total, log1p, highly_variable_genes (flavor seurat: the cutoffs, and n_top_genes=2000;
  flavor seurat_v3 with n_top_genes=2000 on the counts), scale, pca (random_state=seed),
  neighbors (random_state=seed), leiden (flavor igraph, n_iterations=2; labels only, as the groups
  of the marker step), rank_genes_groups (t-test, the default, and wilcoxon).
Arrays are written as .npy; counts.h5ad holds the counts of the kept cells for the probe.
The number of numba threads is recorded: scanpy's per-gene sums are accumulated in that many
stripes of cells, so their last digits depend on it.
"""
import argparse
import json
import os
import sys
import warnings

import numpy as np
import scipy.sparse as sp


def save(out, name, array):
    np.save(os.path.join(out, name + ".npy"), np.ascontiguousarray(array))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--h5mu")
    ap.add_argument("--mod", default="rna")
    ap.add_argument("--matrix-h5")
    ap.add_argument("--h5ad")
    ap.add_argument("--cells")
    ap.add_argument("--seeds", default="0,1,2,3,4,5")
    ap.add_argument("--counts-dtype", default="float32", choices=["float32", "int64"])
    ap.add_argument("--no-scale-chain", action="store_true",
                    help="skip scale: pca reads the log-normalized values (the route of the current tutorial)")
    ap.add_argument("--skip-markers", action="store_true")
    ap.add_argument("--hvg-for-pca", default="default", choices=["default", "top2000"])
    args = ap.parse_args()

    import anndata as ad
    import numba
    import scanpy as sc

    warnings.simplefilter("ignore")
    os.makedirs(args.out, exist_ok=True)
    seeds = [int(s) for s in args.seeds.split(",") if s != ""]

    if args.h5mu:
        import mudata as md
        a = md.read_h5mu(args.h5mu).mod[args.mod]
        if "counts" in a.layers:
            a.X = a.layers["counts"]
    elif args.matrix_h5:
        a = sc.read_10x_h5(args.matrix_h5)
        a.var_names_make_unique()
    else:
        a = ad.read_h5ad(args.h5ad)
    if args.cells:
        wanted = [l.strip() for l in open(args.cells) if l.strip()]
        names = set(a.obs_names)
        if not set(wanted) <= names:
            wanted = [w.split("-")[0] for w in wanted]
        if not set(wanted) <= names:
            a.obs_names = [n.split("-")[0] for n in a.obs_names]
        a = a[wanted].copy()
    counts = sp.csr_matrix(a.X).astype(np.float32)
    counts.sort_indices()
    counts.eliminate_zeros()
    a = ad.AnnData(X=counts.astype(args.counts_dtype), obs=a.obs[[]].copy(), var=a.var[[]].copy())
    ad.AnnData(X=counts, obs=a.obs.copy(), var=a.var.copy()).write_h5ad(os.path.join(args.out, "counts.h5ad"))
    n, g = a.shape

    record = {
        "n_cells": int(n), "n_genes": int(g), "counts_dtype": args.counts_dtype,
        "numba_threads": int(numba.get_num_threads()), "scanpy_n_jobs": int(sc.settings.n_jobs),
        "seeds": seeds, "scale_chain": not args.no_scale_chain, "hvg_for_pca": args.hvg_for_pca,
        "versions": {m.__name__: m.__version__ for m in (sc, ad, np, numba, __import__("scipy"),
                                                           __import__("sklearn"), __import__("umap"),
                                                           __import__("pynndescent"), __import__("pandas"),
                                                           __import__("statsmodels"))},
    }

    # highly_variable_genes, flavor seurat_v3, on the counts
    v3 = sc.pp.highly_variable_genes(a, flavor="seurat_v3", n_top_genes=2000, inplace=False)
    for col in ("means", "variances", "variances_norm", "highly_variable_rank"):
        save(args.out, "hvg_v3_" + col, v3[col].to_numpy(dtype=np.float64))
    save(args.out, "hvg_v3_highly_variable", v3["highly_variable"].to_numpy(dtype=np.uint8))

    # normalize_total, log1p
    b = a.copy()
    out = sc.pp.normalize_total(b, inplace=False)
    save(args.out, "norm_factor", out["norm_factor"])
    record["norm_factor_dtype"] = str(out["norm_factor"].dtype)
    sc.pp.normalize_total(b)
    record["normalized_dtype"] = str(b.X.dtype)
    save(args.out, "norm_data", b.X.data)
    b10k = a.copy()
    sc.pp.normalize_total(b10k, target_sum=1e4)
    save(args.out, "norm10k_data", b10k.X.data)
    del b10k
    sc.pp.log1p(b)
    save(args.out, "log_data", b.X.data)
    assert np.array_equal(b.X.indices, counts.indices) and np.array_equal(b.X.indptr, counts.indptr)

    # highly_variable_genes, flavor seurat (the default): cutoffs, and n_top_genes=2000
    for tag, kw in (("default", {}), ("top2000", {"n_top_genes": 2000})):
        df = sc.pp.highly_variable_genes(b, inplace=False, **kw)
        save(args.out, f"hvg_{tag}_means", df["means"].to_numpy(dtype=np.float64))
        save(args.out, f"hvg_{tag}_dispersions", df["dispersions"].to_numpy(dtype=np.float64))
        save(args.out, f"hvg_{tag}_dispersions_norm", df["dispersions_norm"].to_numpy(dtype=np.float64))
        save(args.out, f"hvg_{tag}_highly_variable", df["highly_variable"].to_numpy(dtype=np.uint8))
        record[f"hvg_{tag}_n"] = int(df["highly_variable"].sum())
    sc.pp.highly_variable_genes(b, **({} if args.hvg_for_pca == "default" else {"n_top_genes": 2000}))
    record["hvg_stored_dispersions_norm_dtype"] = str(b.var["dispersions_norm"].dtype)
    hv = b.var["highly_variable"].to_numpy()
    lognorm = b.copy()

    # scale
    if not args.no_scale_chain:
        sc.pp.scale(b)
        record["scaled_dtype"] = str(b.X.dtype)
        save(args.out, "scale_mean", b.var["mean"].to_numpy())
        save(args.out, "scale_std", b.var["std"].to_numpy())
        save(args.out, "scaled_hvg", np.asarray(b.X[:, hv]))

    # pca and neighbors for each seed
    for seed in seeds:
        c = b.copy()
        sc.pp.pca(c, random_state=seed)
        save(args.out, f"pca_seed{seed}", c.obsm["X_pca"])
        save(args.out, f"pca_components_seed{seed}", c.varm["PCs"][hv])
        save(args.out, f"pca_variance_seed{seed}", c.uns["pca"]["variance"])
        save(args.out, f"pca_variance_ratio_seed{seed}", c.uns["pca"]["variance_ratio"])
        record["pca_dtype"] = str(c.obsm["X_pca"].dtype)
        sc.pp.neighbors(c, random_state=seed)
        d = c.obsp["distances"]
        w = c.obsp["connectivities"]
        record["distances_dtype"] = str(d.dtype)
        record["connectivities_dtype"] = str(w.dtype)
        record["distances_rows"] = sorted(int(x) for x in np.unique(np.diff(d.indptr)))
        for name, m in (("distances", d), ("connectivities", w)):
            save(args.out, f"{name}_indptr_seed{seed}", m.indptr.astype(np.int64))
            save(args.out, f"{name}_indices_seed{seed}", m.indices.astype(np.int32))
            save(args.out, f"{name}_data_seed{seed}", m.data)
        if seed == seeds[0]:
            sc.tl.leiden(c, flavor="igraph", n_iterations=2, random_state=seed)
            labels = c.obs["leiden"].astype(int).to_numpy().astype(np.int32)
            save(args.out, "labels", labels)
            record["n_groups"] = int(labels.max() + 1)

    # rank_genes_groups on the log-normalized values with the groups above
    if not args.skip_markers:
        lognorm.obs["group"] = np.load(os.path.join(args.out, "labels.npy")).astype(str)
        lognorm.obs["group"] = lognorm.obs["group"].astype("category")
        cats = [int(x) for x in lognorm.obs["group"].cat.categories]
        save(args.out, "marker_group_order", np.asarray(cats, dtype=np.int32))
        for method in ("t-test", "wilcoxon"):
            tag = method.replace("-", "")
            if method == "t-test":
                sc.tl.rank_genes_groups(lognorm, "group")
            else:
                sc.tl.rank_genes_groups(lognorm, "group", method=method)
            r = lognorm.uns["rank_genes_groups"]
            record[f"markers_{tag}_params"] = {k: (v if isinstance(v, (str, int, float, bool, type(None))) else str(v))
                                              for k, v in r["params"].items()}
            index = {name: i for i, name in enumerate(lognorm.var_names)}
            groups = list(r["names"].dtype.names)
            save(args.out, f"markers_{tag}_gene", np.stack([[index[x] for x in r["names"][k]] for k in groups]).astype(np.int32))
            for col in ("scores", "logfoldchanges", "pvals", "pvals_adj"):
                save(args.out, f"markers_{tag}_{col}", np.stack([r[col][k] for k in groups]))
                record[f"markers_{col}_dtype"] = str(r[col][groups[0]].dtype)
            record["marker_groups"] = groups

    with open(os.path.join(args.out, "record.json"), "w") as f:
        json.dump(record, f, indent=1)
    print(json.dumps(record, indent=1))


if __name__ == "__main__":
    sys.exit(main())
