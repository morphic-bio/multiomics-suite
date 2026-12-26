#!/usr/bin/env python3
"""Write the reference files of analysis/tests/python/test_scanpy_compat.py: what scanpy 1.11.5
(with umap-learn 0.5.12 and pynndescent 0.6.0) returns for the constructed inputs of
analysis/tests/python/scanpy_compat_inputs.py.

  make_reference.py OUT_DIR        (OUT_DIR: analysis/tests/python/scanpy_compat)

Run once with one numba thread (NUMBA_NUM_THREADS=1): writes everything. Run again with
NUMBA_NUM_THREADS=4: writes only stripes4.tsv, the per-gene statistics of the wide-range matrix
as scanpy computes them with four threads, and digests_threads4.tsv, pynndescent's lists for one
embedding with n_jobs = 4.

Values that the library reproduces bit for bit are kept as SHA-256 digests of the arrays' bytes
(digests.tsv) next to small tables for reading; values reproduced to rounding are kept as tables.
"""
import hashlib
import os
import sys
import warnings

import numpy as np
import pandas as pd
import scipy.sparse as sp

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "analysis", "tests", "python"))
import scanpy_compat_inputs as inputs  # noqa: E402


def digest(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def csr_sorted(m):
    m = sp.csr_matrix(m).copy()
    m.sort_indices()
    return m


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    warnings.simplefilter("ignore")
    import anndata as ad
    import numba
    import scanpy as sc
    import umap
    import pynndescent
    threads = int(numba.get_num_threads())

    # Per-gene sums that depend on the number of numba threads.
    wide = inputs.wide_matrix()
    a = ad.AnnData(X=wide.copy())
    sc.pp.scale(a)
    pd.DataFrame({"mean": [repr(float(v)) for v in a.var["mean"]], "std": [repr(float(v)) for v in a.var["std"]]}).to_csv(
        os.path.join(out, f"stripes{threads}.tsv"), sep="\t", index=False)
    if threads != 1:
        # pynndescent with scanpy.settings.n_jobs = the number of threads: its descent then draws
        # the candidates' priorities per thread, and the lists are other lists than with one.
        from pynndescent import NNDescent
        name, cells_n, dims, emb_seed = [c for c in inputs.NND_CASES if c[0] == "d50"][0]
        x = inputs.embedding(cells_n, dims, emb_seed)
        n_trees, n_iters = inputs.nnd_arguments(cells_n)
        index = NNDescent(x, metric="euclidean", metric_kwds={}, n_neighbors=inputs.N_NEIGHBORS + 1, n_trees=n_trees,
                          n_iters=n_iters, random_state=0, n_jobs=threads, low_memory=True)
        nn_idx, nn_dist = index.neighbor_graph
        with open(os.path.join(out, f"digests_threads{threads}.tsv"), "w") as f:
            f.write(f"nnd_{name}_seed0_index\t{digest(nn_idx[:, : inputs.N_NEIGHBORS].astype(np.int32))}\n")
            f.write(f"nnd_{name}_seed0_distance\t{digest(nn_dist[:, : inputs.N_NEIGHBORS].astype(np.float32))}\n")
        print("wrote stripes%d.tsv and digests_threads%d.tsv only" % (threads, threads))
        return 0

    d = {}
    counts, group = inputs.counts()
    n, g = counts.shape
    coo = counts.tocoo()
    order = np.lexsort((coo.col, coo.row))
    np.savetxt(os.path.join(out, "counts.tsv"), np.c_[coo.row[order], coo.col[order], coo.data[order].astype(np.int64)], fmt="%d", delimiter="\t")
    a = ad.AnnData(X=counts.copy(), obs=pd.DataFrame(index=[f"cell{i}" for i in range(n)]),
                   var=pd.DataFrame(index=[f"gene{j}" for j in range(g)]))
    genes = pd.DataFrame(index=a.var_names)
    v3 = sc.pp.highly_variable_genes(a, flavor="seurat_v3", n_top_genes=inputs.N_TOP, inplace=False)
    for col in ("means", "variances", "variances_norm", "highly_variable_rank"):
        genes["v3_" + col] = [repr(float(v)) for v in v3[col]]
    genes["v3_highly_variable"] = v3["highly_variable"].to_numpy().astype(int)
    d["v3_means"] = digest(v3["means"].to_numpy(np.float64))
    d["v3_variances"] = digest(v3["variances"].to_numpy(np.float64))
    d["v3_highly_variable"] = digest(v3["highly_variable"].to_numpy(np.uint8))

    b = a.copy()
    res = sc.pp.normalize_total(b, inplace=False)
    cells = pd.DataFrame({"group": group, "norm_factor": [repr(float(v)) for v in res["norm_factor"]]})
    cells.to_csv(os.path.join(out, "cells.tsv"), sep="\t", index=False)
    d["norm_factor"] = digest(res["norm_factor"].astype(np.float32))
    sc.pp.normalize_total(b)
    d["norm_data"] = digest(b.X.data.astype(np.float32))
    b10k = a.copy()
    sc.pp.normalize_total(b10k, target_sum=1e4)
    d["norm10k_data"] = digest(b10k.X.data.astype(np.float32))
    sc.pp.log1p(b)
    d["log_data"] = digest(b.X.data.astype(np.float32))
    assert np.array_equal(b.X.indices, counts.indices)
    for tag, kw in (("default", {}), ("top", {"n_top_genes": inputs.N_TOP})):
        df = sc.pp.highly_variable_genes(b, inplace=False, **kw)
        for col in ("means", "dispersions", "dispersions_norm"):
            if tag == "default":
                genes["seurat_" + col] = [repr(float(v)) for v in df[col]]
            d[f"seurat_{tag}_{col}"] = digest(df[col].to_numpy(np.float64))
        genes[f"seurat_{tag}_highly_variable"] = df["highly_variable"].to_numpy().astype(int)
        d[f"seurat_{tag}_highly_variable"] = digest(df["highly_variable"].to_numpy(np.uint8))
    sc.pp.highly_variable_genes(b)
    hv = b.var["highly_variable"].to_numpy()
    lognorm = b.copy()
    sc.pp.scale(b)
    genes["scale_mean"] = [repr(float(v)) for v in b.var["mean"]]
    genes["scale_std"] = [repr(float(v)) for v in b.var["std"]]
    d["scale_mean"] = digest(b.var["mean"].to_numpy(np.float64))
    d["scale_std"] = digest(b.var["std"].to_numpy(np.float64))
    d["scaled_hvg"] = digest(np.asarray(b.X[:, hv], dtype=np.float64))
    genes.to_csv(os.path.join(out, "genes.tsv"), sep="\t", index_label="gene")

    # pca for two seeds (the embedding of seed 0 is the input of the neighbour step), neighbors
    pca_table = {}
    for seed in (0, 3):
        c = b.copy()
        sc.pp.pca(c, n_comps=inputs.N_COMPS, random_state=seed)
        emb = c.obsm["X_pca"]
        assert emb.dtype == np.float32
        for k in range(inputs.N_COMPS):
            pca_table[f"seed{seed}_pc{k + 1}"] = [repr(float(v)) for v in emb[:, k]]
        if seed == 0:
            pd.DataFrame({"variance": [repr(float(v)) for v in c.uns["pca"]["variance"]],
                          "variance_ratio": [repr(float(v)) for v in c.uns["pca"]["variance_ratio"]]}).to_csv(
                os.path.join(out, "pca_variance.tsv"), sep="\t", index=False)
            sc.pp.neighbors(c, n_neighbors=inputs.N_NEIGHBORS, random_state=seed)
            dist = c.obsp["distances"]
            conn = csr_sorted(c.obsp["connectivities"])
            assert np.all(np.diff(dist.indptr) == inputs.N_NEIGHBORS - 1)
            d["neighbors_index"] = digest(dist.indices.astype(np.int32))
            d["neighbors_distance"] = digest(dist.data.astype(np.float32))
            assert np.array_equal(dist.data.astype(np.float32).astype(np.float64), dist.data)
            d["connectivities_indptr"] = digest(conn.indptr.astype(np.int64))
            d["connectivities_indices"] = digest(conn.indices.astype(np.int32))
            d["connectivities_data"] = digest(conn.data.astype(np.float32))
            np.savetxt(os.path.join(out, "neighbors.tsv"), dist.indices.reshape(n, -1), fmt="%d", delimiter="\t")
    pd.DataFrame(pca_table).to_csv(os.path.join(out, "pca.tsv"), sep="\t", index=False)

    # rank_genes_groups on the log-normalized values, groups as constructed
    lognorm.obs["group"] = pd.Categorical([str(v) for v in group], categories=[str(k) for k in range(inputs.N_GROUPS)])
    tables = []
    for method in ("t-test", "wilcoxon"):
        if method == "t-test":
            sc.tl.rank_genes_groups(lognorm, "group")
        else:
            sc.tl.rank_genes_groups(lognorm, "group", method=method)
        r = lognorm.uns["rank_genes_groups"]
        index = {name: i for i, name in enumerate(lognorm.var_names)}
        tag = method.replace("-", "")
        gene = np.stack([[index[x] for x in r["names"][str(k)]] for k in range(inputs.N_GROUPS)]).astype(np.int32)
        d[f"markers_{tag}_gene"] = digest(gene)
        d[f"markers_{tag}_scores"] = digest(np.stack([r["scores"][str(k)] for k in range(inputs.N_GROUPS)]).astype(np.float32))
        d[f"markers_{tag}_logfoldchanges"] = digest(np.stack([r["logfoldchanges"][str(k)] for k in range(inputs.N_GROUPS)]).astype(np.float32))
        for k in range(inputs.N_GROUPS):
            tables.append(pd.DataFrame({"method": method, "group": k, "position": np.arange(g), "gene": gene[k],
                                        "score": [repr(float(v)) for v in r["scores"][str(k)]],
                                        "pval": [repr(float(v)) for v in r["pvals"][str(k)]],
                                        "pval_adj": [repr(float(v)) for v in r["pvals_adj"][str(k)]]}))
    pd.concat(tables).to_csv(os.path.join(out, "markers.tsv"), sep="\t", index=False)

    # flavour seurat_v3 on large counts, as integers and as single precision
    big = inputs.big_counts()
    for dtype in ("int64", "float32"):
        t = sc.pp.highly_variable_genes(ad.AnnData(X=big.astype(dtype)), flavor="seurat_v3", n_top_genes=10, inplace=False)
        d[f"big_{dtype}_v3_variances"] = digest(t["variances"].to_numpy(np.float64))
        d[f"big_{dtype}_v3_means"] = digest(t["means"].to_numpy(np.float64))
        d[f"big_{dtype}_v3_highly_variable"] = digest(t["highly_variable"].to_numpy(np.uint8))
    assert d["big_int64_v3_variances"] != d["big_float32_v3_variances"]

    # the graph from constructed lists, as scanpy calls umap-learn
    from umap.umap_ import fuzzy_simplicial_set
    idx, dist = inputs.graph_lists()
    conn, _, _ = fuzzy_simplicial_set(sp.coo_matrix((idx.shape[0], 1)), idx.shape[1], None, None, knn_indices=idx, knn_dists=dist,
                                      set_op_mix_ratio=1.0, local_connectivity=1.0)
    conn = csr_sorted(conn)
    d["graph_indptr"] = digest(conn.indptr.astype(np.int64))
    d["graph_indices"] = digest(conn.indices.astype(np.int32))
    d["graph_data"] = digest(conn.data.astype(np.float32))
    coo = conn.tocoo()
    pd.DataFrame({"row": coo.row, "col": coo.col, "weight": [repr(float(v)) for v in coo.data]}).to_csv(
        os.path.join(out, "graph.tsv"), sep="\t", index=False)

    # pynndescent as scanpy calls it, on constructed embeddings
    from pynndescent import NNDescent
    from pynndescent.rp_trees import rptree_leaf_array
    for name, cells_n, dims, emb_seed in inputs.NND_CASES:
        x = inputs.embedding(cells_n, dims, emb_seed)
        n_trees, n_iters = inputs.nnd_arguments(cells_n)
        for seed in inputs.NND_SEEDS:
            index = NNDescent(x, metric="euclidean", metric_kwds={}, n_neighbors=inputs.N_NEIGHBORS + 1, n_trees=n_trees,
                              n_iters=n_iters, random_state=seed, n_jobs=sc.settings.n_jobs, low_memory=True)
            nn_idx, nn_dist = index.neighbor_graph
            leaves = rptree_leaf_array(index._rp_forest).astype(np.int32)
            key = f"nnd_{name}_seed{seed}"
            d[key + "_leaves"] = digest(leaves)
            d[key + "_leaves_shape"] = list(leaves.shape)
            d[key + "_index"] = digest(nn_idx[:, : inputs.N_NEIGHBORS].astype(np.int32))
            d[key + "_distance"] = digest(nn_dist[:, : inputs.N_NEIGHBORS].astype(np.float32))
            conn, _, _ = fuzzy_simplicial_set(sp.coo_matrix((cells_n, 1)), inputs.N_NEIGHBORS, None, None,
                                              knn_indices=nn_idx[:, : inputs.N_NEIGHBORS], knn_dists=nn_dist[:, : inputs.N_NEIGHBORS],
                                              set_op_mix_ratio=1.0, local_connectivity=1.0)
            conn = csr_sorted(conn)
            d[key + "_connectivities_indices"] = digest(conn.indices.astype(np.int32))
            d[key + "_connectivities_data"] = digest(conn.data.astype(np.float32))
    # fewer cells than items: the random fill of the heaps
    for name, cells_n, dims, emb_seed in inputs.NND_SMALL_CASES:
        x = inputs.small_embedding(cells_n, dims, emb_seed)
        n_trees, n_iters = inputs.nnd_arguments(cells_n)
        for seed in inputs.NND_SMALL_SEEDS:
            index = NNDescent(x, metric="euclidean", metric_kwds={}, n_neighbors=inputs.N_NEIGHBORS + 1, n_trees=n_trees,
                              n_iters=n_iters, random_state=seed, n_jobs=sc.settings.n_jobs, low_memory=True)
            nn_idx, nn_dist = index.neighbor_graph
            key = f"nnd_{name}_seed{seed}"
            d[key + "_index"] = digest(nn_idx[:, : inputs.N_NEIGHBORS].astype(np.int32))
            d[key + "_distance"] = digest(nn_dist[:, : inputs.N_NEIGHBORS].astype(np.float32))
            d[key + "_missing"] = int((nn_idx[:, : inputs.N_NEIGHBORS] < 0).sum())

    d["versions"] = {"scanpy": sc.__version__, "anndata": ad.__version__, "numpy": np.__version__, "pandas": pd.__version__,
                     "scipy": __import__("scipy").__version__, "scikit-learn": __import__("sklearn").__version__,
                     "scikit-misc": __import__("skmisc").__version__, "numba": numba.__version__,
                     "umap-learn": umap.__version__, "pynndescent": pynndescent.__version__,
                     "statsmodels": __import__("statsmodels").__version__}
    d["numba_threads"] = threads
    d["n_hvg_default"] = int(hv.sum())
    # one "key<TAB>value" line per entry; shapes as ROWSxCOLS, versions as version:PACKAGE
    with open(os.path.join(out, "digests.tsv"), "w") as f:
        for key in sorted(d):
            value = d[key]
            if isinstance(value, dict):
                for inner in sorted(value):
                    f.write(f"{key[:-1]}:{inner}\t{value[inner]}\n")
            elif isinstance(value, list):
                f.write(f"{key}\t{'x'.join(str(v) for v in value)}\n")
            else:
                f.write(f"{key}\t{value}\n")
    print("wrote", out, "default hvg", int(hv.sum()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
