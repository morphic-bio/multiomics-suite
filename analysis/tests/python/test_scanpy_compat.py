"""Check the library's scanpy-style RNA chain (include/msa/scanpy_rna.hpp, numpy_random.hpp,
pynndescent.hpp) through the probe msa_scanpy_compat_probe.

The reference files in scanpy_compat/ are what scanpy 1.11.5 (numpy 1.26.4, scikit-learn 1.9.1,
umap-learn 0.5.12, pynndescent 0.6.0) returns for the constructed inputs of
scanpy_compat_inputs.py: every function at its defaults, except n_top_genes=60, n_comps=10 where
the small matrix needs them. validation/scanpy_compat/make_reference.py wrote them.

Reproduced bit for bit (SHA-256 of the arrays in digests.tsv): normalize_total, log1p,
highly_variable_genes (flavor seurat: means, dispersions, normalized dispersions, selection;
flavor seurat_v3: means, variances, selection and order), scale, the exact neighbour lists and
distances and the graph on scanpy's embedding, the graph from degenerate lists, pynndescent's
leaves, lists and distances for the same seed, rank_genes_groups' rows, scores and fold changes.
Reproduced to rounding (tolerances below): seurat_v3's standardized variance, pca, P values.
"""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parent))
import scanpy_compat_inputs as inputs  # noqa: E402

probe, out = sys.argv[1], Path(sys.argv[2])
ref = Path(__file__).resolve().parent / "scanpy_compat"
out.mkdir(parents=True, exist_ok=False)
digests = dict(line.split("\t") for line in (ref / "digests.tsv").read_text().splitlines())
N, G, K = inputs.N_CELLS, inputs.N_GENES, inputs.N_NEIGHBORS


def run(name, *args):
    p = subprocess.run([probe, f"out={out / name}"] + [str(a) for a in args], capture_output=True, text=True)
    assert p.returncode == 0, (name, p.stderr[-2000:])
    return out / name


def load(d, name, dtype):
    return np.fromfile(d / name, dtype=dtype)


def same(key, array):
    got = hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest()
    assert got == digests[key], f"{key}: the library's values are not the package's"


def floats(series):
    return np.array([float(v) for v in series], dtype=np.float64)


def csr_sorted(d, name, n):
    m = sparse.csr_matrix((load(d, name + "_data.f32", np.float32), load(d, name + "_indices.i32", np.int32),
                           load(d, name + "_indptr.i64", np.int64)), shape=(n, n))
    assert m.has_sorted_indices or n == 0
    return m


# ---- inputs -------------------------------------------------------------------------------
counts, group = inputs.counts()
t = np.loadtxt(ref / "counts.tsv", dtype=np.int64)
stored = sparse.csr_matrix((t[:, 2].astype(np.float32), (t[:, 0], t[:, 1])), shape=(N, G))
assert (stored != counts).nnz == 0, "counts.tsv is not the constructed matrix"
ad.AnnData(counts, obs=pd.DataFrame(index=[f"cell{i}" for i in range(N)]),
           var=pd.DataFrame(index=[f"gene{j}" for j in range(G)])).write_h5ad(out / "counts.h5ad")
genes = pd.read_csv(ref / "genes.tsv", sep="\t", float_precision="round_trip")
cells = pd.read_csv(ref / "cells.tsv", sep="\t", float_precision="round_trip")
assert np.array_equal(cells["group"].to_numpy(), group)

# ---- normalize_total, log1p, highly_variable_genes, scale, pca, neighbors --------------------
c = run("chain", "mode=chain", f"counts={out / 'counts.h5ad'}", f"ntop={inputs.N_TOP}", f"comps={inputs.N_COMPS}", f"neighbors={K}")
same("norm_data", load(c, "norm_data.f32", np.float32))
same("norm_factor", load(c, "norm_factor.f32", np.float32))
same("log_data", load(c, "log_data.f32", np.float32))
for tag in ("default", "top"):
    for col in ("means", "dispersions", "dispersions_norm"):
        same(f"seurat_{tag}_{col}", load(c, f"hvg_{tag}_{col}.f64", np.float64))
    same(f"seurat_{tag}_highly_variable", load(c, f"hvg_{tag}_highly_variable.u8", np.uint8))
assert int(load(c, "hvg_default_highly_variable.u8", np.uint8).sum()) == int(digests["n_hvg_default"])
same("v3_means", load(c, "hvg_v3_means.f64", np.float64))
same("v3_variances", load(c, "hvg_v3_variances.f64", np.float64))
same("v3_highly_variable", load(c, "hvg_v3_highly_variable.u8", np.uint8))
v3_norm, v3_ref = load(c, "hvg_v3_variances_norm.f64", np.float64), floats(genes["v3_variances_norm"])
assert np.max(np.abs(v3_norm - v3_ref) / np.maximum(np.abs(v3_ref), 1e-300)) < 1e-9, "seurat_v3 standardized variance"
rank, rank_ref = load(c, "hvg_v3_rank.f64", np.float64), floats(genes["v3_highly_variable_rank"])
assert np.array_equal(np.isnan(rank), np.isnan(rank_ref)) and np.array_equal(rank[~np.isnan(rank)], rank_ref[~np.isnan(rank_ref)]), "seurat_v3 order"
same("scale_mean", load(c, "scale_mean.f64", np.float64))
same("scale_std", load(c, "scale_std.f64", np.float64))
same("scaled_hvg", load(c, "scaled_hvg.f64", np.float64))

# pca: to rounding. The yardstick is scanpy itself: its embedding for another seed differs from
# its embedding for seed 0 by the rounding of the iterative solver; the library, which has no
# seed, must be as close to seed 0 as that, up to a factor.
pca_ref = pd.read_csv(ref / "pca.tsv", sep="\t", float_precision="round_trip")
emb0 = np.stack([floats(pca_ref[f"seed0_pc{k + 1}"]) for k in range(inputs.N_COMPS)], axis=1)
emb3 = np.stack([floats(pca_ref[f"seed3_pc{k + 1}"]) for k in range(inputs.N_COMPS)], axis=1)
emb = load(c, "pca.f64", np.float64).reshape(N, inputs.N_COMPS)
assert np.all((emb * emb0).sum(axis=0) > 0), "pca: a component has the other sign"
scanpy_between_seeds = np.abs(emb3 - emb0).max()
library_to_scanpy = np.abs(emb - emb0).max()
assert library_to_scanpy <= max(8 * scanpy_between_seeds, 2e-5), ("pca", library_to_scanpy, scanpy_between_seeds)
var_ref = pd.read_csv(ref / "pca_variance.tsv", sep="\t", float_precision="round_trip")
assert np.allclose(load(c, "pca_variance.f64", np.float64), floats(var_ref["variance"]), rtol=1e-10, atol=0)
assert np.allclose(load(c, "pca_variance_ratio.f64", np.float64), floats(var_ref["variance_ratio"]), rtol=1e-10, atol=0)

# flavour seurat_v3 on counts whose squares are not single-precision numbers: scanpy's variance
# depends on whether the counts are integers (exact squares) or single precision
ad.AnnData(inputs.big_counts()).write_h5ad(out / "big.h5ad")
assert digests["big_int64_v3_variances"] != digests["big_float32_v3_variances"]
for dtype, squares in (("int64", "exact"), ("float32", "single")):
    b = run("big_" + dtype, "mode=chain", "upto=hvg", f"counts={out / 'big.h5ad'}", "ntop=10", f"squares={squares}")
    same(f"big_{dtype}_v3_means", load(b, "hvg_v3_means.f64", np.float64))
    same(f"big_{dtype}_v3_variances", load(b, "hvg_v3_variances.f64", np.float64))
    same(f"big_{dtype}_v3_highly_variable", load(b, "hvg_v3_highly_variable.u8", np.uint8))

# normalize_total(target_sum=1e4)
c10k = run("chain10k", "mode=chain", "upto=hvg", "target=10000", f"counts={out / 'counts.h5ad'}", f"ntop={inputs.N_TOP}")
same("norm10k_data", load(c10k, "norm_data.f32", np.float32))

# neighbors on scanpy's embedding (identical input): lists, distances and graph bit for bit
emb0.astype(np.float32).tofile(out / "embedding.f32")
nb = run("neighbors", "mode=neighbors", f"emb={out / 'embedding.f32'}", f"n={N}", f"d={inputs.N_COMPS}", f"neighbors={K}")
idx = load(nb, "nn_idx.i32", np.int32).reshape(N, K)
dist = load(nb, "nn_dist.f64", np.float64).reshape(N, K)
assert np.array_equal(idx[:, 0], np.arange(N)) and np.all(dist[:, 0] == 0)
same("neighbors_index", idx[:, 1:])
same("neighbors_distance", dist[:, 1:].astype(np.float32))
conn = csr_sorted(nb, "conn", N)
same("connectivities_indptr", conn.indptr.astype(np.int64))
same("connectivities_indices", conn.indices.astype(np.int32))
same("connectivities_data", conn.data.astype(np.float32))
assert (conn != conn.T).nnz == 0 and conn.diagonal().sum() == 0
# end to end (the library's own pca in front): the lists agree for nearly every cell
own = load(c, "nn_idx.i32", np.int32).reshape(N, K)
assert (own == idx).all(axis=1).mean() > 0.97, "neighbours from the library's own embedding"

# the graph from degenerate lists
gi, gd = inputs.graph_lists()
gi.tofile(out / "graph_idx.i32")
gd.tofile(out / "graph_dist.f64")
gr = run("graph", "mode=graph", f"idx={out / 'graph_idx.i32'}", f"dist={out / 'graph_dist.f64'}", f"n={gi.shape[0]}", f"k={gi.shape[1]}")
gm = csr_sorted(gr, "conn", gi.shape[0])
same("graph_indptr", gm.indptr.astype(np.int64))
same("graph_indices", gm.indices.astype(np.int32))
same("graph_data", gm.data.astype(np.float32))

# ---- rank_genes_groups -----------------------------------------------------------------------
group.tofile(out / "labels.i32")
markers = pd.read_csv(ref / "markers.tsv", sep="\t", float_precision="round_trip")
for method in ("t-test", "wilcoxon"):
    tag = method.replace("-", "")
    m = run("markers_" + tag, "mode=markers", f"counts={out / 'counts.h5ad'}", f"labels={out / 'labels.i32'}",
            f"groups={inputs.N_GROUPS}", f"method={method}")
    same(f"markers_{tag}_gene", load(m, "markers_gene.i32", np.int32))
    same(f"markers_{tag}_scores", load(m, "markers_scores.f32", np.float32))
    same(f"markers_{tag}_logfoldchanges", load(m, "markers_logfoldchanges.f32", np.float32))
    table = markers[markers["method"] == method]
    for col, name in (("pval", "markers_pvals.f64"), ("pval_adj", "markers_pvals_adj.f64")):
        got, want = load(m, name, np.float64), floats(table[col])
        assert np.allclose(got, want, rtol=1e-10, atol=1e-300), (method, col, np.max(np.abs(got - want)))

# ---- pynndescent for the same seed -------------------------------------------------------------
for name, n_cells, dims, emb_seed in inputs.NND_CASES:
    x = inputs.embedding(n_cells, dims, emb_seed)
    x.tofile(out / f"nnd_{name}.f32")
    n_trees, n_iters = inputs.nnd_arguments(n_cells)
    for seed in inputs.NND_SEEDS:
        key = f"nnd_{name}_seed{seed}"
        r = run(key, "mode=neighbors", "search=pynndescent", "trace=1", f"seed={seed}", f"emb={out / f'nnd_{name}.f32'}",
                f"n={n_cells}", f"d={dims}", f"neighbors={K}")
        record = json.loads((r / "record.json").read_text())
        assert (record["n_trees"], record["n_iters"]) == (n_trees, n_iters), key
        assert f"{record['leaf_rows']}x{record['leaf_cols']}" == digests[key + "_leaves_shape"], key + ": number of leaves"
        same(key + "_leaves", load(r, "trace_leaf_array.i32", np.int32))
        same(key + "_index", load(r, "nn_idx.i32", np.int32))
        same(key + "_distance", load(r, "nn_dist.f64", np.float64).astype(np.float32))
        cm = csr_sorted(r, "conn", n_cells)
        same(key + "_connectivities_indices", cm.indices.astype(np.int32))
        same(key + "_connectivities_data", cm.data.astype(np.float32))
# the lists depend on the seed
a0 = load(out / "nnd_d50_seed0", "nn_idx.i32", np.int32)
a5 = load(out / "nnd_d50_seed5", "nn_idx.i32", np.int32)
assert not np.array_equal(a0, a5)
# and on the number of threads of the descent (scanpy.settings.n_jobs; 1 by default): the
# package's lists with four threads, from the second run of make_reference.py
threads4 = dict(line.split("\t") for line in (ref / "digests_threads4.tsv").read_text().splitlines())
r4 = run("nnd_d50_seed0_threads4", "mode=neighbors", "search=pynndescent", "seed=0", "descent_threads=4",
         f"emb={out / 'nnd_d50.f32'}", "n=2500", "d=50", f"neighbors={K}")
i4 = load(r4, "nn_idx.i32", np.int32)
assert hashlib.sha256(i4.tobytes()).hexdigest() == threads4["nnd_d50_seed0_index"], "lists with four descent threads"
assert hashlib.sha256(load(r4, "nn_dist.f64", np.float64).astype(np.float32).tobytes()).hexdigest() == threads4["nnd_d50_seed0_distance"]
assert not np.array_equal(i4, a0)
# fewer cells than items: the random fill of heaps the leaves cannot fill, and missing items
for name, n_cells, dims, emb_seed in inputs.NND_SMALL_CASES:
    inputs.small_embedding(n_cells, dims, emb_seed).tofile(out / f"nnd_{name}.f32")
    for seed in inputs.NND_SMALL_SEEDS:
        key = f"nnd_{name}_seed{seed}"
        r = run(key, "mode=neighbors", "search=pynndescent", "trace=1", f"seed={seed}", f"emb={out / f'nnd_{name}.f32'}",
                f"n={n_cells}", f"d={dims}", f"neighbors={K}")
        assert json.loads((r / "record.json").read_text())["random_fills"] > 0, key
        small = load(r, "nn_idx.i32", np.int32)
        same(key + "_index", small)
        same(key + "_distance", load(r, "nn_dist.f64", np.float64).astype(np.float32))
        assert int((small < 0).sum()) == int(digests[key + "_missing"]), key

# ---- per-gene sums with scanpy's number of numba threads ----------------------------------------
wide = inputs.wide_matrix()
ad.AnnData(wide).write_h5ad(out / "wide.h5ad")
tables = {t: pd.read_csv(ref / f"stripes{t}.tsv", sep="\t", float_precision="round_trip") for t in (1, 4)}
assert not np.array_equal(floats(tables[1]["mean"]), floats(tables[4]["mean"])), "the reference should depend on the threads"
for threads, table in tables.items():
    w = run(f"wide{threads}", "mode=meanvar", f"x={out / 'wide.h5ad'}", f"stripes={threads}")
    assert np.array_equal(load(w, "mean.f64", np.float64), floats(table["mean"])), f"means with {threads} stripes"
    assert np.array_equal(load(w, "scale_std.f64", np.float64), floats(table["std"])), f"std with {threads} stripes"

# ---- numpy's generator and sort, against the numpy of this environment --------------------------
for seed in (0, 1, 42, 2**32 - 1):
    for n in (1, 7, 1000):
        r = run(f"rng_{seed}_{n}", "mode=rng", f"seed={seed}", f"n={n}")
        rs = np.random.RandomState(seed)
        assert np.array_equal(load(r, "uint32.u32", np.uint32), rs.randint(0, 2**32, size=n, dtype=np.uint32))
        assert np.array_equal(load(r, "random_sample.f64", np.float64), np.random.RandomState(seed).random_sample(n))
        assert np.array_equal(load(r, "uniform_m1_1.f64", np.float64), np.random.RandomState(seed).uniform(-1, 1, n))
        assert np.array_equal(load(r, "randint_2.i64", np.int64), np.random.RandomState(seed).randint(0, 17, n))
        assert np.array_equal(load(r, "randint_5.i64", np.int64), np.random.RandomState(seed).randint(-2147483647, 2147483646, n))
        assert np.array_equal(load(r, "randint_8.i64", np.int64), np.random.RandomState(seed).randint(-5, 5000000000, n))
        assert np.array_equal(load(r, "standard_normal.f64", np.float64), np.random.RandomState(seed).standard_normal(n))
        assert np.array_equal(load(r, "permutation.i64", np.int64), np.random.RandomState(seed).permutation(n))
        assert np.array_equal(load(r, "choice_no_replace.i64", np.int64), np.random.RandomState(seed).choice(n, n // 2, replace=False))
rs = np.random.RandomState(8)
for k, v in enumerate([rs.randint(0, 4, 5000).astype(np.float64), np.round(rs.normal(size=3000), 1),
                       np.where(rs.uniform(size=4000) < 0.8, 0.0, rs.normal(size=4000))]):
    v.tofile(out / f"sort{k}.f64")
    s = run(f"sort{k}", "mode=argsort", f"in={out / f'sort{k}.f64'}")
    got = load(s, "argsort.i64", np.int64)
    assert np.array_equal(v[got], np.sort(v)), "argsort does not sort"
    # Equal values: the order is numpy's on processors without AVX-512. With AVX-512 numpy 1.26
    # sorts by another routine, which leaves equal values in another order (and so does scanpy for
    # tied scores on such a machine); the comparison is skipped there.
    import numpy.core._multiarray_umath as um
    if not um.__cpu_features__.get("AVX512_SKX", False):
        assert np.array_equal(got, np.argsort(v)), "argsort: the order of equal values is not numpy's"

print("scanpy_compat: all checks passed; pca library-to-scanpy", library_to_scanpy, "scanpy between seeds", scanpy_between_seeds)
