#!/usr/bin/env python3
"""Step-by-step comparison of the library's scanpy-style RNA chain with files written by scanpy.

  compare_scanpy_rna.py --export DIR [--chain DIR] [--neighbors DIR --seed S] [--markers-ttest DIR]
      [--markers-wilcoxon DIR] [--out table.tsv]

  --export     directory written by export_scanpy_rna.py
  --chain      probe output of mode=chain on the export's counts.h5ad
  --neighbors  probe output of mode=neighbors on the export's embedding pca_seed<S>.npy
  --markers-*  probe output of mode=markers with the export's labels

One row per quantity: values compared, values that are not bit-identical, largest absolute and
relative difference; for sets and lists, the items that agree.
"""
import argparse
import json
import os
import sys

import numpy as np

rows = []


def add(step, what, n, n_diff, max_abs="", max_rel="", note=""):
    def fmt(v):
        return v if isinstance(v, str) else f"{v:.3e}"
    rows.append((step, what, str(n), str(n_diff), fmt(max_abs), fmt(max_rel), note))


def numeric(step, what, got, ref, note=""):
    got = np.asarray(got)
    ref = np.asarray(ref)
    if got.shape != ref.shape:
        add(step, what, ref.size, "shape", note=f"shapes {got.shape} vs {ref.shape}")
        return
    g = got.astype(np.float64).ravel()
    r = ref.astype(np.float64).ravel()
    both_nan = np.isnan(g) & np.isnan(r)
    same = (g == r) | both_nan
    one_nan = np.isnan(g) ^ np.isnan(r)
    d = np.abs(g - r)
    d[both_nan] = 0
    ok = ~one_nan & ~both_nan
    max_abs = float(d[ok].max()) if ok.any() else 0.0
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = d / np.abs(r)
    rel_ok = ok & (r != 0)
    max_rel = float(rel[rel_ok].max()) if rel_ok.any() else 0.0
    extra = f"{int(one_nan.sum())} NaN on one side only" if one_nan.any() else ""
    add(step, what, r.size, int((~same).sum()), max_abs, max_rel, "; ".join(x for x in (note, extra) if x))


def load(d, name, dtype):
    return np.fromfile(os.path.join(d, name), dtype=dtype)


def csr_rows(indptr, indices, data):
    out = []
    for i in range(len(indptr) - 1):
        a, b = indptr[i], indptr[i + 1]
        order = np.argsort(indices[a:b], kind="stable")
        out.append((indices[a:b][order], data[a:b][order]))
    return out


def graph(step, what, got, ref):
    n = len(ref)
    same_rows = 0
    edges_ref = edges_common = 0
    max_abs = 0.0
    n_values = n_diff = 0
    for (gi, gd), (ri, rd) in zip(got, ref):
        edges_ref += len(ri)
        common, ia, ib = np.intersect1d(gi, ri, return_indices=True)
        edges_common += len(common)
        if len(common):
            d = np.abs(gd[ia].astype(np.float64) - rd[ib].astype(np.float64))
            max_abs = max(max_abs, float(d.max()))
            n_values += len(common)
            n_diff += int((gd[ia] != rd[ib]).sum())
        if len(gi) == len(ri) and np.array_equal(gi, ri):
            same_rows += 1
    edges_got = sum(len(g[0]) for g in got)
    add(step, what + ": stored entries", edges_ref, edges_ref - edges_common, note=f"library has {edges_got}, scanpy {edges_ref}, in both {edges_common}; rows with the same entries {same_rows} of {n}")
    add(step, what + ": weights of common entries", n_values, n_diff, max_abs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--export", required=True)
    ap.add_argument("--chain")
    ap.add_argument("--neighbors")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--markers-ttest")
    ap.add_argument("--markers-wilcoxon")
    ap.add_argument("--out")
    args = ap.parse_args()
    e = args.export
    rec = json.load(open(os.path.join(e, "record.json")))
    n, g = rec["n_cells"], rec["n_genes"]
    seed = args.seed

    if args.chain:
        c = args.chain
        numeric("normalize_total", "values", load(c, "norm_data.f32", np.float32), np.load(f"{e}/norm_data.npy"))
        numeric("normalize_total", "per-cell factor", load(c, "norm_factor.f32", np.float32), np.load(f"{e}/norm_factor.npy"))
        numeric("log1p", "values", load(c, "log_data.f32", np.float32), np.load(f"{e}/log_data.npy"))
        for tag in ("default", "top2000"):
            step = "highly_variable_genes seurat" + ("" if tag == "default" else ", n_top_genes=2000")
            mine = "default" if tag == "default" else "top"   # the probe's file names (ntop=2000 is its default)
            numeric(step, "means", load(c, f"hvg_{mine}_means.f64", np.float64), np.load(f"{e}/hvg_{tag}_means.npy"))
            numeric(step, "dispersions", load(c, f"hvg_{mine}_dispersions.f64", np.float64), np.load(f"{e}/hvg_{tag}_dispersions.npy"))
            numeric(step, "dispersions_norm", load(c, f"hvg_{mine}_dispersions_norm.f64", np.float64), np.load(f"{e}/hvg_{tag}_dispersions_norm.npy"))
            a = load(c, f"hvg_{mine}_highly_variable.u8", np.uint8)
            b = np.load(f"{e}/hvg_{tag}_highly_variable.npy")
            add(step, "selected genes", int(b.sum()), int((a != b).sum()), note=f"library {int(a.sum())}, scanpy {int(b.sum())}, in both {int((a & b).sum())}")
        step = "highly_variable_genes seurat_v3, n_top_genes=2000"
        if os.path.exists(f"{c}/hvg_v3_means.f64"):
            numeric(step, "means", load(c, "hvg_v3_means.f64", np.float64), np.load(f"{e}/hvg_v3_means.npy"))
            numeric(step, "variances", load(c, "hvg_v3_variances.f64", np.float64), np.load(f"{e}/hvg_v3_variances.npy"))
            numeric(step, "variances_norm", load(c, "hvg_v3_variances_norm.f64", np.float64), np.load(f"{e}/hvg_v3_variances_norm.npy"))
            a = load(c, "hvg_v3_highly_variable.u8", np.uint8)
            b = np.load(f"{e}/hvg_v3_highly_variable.npy")
            add(step, "selected genes", int(b.sum()), int((a != b).sum()), note=f"library {int(a.sum())}, scanpy {int(b.sum())}, in both {int((a & b).sum())}")
            ra = load(c, "hvg_v3_rank.f64", np.float64)
            rb = np.load(f"{e}/hvg_v3_highly_variable_rank.npy")
            both = ~np.isnan(ra) & ~np.isnan(rb)
            add(step, "rank of selected genes (order)", int((~np.isnan(rb)).sum()), int(((ra != rb) & both).sum()) + int((np.isnan(ra) ^ np.isnan(rb)).sum()))
        if os.path.exists(f"{c}/scale_mean.f64") and os.path.exists(f"{e}/scale_mean.npy"):
            numeric("scale", "mean", load(c, "scale_mean.f64", np.float64), np.load(f"{e}/scale_mean.npy"))
            numeric("scale", "std", load(c, "scale_std.f64", np.float64), np.load(f"{e}/scale_std.npy"))
            if os.path.exists(f"{e}/scaled_hvg.npy"):
                ref = np.load(f"{e}/scaled_hvg.npy")
                got = load(c, "scaled_hvg.f64", np.float64)
                if got.size == ref.size:
                    numeric("scale", "scaled values of the selected genes", got.reshape(ref.shape), ref)
        if os.path.exists(f"{c}/pca.f64"):
            ref = np.load(f"{e}/pca_seed{seed}.npy")
            got = load(c, "pca.f64", np.float64).reshape(ref.shape).astype(np.float32)
            signs = np.sign((got.astype(np.float64) * ref.astype(np.float64)).sum(axis=0))
            add("pca", "components with the same sign", ref.shape[1], int((signs < 0).sum()))
            numeric("pca", "embedding (single precision), signs as returned", got, ref)
            d = np.abs(got.astype(np.float64) * signs - ref.astype(np.float64))
            scale = np.abs(ref).max(axis=0)
            add("pca", "embedding, per component, signs aligned: largest difference", ref.shape[1], int((d.max(axis=0) > 0).sum()),
                float(d.max()), float((d.max(axis=0) / scale).max()), note="relative to the component's largest value; worst component "
                + str(int(np.argmax(d.max(axis=0) / scale)) + 1))
            numeric("pca", "variance", load(c, "pca_variance.f64", np.float64), np.load(f"{e}/pca_variance_seed{seed}.npy"))
            numeric("pca", "variance ratio", load(c, "pca_variance_ratio.f64", np.float64), np.load(f"{e}/pca_variance_ratio_seed{seed}.npy"))
            refc = np.load(f"{e}/pca_components_seed{seed}.npy")
            gotc = load(c, "pca_components.f64", np.float64)
            if gotc.size == refc.size:
                numeric("pca", "loadings", gotc.reshape(refc.shape), refc)
        if os.path.exists(f"{c}/nn_idx.i32"):
            neighbours("neighbors (library chain end to end)", c, e, seed, n)

    if args.neighbors:
        neighbours("neighbors (on scanpy's embedding)", args.neighbors, e, seed, n)
        d = args.neighbors
        if os.path.exists(f"{d}/suite_fuzzy_indptr.i64"):
            ref = csr_rows(np.load(f"{e}/connectivities_indptr_seed{seed}.npy"), np.load(f"{e}/connectivities_indices_seed{seed}.npy"),
                           np.load(f"{e}/connectivities_data_seed{seed}.npy"))
            got = csr_rows(load(d, "suite_fuzzy_indptr.i64", np.int64), load(d, "suite_fuzzy_indices.i32", np.int32), load(d, "suite_fuzzy_data.f32", np.float32))
            graph("the suite's --graph fuzzy on the same lists", "graph", got, ref)

    for tag, d in (("ttest", args.markers_ttest), ("wilcoxon", args.markers_wilcoxon)):
        if not d:
            continue
        step = "rank_genes_groups " + ("t-test (default)" if tag == "ttest" else "wilcoxon")
        ref_gene = np.load(f"{e}/markers_{tag}_gene.npy")
        order = np.load(f"{e}/marker_group_order.npy")  # scanpy's groups are in text order
        got_gene = load(d, "markers_gene.i32", np.int32).reshape(-1, g)[order]
        add(step, "rows: gene at each position", ref_gene.size, int((got_gene != ref_gene).sum()),
            note=f"{ref_gene.shape[0]} groups x {g} genes")
        for col, dtype in (("scores", np.float32), ("logfoldchanges", np.float32), ("pvals", np.float64), ("pvals_adj", np.float64)):
            ref = np.load(f"{e}/markers_{tag}_{col}.npy")
            got = load(d, f"markers_{col}.{'f32' if dtype == np.float32 else 'f64'}", dtype).reshape(-1, g)[order]
            # compare gene by gene, so that a different order of equal scores does not count
            ref_by_gene = np.empty_like(ref)
            got_by_gene = np.empty_like(got)
            for k in range(ref.shape[0]):
                ref_by_gene[k, ref_gene[k]] = ref[k]
                got_by_gene[k, got_gene[k]] = got[k]
            numeric(step, col + " (gene by gene)", got_by_gene, ref_by_gene)

    header = ("step", "quantity", "compared", "not_identical", "max_abs_diff", "max_rel_diff", "note")
    lines = ["\t".join(header)] + ["\t".join(r) for r in rows]
    text = "\n".join(lines) + "\n"
    if args.out:
        with open(args.out, "w") as f:
            f.write(text)
    sys.stdout.write(text)


def neighbours(step, d, e, seed, n):
    ref_indptr = np.load(f"{e}/distances_indptr_seed{seed}.npy")
    ref_idx = np.load(f"{e}/distances_indices_seed{seed}.npy")
    ref_dist = np.load(f"{e}/distances_data_seed{seed}.npy")
    per_row = np.diff(ref_indptr)
    k_ref = int(per_row[0])
    got_idx = load(d, "nn_idx.i32", np.int32).reshape(n, -1)
    got_dist = load(d, "nn_dist.f64", np.float64).reshape(n, -1)
    k = got_idx.shape[1]
    if not np.all(per_row == k_ref):
        add(step, "lists", n, "n/a", note="scanpy's rows have different lengths")
        return
    ref_idx = ref_idx.reshape(n, k_ref)
    ref_dist = ref_dist.reshape(n, k_ref)
    if k_ref == k - 1:
        # exact search: scanpy's stored matrix leaves the cell itself out
        self_first = int((got_idx[:, 0] == np.arange(n)).sum())
        got_o, got_d = got_idx[:, 1:], got_dist[:, 1:]
        ref_o, ref_d = ref_idx, ref_dist
        note = f"{k - 1} other cells per cell; library lists start with the cell itself in {self_first} of {n}"
    else:
        # approximate search: scanpy stores k + 1 items per cell, the cell itself among them
        ref_order = np.argsort(ref_dist, axis=1, kind="stable")
        ref_o = np.take_along_axis(ref_idx, ref_order, axis=1)[:, :k]
        ref_d = np.take_along_axis(ref_dist, ref_order, axis=1)[:, :k]
        got_o, got_d = got_idx, got_dist
        note = f"{k} items per cell (the cell itself included), from scanpy's {k_ref} stored per cell"
    same_list = (got_o == ref_o).all(axis=1)
    same_set = np.array([set(a) == set(b) for a, b in zip(got_o, ref_o)])
    add(step, "cells with the same list, in order", n, int((~same_list).sum()), note=note + f"; same set {int(same_set.sum())}")
    eq = got_o == ref_o
    dd = np.abs(got_d - ref_d)[eq]
    positive = ref_d[eq] > 0
    add(step, "distances of the same neighbours", int(eq.sum()), int((got_d[eq] != ref_d[eq]).sum()), float(dd.max()) if dd.size else 0.0,
        float((dd[positive] / ref_d[eq][positive]).max()) if positive.any() else 0.0)
    a32 = got_d.astype(np.float32)
    b32 = ref_d.astype(np.float32)
    add(step, "distances rounded to single precision (what the graph reads)", int(eq.sum()), int((a32[eq] != b32[eq]).sum()))
    if os.path.exists(f"{d}/conn_indptr.i64"):
        ref = csr_rows(np.load(f"{e}/connectivities_indptr_seed{seed}.npy"), np.load(f"{e}/connectivities_indices_seed{seed}.npy"),
                       np.load(f"{e}/connectivities_data_seed{seed}.npy"))
        got = csr_rows(load(d, "conn_indptr.i64", np.int64), load(d, "conn_indices.i32", np.int32), load(d, "conn_data.f32", np.float32))
        graph(step, "connectivities", got, ref)


if __name__ == "__main__":
    sys.exit(main())
