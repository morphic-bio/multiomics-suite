#!/usr/bin/env python3
"""The library's chain against a finished run of the Python reference chain (its exported tables).

  compare_reference_run.py --export RUN/export --h5mu FILE [--mod rna] --probe PROBE --work DIR [--seed S]

RUN/export is the export directory of a reference run whose RNA route is scanpy at its defaults
(normalize_total, log1p, highly_variable_genes, scale, pca, neighbors, rank_genes_groups on the
log-normalized values, groups = its RNA clusters). Read from it: 01_doublets_qc/cells_kept.txt,
02_rna/genes_after_filter.txt, hvg_table.tsv, scale_mean_std.tsv, pca_embedding.tsv,
rna_nn_lists_ordered.tsv, rna_nn_lists_ordered_dist.tsv, rna_connectivities_graph.tsv,
rna_clusters.tsv, 08_markers/rna_markers_by_leiden.tsv. The counts of the kept cells and genes are
taken from the packaged object and given to the probe; nothing else of the run is given to it,
except its embedding for the rows marked "on the run's embedding" and its clusters for the markers.

The tables hold single-precision values with 9 significant digits (exact) and double-precision
values with 17 (exact), except the P values of the marker table (9 digits).
"""
import argparse
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--export", required=True)
    ap.add_argument("--h5mu", required=True)
    ap.add_argument("--mod", default="rna")
    ap.add_argument("--probe", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    import anndata as ad
    import mudata as md

    e = args.export
    os.makedirs(args.work, exist_ok=True)
    cells = [l.strip() for l in open(f"{e}/01_doublets_qc/cells_kept.txt") if l.strip()]
    genes = [l.strip() for l in open(f"{e}/02_rna/genes_after_filter.txt") if l.strip()]
    a = md.read_h5mu(args.h5mu).mod[args.mod]
    if "counts" in a.layers:
        a.X = a.layers["counts"]
    if not set(cells) <= set(a.obs_names):
        cells = [c.split("-")[0] for c in cells]
    if not set(genes) <= set(a.var_names):
        for col in a.var.columns:
            if set(genes) <= set(a.var[col].astype(str)):
                a.var_names = a.var[col].astype(str).to_numpy()
                break
    a = a[cells, genes]
    counts = sp.csr_matrix(a.X).astype(np.float32)
    counts.sort_indices()
    counts.eliminate_zeros()
    n, g = counts.shape
    ad.AnnData(X=counts, obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=genes)).write_h5ad(f"{args.work}/counts.h5ad")
    rows = [("step", "quantity", "compared", "not_identical", "max_abs_diff", "note")]

    def run(name, *a_):
        out = f"{args.work}/{name}"
        subprocess.run([args.probe, f"out={out}"] + list(a_), check=True)
        return out

    def load(d, name, dtype):
        return np.fromfile(os.path.join(d, name), dtype=dtype)

    c = run("chain", "mode=chain", f"counts={args.work}/counts.h5ad", f"seed={args.seed}")

    hv = pd.read_csv(f"{e}/02_rna/hvg_table.tsv", sep="\t", float_precision="round_trip")
    assert list(hv["gene"]) == genes
    for col, mine, single in (("means", "hvg_default_means.f64", False), ("dispersions", "hvg_default_dispersions.f64", False),
                              ("dispersions_norm", "hvg_default_dispersions_norm.f64", True)):
        got = load(c, mine, np.float64)
        ref = hv[col].to_numpy(np.float64)
        if single:  # the run stores the standardized dispersion in single precision
            got = got.astype(np.float32).astype(np.float64)
        same = (got == ref) | (np.isnan(got) & np.isnan(ref))
        rows.append(("highly_variable_genes", col + (" (single precision)" if single else ""), g, int((~same).sum()),
                     f"{np.nanmax(np.abs(got - ref)):.3e}", ""))
    sel = load(c, "hvg_default_highly_variable.u8", np.uint8).astype(bool)
    ref_sel = hv["highly_variable"].to_numpy(bool)
    rows.append(("highly_variable_genes", "selected genes", int(ref_sel.sum()), int((sel != ref_sel).sum()), "", f"library {int(sel.sum())}, run {int(ref_sel.sum())}"))

    sc_tab = pd.read_csv(f"{e}/02_rna/scale_mean_std.tsv", sep="\t", float_precision="round_trip")
    for col, mine in (("mean", "scale_mean.f64"), ("std", "scale_std.f64")):
        got = load(c, mine, np.float64)
        ref = sc_tab[col].to_numpy(np.float64)
        rows.append(("scale", col, g, int((got != ref).sum()), f"{np.abs(got - ref).max():.3e}", ""))

    emb_tab = pd.read_csv(f"{e}/02_rna/pca_embedding.tsv", sep="\t", float_precision="round_trip", index_col=0)
    ref_emb = emb_tab.to_numpy(np.float64).astype(np.float32)
    got_emb = load(c, "pca.f64", np.float64).reshape(n, -1).astype(np.float32)
    signs = np.sign((got_emb.astype(np.float64) * ref_emb.astype(np.float64)).sum(axis=0))
    rows.append(("pca", "components with the same sign", ref_emb.shape[1], int((signs < 0).sum()), "", ""))
    rows.append(("pca", "embedding (single precision)", ref_emb.size, int((got_emb != ref_emb).sum()),
                 f"{np.abs(got_emb.astype(np.float64) - ref_emb.astype(np.float64)).max():.3e}", ""))

    ref_idx = np.loadtxt(f"{e}/02_rna/rna_nn_lists_ordered.tsv", dtype=np.int64, delimiter="\t")
    ref_dist = np.loadtxt(f"{e}/02_rna/rna_nn_lists_ordered_dist.tsv", dtype=np.float64, delimiter="\t").astype(np.float32)
    graph_ref = pd.read_csv(f"{e}/02_rna/rna_connectivities_graph.tsv", sep="\t", float_precision="round_trip")
    ref_w = sp.csr_matrix((graph_ref["weight"].to_numpy(np.float64).astype(np.float32), (graph_ref["i"], graph_ref["j"])), shape=(n, n))

    def neighbours(label, d):
        idx = load(d, "nn_idx.i32", np.int32).reshape(n, -1)
        dist = load(d, "nn_dist.f64", np.float64).reshape(n, -1).astype(np.float32)
        if ref_idx.shape[1] == idx.shape[1] - 1:
            idx, dist = idx[:, 1:], dist[:, 1:]
        same = (idx == ref_idx).all(axis=1)
        eq = idx == ref_idx
        rows.append((label, "cells with the same list, in order", n, int((~same).sum()), "", f"{ref_idx.shape[1]} other cells per cell"))
        rows.append((label, "distances of the same neighbours (single precision)", int(eq.sum()), int((dist[eq] != ref_dist[eq]).sum()),
                     f"{np.abs(dist[eq].astype(np.float64) - ref_dist[eq].astype(np.float64)).max():.3e}", ""))
        w = sp.csr_matrix((load(d, "conn_data.f32", np.float32), load(d, "conn_indices.i32", np.int32), load(d, "conn_indptr.i64", np.int64)), shape=(n, n))
        only = (w != 0).astype(np.int8) - (ref_w != 0).astype(np.int8)
        only.eliminate_zeros()
        common = w.multiply(ref_w != 0)
        common_ref = ref_w.multiply(w != 0)
        diff = (common - common_ref)
        diff.eliminate_zeros()
        rows.append((label, "graph: stored entries", ref_w.nnz, int(only.nnz), "", f"library {w.nnz}, run {ref_w.nnz}"))
        rows.append((label, "graph: weights of common entries", int((common != 0).nnz), int(diff.nnz), f"{(np.abs(diff.data).max() if diff.nnz else 0.0):.3e}", ""))

    neighbours("neighbors, library chain end to end", c)
    ref_emb.tofile(f"{args.work}/run_embedding.f32")
    search = "exact" if n < 8192 else "pynndescent"
    nb = run("neighbors", "mode=neighbors", f"search={search}", f"seed={args.seed}", f"emb={args.work}/run_embedding.f32", f"n={n}", f"d={ref_emb.shape[1]}")
    neighbours("neighbors, on the run's embedding", nb)

    clusters = pd.read_csv(f"{e}/02_rna/rna_clusters.tsv", sep="\t")
    labels = clusters["cluster"].to_numpy(np.int32)
    labels.tofile(f"{args.work}/labels.i32")
    k = int(labels.max()) + 1
    m = run("markers", "mode=markers", f"counts={args.work}/counts.h5ad", f"labels={args.work}/labels.i32", f"groups={k}")
    mk = pd.read_csv(f"{e}/08_markers/rna_markers_by_leiden.tsv", sep="\t", float_precision="round_trip")
    index = {name: i for i, name in enumerate(genes)}
    got_gene = load(m, "markers_gene.i32", np.int32).reshape(k, g)
    got = {"scores": load(m, "markers_scores.f32", np.float32).reshape(k, g), "logfoldchanges": load(m, "markers_logfoldchanges.f32", np.float32).reshape(k, g),
           "pvals": load(m, "markers_pvals.f64", np.float64).reshape(k, g), "pvals_adj": load(m, "markers_pvals_adj.f64", np.float64).reshape(k, g)}
    wrong_rows = 0
    worst = {col: 0.0 for col in got}
    different = {col: 0 for col in got}
    for name, table in mk.groupby("group", sort=False):
        grp = int(name)
        ref_gene = np.array([index[x] for x in table["feature"]], dtype=np.int32)
        wrong_rows += int((ref_gene != got_gene[grp]).sum())
        for col in got:
            ref = table[col].to_numpy(np.float64)
            by_gene_ref = np.empty(g); by_gene_ref[ref_gene] = ref
            by_gene_got = np.empty(g); by_gene_got[got_gene[grp]] = got[col][grp]
            if col in ("scores", "logfoldchanges"):
                different[col] += int((by_gene_got.astype(np.float32) != by_gene_ref.astype(np.float32)).sum())
                worst[col] = max(worst[col], float(np.abs(by_gene_got - by_gene_ref).max()))
            else:
                with np.errstate(divide="ignore", invalid="ignore"):
                    rel = np.abs(by_gene_got - by_gene_ref) / np.abs(by_gene_ref)
                rel[by_gene_ref == 0] = np.abs(by_gene_got[by_gene_ref == 0])
                different[col] += int((rel > 1e-8).sum())
                worst[col] = max(worst[col], float(np.nanmax(rel)))
    rows.append(("rank_genes_groups (t-test)", "rows: gene at each position", len(mk), wrong_rows, "", f"{k} groups x {g} genes"))
    rows.append(("rank_genes_groups (t-test)", "scores (single precision)", len(mk), different["scores"], f"{worst['scores']:.3e}", ""))
    rows.append(("rank_genes_groups (t-test)", "fold changes (single precision)", len(mk), different["logfoldchanges"], f"{worst['logfoldchanges']:.3e}", ""))
    rows.append(("rank_genes_groups (t-test)", "P (table has 9 digits): relative difference above 1e-8", len(mk), different["pvals"], f"{worst['pvals']:.3e}", "largest relative difference"))
    rows.append(("rank_genes_groups (t-test)", "adjusted P (9 digits): relative difference above 1e-8", len(mk), different["pvals_adj"], f"{worst['pvals_adj']:.3e}", "largest relative difference"))
    text = "\n".join("\t".join(str(v) for v in r) for r in rows) + "\n"
    with open(f"{args.work}/table.tsv", "w") as f:
        f.write(text)
    sys.stdout.write(text)


if __name__ == "__main__":
    sys.exit(main())
