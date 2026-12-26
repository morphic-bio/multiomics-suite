#!/usr/bin/env python3
"""How far are the suite's existing options from scanpy's rules? (Measurement for the wiring.)

  compare_suite_options.py --export DIR [--chain DIR] [--neighbors DIR --seed S] [--markers-wilcoxon DIR]

The probe directories must have been written with suite=yes. One row per quantity.
"""
import argparse
import json
import os
import sys

import numpy as np


def load(d, name, dtype):
    return np.fromfile(os.path.join(d, name), dtype=dtype)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--export", required=True)
    ap.add_argument("--chain")
    ap.add_argument("--neighbors")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--markers-wilcoxon")
    args = ap.parse_args()
    e = args.export
    rec = json.load(open(os.path.join(e, "record.json")))
    n, g = rec["n_cells"], rec["n_genes"]
    rows = [("existing option", "against scanpy's", "compared", "not_identical", "max_abs_diff", "max_rel_diff", "note")]

    if args.chain:
        c = args.chain
        ref = np.log1p(np.load(f"{e}/norm10k_data.npy"))
        got = load(c, "suite_shifted_log_10k.f32", np.float32)
        d = np.abs(got.astype(np.float64) - ref.astype(np.float64))
        rows.append(("--rna-norm shifted-log (target 10,000)", "normalize_total(target_sum=1e4) + log1p", ref.size, int((got != ref).sum()),
                     f"{d.max():.3e}", f"{(d / np.abs(ref)).max():.3e}", "single-precision values"))
        hv = np.load(f"{e}/hvg_v3_highly_variable.npy").astype(bool)
        rank_ref = np.load(f"{e}/hvg_v3_highly_variable_rank.npy")
        for tag, label in (("direct", "--rna-hvg vst (--rna-hvg-fit direct)"), ("interpolated", "--rna-hvg vst --rna-hvg-fit interpolated")):
            rank = load(c, f"suite_vst_{tag}_rank.i64", np.int64)
            sel = rank >= 0
            same_rank = int(((rank == rank_ref) & hv & sel).sum())
            rows.append((label, "highly_variable_genes(flavor='seurat_v3', n_top_genes=2000)", int(hv.sum()), int(hv.sum() - (sel & hv).sum()), "", "",
                         f"genes in both {int((sel & hv).sum())}; with the same rank {same_rank}"))

    if args.neighbors:
        d = args.neighbors
        s = args.seed
        ref_idx = np.load(f"{e}/distances_indices_seed{s}.npy")
        ref_dist = np.load(f"{e}/distances_data_seed{s}.npy")
        per_row = np.diff(np.load(f"{e}/distances_indptr_seed{s}.npy"))
        idx = load(d, "suite_knn_idx.i32", np.int32).reshape(n, -1)
        dist = load(d, "suite_knn_dist.f32", np.float32).reshape(n, -1)
        k = idx.shape[1]
        if np.all(per_row == k):
            ref_idx = ref_idx.reshape(n, k)
            ref_dist = ref_dist.reshape(n, k)
            same = (idx == ref_idx).all(axis=1)
            eq = idx == ref_idx
            dd = np.abs(dist.astype(np.float64) - ref_dist)[eq]
            rows.append((f"--knn-method exact --knn-k {k}", f"neighbors(n_neighbors={k + 1}), exact search: lists", n, int((~same).sum()), "", "", "cells whose list differs"))
            rows.append((f"--knn-method exact --knn-k {k}", "distances of the same neighbours (single precision)", int(eq.sum()),
                         int((dist[eq] != ref_dist.astype(np.float32)[eq]).sum()), f"{dd.max():.3e}", f"{(dd / ref_dist[eq]).max():.3e}", ""))
        else:
            # approximate search in scanpy: compare the sets with the exact lists
            width = int(per_row[0])
            ref_idx = ref_idx.reshape(n, width)
            ref_dist = ref_dist.reshape(n, width)
            order = np.argsort(ref_dist, axis=1, kind="stable")
            ref_sorted = np.take_along_axis(ref_idx, order, axis=1)
            shared = []
            for i in range(n):
                others = [j for j in ref_sorted[i] if j != i][:k]
                shared.append(len(set(others) & set(idx[i])) / k)
            shared = np.asarray(shared)
            rows.append((f"--knn-method exact --knn-k {k}", f"neighbors(n_neighbors={k + 1}), approximate search (pynndescent): the {k} other cells", n,
                         int((shared < 1).sum()), "", "", f"cells whose set differs; mean shared fraction {shared.mean():.6f} (recall of scanpy's search)"))

    if args.markers_wilcoxon:
        d = args.markers_wilcoxon
        ref_gene = np.load(f"{e}/markers_wilcoxon_gene.npy")
        order = np.load(f"{e}/marker_group_order.npy")
        groups = ref_gene.shape[0]
        for col, mine, what in (("scores", "suite_wilcoxon_z.f64", "z"), ("logfoldchanges", "suite_wilcoxon_logfc.f64", "log fold change"),
                                ("pvals", "suite_wilcoxon_pval.f64", "P"), ("pvals_adj", "suite_wilcoxon_padj.f64", "adjusted P")):
            ref = np.load(f"{e}/markers_wilcoxon_{col}.npy").astype(np.float64)
            got = load(d, mine, np.float64).reshape(groups, g)[order]
            by_gene = np.empty_like(ref)
            for k in range(groups):
                by_gene[k, ref_gene[k]] = ref[k]
            dd = np.abs(got - by_gene)
            finite = np.isfinite(dd)
            with np.errstate(divide="ignore", invalid="ignore"):
                rel = dd / np.abs(by_gene)
            relmax = np.nanmax(np.where(np.isfinite(rel), rel, np.nan))
            rows.append(("--markers wilcoxon, no tie correction, all genes", f"rank_genes_groups(method='wilcoxon'): {what}", ref.size,
                         int((got.astype(np.float32) != by_gene.astype(np.float32)).sum()) if col in ("scores", "logfoldchanges") else int((got != by_gene).sum()),
                         f"{dd[finite].max():.3e}", f"{relmax:.3e}", "compared in single precision" if col in ("scores", "logfoldchanges") else ""))

    sys.stdout.write("\n".join("\t".join(str(v) for v in r) for r in rows) + "\n")


if __name__ == "__main__":
    sys.exit(main())
