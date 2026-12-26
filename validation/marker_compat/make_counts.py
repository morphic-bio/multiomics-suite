#!/usr/bin/env python3
"""Constructed counts for analysis/tests/python/test_marker_compat.py: 800 cells in three groups (A 400, B 240,
C 160), 90 genes and 140 peaks with group effects, and peaks with a count in exactly 17 to 22 cells of group A and in
few other cells, so that their detection fraction in A is 0.0425 to 0.055 (19 of 400 is 0.0475, a half in the third
decimal). The test builds the same matrices with the same generator; this script writes them for the R export.
usage: make_counts.py DIR   (writes rna_counts.tsv and atac_counts.tsv as cell, feature, count, 0-based; groups.tsv)"""
import sys
from pathlib import Path

import numpy as np

N, N_GENES, N_PEAKS, SEED = 800, 90, 140, 19
GROUPS = ["A"] * 400 + ["B"] * 240 + ["C"] * 160
EDGE_CELLS = [17, 18, 19, 20, 21, 22, 19, 19]     # cells of A with a count, for the last eight peaks


def make_counts():
    rng = np.random.RandomState(SEED)
    g = np.array([0] * 400 + [1] * 240 + [2] * 160)
    depth = np.exp(rng.normal(0.0, 0.4, N))
    gene_rate = rng.gamma(1.0, 1.5, (3, N_GENES))
    gene_rate[1:] = gene_rate[0] * np.exp(rng.normal(0.0, 0.5, (2, N_GENES)))
    rna = rng.poisson(depth[:, None] * gene_rate[g])
    rna[:, 0] += 1                                    # every cell has RNA counts
    n_free = N_PEAKS - len(EDGE_CELLS)
    peak_rate = rng.gamma(0.6, 0.25, (3, n_free))
    peak_rate[1:] = peak_rate[0] * np.exp(rng.normal(0.0, 0.7, (2, n_free)))
    atac = np.zeros((N, N_PEAKS), dtype=np.int64)
    atac[:, :n_free] = rng.poisson(depth[:, None] * peak_rate[g])
    for j, k in enumerate(EDGE_CELLS):                # counts in k cells of A and in 3 + j cells outside it
        atac[rng.choice(400, k, replace=False), n_free + j] = 1 + rng.poisson(0.5, k)
        atac[400 + rng.choice(400, 3 + j, replace=False), n_free + j] = 1
    return rna.astype(np.int64), atac


if __name__ == "__main__":
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    rna, atac = make_counts()
    for name, x in (("rna", rna), ("atac", atac)):
        cell, feature = np.nonzero(x)
        with open(out / f"{name}_counts.tsv", "w") as f:
            for c, j in zip(cell, feature):
                f.write(f"{c}\t{j}\t{x[c, j]}\n")
    (out / "groups.tsv").write_text("".join(f"cell{i}\t{g}\n" for i, g in enumerate(GROUPS)))
    print(rna.shape, int(rna.sum()), atac.shape, int(atac.sum()), [int((atac[:400, -8 + j] > 0).sum()) for j in range(8)])
