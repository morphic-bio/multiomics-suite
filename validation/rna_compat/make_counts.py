"""Constructed RNA counts for the rna_compat test: 200 cells in five groups, 300 genes.

usage: make_counts.py OUT_DIR   (writes counts.tsv: cell, gene, count; 0-based; one line per non-zero)

Gene rates span 0.02 to 20 counts per cell, so the fit of variance on mean is used below and above
one count per cell. The five groups have different sizes and each raises its own block of 30 genes
by its own factor, so that the leading components are well separated. The last 40 genes have
counts in one cell of the smallest group only, each a different count: ScaleData clips them at 10,
and they keep a negative mean that the choice of centring acts on.
"""
import sys
from pathlib import Path

import numpy as np

out = Path(sys.argv[1])
rng = np.random.default_rng(20261013)
n_cells, n_genes, n_groups = 200, 300, 5
group = np.repeat(np.arange(n_groups), [70, 50, 40, 25, 15])
rate = np.exp(rng.uniform(np.log(0.02), np.log(20.0), n_genes))
rate[260:] = 0.0                                   # the last 40 genes: counts in one cell only
depth = np.exp(rng.normal(0.0, 0.25, n_cells))
mu = depth[:, None] * rate[None, :]
for g, factor in enumerate([9.0, 7.0, 5.0, 4.0, 3.0]):
    mu[np.ix_(group == g, np.arange(30 * g, 30 * (g + 1)))] *= factor
# overdispersion that grows with the mean, so that high-mean genes are among the variable ones
shape = 1.0 / (0.05 + 0.4 * rng.uniform(size=n_genes))
counts = rng.poisson(rng.gamma(shape[None, :], mu / shape[None, :] + 1e-300))
small = np.flatnonzero(group == n_groups - 1)
for j in range(260, n_genes):
    counts[small[(j * 7) % len(small)], j] = j - 258   # 2 to 41: no two of these genes have the same counts
with open(out / "counts.tsv", "w") as f:
    for i, j in zip(*np.nonzero(counts)):
        f.write(f"{i}\t{j}\t{counts[i, j]}\n")
print(n_cells, n_genes, int((counts > 0).sum()), "non-zero;", int((counts.sum(0) == 0).sum()), "genes without counts")
