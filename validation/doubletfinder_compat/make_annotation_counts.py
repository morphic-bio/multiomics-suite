#!/usr/bin/env python3
"""Constructed counts for the annotation-cluster check of analysis/tests/python/test_doubletfinder.py: 600 cells in
six groups of unequal size, 500 genes, 25 genes mildly raised in each group (so that the groups overlap and the
clusters depend on the embedding in detail), a per-cell depth factor and Poisson counts. The test builds the same
matrix with the same generator; this script writes it as counts.tsv (cell, gene, count; 0-based) for
export_annotation_reference.R.
usage: make_annotation_counts.py DIR"""
import sys
from pathlib import Path

import numpy as np

N_CELLS, N_GENES, SEED = 600, 500, 4711
SIZES = [200, 150, 100, 70, 50, 30]


def make_counts():
    rng = np.random.RandomState(SEED)
    group = np.repeat(np.arange(len(SIZES)), SIZES)
    depth = np.exp(rng.normal(0.0, 0.3, N_CELLS))
    rate = np.tile(rng.gamma(0.8, 1.2, N_GENES), (len(SIZES), 1))
    for g in range(len(SIZES)):
        rate[g, 25 * g:25 * (g + 1)] *= 1.5 + 0.1 * g
    x = rng.poisson(depth[:, None] * rate[group]).astype(np.int64)
    x[:, N_GENES - 1] += 1          # every cell has counts
    return x


if __name__ == "__main__":
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    x = make_counts()
    cell, gene = np.nonzero(x)
    with open(out / "counts.tsv", "w") as f:
        for c, j in zip(cell, gene):
            f.write(f"{c}\t{j}\t{x[c, j]}\n")
    print(x.shape, int((x > 0).sum()), int(x.sum()))
