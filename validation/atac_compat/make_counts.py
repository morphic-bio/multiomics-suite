#!/usr/bin/env python3
"""Constructed peak counts for analysis/tests/python/test_atac_compat.py: 400 cells of 14 groups over 3,000
peaks, each group weaker than the one before, a per-cell depth factor and Poisson counts, so that the tenth and later
components have close singular values (the case in which the working dimension of an iterative decomposition matters). The test builds the same
matrix with the same generator; this script writes it as counts.tsv (cell, peak, count; 0-based) for the R export.
usage: make_counts.py DIR"""
import sys
from pathlib import Path

import numpy as np

N_CELLS, N_PEAKS, N_GROUPS, SEED = 400, 3000, 14, 7


def make_counts():
    rng = np.random.RandomState(SEED)
    group = rng.randint(N_GROUPS, size=N_CELLS)
    depth = np.exp(rng.normal(0.0, 0.5, N_CELLS))
    profile = np.tile(rng.gamma(0.5, 0.04, N_PEAKS), (N_GROUPS, 1))
    for g in range(N_GROUPS):
        on = rng.choice(N_PEAKS, 300, replace=False)
        profile[g, on] += rng.gamma(2.0, 0.2 * 0.84 ** g, 300)   # each group weaker than the one before
    return rng.poisson(depth[:, None] * profile[group]).astype(np.int64)


if __name__ == "__main__":
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    x = make_counts()
    cell, peak = np.nonzero(x)
    with open(out / "counts.tsv", "w") as f:
        for c, p in zip(cell, peak):
            f.write(f"{c}\t{p}\t{x[c, p]}\n")
    print(x.shape, int((x > 0).sum()), int(x.sum()))
