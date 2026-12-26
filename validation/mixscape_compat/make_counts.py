#!/usr/bin/env python3
"""Constructed counts for analysis/tests/python/test_mixscape_compat.py: 500 cells (180 controls NT, 140 of target A,
120 of target B, 60 of target C), 150 genes, a per-cell depth factor and Poisson counts. 90 cells of A respond on
genes 0-21 and 75 cells of B on genes 30-57 (expression lowered); the other cells of A and B and all cells of C do not
respond. The embedding in which the control neighbours are found is five columns of normal draws. The test builds the
same matrices with the same generator; this script writes them for export_seurat_reference.R.
usage: make_counts.py DIR   (writes counts.tsv as cell, gene, count, 0-based; labels.tsv; embedding.tsv)"""
import sys
from pathlib import Path

import numpy as np

N_GENES, SEED = 150, 2024
LABELS = ["NT"] * 180 + ["A"] * 140 + ["B"] * 120 + ["C"] * 60


def make_data():
    rng = np.random.RandomState(SEED)
    n = len(LABELS)
    depth = np.exp(rng.normal(0.0, 0.25, n))
    rate = np.tile(rng.gamma(2.0, 1.5, N_GENES) + 0.3, (n, 1))
    rate[180:270, 0:22] *= 0.35          # responders of A
    rate[320:395, 30:58] *= 0.4          # responders of B
    counts = rng.poisson(depth[:, None] * rate).astype(np.int64)
    counts[:, N_GENES - 1] += 1          # every cell has counts
    embedding = rng.normal(0.0, 1.0, (n, 5))
    return counts, embedding


if __name__ == "__main__":
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    counts, embedding = make_data()
    cell, gene = np.nonzero(counts)
    with open(out / "counts.tsv", "w") as f:
        for c, j in zip(cell, gene):
            f.write(f"{c}\t{j}\t{counts[c, j]}\n")
    (out / "labels.tsv").write_text("".join(f"cell{i}\t{t}\n" for i, t in enumerate(LABELS)))
    np.savetxt(out / "embedding.tsv", embedding, fmt="%.17g", delimiter="\t")
    print(counts.shape, int(counts.sum()), embedding.shape)
