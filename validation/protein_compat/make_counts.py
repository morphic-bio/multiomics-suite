#!/usr/bin/env python3
"""Constructed protein counts for analysis/tests/python/test_protein_compat.py: a raw matrix (10x MEX, feature type
Antibody Capture) of 60 proteins, four of them isotype controls, over 300 cells and 1,500 empty droplets. Cells carry
ambient counts, a per-cell technical factor that also drives the isotype controls, and three populations with their
own marker proteins. The test builds the same files with the same generator.
usage: make_counts.py DIR   (writes DIR/raw/{matrix.mtx.gz,features.tsv.gz,barcodes.tsv.gz} and DIR/cells.txt)"""
import gzip
import sys
from pathlib import Path

import numpy as np

N_CELLS, N_EMPTY, N_PROTEINS, N_ISOTYPES, SEED = 300, 1500, 60, 4, 23


def make_counts():
    rng = np.random.RandomState(SEED)
    names = [f"prot{j}" for j in range(N_PROTEINS - N_ISOTYPES)] + [f"IgG{j + 1}_isotype" for j in range(N_ISOTYPES)]
    ambient = rng.gamma(2.0, 1.5, N_PROTEINS)                      # mean ambient count of a protein in a droplet
    ambient[-N_ISOTYPES:] = rng.gamma(4.0, 0.6, N_ISOTYPES)
    empty = rng.poisson(ambient * np.exp(rng.normal(0.0, 0.35, (N_EMPTY, 1))))
    population = rng.randint(3, size=N_CELLS)
    technical = np.exp(rng.normal(0.0, 0.45, (N_CELLS, 1)))          # per cell: staining and capture
    level = np.tile(ambient * 4.0, (3, 1))
    for g in range(3):
        on = rng.choice(N_PROTEINS - N_ISOTYPES, 14, replace=False)
        level[g, on] *= rng.uniform(15.0, 60.0, 14)
    cells = rng.poisson(technical * level[population] * np.exp(rng.normal(0.0, 0.25, (N_CELLS, N_PROTEINS))))
    cells[:, 0] += 200                                              # every cell is above the empty-droplet range
    barcodes = [f"CELL{i:04d}-1" for i in range(N_CELLS)] + [f"EMPTY{i:05d}-1" for i in range(N_EMPTY)]
    return names, barcodes, np.vstack([cells, empty]).astype(np.int64)


def write_inputs(out):
    out = Path(out); (out / "raw").mkdir(parents=True, exist_ok=True)
    names, barcodes, x = make_counts()
    with gzip.open(out / "raw/features.tsv.gz", "wt") as f:
        for n in names:
            f.write(f"{n}\t{n}\tAntibody Capture\n")
    with gzip.open(out / "raw/barcodes.tsv.gz", "wt") as f:
        f.write("\n".join(barcodes) + "\n")
    cell, protein = np.nonzero(x)
    with gzip.open(out / "raw/matrix.mtx.gz", "wt") as f:
        f.write("%%MatrixMarket matrix coordinate integer general\n")
        f.write(f"{x.shape[1]} {x.shape[0]} {len(cell)}\n")
        for c, j in sorted(zip(cell, protein)):
            f.write(f"{j + 1} {c + 1} {x[c, j]}\n")
    (out / "cells.txt").write_text("\n".join(barcodes[:N_CELLS]) + "\n")
    return names, barcodes, x


if __name__ == "__main__":
    names, barcodes, x = write_inputs(sys.argv[1])
    tot = x.sum(1)
    print(x.shape, "cell totals", int(tot[:N_CELLS].min()), int(tot[:N_CELLS].max()), "empty totals", int(tot[N_CELLS:].min()), int(tot[N_CELLS:].max()),
          "empties in [10^1.5, 10^3]:", int(((tot[N_CELLS:] >= 10 ** 1.5) & (tot[N_CELLS:] <= 1000)).sum()))
