"""Constructed embeddings for the graph, clustering and joint-analysis reference.

emb_a, emb_b, emb_c: 150 cells in five groups. Modality a separates all five groups, b joins two of
them and c is mostly noise, so that the modality weights of the joint analysis differ between cells.
Written with 17 significant digits so that R and the suite read the same doubles.

emb_p, emb_q: 600 cells in six overlapping groups, for the annoy reference. They are large and
diffuse enough that annoy's lists differ from the exact ones in some cells. Written with five
decimals (both readers parse the same double from the same decimal).

emb_t: 127 cells, the points of a 5 x 5 x 5 integer lattice and two repeats of earlier points, so
that many distances are equal and two cells have an identical cell before them.

    python make_embeddings.py OUT_DIR
"""
import sys
from pathlib import Path

import numpy as np

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
rng = np.random.RandomState(20261012)
group = np.repeat(np.arange(5), 30)
centres_a = 3.0 * rng.normal(size=(5, 6))
centres_b = 3.0 * rng.normal(size=(5, 5))
centres_b[4] = centres_b[3]
centres_c = 0.7 * rng.normal(size=(5, 4))
for name, centres in (("a", centres_a), ("b", centres_b), ("c", centres_c)):
    x = centres[group] + rng.normal(size=(150, centres.shape[1]))
    with open(out / f"emb_{name}.tsv", "w") as f:
        for row in x:
            f.write("\t".join(repr(float(v)) for v in row) + "\n")

rng = np.random.RandomState(20261013)
group = np.repeat(np.arange(6), 100)
centres_p = 1.5 * rng.normal(size=(6, 8))
centres_q = 1.2 * rng.normal(size=(6, 6))
centres_q[5] = centres_q[4]
for name, centres in (("p", centres_p), ("q", centres_q)):
    x = np.round(centres[group] + rng.normal(size=(600, centres.shape[1])), 5)
    with open(out / f"emb_{name}.tsv", "w") as f:
        for row in x:
            f.write("\t".join(f"{v:.5f}" for v in row) + "\n")
lattice = [(i, j, k) for i in range(5) for j in range(5) for k in range(5)]
lattice += [lattice[7], lattice[60]]
with open(out / "emb_t.tsv", "w") as f:
    for row in lattice:
        f.write("\t".join(str(v) for v in row) + "\n")
