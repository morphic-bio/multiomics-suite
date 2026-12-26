#!/usr/bin/env python
"""Where the library's count of simulated neighbours differs from SnapATAC2's for a row of the stacked matrix:
is the row's last neighbour in SnapATAC2's list a cell or its own doublet (a simulated pair of the cell with
itself), with the other of the two just outside the list?

usage: check_self_pair_rows.py SNAP_SEED_DIR LIB_WHOLE_DIR [more pairs of directories ...]
  SNAP_SEED_DIR: a seed directory of export_doublet_steps.py (pairs, embedding, neighbour matrix, counts)
  LIB_WHOLE_DIR: msa_snapatac2_steps_probe mode=scrublet on the same tile matrix
"""
import json
import sys
from pathlib import Path

import numpy as np

args = sys.argv[1:]
for snap, lib in zip(args[0::2], args[1::2]):
    snap, lib = Path(snap), Path(lib)
    steps = json.loads((snap / "steps.json").read_text())
    n, k = steps["cells"], steps["k_adj"]
    pairs = np.fromfile(snap / "pairs.i64", dtype=np.int64).reshape((-1, 2))
    a = np.fromfile(lib / "sim_neighbours.i64", dtype=np.int64)
    b = np.fromfile(snap / "sim_neighbours.i64", dtype=np.int64)
    idx = np.fromfile(snap / "knn_indices.i32", dtype=np.int32).reshape((-1, k))
    dist = np.fromfile(snap / "knn_dist.f64").reshape((-1, k))
    emb = np.fromfile(snap / "merged_embedding.f64").reshape((idx.shape[0], -1))
    own = np.flatnonzero(pairs[:, 0] == pairs[:, 1])
    partner = {}
    for s in own:                       # the cell and the stacked row of its own doublet
        partner[int(pairs[s, 0])] = int(n + s)
        partner[int(n + s)] = int(pairs[s, 0])
    rows = np.flatnonzero(a != b)
    explained = 0
    details = []
    for q in rows:
        last = int(idx[q, np.argmax(dist[q])])
        other = partner.get(last)
        ok = other is not None and other not in set(idx[q].tolist())
        if ok:
            d_last = float(np.sqrt(((emb[q] - emb[last]) ** 2).sum()))
            d_other = float(np.sqrt(((emb[q] - emb[other]) ** 2).sum()))
            details.append(f"row {int(q)}: last neighbour {last}, its partner {other} outside; distances {d_last:.17g} and {d_other:.17g} "
                           f"(relative difference {abs(d_last - d_other) / d_last:.2g})")
        explained += ok
    twin = [float(np.sqrt(((emb[c] - emb[partner[c]]) ** 2).sum())) for c in partner if c < n]
    print(f"{snap.parent.name}/{snap.name}: pairs of a cell with itself {own.size}; rows with another count {rows.size}; of them with a cell or its own "
          f"doublet as the last neighbour and the other outside {explained}; distance between a cell and its own doublet in SnapATAC2's embedding "
          f"{min(twin) if twin else float('nan'):.3g} to {max(twin) if twin else float('nan'):.3g}")
    for d in details:
        print("   " + d)
