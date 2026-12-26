#!/usr/bin/env python
"""Table of what self_variation_spectral.py measured: SnapATAC2's spectral and multi_spectral on one fixed
input, compared between seeds, processes, thread counts and BLAS kernel settings.

usage: self_variation_summary.py DIR OUT.tsv LABEL=TAG_A:SEED_A:TAG_B:SEED_B [...]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

d, out = Path(sys.argv[1]), Path(sys.argv[2])
rows = []
for item in sys.argv[3:]:
    label, spec = item.split("=")
    ta, sa, tb, sb = spec.split(":")
    for step in ("spectral", "joint"):
        if not (d / f"{ta}_{step}_seed{sa}_embedding.npy").exists():
            continue
        ea, eb = (np.load(d / f"{t}_{step}_seed{s}_embedding.npy") for t, s in ((ta, sa), (tb, sb)))
        va, vb = (np.load(d / f"{t}_{step}_seed{s}_eigenvalues.npy") for t, s in ((ta, sa), (tb, sb)))
        ka, kb = (np.load(d / f"{t}_{step}_seed{s}_knn_indices.npy").reshape(ea.shape[0], -1) for t, s in ((ta, sa), (tb, sb)))
        k = min(va.size, vb.size)
        sign = np.sign((ea[:, :k] * eb[:, :k]).sum(0))
        sign[sign == 0] = 1
        rows.append({
            "comparison": label, "step": "tl.spectral" if step == "spectral" else "tl.multi_spectral",
            "a": f"{ta} seed {sa}", "b": f"{tb} seed {sb}",
            "components": f"{va.size} / {vb.size}",
            "bit-identical": bool(ea.shape == eb.shape and np.array_equal(ea, eb)),
            "eigenvalue max rel diff": float(np.max(np.abs(va[:k] - vb[:k]) / np.abs(va[:k]))),
            "largest difference, signs aligned": float(np.abs(ea[:, :k] - sign * eb[:, :k]).max()),
            "components with the other sign": int((sign < 0).sum()),
            "cells with the same 50 neighbours": f"{int((ka == kb).all(1).sum())} of {ka.shape[0]}",
        })
df = pd.DataFrame(rows)
out.parent.mkdir(parents=True, exist_ok=True)
df.to_csv(out, sep="\t", index=False, float_format="%.3g")
pd.set_option("display.width", 260, "display.max_columns", 30)
print(df.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
