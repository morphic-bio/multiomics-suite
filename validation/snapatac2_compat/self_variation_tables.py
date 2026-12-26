#!/usr/bin/env python
"""SnapATAC2 against itself on one fixed input: diff_test tables and motif_enrichment tables written by
export_marker_steps.py / export_motif_steps.py under several settings (another process, thread count, BLAS kernel).

usage: self_variation_tables.py OUT.tsv KIND BASE_DIR LABEL=DIR [LABEL=DIR ...]
  KIND: difftest or motifs
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

out, kind, base = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
rows = []


def table(p):
    return pd.read_csv(p, sep="\t", float_precision="round_trip")


for arg in sys.argv[4:]:
    label, d = arg.split("=", 1)
    d = Path(d)
    if kind == "difftest":
        a, b = table(base / "difftest.tsv"), table(d / "difftest.tsv")
        r = {"comparison": label, "rows": f"{len(a)} / {len(b)}", "the same features": set(a["feature name"]) == set(b["feature name"]),
             "files identical": (base / "difftest.tsv").read_bytes() == (d / "difftest.tsv").read_bytes()}
        j = a.merge(b, on="feature name", suffixes=("_a", "_b"))
        pa, pb = j["p-value_a"].to_numpy(), j["p-value_b"].to_numpy()
        rel = np.abs(pa - pb) / np.maximum(pa, 1e-300)
        r["fold changes bit-identical"] = f"{int((j['log2(fold_change)_a'] == j['log2(fold_change)_b']).sum())} of {len(j)}"
        r["P bit-identical"] = f"{int((pa == pb).sum())} of {len(j)}"
        r["P relative difference: median, largest"] = f"{np.median(rel):.3g}, {rel.max():.3g}"
        r["rows above 1e-12, 1e-9, 1e-6"] = f"{int((rel > 1e-12).sum())}, {int((rel > 1e-9).sum())}, {int((rel > 1e-6).sum())}"
        qa, qb = j["adjusted p-value_a"].to_numpy(), j["adjusted p-value_b"].to_numpy()
        r["adjusted P below 0.01"] = f"{int((qa < 0.01).sum())} / {int((qb < 0.01).sum())}, {int(((qa < 0.01) & (qb < 0.01)).sum())} in both"
        r["same row order"] = list(a["feature name"]) == list(b["feature name"])
    else:
        names = sorted(p.name for p in base.glob("motif_enrichment_*.tsv"))
        same_bytes, n, worst_p, worst_fc, bit = 0, 0, 0.0, 0.0, 0
        for name in names:
            same_bytes += (base / name).read_bytes() == (d / name).read_bytes()
            a, b = table(base / name), table(d / name)
            pa, pb = a["p-value"].to_numpy(float), b["p-value"].to_numpy(float)
            fa, fb = a["log2(fold change)"].to_numpy(float), b["log2(fold change)"].to_numpy(float)
            ok = np.isfinite(fa) & np.isfinite(fb)
            worst_fc = max(worst_fc, float(np.abs(fa[ok] - fb[ok]).max()) if ok.any() else 0.0)
            worst_p = max(worst_p, float(np.abs(pa - pb).max()))
            bit += int((pa == pb).sum())
            n += len(a)
        r = {"comparison": label, "tables identical byte for byte": f"{same_bytes} of {len(names)}", "P bit-identical": f"{bit} of {n}",
             "largest difference of log2 fold change": f"{worst_fc:.3g}", "largest difference of P": f"{worst_p:.3g}"}
        fa, fb = base / "bound.u8", d / "bound.u8"
        if fa.exists() and fb.exists():
            r["scanner results identical"] = fa.read_bytes() == fb.read_bytes()
    rows.append(r)
t = pd.DataFrame(rows)
t.to_csv(out, sep="\t", index=False)
with pd.option_context("display.width", 250, "display.max_colwidth", 80):
    print(t.T.to_string())
