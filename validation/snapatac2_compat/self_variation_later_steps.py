#!/usr/bin/env python
"""How SnapATAC2 behaves against itself in the doublet step, marker_regions and motif_enrichment, from finished
runs of the Python reference chain: one block per pair of runs (the repeat, another thread count, another BLAS
kernel setting, another seed), each step as the chain ran it on that run's own upstream results, and what moves
downstream of the doublet step (cells kept, clusters, merged peaks).

usage: self_variation_later_steps.py RUNS_DIR OUT.tsv LABEL=RUN_A:RUN_B [LABEL=RUN_A:RUN_B ...]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score

runs = Path(sys.argv[1])
out = Path(sys.argv[2])
pairs = [(a.split("=")[0], *a.split("=")[1].split(":")) for a in sys.argv[3:]]
rows = []


def lines(p):
    return [l for l in p.read_text().split("\n") if l]


def add(label, a, b, step, quantity, value):
    rows.append({"comparison": label, "run_a": a, "run_b": b, "step": step, "quantity": quantity, "value": value})


def doublets(label, a, b):
    ea, eb = runs / a / "export" / "01_doublets_qc", runs / b / "export" / "01_doublets_qc"
    qa = pd.read_csv(ea / "cells_pre_qc.tsv", sep="\t", float_precision="round_trip", index_col=0)
    qb = pd.read_csv(eb / "cells_pre_qc.tsv", sep="\t", float_precision="round_trip", index_col=0)
    ca, cb = lines(ea / "cells_passing_qc.txt"), lines(eb / "cells_passing_qc.txt")
    add(label, a, b, "scrublet", "cells in (the same cells in the same order)", f"{len(ca)} / {len(cb)} ({ca == cb})")
    if ca != cb:
        return
    sa, sb = np.loadtxt(ea / "atac_scrublet_simulated_scores.tsv"), np.loadtxt(eb / "atac_scrublet_simulated_scores.tsv")
    add(label, a, b, "scrublet", "simulated scores that differ", f"{int((sa != sb).sum())} of {sa.size}")
    xa, xb = qa.loc[ca, "atac_scrublet_score"].to_numpy(), qb.loc[ca, "atac_scrublet_score"].to_numpy()
    add(label, a, b, "scrublet", "cell scores that differ", f"{int((xa != xb).sum())} of {xa.size}")
    add(label, a, b, "scrublet", "correlation of the cell scores", f"{np.corrcoef(xa, xb)[0, 1]:.6g}")
    pa, pb = qa.loc[ca, "atac_scrublet_probability"].to_numpy(), qb.loc[ca, "atac_scrublet_probability"].to_numpy()
    add(label, a, b, "scrublet", "probabilities bit-identical", f"{int((pa == pb).sum())} of {pa.size}")
    add(label, a, b, "scrublet", "largest probability difference", f"{np.abs(pa - pb).max():.3g}")
    da, db = pa > 0.5, pb > 0.5
    add(label, a, b, "filter_doublets", "cells removed", f"{int(da.sum())} / {int(db.sum())}, {int((da & db).sum())} in both")
    ka, kb = lines(ea / "cells_kept.txt"), lines(eb / "cells_kept.txt")
    add(label, a, b, "filter_doublets", "cells kept", f"{len(ka)} / {len(kb)}, {len(set(ka) & set(kb))} in both")
    add(label, a, b, "filter_doublets", "kept cells identical", ka == kb)
    for sub, name in (("04_atac/atac_clusters.tsv", "ATAC clusters"), ("05_joint/joint_clusters.tsv", "joint clusters")):
        fa, fb = runs / a / "export" / sub, runs / b / "export" / sub
        if not (fa.exists() and fb.exists()):
            continue
        la = pd.read_csv(fa, sep="\t", dtype=str).set_index("barcode").cluster
        lb = pd.read_csv(fb, sep="\t", dtype=str).set_index("barcode").cluster
        shared = [c for c in la.index if c in set(lb.index)]
        add(label, a, b, "downstream", name, f"{la.nunique()} / {lb.nunique()} clusters; ARI on the {len(shared)} shared cells "
            f"{adjusted_rand_score(la.loc[shared], lb.loc[shared]):.4f}")
    fa, fb = runs / a / "export" / "03_peaks" / "merged_peaks.tsv", runs / b / "export" / "03_peaks" / "merged_peaks.tsv"
    if fa.exists() and fb.exists():
        ma, mb = pd.read_csv(fa, sep="\t", usecols=["Peaks"]).Peaks, pd.read_csv(fb, sep="\t", usecols=["Peaks"]).Peaks
        add(label, a, b, "downstream", "merged peaks", f"{len(ma)} / {len(mb)}, {len(set(ma) & set(mb))} in both as the same interval")


def markers(label, a, b):
    for grouping in ("joint_leiden", "leiden"):
        fa = runs / a / "export" / "08_markers" / f"marker_regions_by_{grouping}.tsv"
        fb = runs / b / "export" / "08_markers" / f"marker_regions_by_{grouping}.tsv"
        if not (fa.exists() and fb.exists()):
            continue
        ta, tb = pd.read_csv(fa, sep="\t", dtype=str), pd.read_csv(fb, sep="\t", dtype=str)
        same = ta.equals(tb)
        add(label, a, b, "marker_regions", f"rows by {grouping}", f"{len(ta)} / {len(tb)}; files identical: {same}")
        if not same:
            add(label, a, b, "marker_regions", f"distinct marker peaks by {grouping}",
                f"{ta.peak.nunique()} / {tb.peak.nunique()}, {len(set(ta.peak) & set(tb.peak))} in both as the same interval")


def motifs(label, a, b):
    da, db = runs / a / "export" / "07_motifs", runs / b / "export" / "07_motifs"
    fa = sorted(p.name for p in da.glob("motif_enrichment_joint_leiden_*.tsv")) if da.exists() else []
    fb = sorted(p.name for p in db.glob("motif_enrichment_joint_leiden_*.tsv")) if db.exists() else []
    if not fa or not fb:
        return
    add(label, a, b, "motif_enrichment", "groups", f"{len(fa)} / {len(fb)}")
    if fa != fb:
        return
    worst_fc, worst_p, n, same_bytes = 0.0, 0.0, 0, 0
    for name in fa:
        same_bytes += (da / name).read_bytes() == (db / name).read_bytes()
        ta = pd.read_csv(da / name, sep="\t", float_precision="round_trip")
        tb = pd.read_csv(db / name, sep="\t", float_precision="round_trip")
        if list(ta["id"]) != list(tb["id"]):
            add(label, a, b, "motif_enrichment", f"{name}", "other motif rows")
            continue
        x, y = ta["log2(fold change)"].to_numpy(), tb["log2(fold change)"].to_numpy()
        ok = np.isfinite(x) & np.isfinite(y)
        worst_fc = max(worst_fc, float(np.abs(x[ok] - y[ok]).max()) if ok.any() else 0.0)
        worst_p = max(worst_p, float(np.abs(ta["p-value"].to_numpy() - tb["p-value"].to_numpy()).max()))
        n += len(ta)
    add(label, a, b, "motif_enrichment", "tables identical byte for byte", f"{same_bytes} of {len(fa)}")
    add(label, a, b, "motif_enrichment", "largest difference of log2 fold change / P", f"{worst_fc:.3g} / {worst_p:.3g} over {n} rows")


for label, a, b in pairs:
    doublets(label, a, b)
    markers(label, a, b)
    motifs(label, a, b)
t = pd.DataFrame(rows)
t.to_csv(out, sep="\t", index=False)
with pd.option_context("display.width", 250, "display.max_colwidth", 120, "display.max_rows", 500):
    print(t.drop(columns=["run_a", "run_b"]).to_string(index=False))
