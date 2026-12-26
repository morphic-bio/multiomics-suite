#!/usr/bin/env python
"""The library's motif scanner and motif_enrichment against SnapATAC2's on identical sequences.

usage: compare_motif_steps.py SNAP_DIR LIB_DIR OUT.json [chain=RUN_EXPORT_07_MOTIFS] [suite=SUITE_SCAN_DIR]
  SNAP_DIR: written by export_motif_steps.py; LIB_DIR: msa_snapatac2_steps_probe mode=motifs on its files
  chain: compare with a chain run's exported tables (nine digits) instead of full-precision tables
  suite: msa_snapatac2_steps_probe mode=suite_scan (the suite's existing scanner on the same sequences)
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

snap, lib, out_json = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
extra = dict(a.split("=", 1) for a in sys.argv[4:])
res = {"snapatac2": str(snap), "library": str(lib)}
n_seq = sum(1 for l in open(snap / "sequences.tsv") if l.strip()) if (snap / "sequences.tsv").exists() else None
ids = [l for l in (lib / "motif_ids.txt").read_text().split("\n") if l]
M = len(ids)


def bits(p, n_motifs):
    b = np.fromfile(p, dtype=np.uint8).reshape((n_motifs, -1))
    return np.unpackbits(b, axis=1)[:, :n_seq].astype(bool)


if (snap / "bound.u8").exists():
    a, b = bits(lib / "bound.u8", M), bits(snap / "bound.u8", M)
    res["scanner"] = {"motifs": M, "sequences": n_seq, "entries": int(a.size), "sites_snapatac2": int(b.sum()), "sites_library": int(a.sum()),
                      "entries_that_differ": int((a != b).sum()), "motifs_with_a_difference": int((a != b).any(1).sum())}
    print(f"scanner: {M} motifs x {n_seq} sequences; with a site: SnapATAC2 {b.sum()}, library {a.sum()}; entries that differ {res['scanner']['entries_that_differ']}")
    if (snap / "sites.tsv").exists():
        thr = np.fromfile(lib / "thresholds.f64")
        s = pd.read_csv(snap / "sites.tsv", sep="\t", float_precision="round_trip")
        if len(s):
            margin = s["score"].to_numpy() - thr[s["motif"].to_numpy()]
            res["scanner"]["snapatac2_sites_checked"] = int(len(s))
            res["scanner"]["sites_below_the_library_threshold"] = int((margin < 0).sum())
            res["scanner"]["smallest_margin_of_a_site_over_the_threshold"] = float(margin.min())
    if "suite" in extra:
        sd = Path(extra["suite"])
        sids = [l.split(" ")[0] for l in (sd / "motif_ids.txt").read_text().split("\n") if l]
        c = bits(sd / "bound.u8", len(sids))
        order = {i.split(" ")[0]: k for k, i in enumerate(ids)}
        keep = [k for k, i in enumerate(sids) if i in order]
        c2 = np.zeros_like(b)
        for k in keep:
            c2[order[sids[k]]] = c[k]
        both, either = int((b & c2).sum()), int((b | c2).sum())
        per_motif = [(float(np.corrcoef(b[m], c2[m])[0, 1]) if b[m].std() > 0 and c2[m].std() > 0 else np.nan) for m in range(M)]
        res["suite_scanner"] = {"motifs_matched_by_id": len(keep), "sites_suite": int(c2.sum()), "sites_snapatac2": int(b.sum()), "in_both": both,
                                "jaccard": both / either if either else 1.0, "entries_that_differ": int((b != c2).sum()), "entries": int(b.size),
                                "motifs_with_identical_rows": int((b == c2).all(1).sum()),
                                "median_correlation_per_motif": float(np.nanmedian(per_motif)),
                                "ratio_of_sites_per_motif_median": float(np.nanmedian(c2.sum(1) / np.maximum(b.sum(1), 1)))}
        print("suite scanner on the same sequences:", json.dumps(res["suite_scanner"]))

tables = sorted(lib.glob("motif_enrichment_*.tsv"))
worst = {"log2fc": 0.0, "p_abs": 0.0, "p_rel_above_1e-10": 0.0, "q_abs": 0.0}
counts = {"rows": 0, "log2fc_bit_identical": 0, "p_bit_identical": 0, "ids_in_order": 0, "tables": 0, "p_rows_differing_by_more_than_1e-12_relative_above_1e-10": 0,
          "p_below_1e-10_rows": 0, "p_below_1e-10_rows_that_differ": 0, "infinite_fold_changes": 0, "infinite_the_same": 0}
for t in tables:
    g = t.stem[len("motif_enrichment_"):]
    l = pd.read_csv(t, sep="\t", float_precision="round_trip")
    if "chain" in extra:
        sp = Path(extra["chain"]) / f"motif_enrichment_joint_leiden_{g}.tsv"
        digits = 9
    else:
        sp = snap / f"motif_enrichment_{g}.tsv"
        digits = 17
    s = pd.read_csv(sp, sep="\t", float_precision="round_trip")
    counts["tables"] += 1
    counts["ids_in_order"] += int(list(s["id"]) == list(l["id"]))
    fa, fb = l["log2(fold change)"].to_numpy(float), s["log2(fold change)"].to_numpy(float)
    pa, pb = l["p-value"].to_numpy(float), s["p-value"].to_numpy(float)
    qa, qb = l["adjusted p-value"].to_numpy(float), s["adjusted p-value"].to_numpy(float)
    if digits == 9:
        fa, pa, qa = (np.array([float(f"{v:.9g}") for v in x]) for x in (fa, pa, qa))
    counts["rows"] += len(l)
    inf = ~np.isfinite(fb)
    counts["infinite_fold_changes"] += int(inf.sum())
    counts["infinite_the_same"] += int((fa[inf] == fb[inf]).sum())
    counts["log2fc_bit_identical"] += int((fa == fb).sum())
    counts["p_bit_identical"] += int((pa == pb).sum())
    fin = np.isfinite(fa) & np.isfinite(fb)
    worst["log2fc"] = max(worst["log2fc"], float(np.abs(fa[fin] - fb[fin]).max()) if fin.any() else 0.0)
    worst["p_abs"] = max(worst["p_abs"], float(np.abs(pa - pb).max()))
    worst["q_abs"] = max(worst["q_abs"], float(np.abs(qa - qb).max()))
    big = pb >= 1e-10
    rel = np.abs(pa[big] - pb[big]) / pb[big]
    if rel.size:
        worst["p_rel_above_1e-10"] = max(worst["p_rel_above_1e-10"], float(rel.max()))
        counts["p_rows_differing_by_more_than_1e-12_relative_above_1e-10"] += int((rel > 1e-12).sum())
    counts["p_below_1e-10_rows"] += int((~big).sum())
    counts["p_below_1e-10_rows_that_differ"] += int((pa[~big] != pb[~big]).sum())
res["enrichment"] = {"compared_at_digits": 9 if "chain" in extra else 17, **counts, "largest": worst}
print("enrichment:", json.dumps(res["enrichment"]))
out_json.write_text(json.dumps(res, indent=1) + "\n")
