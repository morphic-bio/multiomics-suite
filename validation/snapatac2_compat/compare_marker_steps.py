#!/usr/bin/env python
"""The library's marker_regions and diff_test against SnapATAC2's on identical inputs.

usage: compare_marker_steps.py SNAP_DIR OUT.json [markers:GROUPING=LIB_DIR ...] [difftest=LIB_DIR]
  SNAP_DIR: written by export_marker_steps.py; LIB_DIR: msa_snapatac2_steps_probe mode=markers / mode=difftest
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

snap = Path(sys.argv[1])
out_json = Path(sys.argv[2])
res = {"snapatac2": str(snap)}


def lines(p):
    return [l for l in Path(p).read_text().split("\n") if l]


def matrix_cmp(a, b):
    both_nan = np.isnan(a) & np.isnan(b)
    same = (a == b) | both_nan
    ok = np.isfinite(a) & np.isfinite(b)
    d = np.abs(a[ok] - b[ok])
    r = d / np.maximum(np.abs(b[ok]), 1e-300)
    return {"values": int(a.size), "bit_identical": int(same.sum()), "nan_in_one_only": int((np.isnan(a) != np.isnan(b)).sum()),
            "largest_difference": float(d.max()) if d.size else 0.0, "largest_relative_difference": float(r.max()) if r.size else 0.0}


for arg in sys.argv[3:]:
    key, d = arg.split("=", 1)
    d = Path(d)
    if key.startswith("markers:"):
        g = key.split(":", 1)[1]
        groups_s, groups_l = lines(snap / f"markers_{g}_groups.txt"), lines(d / "groups.txt")
        r = {"groups": len(groups_s), "group_order_identical": groups_s == groups_l}
        G = len(groups_s)
        for name in ("rpkm", "z", "sf"):
            a = np.fromfile(d / f"{name}.f64").reshape((G, -1))
            b = np.fromfile(snap / f"markers_{g}_{name}.f64").reshape((G, -1))
            r[name] = matrix_cmp(a, b)
        ts = pd.read_csv(snap / f"markers_{g}.tsv", sep="\t", dtype=str)
        tl = pd.read_csv(d / "markers.tsv", sep="\t", dtype=str)
        r["rows"] = [len(tl), len(ts)]
        r["rows_identical_in_order"] = bool(ts.equals(tl))
        ss, sl = set(map(tuple, ts.to_numpy())), set(map(tuple, tl.to_numpy()))
        r["rows_in_both"] = len(ss & sl)
        b = np.fromfile(snap / f"markers_{g}_sf.f64")
        r["smallest_relative_distance_of_a_tail_probability_from_the_threshold"] = float(np.nanmin(np.abs(b - 0.01) / 0.01))
        res[f"markers_{g}"] = r
        print(f"marker_regions by {g}: groups {r['groups']} order identical {r['group_order_identical']}; RPKM {r['rpkm']['bit_identical']} of "
              f"{r['rpkm']['values']} bit-identical (largest relative difference {r['rpkm']['largest_relative_difference']:.3g}); z "
              f"{r['z']['bit_identical']} bit-identical, largest difference {r['z']['largest_difference']:.3g}; tail probability largest relative "
              f"difference {r['sf']['largest_relative_difference']:.3g}; rows {r['rows']} identical in order {r['rows_identical_in_order']}")
    elif key == "difftest":
        ts = pd.read_csv(snap / "difftest.tsv", sep="\t", float_precision="round_trip")
        tl = pd.read_csv(d / "difftest.tsv", sep="\t", float_precision="round_trip")
        r = {"rows": [len(tl), len(ts)], "the_same_features": bool(set(ts["feature name"]) == set(tl["feature name"]))}
        m = ts.merge(tl, on="feature name", suffixes=("_s", "_l"))
        r["rows_in_both"] = len(m)
        fa, fb = m["log2(fold_change)_l"].to_numpy(), m["log2(fold_change)_s"].to_numpy()
        r["log2_fold_change"] = {"bit_identical": int((fa == fb).sum()), "largest_difference": float(np.abs(fa - fb).max())}
        pa, pb = m["p-value_l"].to_numpy(), m["p-value_s"].to_numpy()
        rel = np.abs(pa - pb) / np.maximum(pb, 1e-300)
        r["p_value"] = {"bit_identical": int((pa == pb).sum()), "largest_relative_difference": float(rel.max()),
                        "median_relative_difference": float(np.median(rel)),
                        "rows_with_relative_difference_above": {t: int((rel > float(t)).sum()) for t in ("1e-12", "1e-9", "1e-6", "1e-3", "1e-2")},
                        "largest_difference_of_log10_p": float(np.abs(np.log10(np.maximum(pa, 1e-300)) - np.log10(np.maximum(pb, 1e-300))).max())}
        qa, qb = m["adjusted p-value_l"].to_numpy(), m["adjusted p-value_s"].to_numpy()
        relq = np.abs(qa - qb) / np.maximum(qb, 1e-300)
        r["adjusted_p_value"] = {"largest_relative_difference": float(relq.max()),
                                 "calls_at_0.01": [int((qa < 0.01).sum()), int((qb < 0.01).sum()), int(((qa < 0.01) & (qb < 0.01)).sum())],
                                 "calls_at_0.05": [int((qa < 0.05).sum()), int((qb < 0.05).sum()), int(((qa < 0.05) & (qb < 0.05)).sum())]}
        r["library_fits"] = {"status_counts_reduced": {str(k): int(v) for k, v in tl["status_reduced"].value_counts().items()},
                             "status_counts_full": {str(k): int(v) for k, v in tl["status_full"].value_counts().items()},
                             "largest_iterations": [int(tl["iterations_reduced"].max()), int(tl["iterations_full"].max())]}
        fo = snap / "difftest_followed.tsv"
        if fo.exists():
            f = pd.read_csv(fo, sep="\t", float_precision="round_trip").merge(tl, left_on="feature", right_on="feature name")
            r["followed_fits"] = {
                "features": len(f),
                "iterations_reduced_the_same": int((f["reduced_iterations"] == f["iterations_reduced"]).sum()),
                "iterations_full_the_same": int((f["full_iterations"] == f["iterations_full"]).sum()),
                "loglik_reduced_largest_difference": float(np.abs(f["reduced_loglik"] - f["loglik_reduced"]).max()),
                "loglik_full_largest_difference": float(np.abs(f["full_loglik"] - f["loglik_full"]).max()),
                "chi_largest_difference": float(np.abs(f["chi_x"] - f["chi_y"]).max()) if "chi_x" in f else float(np.abs(f["chi"] - f["chi_l"]).max()) if "chi_l" in f else None}
        res["difftest"] = r
        print(f"diff_test: rows {r['rows']} the same features {r['the_same_features']}; log2 fold change {r['log2_fold_change']['bit_identical']} bit-identical "
              f"(largest difference {r['log2_fold_change']['largest_difference']:.3g}); P: {r['p_value']['bit_identical']} bit-identical, median relative "
              f"difference {r['p_value']['median_relative_difference']:.3g}, largest {r['p_value']['largest_relative_difference']:.3g}, rows above "
              f"{r['p_value']['rows_with_relative_difference_above']}; adjusted P calls at 0.01 (library, SnapATAC2, both) {r['adjusted_p_value']['calls_at_0.01']}; "
              f"fits {r['library_fits']}; followed {r.get('followed_fits')}")
out_json.write_text(json.dumps(res, indent=1) + "\n")
