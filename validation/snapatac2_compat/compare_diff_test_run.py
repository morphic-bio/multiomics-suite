"""differential --method snapatac2-lr against SnapATAC2's tl.diff_test table (17 significant digits), row by row.

usage: compare_diff_test_run.py SNAPATAC2_TABLE SUITE_TABLE OUT.json
"""
import json
import sys

import numpy as np
import pandas as pd

a = pd.read_csv(sys.argv[1], sep="\t", float_precision="round_trip")
b = pd.read_csv(sys.argv[2], sep="\t", float_precision="round_trip")
res = {"snapatac2": sys.argv[1], "suite": sys.argv[2], "tested_snapatac2": int(len(a)), "tested_suite": int(len(b)),
       "tested_in_both": int(len(set(a["feature name"]) & set(b["feature name"])))}
j = a.merge(b, on="feature name", suffixes=("_s", "_l"))
fa, fb = j["log2(fold_change)_s"].to_numpy(), j["log2(fold_change)_l"].to_numpy()
pa, pb = j["p-value_s"].to_numpy(), j["p-value_l"].to_numpy()
qa, qb = j["adjusted p-value_s"].to_numpy(), j["adjusted p-value_l"].to_numpy()
rel = np.abs(pa - pb) / np.maximum(pa, 1e-300)
res.update({
    "fold_changes_bit_identical": int((fa == fb).sum()), "largest_difference_of_a_fold_change": float(np.abs(fa - fb).max()),
    "p_values_bit_identical": int((pa == pb).sum()),
    "relative_difference_of_p_median": float(np.median(rel)), "relative_difference_of_p_largest": float(rel.max()),
    "rows_above_1e-12": int((rel > 1e-12).sum()), "rows_above_1e-9": int((rel > 1e-9).sum()), "rows_above_1e-6": int((rel > 1e-6).sum()),
    "adjusted_p_below_0.01_snapatac2": int((qa < 0.01).sum()), "adjusted_p_below_0.01_suite": int((qb < 0.01).sum()),
    "adjusted_p_below_0.01_both": int(((qa < 0.01) & (qb < 0.01)).sum()),
    "same_row_order": bool(list(a["feature name"]) == list(b["feature name"])),
    "rows_at_the_same_place": int((a["feature name"].to_numpy()[:min(len(a), len(b))] == b["feature name"].to_numpy()[:min(len(a), len(b))]).sum()),
})
open(sys.argv[3], "w").write(json.dumps(res, indent=1) + "\n")
print(json.dumps(res))
