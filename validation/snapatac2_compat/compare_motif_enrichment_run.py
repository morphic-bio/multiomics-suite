"""regulatory --enrichment-compat snapatac2 against the motif-enrichment tables of one run of the Python reference
chain (export/07_motifs, written with nine significant digits), group by group.

usage: compare_motif_enrichment_run.py REFERENCE_RUN SUITE_ENRICHMENT_DIR OUT.json
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ref = Path(sys.argv[1]) / "export/07_motifs"
run = Path(sys.argv[2])
res = {"reference": str(ref), "suite": str(run), "groups": {}}
tot = {"groups_reference": 0, "groups_suite": len(list((run / "tables").glob("motif_enrichment_*.tsv"))), "rows": 0,
       "fold_changes_equal_at_9_digits": 0, "fold_changes_infinite": 0, "p_values_equal_at_9_digits": 0,
       "largest_absolute_difference_of_a_p_value": 0.0, "adjusted_p_values_equal_at_9_digits": 0,
       "largest_absolute_difference_of_an_adjusted_p_value": 0.0, "same_motifs_in_the_same_order": True}


def nine(a, b):
    """Equal as numbers printed with nine significant digits (the reference's precision); infinities by sign."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    inf = np.isinf(a) | np.isinf(b)
    eq = np.zeros(len(a), bool)
    eq[inf] = a[inf] == b[inf]
    fin = ~inf
    r = np.array([float("%.9g" % v) for v in b[fin]])
    eq[fin] = (r == a[fin]) | (np.abs(a[fin] - b[fin]) <= 5.5e-9 * np.abs(a[fin]))
    return eq


for f in sorted(ref.glob("motif_enrichment_joint_leiden_*.tsv")):
    g = f.stem.rsplit("_", 1)[1]
    tot["groups_reference"] += 1
    sf = run / f"tables/motif_enrichment_{g}.tsv"
    if not sf.exists():
        res["groups"][g] = {"note": "no table for this group in the suite run"}
        continue
    a = pd.read_csv(f, sep="\t", float_precision="round_trip", keep_default_na=False, na_values=[""])
    b = pd.read_csv(sf, sep="\t", float_precision="round_trip", keep_default_na=False, na_values=[""])
    ids_b = list(b["id"].astype(str) + " " + b["name"].astype(str))
    same = list(a["id"].astype(str)) == ids_b
    d = {"rows_reference": int(len(a)), "rows_suite": int(len(b)), "same_motifs_in_the_same_order": same}
    tot["same_motifs_in_the_same_order"] &= same
    if same:
        fa, fb = a["log2(fold change)"].to_numpy(float), b["log2(fold change)"].to_numpy(float)
        pa, pb = a["p-value"].to_numpy(float), b["p-value"].to_numpy(float)
        qa, qb = a["adjusted p-value"].to_numpy(float), b["adjusted p-value"].to_numpy(float)
        d["fold_changes_equal_at_9_digits"] = int(nine(fa, fb).sum())
        d["fold_changes_infinite"] = int(np.isinf(fa).sum())
        d["p_values_equal_at_9_digits"] = int(nine(pa, pb).sum())
        other = ~nine(pa, pb)
        d["p_values_not_equal_at_9_digits_largest_absolute_difference"] = float(np.abs(pa - pb)[other].max()) if other.any() else 0.0
        d["p_values_not_equal_at_9_digits_largest_reference_value"] = float(pa[other].max()) if other.any() else 0.0
        d["largest_absolute_difference_of_a_p_value"] = float(np.abs(pa - pb).max())
        d["adjusted_p_values_equal_at_9_digits"] = int(nine(qa, qb).sum())
        d["largest_absolute_difference_of_an_adjusted_p_value"] = float(np.abs(qa - qb).max())
        d["regions_of_the_group"] = int(b["N_fg"].iloc[0])
        d["adjusted_p_below_0.01_reference"] = int((qa < 0.01).sum())
        d["adjusted_p_below_0.01_suite"] = int((qb < 0.01).sum())
        d["adjusted_p_below_0.01_both"] = int(((qa < 0.01) & (qb < 0.01)).sum())
        tot["rows"] += len(a)
        for k in ("fold_changes_equal_at_9_digits", "fold_changes_infinite", "p_values_equal_at_9_digits", "adjusted_p_values_equal_at_9_digits"):
            tot[k] += d[k]
        for k in ("largest_absolute_difference_of_a_p_value", "largest_absolute_difference_of_an_adjusted_p_value",
                  "p_values_not_equal_at_9_digits_largest_absolute_difference", "p_values_not_equal_at_9_digits_largest_reference_value"):
            tot.setdefault(k, 0.0)
            tot[k] = max(tot[k], d[k])
    res["groups"][g] = d
res["total"] = tot
Path(sys.argv[3]).write_text(json.dumps(res, indent=1) + "\n")
print(json.dumps(tot))
