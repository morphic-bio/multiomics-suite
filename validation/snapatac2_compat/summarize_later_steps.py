#!/usr/bin/env python
"""One line per data set and seed from the comparison files of the later SnapATAC2 steps
(compare_doublet_steps.py, compare_doublet_e2e.py, compare_marker_steps.py, compare_motif_steps.py).

usage: summarize_later_steps.py TABLES_DIR OUT_PREFIX
Writes OUT_PREFIX_doublets.tsv, _doublets_e2e.tsv, _markers.tsv, _difftest.tsv, _motifs.tsv and prints them."""
import json
import re
import sys
from pathlib import Path

import pandas as pd

tables, prefix = Path(sys.argv[1]), sys.argv[2]


def load(p):
    return json.loads(p.read_text())


def show(name, rows):
    if not rows:
        return
    t = pd.DataFrame(rows)
    t.to_csv(f"{prefix}_{name}.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 320, "display.max_colwidth", 60, "display.max_columns", 40):
        print(f"\n== {name}\n{t.to_string(index=False)}")


rows = []
for p in sorted(tables.glob("doublets_*_seed*.json")):
    if "_e2e_" in p.name:
        continue
    r = load(p)
    name = re.match(r"doublets_(.+)_seed(\d+)\.json", p.name)
    row = {"data": name.group(1).replace("_b", ""), "seed": int(name.group(2)), "cells": r["cells"], "simulated": r["simulated"], "k_adj": r["k_adj"]}
    if "pairs" in r:
        row["pairs identical"] = r["pairs"]["identical"]
    if "scores_on_snapatac2_embedding" in r:
        s = r["scores_on_snapatac2_embedding"]
        row["own emb: rows with another count"] = s["rows_with_another_count"]
    if "mixture_on_snapatac2_scores" in r:
        m = r["mixture_on_snapatac2_scores"]
        row["mixture: starts same labels / iterations"] = f"{m['starts_with_the_same_kmeans_labels']} / {m['starts_with_the_same_iterations']}"
        row["kept start"] = f"{m['kept_start'][0]} / {m['kept_start'][1]}"
        row["iterations"] = f"{m['iterations'][0]} / {m['iterations'][1]}"
        row["means rel"] = f"{m['parameters_rel']['means']:.2g}"
        row["probability max diff"] = f"{m['probability']['largest_difference']:.2g}"
        row["calls that differ"] = m["probability"]["calls_that_differ"]
    if "whole_step" in r:
        w = r["whole_step"]
        e = w["embedding"]
        row["whole: components"] = f"{e['components'][0]} / {e['components'][1]}"
        row["whole: embedding max diff"] = f"{e.get('largest_difference_signs_aligned', float('nan')):.2g}"
        row["whole: rows with another count (cells)"] = f"{w['scores']['rows_with_another_count']} ({w['scores']['cells_with_another_count']})"
        row["whole: sim scores differ"] = w["scores"]["score_sim"]["differ"]
        row["whole: probability max diff"] = f"{w['mixture']['probability']['largest_difference']:.2g}"
        row["whole: kept library / SnapATAC2 (differ)"] = (f"{w['mixture']['kept']['library']} / {w['mixture']['kept']['snapatac2']} "
                                                           f"({w['mixture']['kept']['cells_that_differ']})")
    rows.append(row)
show("doublets", sorted(rows, key=lambda x: (x["data"], x["seed"])))

rows = []
for p in sorted(tables.glob("doublets_e2e_*_seed*.json")):
    r = load(p)
    name = re.match(r"doublets_e2e_(.+)_seed(\d+)\.json", p.name)
    rows.append({"data": name.group(1), "seed": int(name.group(2)), "cells before": f"{r['cells_before_the_doublet_step'][0]} / {r['cells_before_the_doublet_step'][1]}",
                 "same cells and order": r["the_same_cells_in_the_same_order"], "kept": f"{r['kept'][0]} / {r['kept'][1]}", "in both": r["kept_in_both"],
                 "identical": r["kept_identical_in_order"], "cell scores differ": r.get("cell_scores_that_differ"),
                 "sim scores differ": r.get("simulated_scores_that_differ"), "probability max diff": f"{r.get('largest_probability_difference', float('nan')):.2g}"})
show("doublets_e2e", rows)

rows, drows = [], []
for p in sorted(tables.glob("markers_*.json")):
    r = load(p)
    name = p.stem[len("markers_"):]
    for g in ("joint_leiden", "leiden"):
        k = f"markers_{g}"
        if k in r:
            m = r[k]
            rows.append({"run": name, "grouping": g, "groups": m["groups"], "order identical": m["group_order_identical"],
                         "z values": m["z"]["values"], "z bit-identical": m["z"]["bit_identical"], "z max diff": m["z"]["largest_difference"],
                         "tail P max rel diff": f"{m['sf']['largest_relative_difference']:.2g}", "rows": f"{m['rows'][0]} / {m['rows'][1]}",
                         "rows identical in order": m["rows_identical_in_order"]})
    if "difftest" in r:
        d = r["difftest"]
        f = d.get("followed_fits") or {}
        drows.append({"run": name, "tested": f"{d['rows'][0]} / {d['rows'][1]}", "same features": d["the_same_features"],
                      "fold change bit-identical": d["log2_fold_change"]["bit_identical"], "P bit-identical": d["p_value"]["bit_identical"],
                      "P rel diff median": f"{d['p_value']['median_relative_difference']:.2g}", "largest": f"{d['p_value']['largest_relative_difference']:.2g}",
                      "rows > 1e-12 / 1e-9 / 1e-6": " / ".join(str(d["p_value"]["rows_with_relative_difference_above"][t]) for t in ("1e-12", "1e-9", "1e-6")),
                      "adjusted P < 0.01: library / SnapATAC2 / both": " / ".join(str(v) for v in d["adjusted_p_value"]["calls_at_0.01"]),
                      "followed fits with the same iterations (reduced / full of n)": f"{f.get('iterations_reduced_the_same')} / {f.get('iterations_full_the_same')} of {f.get('features')}"})
show("markers", rows)
show("difftest", drows)

rows = []
for p in sorted(tables.glob("motifs_*.json")):
    r = load(p)
    row = {"run": p.stem[len("motifs_"):]}
    if "scanner" in r:
        s = r["scanner"]
        row.update({"motifs x sequences": f"{s['motifs']} x {s['sequences']}", "with a site SnapATAC2 / library": f"{s['sites_snapatac2']} / {s['sites_library']}",
                    "entries that differ": s["entries_that_differ"]})
    if "suite_scanner" in r:
        s = r["suite_scanner"]
        row.update({"suite scanner sites": s["sites_suite"], "in both": s["in_both"], "Jaccard": f"{s['jaccard']:.3f}",
                    "motifs with identical rows": s["motifs_with_identical_rows"], "median r per motif": f"{s['median_correlation_per_motif']:.2f}"})
    if "enrichment" in r:
        e = r["enrichment"]
        row.update({"digits": e["compared_at_digits"], "rows": e["rows"], "fold change identical": e["log2fc_bit_identical"], "P identical": e["p_bit_identical"],
                    "P max abs diff": f"{e['largest']['p_abs']:.2g}", "adjusted P max abs diff": f"{e['largest']['q_abs']:.2g}"})
    rows.append(row)
show("motifs", rows)
