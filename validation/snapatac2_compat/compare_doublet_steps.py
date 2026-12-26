#!/usr/bin/env python
"""The library's doublet step against SnapATAC2's, piece by piece.

usage: compare_doublet_steps.py SNAP_SEED_DIR OUT.json [pairs=DIR] [scores=DIR] [mixture=DIR] [scrublet=DIR]
  SNAP_SEED_DIR: one seed directory written by export_doublet_steps.py
  pairs, scores, mixture: outputs of msa_snapatac2_steps_probe in those modes on SnapATAC2's own inputs
  scrublet: its output in mode=scrublet on the same tile matrix (every piece from the library's own previous piece)
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

snap = Path(sys.argv[1])
out_json = Path(sys.argv[2])
dirs = dict(a.split("=", 1) for a in sys.argv[3:])
steps = json.loads((snap / "steps.json").read_text())
smix = json.loads((snap / "mixture.json").read_text())
n_obs, n_sim = steps["cells"], steps["simulated"]
res = {"snapatac2": str(snap), "seed": steps["seed"], "cells": n_obs, "simulated": n_sim, "k_adj": steps["k_adj"]}


def f64(p):
    return np.fromfile(p, dtype=np.float64)


def rel(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return float(np.max(np.abs(a - b) / np.maximum(np.abs(b), 1e-300))) if a.size else 0.0


def compare_pairs(d):
    a = np.fromfile(Path(d) / "pairs.i64", dtype=np.int64)
    b = np.fromfile(snap / "pairs.i64", dtype=np.int64)
    return {"pairs": int(b.size // 2), "identical": bool(np.array_equal(a, b)),
            "values_that_differ": int((a != b).sum()) if a.size == b.size else -1}


def compare_scores(d):
    d = Path(d)
    a = np.fromfile(d / "sim_neighbours.i64", dtype=np.int64)
    b = np.fromfile(snap / "sim_neighbours.i64", dtype=np.int64)
    r = {"rows": int(b.size), "rows_with_another_count": int((a != b).sum()),
         "cells_with_another_count": int((a[:n_obs] != b[:n_obs]).sum()),
         "largest_count_difference": int(np.abs(a - b).max())}
    for name in ("score_obs", "score_sim"):
        x, y = f64(d / f"{name}.f64"), f64(snap / f"{name}.f64")
        r[name] = {"values": int(y.size), "bit_identical": int((x == y).sum()), "differ": int((x != y).sum()),
                   "largest_difference": float(np.abs(x - y).max())}
    rec = json.loads((d / "record.json").read_text())
    r["library_ties"] = rec["scores"]
    return r


def compare_mixture(d):
    d = Path(d)
    rec = json.loads((d / "record.json").read_text())["mixture"]
    st = pd.read_csv(d / "mixture_starts.tsv", sep="\t", float_precision="round_trip")
    lb = [np.array([float(v) for v in line.split("\t")]) for line in open(d / "mixture_lower_bounds.tsv") if line.strip()]
    labels = np.fromfile(d / "kmeans_labels.u8", dtype=np.uint8).reshape((len(st), -1))
    slabels = np.fromfile(snap / "kmeans_labels.u8", dtype=np.uint8).reshape((len(smix["starts"]), -1))
    rows = []
    for i, s in enumerate(smix["starts"]):
        row = st.iloc[i]
        same_len = len(lb[i]) == len(s["lower_bound"])
        rows.append({
            "start": i,
            "kmeans_labels_that_differ": int((labels[i] != slabels[i]).sum()),
            "kmeans_iterations": [int(row["kmeans_iterations"]), s["kmeans_iterations"]],
            "kmeans_centers_rel": rel([row["kmeans_center_0"], row["kmeans_center_1"]], s["kmeans_centers"]),
            "iterations": [int(row["iterations"]), s["iterations"]],
            "lower_bound_final": [float(row["lower_bound"]), s["lower_bound"][-1]],
            "lower_bound_trace_largest_difference": float(np.abs(lb[i] - np.array(s["lower_bound"])).max()) if same_len else None,
            "means_rel": rel([row["mean_0"], row["mean_1"]], s["means"]),
            "covariances_rel": rel([row["covariance_0"], row["covariance_1"]], s["covariances"]),
        })
    fit = smix["fit"]
    # the kept fit at full precision
    p = {}
    for line in open(d / "mixture_fit.tsv"):
        f = line.rstrip("\n").split("\t")
        p[f[0]] = [float(v) for v in f[1:]]
    rec = dict(rec, mean_prior=p["mean_prior"][0], covariance_prior=p["covariance_prior"][0], lower_bound=p["lower_bound"][0],
               weights=p["weights"])
    r = {"starts": rows,
         "starts_with_the_same_kmeans_labels": sum(x["kmeans_labels_that_differ"] == 0 for x in rows),
         "starts_with_the_same_iterations": sum(x["iterations"][0] == x["iterations"][1] for x in rows),
         "largest_lower_bound_difference": max(abs(x["lower_bound_final"][0] - x["lower_bound_final"][1]) for x in rows),
         "kept_start": [rec["kept_start"], smix["kept_start"]],
         "iterations": [rec["iterations"], fit["iterations"]],
         "lower_bound": [rec["lower_bound"], fit["lower_bound"]],
         "priors_rel": {"mean": rel([rec["mean_prior"]], smix["mean_prior"]),
                        "covariance": rel([rec["covariance_prior"]], smix["covariance_prior"])},
         "parameters_rel": {"means": rel(p["means"], fit["means"]), "covariances": rel(p["covariances"], fit["covariances"]),
                            "precisions_cholesky": rel(p["precisions_cholesky"], fit["precisions_cholesky"]),
                            "mean_precision": rel(p["mean_precision"], fit["mean_precision"]),
                            "degrees_of_freedom": rel(p["degrees_of_freedom"], fit["degrees_of_freedom"]),
                            "weight_a": rel(p["weight_a"], fit["weight_concentration"][0]),
                            "weight_b": rel(p["weight_b"], fit["weight_concentration"][1]),
                            "weights": rel(rec["weights"], fit["weights"])},
         "component_of_the_larger_mean": [rec["component_of_the_larger_mean"], smix["component_of_the_larger_mean"]]}
    a, b = f64(d / "probability.f64"), f64(snap / "probability.f64")
    r["probability"] = {"cells": int(b.size), "bit_identical": int((a == b).sum()), "largest_difference": float(np.abs(a - b).max()),
                        "largest_relative_difference": rel(a, np.where(b == 0, 1e-300, b)),
                        "calls_that_differ": int(((a > 0.5) != (b > 0.5)).sum()),
                        "smallest_distance_of_a_probability_from_0.5": float(np.abs(b - 0.5).min())}
    ka, kb = np.fromfile(d / "kept.u8", dtype=np.uint8), np.fromfile(snap / "kept.u8", dtype=np.uint8)
    r["kept"] = {"library": int(ka.sum()), "snapatac2": int(kb.sum()), "cells_that_differ": int((ka != kb).sum())}
    return r


def compare_embedding(d):
    d = Path(d)
    ev_a, ev_b = f64(d / "merged_eigenvalues.f64"), f64(snap / "merged_eigenvalues.f64")
    r = {"components": [int(ev_a.size), int(ev_b.size)]}
    if ev_a.size != ev_b.size:
        return r
    k = ev_b.size
    A = f64(d / "merged_embedding.f64").reshape((-1, k))
    B = f64(snap / "merged_embedding.f64").reshape((-1, k))
    sign = np.sign((A * B).sum(0))
    r["eigenvalues_rel"] = rel(ev_a, ev_b)
    r["components_with_the_other_sign"] = int((sign < 0).sum())
    r["largest_difference_signs_aligned"] = float(np.abs(A * sign - B).max())
    r["lowest_correlation"] = float(min(abs(np.corrcoef(A[:, j], B[:, j])[0, 1]) for j in range(k)))
    return r


if "pairs" in dirs:
    res["pairs"] = compare_pairs(dirs["pairs"])
if "scores" in dirs:
    res["scores_on_snapatac2_embedding"] = compare_scores(dirs["scores"])
if "mixture" in dirs:
    res["mixture_on_snapatac2_scores"] = compare_mixture(dirs["mixture"])
if "scrublet" in dirs:
    d = dirs["scrublet"]
    res["whole_step"] = {"pairs": compare_pairs(d), "embedding": compare_embedding(d), "scores": compare_scores(d),
                         "mixture": compare_mixture(d), "record": json.loads((Path(d) / "record.json").read_text())}
out_json.write_text(json.dumps(res, indent=1) + "\n")


def brief(name, r):
    if name == "pairs":
        return f"pairs {r['pairs']} identical={r['identical']}"
    if name == "scores":
        return (f"neighbour counts: rows with another count {r['rows_with_another_count']} of {r['rows']} (cells {r['cells_with_another_count']}); "
                f"scores differing obs {r['score_obs']['differ']} sim {r['score_sim']['differ']}; ties {r['library_ties']}")
    if name == "mixture":
        return (f"k-means labels the same in {r['starts_with_the_same_kmeans_labels']} of {len(r['starts'])} starts; iterations the same in "
                f"{r['starts_with_the_same_iterations']}; largest lower-bound difference {r['largest_lower_bound_difference']:.3g}; kept start {r['kept_start']}; "
                f"iterations {r['iterations']}; means rel {r['parameters_rel']['means']:.3g}; covariances rel {r['parameters_rel']['covariances']:.3g}; "
                f"probability: {r['probability']['bit_identical']} of {r['probability']['cells']} bit-identical, largest difference "
                f"{r['probability']['largest_difference']:.3g}; calls that differ {r['probability']['calls_that_differ']}; kept {r['kept']}")
    if name == "embedding":
        if "eigenvalues_rel" not in r:
            return f"components {r['components']}"
        return (f"components {r['components']}; eigenvalues rel {r['eigenvalues_rel']:.3g}; largest difference {r['largest_difference_signs_aligned']:.3g} "
                f"({r['components_with_the_other_sign']} with the other sign); lowest correlation {r['lowest_correlation']:.16f}")
    return ""


print(f"seed {res['seed']}: {n_obs} cells, {n_sim} simulated, k_adj {res['k_adj']}")
if "pairs" in res:
    print("  [identical input] " + brief("pairs", res["pairs"]))
if "scores_on_snapatac2_embedding" in res:
    print("  [identical input] " + brief("scores", res["scores_on_snapatac2_embedding"]))
if "mixture_on_snapatac2_scores" in res:
    print("  [identical input] " + brief("mixture", res["mixture_on_snapatac2_scores"]))
if "whole_step" in res:
    w = res["whole_step"]
    for k in ("pairs", "embedding", "scores", "mixture"):
        print("  [whole step] " + brief(k, w[k]))
