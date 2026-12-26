"""Check run --atac-compat signac and its single options --atac-lsi-extra-work and --atac-lsi-start.

The value sets Signac's own defaults (RunTFIDF, FindTopFeatures' percentile rule at q5, RunSVD(n = 50), components
2 to n). The reference files were written with RunSVD(n = 10) and every component kept, so the runs that are
compared with them give --atac-n-comps 10 and the depth rule with a limit above 1 beside the value.

The peak counts are constructed (400 cells of 14 groups, 3,000 peaks; the generator below is that of
validation/atac_compat/make_counts.py). The reference files in atac_compat/ are what Signac 1.15.0
returns for them: the peaks FindTopFeatures(min.cutoff = "q5") keeps, the embedding and singular
values of RunTFIDF(method = 1) and RunSVD(n = 10), and, for the same TF-IDF matrix, R's irlba in its
default working dimension and a full decomposition by R's svd; r_start_seed1.txt holds the start
vector of that RunSVD call, R's draws after set.seed(1), one per kept peak in Signac's order.
validation/atac_compat/ has the scripts that wrote them.
"""
import json
from pathlib import Path
import subprocess
import sys

import anndata as ad
import h5py
import mudata as md
import numpy as np
import pandas as pd
from scipy import sparse

exe, out = sys.argv[1], Path(sys.argv[2])
ref = Path(__file__).resolve().parent / "atac_compat"
out.mkdir(parents=True, exist_ok=False)
md.set_options(pull_on_update=False)
N_CELLS, N_PEAKS, N_GROUPS, SEED, n = 400, 3000, 14, 7, 10


def make_counts():
    rng = np.random.RandomState(SEED)
    group = rng.randint(N_GROUPS, size=N_CELLS)
    depth = np.exp(rng.normal(0.0, 0.5, N_CELLS))
    profile = np.tile(rng.gamma(0.5, 0.04, N_PEAKS), (N_GROUPS, 1))
    for g in range(N_GROUPS):
        on = rng.choice(N_PEAKS, 300, replace=False)
        profile[g, on] += rng.gamma(2.0, 0.2 * 0.84 ** g, 300)   # each group weaker than the one before
    return rng.poisson(depth[:, None] * profile[group]).astype(np.int64)


counts = make_counts()
peaks = [f"chr1:{1000 * j}-{1000 * j + 500}" for j in range(N_PEAKS)]
atac = ad.AnnData(sparse.csr_matrix(counts.astype(np.float32)), obs=pd.DataFrame(index=[f"cell{i}" for i in range(N_CELLS)]),
                  var=pd.DataFrame(index=peaks))
md.MuData({"atac": atac}).write_h5mu(out / "counts.h5mu")
# Every component is kept (--lsi-depth-cor-max above 1) so that the ten can be compared.
base = [exe, "run", "--input-h5mu", out / "counts.h5mu", "--cell-filter", "none", "--doublets", "none", "--markers", "none",
        "--atac-markers", "none", "--umap", "no", "--cluster", "none", "--joint", "none", "--threads", "2",
        "--atac-n-comps", n, "--lsi-depth-cor-max", "1.5"]


def run(name, extra, ok=True, command=None):
    p = subprocess.run([str(a) for a in (command or base) + extra + ["--out-dir", out / name]], capture_output=True, text=True)
    assert (p.returncode == 0) == ok, (name, p.stderr[-2000:])
    if not ok:
        return p.stderr
    record = json.loads((out / name / "run_record.json").read_text())
    with h5py.File(out / name / "analysis.h5mu", "r") as f:
        var = f["mod/atac/var"]
        return {"record": record, "resolved": record["params"]["resolved"], "reduction": record["results"]["atac"]["reduction"],
                "selected": var["selected"][()].astype(bool), "lsi": f["mod/atac/obsm/X_lsi"][()].astype(float)}


def worst(a, b):
    """Largest coordinate difference per component, each component given the sign of the reference."""
    s = np.sign((a * b).sum(axis=0))
    return np.abs(a * s - b).max(axis=0)


signac = np.loadtxt(ref / "signac_lsi.tsv")
irlba_default = np.loadtxt(ref / "irlba_default_work.tsv")
full = np.loadtxt(ref / "svd_full.tsv")
kept = np.loadtxt(ref / "signac_kept_peaks.txt", dtype=int)
full_d = np.loadtxt(ref / "svd_full_singular_values.txt")
# The constructed case: the tenth singular value is 4% above the eleventh, which is 1% above the twelfth.
assert 1.02 < full_d[9] / full_d[10] < 1.06 and full_d[10] / full_d[11] < 1.02, full_d
# RunSVD (working dimension 3 n) returns the full decomposition to 1e-6 in every component; R's irlba in its
# default working dimension (n + 7), at the same tolerance, does not in the last one.
assert worst(signac, full).max() < 1e-6, worst(signac, full)
assert worst(irlba_default, full)[-1] > 1e-4, worst(irlba_default, full)

# ---- Defaults: the record has none of the new entries.
default = run("default", [])
for key in ("atac_compat", "atac_lsi_extra_work", "atac_lsi_start", "atac_lsi_precision", "atac_compat_reference", "atac_compat_not_reproduced"):
    assert key not in default["resolved"], key
assert "extra_work" not in default["reduction"] and "start_vector" not in default["reduction"]
assert "values_precision" not in default["reduction"]
# The kept peaks are those of FindTopFeatures(min.cutoff = "q5") that have a count (here the 5% quantile of the
# peak totals is 0, and Signac then also keeps the peaks without counts, which are zero columns of the
# decomposed matrix), and the ten components are all kept.
with_counts = np.flatnonzero(counts.sum(axis=0) > 0)
assert len(kept) == N_PEAKS and len(with_counts) < N_PEAKS
assert sorted(np.flatnonzero(default["selected"])) == sorted(with_counts)
assert default["lsi"].shape == (N_CELLS, n) and default["reduction"]["kept_components"] == list(range(n))
d_default = worst(default["lsi"], signac)

# ---- The compatibility value: FindTopFeatures' kept peaks, RunSVD's working dimension, its embedding. The value
# keeps components by position (2 to n, the vignette's dims); here every component is kept through the depth rule
# of the base command, given beside the value, so that the ten can be compared with the reference files, which
# were written with RunSVD(n = 10).
V = ["--atac-compat", "signac", "--atac-lsi-drop-first", "rule"]
compat = run("compat", V)
r = compat["resolved"]
assert (r["atac_compat"], r["atac_lsi_extra_work"], r["atac_lsi_start"], r["atac_lsi_precision"]) == ("signac", 2 * n, "r", "double")
assert compat["reduction"]["values_precision"] == "double"
assert "RunSVD" in r["atac_compat_reference"] and any("start vector" in x for x in r["atac_compat_not_reproduced"])
assert "set.seed(0)" in compat["reduction"]["start_vector"] and "order of the peak matrix of this run" in compat["reduction"]["start_vector_order"]
given = [x for x in r["atac_compat_not_reproduced"] if "this run was given" in x]
assert len(given) == 1 and f"--atac-n-comps {n}" in given[0] and "--atac-features count-percentile" in given[0], given
assert (r["atac_features"], r["atac_feature_value"], r["atac_norm"], r["atac_lsi_drop_first"]) == ("count-percentile", 0.05, "log-tfidf", "rule")
assert compat["reduction"]["extra_work"] == 2 * n
d_compat = worst(compat["lsi"], signac)
# single precision in the object: 1e-5 of a standardized coordinate is the criterion for equality
assert d_compat.max() < 1e-5, d_compat
assert d_default[:-1].max() < 1e-5 and d_default[-1] > 20 * d_compat[-1] and d_default[-1] > 1e-4, (d_default, d_compat)
# The value's percentile rule keeps what FindTopFeatures keeps: here every peak, those without counts included.
assert compat["selected"].all() and sorted(np.flatnonzero(compat["selected"])) == sorted(kept)
quantile = run("compat_quantile", V + ["--atac-features", "count-quantile"])
assert (quantile["selected"] == default["selected"]).all() and worst(quantile["lsi"], signac).max() < 1e-5
assert any("--atac-features count-quantile" in x for x in quantile["resolved"]["atac_compat_not_reproduced"])

# ---- The single options by themselves are the same run; a given option overrides the value.
spelled = run("spelled", ["--atac-lsi-extra-work", 2 * n, "--atac-lsi-start", "r", "--atac-lsi-precision", "double",
                          "--atac-features", "count-percentile"])
assert spelled["resolved"]["atac_compat"] == "none" and spelled["resolved"]["atac_lsi_extra_work"] == 2 * n
assert spelled["resolved"]["atac_lsi_start"] == "r" and "atac_compat_reference" not in spelled["resolved"]
assert np.array_equal(spelled["lsi"], compat["lsi"])
override = run("override", V + ["--atac-lsi-extra-work", "auto", "--atac-lsi-start", "suite",
                                "--atac-lsi-precision", "single", "--atac-features", "count-quantile"])
assert override["resolved"]["atac_lsi_extra_work"] == "auto" and "extra_work" not in override["reduction"]
assert override["resolved"]["atac_lsi_start"] == "suite" and "start_vector" not in override["reduction"]
assert any("another --atac-lsi-extra-work" in x for x in override["resolved"]["atac_compat_not_reproduced"])
assert any("--atac-lsi-start suite" in x for x in override["resolved"]["atac_compat_not_reproduced"])
assert any("--atac-lsi-precision single" in x for x in override["resolved"]["atac_compat_not_reproduced"])
assert override["resolved"]["atac_lsi_precision"] == "single" and "values_precision" not in override["reduction"]
assert np.array_equal(override["lsi"], default["lsi"])

# ---- The start vector. The reference embedding is RunSVD's after set.seed(1): with --seed 1 the decomposition
# starts from R's vector for that call. Signac's order of the kept peaks is by decreasing count, equal counts in
# the order of the matrix rows; a peak's draw is the one at its place in that order (the peaks without counts,
# which Signac keeps here, and this command with it under the value's percentile rule, come last).
total = counts.sum(axis=0)
order = np.argsort(-total, kind="stable")
assert np.array_equal(order, kept)                                   # Signac's order of the kept peaks
r_start = np.loadtxt(ref / "r_start_seed1.txt")
assert r_start.shape == (N_PEAKS,)
seed1 = run("seed1", V + ["--seed", "1"])
start_only = run("start_only", ["--atac-lsi-start", "r", "--seed", "1"])
assert "set.seed(1)" in seed1["reduction"]["start_vector"]
# The record names the first peaks of that order and their draws.
assert seed1["reduction"]["start_vector_first_peaks"] == [peaks[j] for j in kept[:5]]
assert np.allclose(seed1["reduction"]["start_vector_first_values"], r_start[:5], rtol=0, atol=1e-9)  # ten digits in the record
assert start_only["resolved"]["atac_lsi_extra_work"] == "auto" and start_only["resolved"]["atac_lsi_start"] == "r"
d_seed1 = worst(seed1["lsi"], signac)
assert d_seed1.max() < 1e-5, d_seed1
assert seed1["selected"].all()
# Where the decomposition stops short of convergence the start decides the result: R's irlba in its default
# working dimension (n + 7) after set.seed(1) leaves the last component 8.5e-4 from the full decomposition. From
# R's start in that working dimension this command returns R's vector; from its own start another one.
seven_r = run("seven_r", ["--atac-lsi-extra-work", "7", "--atac-lsi-start", "r", "--seed", "1"])
seven_suite = run("seven_suite", ["--atac-lsi-extra-work", "7", "--seed", "1"])
d_seven_r, d_seven_suite = worst(seven_r["lsi"], irlba_default), worst(seven_suite["lsi"], irlba_default)
assert d_seven_r.max() < 1e-5 and d_seven_suite[-1] > 1e-4 and worst(seven_r["lsi"], full)[-1] > 1e-4, (d_seven_r, d_seven_suite)
# R's irlba in its default working dimension (n + 7) is extra work 7 here.
seven = run("seven", ["--atac-lsi-extra-work", "7"])
assert seven["reduction"]["extra_work"] == 7
assert worst(seven["lsi"], full)[-1] > 1e-4

# ---- Precision of the TF-IDF values in the decomposition. Signac decomposes double-precision values. On this
# small matrix both precisions give RunSVD's embedding to what its single-precision storage leaves (3e-7 of a
# standardized coordinate); the embedding from the double values is not further from it in any component.
single = run("single", V + ["--seed", "1", "--atac-lsi-precision", "single"])
d_single = worst(single["lsi"], signac)
assert seed1["resolved"]["atac_lsi_precision"] == "double" and single["resolved"]["atac_lsi_precision"] == "single"
assert not np.array_equal(single["lsi"], seed1["lsi"])
assert d_seed1.max() < 3e-7 and d_single.max() < 4e-7 and (d_seed1 <= d_single + 1e-12).all(), (d_seed1, d_single)
assert np.array_equal(run("double_only", ["--atac-lsi-precision", "double"])["selected"], default["selected"])
assert "--atac-lsi-precision needs --atac-reduction lsi" in run(
    "bad_precision", ["--atac-lsi-precision", "double", "--atac-reduction", "spectral"], ok=False)
assert "invalid value for --atac-lsi-precision" in run("bad_precision_value", ["--atac-lsi-precision", "half"], ok=False)

# ---- Components kept by position (--atac-lsi-drop-first); the compatibility value sets it to 1.
assert "atac_lsi_drop_first" not in default["resolved"] and compat["resolved"]["atac_lsi_drop_first"] == "rule"
assert "kept_by" not in default["reduction"]
by_rule = run("by_rule", [], command=base[:-2])                       # the depth rule at its default limit
dropped = [c for c in range(n) if c not in by_rule["reduction"]["kept_components"]]
assert dropped == [0], dropped                                       # the first component follows depth
first = run("drop_first", ["--atac-lsi-drop-first", "1"], command=base[:-2])
assert first["resolved"]["atac_lsi_drop_first"] == 1 and "after the first 1" in first["reduction"]["kept_by"]
assert first["reduction"]["kept_components"] == list(range(1, n)) and np.array_equal(first["lsi"], by_rule["lsi"])
none_dropped = run("drop_none", ["--atac-lsi-drop-first", "0"], command=base[:-2])
assert none_dropped["reduction"]["kept_components"] == list(range(n)) and np.array_equal(none_dropped["lsi"], default["lsi"])
three = run("drop_three", ["--atac-lsi-drop-first", "3", "--atac-compat", "signac"], command=base[:-2])
assert three["lsi"].shape == (N_CELLS, n - 3) and np.array_equal(three["lsi"], compat["lsi"][:, 3:])
assert any("kept by position" in x for x in three["resolved"]["atac_compat_not_reproduced"])
assert run("drop_rule", ["--atac-lsi-drop-first", "rule"], command=base[:-2])["resolved"]["atac_lsi_drop_first"] == "rule"
assert "give one of the two" in run("bad_drop_both", ["--atac-lsi-drop-first", "1"], ok=False)   # base gives --lsi-depth-cor-max
assert "--atac-lsi-drop-first must be rule or a whole number" in run("bad_drop", ["--atac-lsi-drop-first", str(n)], ok=False, command=base[:-2])
assert "--atac-lsi-drop-first needs --atac-reduction lsi" in run(
    "bad_drop_reduction", ["--atac-lsi-drop-first", "1", "--atac-reduction", "spectral"], ok=False, command=base[:-2])

assert "--atac-compat must be none, signac or snapatac2" in run("bad_compat", ["--atac-compat", "archr"], ok=False)
assert "--atac-lsi-extra-work must be auto or a whole number above 0" in run("bad_work", ["--atac-lsi-extra-work", "0"], ok=False)
assert "--atac-lsi-extra-work needs --atac-reduction lsi" in run(
    "bad_reduction", ["--atac-lsi-extra-work", "20", "--atac-reduction", "spectral"], ok=False)
assert "invalid value for --atac-lsi-start" in run("bad_start", ["--atac-lsi-start", "signac"], ok=False)
assert "--atac-lsi-start needs --atac-reduction lsi" in run(
    "bad_start_reduction", ["--atac-lsi-start", "r", "--atac-reduction", "spectral"], ok=False)
assert "R's seeds end at 2147483647" in run("bad_seed", V + ["--seed", "2147483648"], ok=False)
# ---- The value by itself: the functions' own defaults (RunTFIDF(method = 1, scale.factor = 1e4), FindTopFeatures'
# percentile rule at q5, RunSVD(n = 50)) and components 2 to 50. Its second to tenth components are those of the
# full decomposition of the reference files.
alone = base[:-4]                                                    # without --atac-n-comps and --lsi-depth-cor-max
assert alone[-1] == "2" and "--atac-n-comps" not in alone
value = run("value", ["--atac-compat", "signac", "--seed", "1"], command=alone)
r = value["resolved"]
assert (r["atac_norm"], r["atac_scale_factor"], r["atac_features"], r["atac_feature_value"], r["atac_n_comps"], r["atac_lsi_drop_first"],
        r["atac_lsi_extra_work"]) == ("log-tfidf", 10000, "count-percentile", 0.05, 50, 1, 100)
assert not any("this run was given" in x for x in r["atac_compat_not_reproduced"])
assert value["selected"].all() and value["reduction"]["kept_components"] == list(range(1, 50)) and value["lsi"].shape == (N_CELLS, 49)
d_value = worst(value["lsi"][:, :n - 1], full[:, 1:])
assert d_value.max() < 1e-5, d_value
assert "--atac-compat signac keeps components by position" in run("bad_value_depth", ["--atac-compat", "signac"], ok=False)
print("atac compat checks passed; largest difference from RunSVD per component, default:",
      " ".join(f"{x:.1e}" for x in d_default), "| compat:", " ".join(f"{x:.1e}" for x in d_compat),
      "| seed 1, R's start, values in double:", " ".join(f"{x:.1e}" for x in d_seed1), "| in single:", " ".join(f"{x:.1e}" for x in d_single),
      "| from R's irlba in its default working dimension, last component: R's start %.1e, suite start %.1e" % (d_seven_r[-1], d_seven_suite[-1]))
