"""Check run --marker-compat seurat5 and its single options --marker-continuity,
--atac-marker-depth and --atac-marker-pct-round.

The counts are constructed (800 cells in three groups, 90 genes, 140 peaks; the generator below is
that of validation/marker_compat/make_counts.py). The reference files in marker_compat/ are what
Seurat 5.3.0's FindMarkers returns for them when it is called as the reference chain calls it:
test.use = "wilcox" with min.pct = 0 on the normalized RNA values, and test.use = "LR" on the peak
counts with latent variable log1p(peak counts of the cell) and min.pct = 0.048, each group against
the other cells. validation/marker_compat/ has the scripts that wrote them.

The value itself sets FindAllMarkers' own defaults for every modality (the Wilcoxon test on the data
layer, min.pct = 0.01, logfc.threshold = 0.1, min.cells.group = 3, return.thresh = 0.01, Seurat's
avg_log2FC). seurat_findallmarkers_rna.tsv and seurat_findallmarkers_atac.tsv are FindAllMarkers at
its defaults on the same counts, the peak assay holding TF-IDF values in its data layer
(validation/marker_compat/export_findallmarkers_reference.R). The comparisons with the first two files
give the earlier calls beside the value as explicit options (EARLIER).
"""
import json
from pathlib import Path
import subprocess
import sys

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
from scipy import sparse

exe, out = sys.argv[1], Path(sys.argv[2])
ref = Path(__file__).resolve().parent / "marker_compat"
out.mkdir(parents=True, exist_ok=True)
md.set_options(pull_on_update=False)
N, N_GENES, N_PEAKS, SEED = 800, 90, 140, 19
GROUPS = ["A"] * 400 + ["B"] * 240 + ["C"] * 160
EDGE_CELLS = [17, 18, 19, 20, 21, 22, 19, 19]     # cells of A with a count, for the last eight peaks
MIN_PCT = 0.048


def make_counts():
    rng = np.random.RandomState(SEED)
    g = np.array([0] * 400 + [1] * 240 + [2] * 160)
    depth = np.exp(rng.normal(0.0, 0.4, N))
    gene_rate = rng.gamma(1.0, 1.5, (3, N_GENES))
    gene_rate[1:] = gene_rate[0] * np.exp(rng.normal(0.0, 0.5, (2, N_GENES)))
    rna = rng.poisson(depth[:, None] * gene_rate[g])
    rna[:, 0] += 1                                    # every cell has RNA counts
    n_free = N_PEAKS - len(EDGE_CELLS)
    peak_rate = rng.gamma(0.6, 0.25, (3, n_free))
    peak_rate[1:] = peak_rate[0] * np.exp(rng.normal(0.0, 0.7, (2, n_free)))
    atac = np.zeros((N, N_PEAKS), dtype=np.int64)
    atac[:, :n_free] = rng.poisson(depth[:, None] * peak_rate[g])
    for j, k in enumerate(EDGE_CELLS):                # counts in k cells of A and in 3 + j cells outside it
        atac[rng.choice(400, k, replace=False), n_free + j] = 1 + rng.poisson(0.5, k)
        atac[400 + rng.choice(400, 3 + j, replace=False), n_free + j] = 1
    return rna.astype(np.int64), atac


rna, atac = make_counts()
cells = [f"cell{i}" for i in range(N)]
obs = pd.DataFrame({"group": GROUPS}, index=cells)
genes, peaks = [f"gene{j}" for j in range(N_GENES)], [f"chr1:{1000 * j}-{1000 * j + 500}" for j in range(N_PEAKS)]
peak_name = {p: f"peak{j}" for j, p in enumerate(peaks)}
mods = {"rna": ad.AnnData(sparse.csr_matrix(rna.astype(np.float32)), obs=obs.copy(), var=pd.DataFrame(index=genes)),
        "atac": ad.AnnData(sparse.csr_matrix(atac.astype(np.float32)), obs=obs.copy(), var=pd.DataFrame(index=peaks))}
m = md.MuData(mods)
m.obs = obs.copy()
m.write_h5mu(out / "counts.h5mu")
base = [exe, "run", "--input-h5mu", str(out / "counts.h5mu"), "--cell-filter", "none", "--doublets", "none",
        "--rna-reduction", "none", "--atac-reduction", "none", "--cluster", "none", "--joint", "none", "--umap", "no",
        "--marker-groups", "obs:group", "--marker-top", "0", "--atac-marker-min-pct", str(MIN_PCT), "--threads", "2"]


def run(name, extra=(), ok=True):
    p = subprocess.run(base + ["--out-dir", str(out / name)] + list(extra), capture_output=True, text=True)
    assert (p.returncode == 0) == ok, (name, p.stderr[-2000:])
    if not ok:
        return p.stderr
    record = json.loads((out / name / "run_record.json").read_text())
    kw = dict(sep="\t", dtype={"group": str, "feature": str}, float_precision="round_trip")
    wil = pd.read_csv(out / name / "tables/markers_rna.tsv", **kw).set_index(["group", "feature"])
    lr = pd.read_csv(out / name / "tables/markers_atac_full.tsv.gz", **kw)
    lr["feature"] = lr["feature"].map(peak_name)
    return record, wil, lr.set_index(["group", "feature"])


kw = dict(sep="\t", dtype={"group": str, "feature": str}, float_precision="round_trip")
r_rna = pd.read_csv(ref / "seurat_rna_markers.tsv", **kw).set_index(["group", "feature"])
r_atac = pd.read_csv(ref / "seurat_atac_markers.tsv", **kw).set_index(["group", "feature"])
assert len(r_rna) == 3 * N_GENES and 200 < len(r_atac) < 3 * N_PEAKS


def log10_p_gap(suite, r):
    """Largest |difference of log10 P| over the rows of R's table."""
    a = suite.loc[r.index, "pval"].to_numpy(float)
    b = r["p_val"].to_numpy(float)
    assert (a > 0).all() and (b > 0).all()
    return float(np.abs(np.log10(a) - np.log10(b)).max())


# ---- Defaults: no new entry in the record; other P values and other tested peaks than Seurat's.
r_default, w_default, l_default = run("default")
resolved = r_default["params"]["resolved"]
for key in ("marker_compat", "marker_continuity", "atac_marker_depth", "atac_marker_pct_round", "marker_compat_reference",
            "marker_compat_not_reproduced"):
    assert key not in resolved, key
assert "no continuity correction" in r_default["results"]["markers"]["rna"]["method"]
assert "max(" in r_default["results"]["markers"]["atac"]["depth"] and "rounded" not in r_default["results"]["markers"]["atac"]["filter"]
gap_default = log10_p_gap(w_default, r_rna)
assert 1e-4 < gap_default < 0.1, gap_default
edge = {f"peak{N_PEAKS - 8 + j}": k for j, k in enumerate(EDGE_CELLS)}
# R tests the peaks with a count in 19 of the 400 cells of A: round(0.0475, 3) is 0.048. Unrounded, 0.0475 is under 0.048.
r_a = set(r_atac.loc["A"].index)
assert {p for p, k in edge.items() if k >= 19} <= r_a and not {p for p, k in edge.items() if k < 19} & r_a
d_a = set(l_default.loc["A"].index)
assert {p for p, k in edge.items() if k >= 20} <= d_a and not {p for p, k in edge.items() if k <= 19} & d_a
assert set(l_default.index) != set(r_atac.index)

# ---- The compatibility value with the earlier reference chain's calls as explicit options beside it (every gene
# listed, the likelihood-ratio test on peak counts with a depth covariate at the base command's detection limit):
# Seurat's P values for every gene, its tested peaks, their P values.
EARLIER = ["--atac-markers", "lr", "--marker-min-pct", "0", "--marker-logfc-threshold", "0", "--marker-min-cells-group", "0",
           "--marker-max-pval", "none", "--marker-fold-change", "suite", "--marker-pct-round", "none"]
r_compat, w_compat, l_compat = run("compat", ["--marker-compat", "seurat5"] + EARLIER)
resolved = r_compat["params"]["resolved"]
assert (resolved["marker_compat"], resolved["marker_continuity"], resolved["atac_marker_depth"], resolved["atac_marker_pct_round"]) == \
    ("seurat5", True, "log1p", "3")
assert "FindAllMarkers" in resolved["marker_compat_reference"]
given = [x for x in resolved["marker_compat_not_reproduced"] if "this run was given" in x]
assert len(given) == 4 and any("--atac-markers lr" in x for x in given) and any(x.startswith("rows:") for x in given) \
    and any("--marker-fold-change suite" in x for x in given) and any("--marker-pct-round none" in x for x in given), given
assert "continuity correction" in r_compat["results"]["markers"]["rna"]["method"] and \
    "no continuity" not in r_compat["results"]["markers"]["rna"]["method"]
assert "log(1 +" in r_compat["results"]["markers"]["atac"]["depth"] and "rounded" in r_compat["results"]["markers"]["atac"]["filter"]
gap_rna = log10_p_gap(w_compat, r_rna)
assert gap_rna < 2.5e-6, gap_rna                     # the table prints six significant digits: up to 2.2e-6
assert set(l_compat.index) == set(r_atac.index), (len(l_compat), len(r_atac))
gap_atac = log10_p_gap(l_compat, r_atac)
assert gap_atac < 1e-6, gap_atac
got = l_compat.loc[r_atac.index]
assert np.array_equal(got["pct_in"].to_numpy(float), r_atac["pct_1"].to_numpy(float))
assert np.array_equal(got["pct_out"].to_numpy(float), r_atac["pct_2"].to_numpy(float))

# ---- Each single option by itself; an option overrides the value.
r_c, w_c, l_c = run("continuity", ["--marker-continuity", "yes"])
assert r_c["params"]["resolved"]["marker_compat"] == "none" and "marker_compat_reference" not in r_c["params"]["resolved"]
assert log10_p_gap(w_c, r_rna) < 2.5e-6 and set(l_c.index) == set(l_default.index)
assert np.array_equal(l_c["pval"].to_numpy(), l_default.loc[l_c.index, "pval"].to_numpy())
_, w_d, l_d = run("depth", ["--atac-marker-depth", "log1p"])
assert set(l_d.index) == set(l_default.index) and np.array_equal(w_d["pval"].to_numpy(), w_default.loc[w_d.index, "pval"].to_numpy())
shared = r_atac.index.intersection(l_d.index)
assert len(shared) > 200 and log10_p_gap(l_d, r_atac.loc[shared]) < 1e-6
assert log10_p_gap(l_default, r_atac.loc[shared]) > 1e-4          # log(depth) is another covariate
_, _, l_r = run("round", ["--atac-marker-pct-round", "3"])
assert set(l_r.index) == set(r_atac.index)
r_o, w_o, l_o = run("override", ["--marker-compat", "seurat5", "--marker-continuity", "no", "--atac-marker-pct-round", "none"] +
                    [x for i, x in enumerate(EARLIER) if x != "--marker-pct-round" and (i == 0 or EARLIER[i - 1] != "--marker-pct-round")])
assert any("--marker-continuity no" in x for x in r_o["params"]["resolved"]["marker_compat_not_reproduced"])
assert any("--atac-marker-pct-round none" in x for x in r_o["params"]["resolved"]["marker_compat_not_reproduced"])
assert np.array_equal(w_o["pval"].to_numpy(), w_default.loc[w_o.index, "pval"].to_numpy()) and set(l_o.index) == set(l_default.index)

# ---- The value by itself: FindAllMarkers at its defaults for RNA and for the peaks (the Wilcoxon test on the
# TF-IDF values). The same rows, P values, fold changes and detection fractions as Seurat's tables.
def without(command, *options):
    return [x for i, x in enumerate(command) if x not in options and (i == 0 or command[i - 1] not in options)]


alone = without(base, "--atac-marker-min-pct", "--marker-top")
p = subprocess.run(alone + ["--out-dir", str(out / "value"), "--marker-compat", "seurat5"], capture_output=True, text=True)
assert p.returncode == 0, p.stderr[-2000:]
r_value = json.loads((out / "value/run_record.json").read_text())
resolved = r_value["params"]["resolved"]
want = {"markers": "wilcoxon", "atac_markers": "wilcoxon", "marker_continuity": True, "marker_min_pct": 0.01, "atac_marker_min_pct": 0.01,
        "marker_logfc_threshold": 0.1, "marker_min_cells_group": 3, "marker_max_pval": 0.01, "marker_fold_change": "seurat5",
        "marker_pct_round": "3", "atac_marker_pct_round": "3", "marker_top": 0, "marker_precision": "rank-single", "marker_ties": "below-largest"}
assert {k: resolved[k] for k in want} == want, {k: resolved[k] for k in want}
assert not any("this run was given" in x for x in resolved["marker_compat_not_reproduced"])
assert r_value["results"]["markers"]["rna"]["rows"]["max_pval"] == 0.01 and "sum(expm1(x_in)) + 1" in r_value["results"]["markers"]["rna"]["fold_change"]
assert r_value["results"]["markers"]["atac"]["test"] == "wilcoxon" and "mean(x_in) + 1/10000" in r_value["results"]["markers"]["atac"]["fold_change"]
assert r_value["results"]["markers"]["atac"]["values_precision"] == "double" and r_value["results"]["markers"]["rna"]["values_precision"] == "double"
largest = {}
p = subprocess.run(alone + ["--out-dir", str(out / "ties_all"), "--marker-compat", "seurat5", "--marker-ties", "all"], capture_output=True, text=True)
assert p.returncode == 0, p.stderr[-2000:]
r_ties = json.loads((out / "ties_all/run_record.json").read_text())
assert r_ties["params"]["resolved"]["marker_ties"] == "all" and any("--marker-ties all" in x for x in r_ties["params"]["resolved"]["marker_compat_not_reproduced"])
assert "tie_term" in r_value["results"]["markers"]["rna"] and "tie_term" in r_value["results"]["markers"]["atac"] and "tie_term" not in r_ties["results"]["markers"]["rna"]
r_test = pd.read_csv(ref / "r_wilcox_test_peaks.tsv", **kw).set_index(["group", "feature"])
assert len(r_test) == 408 and int((np.abs(r_test["presto"] - r_test["wilcox_test"]) / r_test["wilcox_test"] > 1e-12).sum()) == 57
for name, table, reference, rename in (("rna", "markers_rna.tsv", "seurat_findallmarkers_rna.tsv", None),
                                       ("peaks", "markers_atac_full.tsv.gz", "seurat_findallmarkers_atac.tsv", peak_name),
                                       ("peaks, listed", "markers_atac.tsv", "seurat_findallmarkers_atac.tsv", peak_name)):
    got = pd.read_csv(out / "value/tables" / table, **kw)
    if rename:
        got["feature"] = got["feature"].map(rename)
    got = got.set_index(["group", "feature"]); r_all = pd.read_csv(ref / reference, **kw).set_index(["group", "feature"])
    assert 100 < len(r_all) < len(got.index.levels[1]) * 3
    assert set(got.index) == set(r_all.index), (name, len(got), len(r_all), sorted(set(got.index) ^ set(r_all.index))[:5])
    got = got.loc[r_all.index]
    # RNA: the table prints six digits. Peaks: the function Seurat calls for the test (presto 1.0.0) returns P
    # values up to 1e-5 (relative) from those of R's own wilcox.test(exact = FALSE, correct = TRUE) on the same
    # values (57 of the 408 tests of r_wilcox_test_peaks.tsv): its tie term has no part for the cells that share
    # the largest value. The value sets that rule (--marker-ties below-largest), so the P values are Seurat's;
    # with --marker-ties all beside the value they are wilcox.test's.
    assert log10_p_gap(got, r_all) < (2.5e-6 if name == "rna" else 1e-10), (name, log10_p_gap(got, r_all))
    if name != "rna":
        own = r_test.loc[r_all.index]
        assert (np.abs(own["presto"].to_numpy(float) - r_all["p_val"].to_numpy(float)) <= 1e-13 * r_all["p_val"].to_numpy(float)).all()
        rel = np.abs(got["pval"].to_numpy(float) - own["presto"].to_numpy(float)) / own["presto"].to_numpy(float)
        assert rel.max() < 1e-11, (name, rel.max())
        every = pd.read_csv(out / "ties_all/tables" / table, **kw)
        every["feature"] = every["feature"].map(rename); every = every.set_index(["group", "feature"]).loc[r_all.index]
        rel = np.abs(every["pval"].to_numpy(float) - own["wilcox_test"].to_numpy(float)) / own["wilcox_test"].to_numpy(float)
        assert rel.max() < 1e-12, (name, rel.max())
        assert int((every["pval"].to_numpy(float) != got["pval"].to_numpy(float)).sum()) >= 1
    fold = np.abs(got["logfc"].to_numpy(float) - r_all["avg_log2FC"].to_numpy(float)) / np.abs(r_all["avg_log2FC"].to_numpy(float))
    assert fold.max() < (1e-5 if name == "rna" else 1e-9), (name, fold.max())                  # six printed digits for RNA
    assert np.abs(got["pct_in"].to_numpy(float) - r_all["pct_1"].to_numpy(float)).max() < 1e-12, name
    assert np.abs(got["pct_out"].to_numpy(float) - r_all["pct_2"].to_numpy(float)).max() < 1e-12, name
    assert (r_all["p_val"].to_numpy(float) < 0.01).all() and (np.abs(r_all["avg_log2FC"].to_numpy(float)) >= 0.1).all()
    largest[name] = (len(r_all), log10_p_gap(got, r_all), float(fold.max()))
# Each row rule by itself lists fewer rows than no rule and more than all of them together; a rule is recorded when given.
counts = {}
for name, extra in (("none", []), ("min_pct", ["--marker-min-pct", "0.4"]), ("logfc", ["--marker-logfc-threshold", "0.5"]),
                    ("max_pval", ["--marker-max-pval", "1e-6"]), ("all_three", ["--marker-min-pct", "0.4", "--marker-logfc-threshold", "0.5", "--marker-max-pval", "1e-6"])):
    rec, wil, _ = run("rows_" + name, extra)
    counts[name] = len(wil)
    assert ("rows" in rec["results"]["markers"]["rna"]) == bool(extra) and ("marker_min_pct" in rec["params"]["resolved"]) == bool(extra)
    if name == "logfc":
        assert (wil["logfc"].abs() >= 0.5).all()
    if name == "max_pval":
        assert (wil["pval"] < 1e-6).all()
assert counts["none"] == 3 * N_GENES > max(counts["min_pct"], counts["logfc"], counts["max_pval"]) and counts["all_three"] < min(counts["min_pct"], counts["logfc"], counts["max_pval"])
rec, wil, _ = run("small_group", ["--marker-min-cells-group", "200"])           # group C has 160 cells: no rows for it
assert set(wil.index.get_level_values(0)) == {"A", "B"} and rec["results"]["markers"]["rna"]["rows"]["groups_without_rows_for_their_size"] == 1
rec, wil, _ = run("fold_seurat", ["--marker-fold-change", "seurat5"])
assert rec["params"]["resolved"]["marker_fold_change"] == "seurat5" and not np.allclose(wil["logfc"].to_numpy(), w_default.loc[wil.index, "logfc"].to_numpy())
assert np.array_equal(wil["pval"].to_numpy(), w_default.loc[wil.index, "pval"].to_numpy())
assert "invalid value for --marker-fold-change" in run("bad_fold", ["--marker-fold-change", "seurat4"], ok=False)
assert "--marker-max-pval must be none or above 0" in run("bad_max_pval", ["--marker-max-pval", "0"], ok=False)
assert "--marker-compat must be none, seurat5 or scanpy" in run("bad_compat", ["--marker-compat", "seurat"], ok=False)
assert "invalid value for --atac-marker-depth" in run("bad_depth", ["--atac-marker-depth", "raw"], ok=False)
assert "invalid value for --atac-marker-pct-round" in run("bad_round", ["--atac-marker-pct-round", "2"], ok=False)
print("marker compat: FindAllMarkers at its defaults, rows / largest difference of log10 P / of the fold change (relative): " +
      "; ".join(f"{k} {v[0]} / {v[1]:.1e} / {v[2]:.1e}" for k, v in largest.items()))
print(f"marker compat checks passed; largest |difference of log10 P| from Seurat: RNA {gap_rna:.1e} (default {gap_default:.1e}), "
      f"peaks {gap_atac:.1e}; {len(r_atac)} peak tests")
