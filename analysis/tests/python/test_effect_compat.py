"""Check perturbation --effect-compat none|seurat5|seurat4 and the single options --effect-pct-round,
--effect-continuity, --effect-ties, --effect-min-group-cells, --effect-atac-test, --effect-atac-logfc,
--effect-atac-depth and --effect-atac-fold-change.

The counts are constructed (800 cells in three groups, 90 genes, 140 peaks; the generator below is
that of validation/marker_compat/make_counts.py). Group A is the control, B and C are targets. The
reference files in effect_compat/ are what Seurat 5.3.0's FindMarkers returns for a target against
the control:
- with its defaults for RNA (test.use = "wilcox", min.pct = 0.01, logfc.threshold = 0.1):
  seurat_rna_effects.tsv;
- with its defaults for peaks whose data layer holds Signac's TF-IDF values, in Signac's
  ChromatinAssay, where Signac's fold change applies (seurat_atac_effects_chromatin.tsv; what
  --effect-compat seurat5 gives), and in a plain assay, where Seurat's own applies
  (seurat_atac_effects_default.tsv; --effect-atac-fold-change seurat5);
- for peaks called as the earlier reference chain called it (test.use = "LR" on the counts with
  latent variable log1p(peak counts of the cell), min.pct = 0.048, logfc.threshold = 0, a plain
  assay): seurat_atac_effects.tsv.
validation/effect_compat/ has the script that wrote them.
"""
import json
from pathlib import Path
import shutil
import subprocess
import sys

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
from scipy import sparse

exe, out = sys.argv[1], Path(sys.argv[2])
ref = Path(__file__).resolve().parent / "effect_compat"
if out.exists():
    shutil.rmtree(out)          # the stage wants a new output directory; a rerun starts clean
out.mkdir(parents=True)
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
obs = pd.DataFrame({"target": GROUPS}, index=cells)


def modality(x, names):
    a = ad.AnnData(sparse.csr_matrix(x.astype(np.float32)), obs=obs.copy(), var=pd.DataFrame(index=names))
    a.layers["counts"] = a.X.copy()
    return a


m = md.MuData({"rna": modality(rna, [f"gene{j}" for j in range(N_GENES)]), "atac": modality(atac, [f"peak{j}" for j in range(N_PEAKS)])})
m.obs = obs.copy()
m.write_h5mu(out / "counts.h5mu")
base = [exe, "perturbation", "--input", str(out / "counts.h5mu"), "--target-column", "target", "--control", "A", "--mixscape", "no",
        "--effects", "yes", "--write-analysis", "no", "--threads", "2"]
kw = dict(sep="\t", dtype={"target": str, "feature": str}, float_precision="round_trip")
NEW = ("effect_pct_round", "effect_continuity", "effect_min_group_cells", "effect_atac_depth", "effect_atac_fold_change", "effect_atac_logfc",
       "effect_compat_reference", "effect_compat_sets", "effect_compat_not_reproduced")


def run(name, extra=(), ok=True):
    p = subprocess.run(base + ["--out-dir", str(out / name)] + list(extra), capture_output=True, text=True)
    assert (p.returncode == 0) == ok, (name, p.stderr[-2000:])
    if not ok:
        return p.stderr
    record = json.loads((out / name / "run_record.json").read_text())
    tables = [pd.read_csv(out / name / f"tables/{mod}_perturbation_effects.tsv", **kw).set_index(["target", "feature"]) for mod in ("rna", "atac")]
    return record, tables[0], tables[1]


r_rna = pd.read_csv(ref / "seurat_rna_effects.tsv", **kw).set_index(["target", "feature"])
r_atac = pd.read_csv(ref / "seurat_atac_effects.tsv", **kw).set_index(["target", "feature"])
r_atac_default = pd.read_csv(ref / "seurat_atac_effects_default.tsv", **kw).set_index(["target", "feature"])
r_atac_chromatin = pd.read_csv(ref / "seurat_atac_effects_chromatin.tsv", **kw).set_index(["target", "feature"])
assert 100 < len(r_rna) < 2 * N_GENES and 150 < len(r_atac) < 2 * N_PEAKS and 150 < len(r_atac_default) < 2 * N_PEAKS
# The two classes of assay give a peak the same P and fractions and another fold change, hence other rows.
shared = r_atac_default.index.intersection(r_atac_chromatin.index)
assert 150 < len(shared) < min(len(r_atac_default), len(r_atac_chromatin)) and set(r_atac_default.index) != set(r_atac_chromatin.index)
assert r_atac_default.loc[shared, "p_val"].equals(r_atac_chromatin.loc[shared, "p_val"])
assert (r_atac_default.loc[shared, "avg_log2FC"] - r_atac_chromatin.loc[shared, "avg_log2FC"]).abs().max() > .1


def gaps(suite, r):
    """Over the rows of R's table: largest |difference of log10 P| and of the fold change; fractions and Bonferroni P."""
    s = suite.loc[r.index]
    a, b = s["pval"].to_numpy(float), r["p_val"].to_numpy(float)
    assert (a > 0).all() and (b > 0).all()
    return (float(np.abs(np.log10(a) - np.log10(b)).max()), float(np.abs(s["effect"].to_numpy(float) - r["avg_log2FC"].to_numpy(float)).max()),
            np.array_equal(s["pct_target"].to_numpy(float), r["pct_1"].to_numpy(float)) and np.array_equal(s["pct_control"].to_numpy(float), r["pct_2"].to_numpy(float)),
            float(np.abs(s["padj_bonferroni"].to_numpy(float) - r["p_val_adj"].to_numpy(float)).max()))


# ---- Defaults: the set named none (earlier builds called it seurat5); no new entry in the record.
rec_d, rna_d, atac_d = run("default")
p = rec_d["params"]
assert [p[k] for k in ("effect_compat", "effect_min_pct", "effect_min_feature_cells", "effect_logfc", "effect_atac_test", "effect_atac_min_pct",
                       "effect_atac_min_feature_cells")] == ["none", .01, 10, .1, "lr", .05, 3]
for key in NEW:
    assert key not in p, key
e = rec_d["results"]["effects"]
assert "no continuity correction" in e["rna"]["test"] and "natural log of the full-assay" in e["atac"]["test"]
assert e["atac"]["effect"] == "normalized mean difference" and "pct_round" not in e["rna"] and "pct_round" not in e["atac"]
rec_n, rna_n, atac_n = run("none", ["--effect-compat", "none"])
assert rna_n.equals(rna_d) and atac_n.equals(atac_d) and rec_n["params"]["effect_min_group_cells"] == 5
assert "effect_compat_reference" not in rec_n["params"]
gap_default = gaps(rna_d, r_rna.loc[r_rna.index.intersection(rna_d.index)])
assert 1e-4 < gap_default[0] < 0.1, gap_default      # another P: no continuity correction

# ---- seurat5: FindMarkers at its defaults for every modality. RNA and peaks: its rows, P values, fold changes and
# fractions; for peaks the same call on the TF-IDF values (Wilcoxon, min.pct 0.01, logfc.threshold 0.1).
rec_5, rna_5, atac_5 = run("seurat5", ["--effect-compat", "seurat5"])
p = rec_5["params"]
assert [p[k] for k in ("effect_compat", "effect_min_pct", "effect_min_feature_cells", "effect_logfc", "effect_pct_round", "effect_continuity",
                       "effect_min_group_cells", "effect_atac_test", "effect_atac_min_pct", "effect_atac_min_feature_cells", "effect_atac_logfc",
                       "effect_atac_fold_change")] == ["seurat5", .01, 0, .1, "3", True, 3, "wilcoxon", .01, 0, .1, "signac"]
assert "FindMarkers" in p["effect_compat_reference"] and not any("this run was given" in x for x in p["effect_compat_not_reproduced"])
assert p["effect_compat_sets"]["effect_atac_test"] == "wilcoxon" and p["effect_compat_sets"]["effect_atac_logfc"] == .1
assert p["effect_compat_sets"]["effect_atac_fold_change"] == "signac" and "ChromatinAssay" in p["effect_compat_reference"]
e = rec_5["results"]["effects"]
assert "continuity correction" in e["rna"]["test"] and "no continuity" not in e["rna"]["test"]
assert "Wilcoxon" in e["atac"]["test"] and "no continuity" not in e["atac"]["test"] and e["atac"]["logfc"] == .1
assert "rounded" in e["rna"]["pct_round"] and "Signac" in e["atac"]["effect"] and "every cell of the input" in e["atac"]["normalization"]
assert set(rna_5.index) == set(r_rna.index), (len(rna_5), len(r_rna))
gap_rna = gaps(rna_5, r_rna)
assert gap_rna[0] < 1e-10 and gap_rna[1] < 1e-5 and gap_rna[2] and gap_rna[3] < 1e-9, gap_rna      # the P values to the last digits
# A peak assay as the reference chain holds it (Signac's ChromatinAssay): its rows, P values, fractions, fold change.
assert set(atac_5.index) == set(r_atac_chromatin.index), (len(atac_5), len(r_atac_chromatin))
gap_atac_default = gaps(atac_5, r_atac_chromatin)
assert gap_atac_default[0] < 1e-10 and gap_atac_default[1] < 1e-5 and gap_atac_default[2] and gap_atac_default[3] < 1e-9, gap_atac_default
assert atac_5["coefficient"].isna().all() and (atac_5["fit_status"] == "ok").all()       # no regression under the set
# The same values in a plain assay: Seurat's own fold change, hence other rows; the P of a peak is the same.
rec_p, _, atac_p = run("plain_assay", ["--effect-compat", "seurat5", "--effect-atac-fold-change", "seurat5"])
assert set(atac_p.index) == set(r_atac_default.index) and set(atac_p.index) != set(atac_5.index)
gap_atac_plain = gaps(atac_p, r_atac_default)
assert gap_atac_plain[0] < 1e-10 and gap_atac_plain[1] < 1e-5 and gap_atac_plain[2] and gap_atac_plain[3] < 1e-9, gap_atac_plain
assert any("another --effect-atac-fold-change" in x for x in rec_p["params"]["effect_compat_not_reproduced"])
assert "log-TF-IDF" in rec_p["results"]["effects"]["atac"]["effect"] and "Signac" not in rec_p["results"]["effects"]["atac"]["effect"]
# The threshold drops peaks that pass the minimum fraction: fewer rows than without it.
_, _, atac_t = run("no_threshold", ["--effect-compat", "seurat5", "--effect-atac-logfc", "0"])
assert len(atac_t) > len(atac_5) and set(atac_5.index) < set(atac_t.index)
assert (atac_t.loc[list(set(atac_t.index) - set(atac_5.index)), "effect"].abs() < .1).all()

# ---- The earlier reference chain's accessibility call as single options over the value: FindMarkers(test.use = "LR",
# slot = "counts", latent.vars = log1p depth, min.pct = 0.048, logfc.threshold = 0). The tested peaks (fractions
# rounded: 19 of 400 control cells is 0.0475, which R rounds to 0.048), the LR P values, and Seurat's own fold change
# of the TF-IDF values (that chain tested slices held in plain assays).
CHAIN_ATAC = ["--effect-atac-test", "lr", "--effect-atac-min-pct", str(MIN_PCT), "--effect-atac-logfc", "0", "--effect-atac-depth", "log1p",
              "--effect-atac-fold-change", "seurat5"]
rec_s, rna_s, atac_s = run("chain", ["--effect-compat", "seurat5"] + CHAIN_ATAC)
p = rec_s["params"]
assert [p[k] for k in ("effect_atac_test", "effect_atac_min_pct", "effect_atac_min_feature_cells", "effect_atac_logfc", "effect_atac_depth",
                       "effect_atac_fold_change")] == ["lr", MIN_PCT, 0, 0, "log1p", "seurat5"]
given = [x for x in p["effect_compat_not_reproduced"] if "this run was given" in x]
assert len(given) == 4 and all(any(o in x for x in given) for o in ("--effect-atac-test", "--effect-atac-min-pct", "--effect-atac-logfc",
                                                                    "--effect-atac-fold-change")), given
e = rec_s["results"]["effects"]
assert "log(1 +" in e["atac"]["test"] and e["atac"]["logfc"] == "not applied to accessibility" and "log-TF-IDF" in e["atac"]["effect"]
assert rna_s.equals(rna_5)
assert set(atac_s.index) == set(r_atac.index), (len(atac_s), len(r_atac))
gap_atac = gaps(atac_s, r_atac)
assert gap_atac[0] < 1e-6 and gap_atac[1] < 1e-5 and gap_atac[2] and gap_atac[3] < 1e-9, gap_atac
edge = {f"peak{N_PEAKS - 8 + j}": k for j, k in enumerate(EDGE_CELLS)}
tested_b = set(atac_s.loc["B"].index)
assert {f for f, k in edge.items() if k >= 19} <= tested_b

# ---- The single options by themselves are the same tables; each overrides the value.
SINGLE = ["--effect-min-feature-cells", "0", "--effect-pct-round", "3", "--effect-continuity", "yes", "--effect-ties", "below-largest",
          "--effect-min-group-cells", "3"]
rec_o, rna_o, atac_o = run("spelled_chain", SINGLE + CHAIN_ATAC + ["--effect-atac-min-feature-cells", "0"])
assert rec_o["params"]["effect_compat"] == "none" and "effect_compat_reference" not in rec_o["params"]
assert rna_o.equals(rna_s) and atac_o.equals(atac_s)
# Under none the Wilcoxon test of accessibility takes the floors of the Wilcoxon options; the threshold and the fold
# change are given.
rec_w, rna_w, atac_w = run("spelled", SINGLE + ["--effect-atac-test", "wilcoxon", "--effect-atac-logfc", "0.1", "--effect-atac-fold-change", "signac"])
assert rec_w["params"]["effect_compat"] == "none" and rna_w.equals(rna_5) and atac_w.equals(atac_5)
rec_c, rna_c, atac_c = run("no_continuity", ["--effect-compat", "seurat5", "--effect-continuity", "no"] + CHAIN_ATAC)
assert any("another --effect-continuity" in x for x in rec_c["params"]["effect_compat_not_reproduced"])
assert set(rna_c.index) == set(rna_s.index) and gaps(rna_c, r_rna)[0] > 1e-4 and atac_c.equals(atac_s)
_, _, atac_c5 = run("no_continuity_default", ["--effect-compat", "seurat5", "--effect-continuity", "no"])
assert set(atac_c5.index) == set(atac_5.index) and gaps(atac_c5, r_atac_chromatin)[0] > 1e-4      # the correction is part of the peak test too
# The tie term: FindMarkers' P (through presto) leaves out the tie group of the largest value. With every group in
# the term (R's wilcox.test) the P of the features whose largest value is shared by several of the compared cells is
# another (one gene and some thirty peak rows here); every other row is the same.
rec_t, rna_t, atac_t = run("all_ties", ["--effect-compat", "seurat5", "--effect-ties", "all"])
assert any("another --effect-ties" in x for x in rec_t["params"]["effect_compat_not_reproduced"]) and rec_t["params"]["effect_ties"] == "all"
assert rec_5["params"]["effect_ties"] == "below-largest" and "largest value" in rec_5["results"]["effects"]["rna"]["test"]
assert set(rna_t.index) == set(rna_5.index) and set(atac_t.index) == set(atac_5.index)
group_of = np.array(GROUPS)
rna_values = np.log1p(rna / rna.sum(1, keepdims=True) * 1e4).astype(np.float32)
with np.errstate(divide="ignore", invalid="ignore"):
    atac_values = np.nan_to_num(np.log1p(atac * (1.0 / atac.sum(1, keepdims=True)) * (N / atac.sum(0, keepdims=True)) * 1e4)).astype(np.float32)


def shared_largest(values, table, prefix):
    """Rows whose largest value among the compared cells is held by more than one of them."""
    out = set()
    for target, feature in table.index:
        v = values[(group_of == target) | (group_of == "A"), int(feature[prefix:])]
        if v.max() > 0 and (v == v.max()).sum() > 1:
            out.add((target, feature))
    return out


for table_t, table_5, values in ((rna_t, rna_5, rna_values), (atac_t, atac_5, atac_values)):
    moved = set(table_5.index[(table_t.loc[table_5.index, "pval"] != table_5["pval"]).to_numpy()])
    assert moved == shared_largest(values, table_5, 4) and len(moved) >= 1, (len(moved), len(shared_largest(values, table_5, 4)))
moved_rna = int((rna_t.loc[rna_5.index, "pval"] != rna_5["pval"]).sum()); moved_atac = int((atac_t.loc[atac_5.index, "pval"] != atac_5["pval"]).sum())
assert moved_rna == 1 and moved_atac > 20, (moved_rna, moved_atac)
assert 1e-7 < gaps(rna_t, r_rna)[0] < 1e-5 and 1e-6 < gaps(atac_t, r_atac_chromatin)[0] < 1e-4
assert (rna_t.loc[rna_5.index, "pval"] <= rna_5["pval"]).all()        # a smaller tie term gives a larger variance and a larger P
# Unrounded fractions: the peaks at 19 of 400 control cells are under the minimum unless the target passes.
_, rna_u, atac_u = run("unrounded", ["--effect-compat", "seurat5", "--effect-pct-round", "none"] + CHAIN_ATAC)
assert len(atac_u) < len(atac_s) and set(atac_u.index) < set(atac_s.index)
lost = set(atac_s.index) - set(atac_u.index)
assert lost and all((atac[:400, int(f[4:])] > 0).sum() == 19 for _, f in lost), lost
# log(depth) is another covariate; the mean difference is another quantity than Seurat's fold change.
_, _, atac_l = run("log_depth", ["--effect-compat", "seurat5"] + CHAIN_ATAC[:6] + ["--effect-atac-fold-change", "mean-diff"])
assert CHAIN_ATAC[6] == "--effect-atac-depth"
assert set(atac_l.index) == set(atac_s.index) and gaps(atac_l, r_atac)[0] > 1e-4 and gaps(atac_l, r_atac)[1] > 1e-3
# seurat4: the documented thresholds of Seurat 4 with the same test conventions.
rec_4, rna_4, atac_4 = run("seurat4", ["--effect-compat", "seurat4"])
p = rec_4["params"]
assert [p[k] for k in ("effect_compat", "effect_min_pct", "effect_min_feature_cells", "effect_logfc", "effect_pct_round", "effect_continuity",
                       "effect_min_group_cells", "effect_atac_test", "effect_atac_min_pct", "effect_atac_min_feature_cells", "effect_atac_logfc",
                       "effect_atac_fold_change")] == ["seurat4", .1, 0, .25, "3", True, 3, "wilcoxon", .1, 0, .25, "signac"]
assert "documentation" in p["effect_compat_reference"] and any("Seurat 4 was not run" in x for x in p["effect_compat_not_reproduced"])
assert len(rna_4) < len(rna_s) and gaps(rna_4, r_rna.loc[r_rna.index.intersection(rna_4.index)])[0] < 1e-6
# Peaks under seurat4: Signac's fold change again, its rows a subset of those under seurat5 (minimum fraction 0.1,
# threshold 0.25), with the same P and fold change.
assert 0 < len(atac_4) < len(atac_5) and set(atac_4.index) < set(atac_5.index) and (atac_4["effect"].abs() >= .25).all()
g4 = gaps(atac_4, r_atac_chromatin.loc[atac_4.index])
assert g4[0] < 1e-10 and g4[1] < 1e-5 and g4[2], g4
# The Wilcoxon options carry over to peaks under a Seurat set unless the accessibility options are given.
rec_m, _, atac_m = run("min_pct", ["--effect-compat", "seurat5", "--effect-min-pct", "0.2", "--effect-logfc", "0.3"])
assert [rec_m["params"][k] for k in ("effect_atac_min_pct", "effect_atac_logfc")] == [.2, .3] and len(atac_m) < len(atac_5)
assert sum("this run was given" in x for x in rec_m["params"]["effect_compat_not_reproduced"]) == 4
# A comparison needs the minimum of cells in each arm: with 300 the target C (160 cells) is left out.
rec_g, rna_g, _ = run("group_cells", ["--effect-min-group-cells", "300"])
assert set(rna_g.index.get_level_values(0)) == {"B"} or len(rna_g) == 0
assert rec_g["results"]["effects"]["rna"]["skipped_insufficient_cells"] == 2 and rec_g["params"]["effect_min_group_cells"] == 300

for bad, message in ((["--effect-compat", "seurat3"], "--effect-compat must be none, seurat5 or seurat4"),
                     (["--effect-pct-round", "2"], "--effect-pct-round must be none or 3"),
                     (["--effect-atac-depth", "log2"], "--effect-atac-depth must be log or log1p"),
                     (["--effect-atac-fold-change", "counts"], "--effect-atac-fold-change must be mean-diff, signac, seurat5 or seurat4"),
                     (["--effect-ties", "none"], "--effect-ties must be all or below-largest"),
                     (["--effect-min-group-cells", "0"], "--effect-min-group-cells must be 1 or more"),
                     (["--effect-atac-logfc", "-0.1"], "invalid effect test options"),
                     (["--effect-atac-depth", "log1p", "--effect-atac-test", "wilcoxon"], "--effect-atac-depth needs --effect-atac-test lr"),
                     (["--effect-compat", "seurat5", "--effect-atac-depth", "log1p"], "--effect-atac-depth needs --effect-atac-test lr")):
    assert message in run("bad", bad, ok=False), bad
print("effect compat checks passed; RNA: log10 P %.1e, fold change %.1e; accessibility at the defaults (Wilcoxon), ChromatinAssay: log10 P %.1e, "
      "fold change %.1e; plain assay: log10 P %.1e, fold change %.1e; accessibility as the earlier chain (LR): log10 P %.1e, fold change %.1e; "
      "default RNA log10 P %.1e"
      % (gap_rna[0], gap_rna[1], gap_atac_default[0], gap_atac_default[1], gap_atac_plain[0], gap_atac_plain[1], gap_atac[0], gap_atac[1], gap_default[0]))
