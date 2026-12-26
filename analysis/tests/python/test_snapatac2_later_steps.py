"""Check the SnapATAC2 steps after the ATAC chain through the commands: the doublet step
(--doublet-compat snapatac2) and the marker regions (--atac-marker-compat snapatac2) of the run stage,
motif enrichment of region groups (regulatory --enrichment-compat snapatac2) and the two-group test
(differential --method snapatac2-lr).

Run stage. Inputs: the made-up fragment file and annotation of snapatac2_compat/ and the made-up RNA counts of
snapatac2_run/, with ten cells added that have the fragments and counts of two cells of different groups each
(snapatac2_later_inputs.py). The reference files of snapatac2_later_steps/ were written by SnapATAC2 2.8.0
(scikit-learn 1.9.1, igraph 1.0.0, MACS3 3.0.4) and scanpy 1.11.5, every function at its defaults, with the seed
of this test (validation/snapatac2_compat/make_reference_later_steps.py); the seed draws no pair of a cell with
itself. Equal value for value: the cells that pass the filter, the scores of the cells and of the simulated
doublets, the calls and the kept cells, the ATAC and the joint clusters of the kept cells, the merged peaks, the
rows of the marker-region tables of both groupings, the genes of the gene matrix after its gene filter. Equal to
rounding: the doublet probabilities (the mixture). Equal to the nine digits of scanpy's table: the marker table of the
gene matrix prepared with scanpy's filter_genes, normalize_total and log1p (--gene-activity-min-cells,
--gene-activity-norm scanpy, --gene-activity-target-sum median).
Also: the values equal their single options; four threads give the files of one; the cells in byte order of the
barcodes; a score threshold; flagging; what is refused.

regulatory and differential. Inputs and SnapATAC2's results: the made-up files of snapatac2_steps/ (motifs as a
MEME file, sequences, region groups; a peak matrix with groups) and, for count matrices and their conversion,
snapatac2_later_steps/motifs.jaspar with SnapATAC2's tables for both conversions.
"""
import json
from pathlib import Path
import subprocess
import sys

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parent))
from snapatac2_later_inputs import later_inputs  # noqa: E402

exe, out = sys.argv[1], Path(sys.argv[2])
here = Path(__file__).resolve().parent
src, run_dir, steps, ref = here / "snapatac2_compat", here / "snapatac2_run", here / "snapatac2_steps", here / "snapatac2_later_steps"
out.mkdir(parents=True, exist_ok=False)
reference = json.loads((ref / "reference.json").read_text())
assert reference["versions"]["snapatac2"] == "2.8.0" and reference["versions"]["scikit-learn"] == "1.9.1"
SEED = reference["seed"]
assert reference["doublets_input_order"]["pairs_of_a_cell_with_itself"] == 0


def lines(path):
    return [l for l in Path(path).read_text().split("\n") if l]


def table(path, **kw):
    return pd.read_csv(path, sep="\t", float_precision="round_trip", **kw)


def command(name, args, ok=True):
    p = subprocess.run([str(a) for a in args], capture_output=True, text=True)
    assert (p.returncode == 0) == ok, (name, p.stderr[-3000:])
    return p.stderr


# ======================================================================================================================
# the run stage
# ======================================================================================================================
input_cells, counts, pairs = later_inputs(src, run_dir, reference["n_genes"], out / "inputs")
assert len(input_cells) == reference["input_cells"] and len(pairs) == reference["added_cells"]
ad.AnnData(counts, obs=pd.DataFrame(index=input_cells),
           var=pd.DataFrame(index=[f"gene{j}" for j in range(reference["n_genes"])])).write_h5ad(out / "counts.h5ad")
passing = lines(ref / "cells_passing.txt")
kept = lines(ref / "cells_kept.txt")
assert len(passing) == reference["passing"] and len(kept) == reference["kept"] < len(passing), "the doublet step removes cells"

base = [exe, "run", "--input-h5ad", out / "counts.h5ad", "--fragments", out / "inputs" / "fragments.tsv.gz", "--chrom-sizes",
        src / "chrom_sizes.tsv", "--gtf", src / "genes.gtf", "--umap", "no", "--seed", SEED,
        # the RNA side is not this test's: no RNA criterion, a small decomposition, no marker tables of cells
        "--min-rna-counts", "0", "--min-rna-genes", "0", "--rna-n-pcs", "10", "--rna-n-hvg", "100", "--markers", "none"]
chain = ["--qc-compat", "snapatac2", "--atac-compat", "snapatac2", "--peak-compat", "snapatac2", "--joint-compat", "snapatac2",
         "--joint-rna-n-hvg", reference["n_top_genes"]]
# with two or three groups no z-score reaches the default 0.01: the tables are compared at 0.2 as well
values = chain + ["--doublet-compat", "snapatac2", "--atac-marker-compat", "snapatac2", "--atac-marker-pvalue", "0.2"]
single = chain + ["--doublets", "snapatac2", "--doublet-modality", "atac", "--doublet-stage", "post-qc", "--doublet-sim-ratio", "2",
                  "--doublet-n-comps", "15", "--doublet-neighbors", "auto", "--doublet-rate", "0.1", "--doublet-threshold",
                  "bayesian-mixture", "--doublet-probability", "0.5", "--doublet-cell-order", "input", "--doublet-batch-mode",
                  "pooled", "--doublet-action", "remove", "--doublet-neighbor-rounding", "half-even",
                  "--doublet-simulation-rounding", "floor",
                  "--atac-markers", "rpkm-zscore", "--atac-marker-pvalue", "0.2", "--atac-marker-groups", "joint,atac"]


def run(name, extra, threads=1, ok=True):
    args = base + ["--threads", threads, "--out-dir", out / name] + extra
    message = command(name, args, ok)
    if not ok:
        return message
    record = json.loads((out / name / "run_record.json").read_text())
    return {"dir": out / name, "resolved": record["params"]["resolved"], "results": record["results"],
            "cells": table(out / name / "tables" / "cells.tsv", dtype=str, keep_default_na=False)}


def marker_rows(path):
    t_ = table(path, dtype={"group": str, "peak": str})
    return list(zip(t_["group"], t_["peak"]))


def reference_rows(path):
    t_ = table(path, dtype=str)
    return list(zip(t_["group"], t_["peak"]))


r = run("values", values)
d = r["dir"]

# ---- the cells before the doublet step, and the step -----------------------------------------------------------------
before = table(d / "tables" / "cells_before_qc.tsv", dtype=str, keep_default_na=False).set_index("barcode")
assert list(before.index[before["pass_qc"] == "True"]) == passing, "the cells that pass the filter, in the order of the input"
tiles = table(d / "tables" / "atac_tile_features.tsv")
assert np.array_equal(tiles["index"].to_numpy(), np.loadtxt(ref / "selected_tiles.txt", dtype=np.int64)), "selected tiles"


def check_doublets(run_dir_, name, order):
    """The step of a run against SnapATAC2's on the cells in the given order."""
    got = table(run_dir_ / "tables" / "doublets_snapatac2.tsv", dtype={"predicted_doublet": str}).set_index("barcode")
    exp = table(ref / f"doublets_{name}.tsv").set_index("barcode")
    sim = table(run_dir_ / "tables" / "doublets_snapatac2_simulated.tsv")
    sim_exp = np.loadtxt(ref / f"doublets_{name}_simulated.tsv")
    assert list(got.index) == passing, "one row per cell that passed the filter, in the order of the run"
    assert list(exp.index) == order
    assert [got.index[i] for i in np.argsort(got["position"].to_numpy())] == order, f"{name}: the positions the pairs are drawn at"
    g = got.loc[order]
    assert np.array_equal(sim["doublet_score"].to_numpy(), sim_exp), f"{name}: scores of the simulated doublets"
    assert np.array_equal(g["doublet_score"].to_numpy(), exp["doublet_score"].to_numpy()), f"{name}: scores of the cells"
    gap = np.abs(g["doublet_probability"].to_numpy() - exp["doublet_probability"].to_numpy()).max()
    assert gap < 1e-9, f"{name}: probabilities differ by {gap}"
    calls = (g["predicted_doublet"] == "True").to_numpy()
    assert np.array_equal(calls, exp["doublet_probability"].to_numpy() > 0.5), f"{name}: calls"
    assert calls.sum() == reference[f"doublets_{name}"]["calls"] > 0
    return [c for c in passing if not calls[order.index(c)]]


assert check_doublets(d, "input_order", passing) == kept
assert list(r["cells"]["barcode"]) == kept, "the cells the doublet step keeps, in the order of the input"
dv = r["results"]["doublets"]
assert dv["method"] == "snapatac2" and dv["n_cells"] == len(passing) and dv["n_simulated"] == 2 * len(passing)
assert dv["n_predicted_doublets"] == dv["n_removed"] == len(passing) - len(kept) and dv["pairs_of_a_cell_with_itself"] == 0
assert dv["cell_order"].startswith("input") and dv["random_state"] == SEED and dv["k_adj"] == 3 * dv["n_neighbors"]
assert "pp.scrublet" in r["resolved"]["doublet_compat_reference"] and "SnapATAC2 2.8.0" in r["resolved"]["doublet_compat_reference"]
assert "scikit-learn 1.9.1" in r["resolved"]["doublet_compat_reference"] and len(r["resolved"]["doublet_compat_not_reproduced"]) >= 6
assert any("order of the cells" in item for item in r["resolved"]["doublet_compat_not_reproduced"])

# ---- the steps after it run on the kept cells ------------------------------------------------------------------------
atac_r = table(ref / "atac_clusters.tsv", dtype=str)
joint_r = table(ref / "joint_clusters.tsv", dtype=str)
assert list(atac_r["barcode"]) == kept and list(joint_r["barcode"]) == kept
assert list(r["cells"]["atac_leiden"]) == list(atac_r["cluster"]), "ATAC clusters of the kept cells, cell by cell"
assert list(r["cells"]["joint_leiden"]) == list(joint_r["cluster"]), "joint clusters of the kept cells, cell by cell"
merged = table(d / "peaks" / "merged_peaks_groups.tsv", dtype=str)
assert list(merged["Peaks"]) == lines(ref / "merged_peaks.txt"), "merged peaks and their order"

# ---- marker regions, both groupings ----------------------------------------------------------------------------------
for grouping in ("joint", "atac"):
    got = marker_rows(d / "tables" / f"marker_regions_by_{grouping}.tsv")
    exp = reference_rows(ref / f"marker_regions_by_{grouping}_p0.2.tsv")
    assert got == exp and len(exp) == reference["marker_rows"][f"{grouping}_p0.2"] > 0, f"marker regions by {grouping} clusters at 0.2"
mr = r["results"]["markers"]["marker_regions"]
assert set(mr["groupings"]) == {"joint", "atac"} and mr["pvalue"] == 0.2
assert not (d / "tables" / "markers_atac.tsv").exists(), "no table of the tests of cells"
assert "tl.marker_regions" in r["resolved"]["atac_marker_compat_reference"]
assert any("--atac-marker-pvalue" in item for item in r["resolved"]["atac_marker_compat_not_reproduced"])
z = table(d / "tables" / "marker_regions_by_joint.tsv")
assert (z["p_value"] < 0.2).all() and (z["z"] > 0).all() and (z["rpkm"] > 0).all()

# ---- the values are their single options; four threads give the files of one ------------------------------------------
compared = ["tables/cells.tsv", "tables/doublets_snapatac2.tsv", "tables/doublets_snapatac2_simulated.tsv",
            "tables/marker_regions_by_joint.tsv", "tables/marker_regions_by_atac.tsv", "tables/atac_spectral.tsv",
            "tables/joint_spectral.tsv", "peaks/merged_peaks_groups.tsv"]
for name, extra, threads in (("single", single, 1), ("threads4", values, 4)):
    other = run(name, extra, threads)
    for f_ in compared:
        assert (d / f_).read_bytes() == (other["dir"] / f_).read_bytes(), f"{f_} differs: {name}"

# ---- the function's default threshold; scanpy's rules for the other tables in the same run ----------------------------
o = run("default_pvalue", chain + ["--doublet-compat", "snapatac2", "--atac-marker-compat", "snapatac2", "--marker-compat", "scanpy",
                                   "--markers", "t-test", "--gene-activity-min-cells", reference["gene_min_cells"],
                                   "--gene-activity-norm", "scanpy", "--gene-activity-target-sum", "median"])
for grouping in ("joint", "atac"):
    assert marker_rows(o["dir"] / "tables" / f"marker_regions_by_{grouping}.tsv") == \
        reference_rows(ref / f"marker_regions_by_{grouping}_default.tsv"), f"marker regions by {grouping} clusters at the default"
assert o["results"]["markers"]["marker_regions"]["pvalue"] == 0.01
assert not any("--atac-marker-pvalue" in item for item in o["resolved"]["atac_marker_compat_not_reproduced"])
assert (o["dir"] / "tables" / "markers_rna.tsv").exists() and "rank_genes_groups" in o["resolved"]["marker_compat_reference"]
assert list(o["cells"]["barcode"]) == kept
# the gene matrix as scanpy's filter_genes, normalize_total and log1p leave it, and its marker table by joint cluster
with h5py.File(o["dir"] / "analysis.h5mu", "r") as f:
    g_ = f["mod/gene_activity/var"]
    gene_names = [v.decode() if isinstance(v, bytes) else v for v in g_[g_.attrs["_index"]][()]]
assert gene_names == lines(ref / "gene_matrix_genes.txt") and len(gene_names) == reference["gene_matrix_genes"] < reference["gene_matrix_genes_before_the_filter"]
got, exp = table(o["dir"] / "tables" / "markers_gene_activity.tsv", dtype={"group": str}), table(ref / "gene_matrix_markers_by_joint.tsv", dtype={"group": str})
assert len(got) == len(exp) > 0
for g_ in exp["group"].unique():
    a_, b_ = got[got["group"] == g_], exp[exp["group"] == g_]
    assert list(a_["feature"]) == list(b_["feature"]), f"gene-matrix markers of cluster {g_}: rows and their order"
    for mine, theirs in (("z", "scores"), ("logfc", "logfoldchanges")):
        x_, y_ = a_[mine].to_numpy(float), b_[theirs].to_numpy(float)
        assert (np.abs(x_ - y_) <= 5e-9 * np.maximum(np.abs(y_), 1e-30)).all(), f"gene-matrix markers of cluster {g_}: {theirs}"
gv = o["results"]["gene_activity"]
assert gv["n_genes"] == reference["gene_matrix_genes"] and "normalize_total" in gv["X"] and "median" in gv["target_sum_rule"]

# ---- the cells in byte order of their barcodes: other pairs -----------------------------------------------------------
o = run("barcodes", chain + ["--doublet-compat", "snapatac2", "--doublet-cell-order", "barcodes", "--peak-calling", "none",
                             "--gene-activity", "none", "--atac-markers", "none"])
kept_b = check_doublets(o["dir"], "barcode_order", sorted(passing))
assert kept_b == lines(ref / "cells_kept_barcode_order.txt") and list(o["cells"]["barcode"]) == kept_b and kept_b != kept
assert o["results"]["doublets"]["cell_order"].startswith("barcodes")
assert any("--doublet-cell-order barcodes" in item for item in o["resolved"]["doublet_compat_not_reproduced"])

# ---- a score threshold (filter_doublets' score_threshold); flagging ---------------------------------------------------
scores = table(ref / "doublets_input_order.tsv").set_index("barcode")["doublet_score"]
cut = float(np.sort(scores.to_numpy())[-6])       # between two of the scores
cut = (cut + float(np.sort(scores.to_numpy())[scores.to_numpy() < cut].max())) / 2
o = run("score", chain + ["--doublets", "snapatac2", "--doublet-threshold", repr(cut), "--peak-calling", "none", "--gene-activity", "none",
                          "--atac-markers", "none"])
assert list(o["cells"]["barcode"]) == [c for c in passing if not scores[c] > cut] and len(o["cells"]) < len(passing)
o = run("flag", chain + ["--doublet-compat", "snapatac2", "--doublet-action", "flag", "--peak-calling", "none", "--gene-activity", "none",
                         "--atac-markers", "none"])
assert list(o["cells"]["barcode"]) == passing and o["results"]["doublets"]["n_removed"] == 0
assert list(o["cells"]["barcode"][o["cells"]["predicted_doublet"] == "True"]) == [c for c in passing if c not in set(kept)]

# ---- what does not combine -------------------------------------------------------------------------------------------
for extra, text in (
        (["--doublet-compat", "snapatac2"], "--atac-features snapatac2"),
        (chain + ["--doublets", "snapatac2", "--doublet-rate", "auto"], "expected_doublet_rate"),
        (chain + ["--doublet-compat", "snapatac2", "--doublet-batch-mode", "separate"], "pooled"),
        (chain + ["--doublet-compat", "snapatac2", "--doublet-stage", "pre-qc"], "post-qc"),
        (chain + ["--doublet-compat", "snapatac2", "--doublet-modality", "rna"], "--doublet-modality atac"),
        (chain + ["--doublet-compat", "snapatac2", "--doublet-neighbor-rounding", "half-away"], "half-even"),
        (chain + ["--doublet-compat", "snapatac2", "--doublet-min-cells", "3"], "is not read by --doublets snapatac2"),
        (chain + ["--doublet-compat", "snapatac2", "--doublet-threshold", "0.3", "--doublet-probability", "0.4"], "by their score"),
        (chain + ["--doublets", "none", "--doublet-probability", "0.4"], "is read by --doublets snapatac2"),
        (chain + ["--doublets", "none", "--doublet-cell-order", "barcodes"], "is read by --doublets snapatac2"),
        (chain + ["--doublets", "scrublet", "--doublet-threshold", "bayesian-mixture"], "--doublets snapatac2"),
        (chain + ["--doublet-compat", "snapatac"], "--doublet-compat must be"),
        (chain + ["--doublets", "none", "--atac-marker-pvalue", "0.05"], "is read by --atac-markers rpkm-zscore"),
        (chain + ["--doublets", "none", "--atac-marker-compat", "snapatac2", "--atac-marker-groups", "cells"], "--atac-marker-groups takes"),
        (chain + ["--doublets", "none", "--atac-marker-compat", "snapatac2", "--atac-marker-min-pct", "0.1"], "tests none"),
        (chain + ["--doublets", "none", "--atac-marker-compat", "marker_regions"], "--atac-marker-compat must be"),
        (chain + ["--doublets", "none", "--gene-activity-target-sum", "median"], "--gene-activity-norm scanpy"),
        (chain + ["--doublets", "none", "--gene-activity", "none", "--gene-activity-min-cells", "5"], "about the gene matrix"),
        (chain + ["--doublets", "none", "--gene-activity-norm", "scanpy", "--markers", "wilcoxon", "--marker-precision", "double"],
         "--marker-precision single"),
        (chain + ["--doublets", "none", "--atac-marker-compat", "snapatac2", "--atac-marker-groups", "wnn"], "no such clusters")):
    message = run("refused", extra, ok=False)
    assert text in message, (extra, message[-500:])

# ======================================================================================================================
# regulatory --enrichment-compat snapatac2
# ======================================================================================================================
m = steps / "motifs"
genome = out / "genome.fa"
genome.write_text((m / "genome.fa").read_text())
# the index of the sequence file (one sequence, lines of 60 letters)
body = (m / "genome.fa").read_text().split("\n")
header, sequence_lines = body[0], [l for l in body[1:] if l]
assert header == ">chrT" and all(len(l) == 60 for l in sequence_lines[:-1])
(out / "genome.fa.fai").write_text(f"chrT\t{sum(len(l) for l in sequence_lines)}\t{len(header) + 1}\t60\t61\n")
groups = ["g0", "g1", "g10"]


def enrichment(name, extra, ok=True, threads=1):
    args = [exe, "regulatory", "--fasta", genome, "--out-dir", out / name, "--threads", threads] + extra
    message = command(name, args, ok)
    return message if not ok else out / name


def check_enrichment(e, expected, joined_identifier=True):
    record = json.loads((e / "run_record.json").read_text())
    for g in groups:
        got, exp = table(e / "tables" / f"motif_enrichment_{g}.tsv"), table(expected(g), keep_default_na=False, na_values=[""])
        ids = list(got["id"] + " " + got["name"])
        assert ids == list(exp["id"]), f"{g}: motifs and their order"
        a, b = got["log2(fold change)"].to_numpy(float), exp["log2(fold change)"].to_numpy(float)
        assert np.array_equal(a, b), f"{g}: fold changes"
        for column in ("p-value", "adjusted p-value"):
            gap = np.abs(got[column].to_numpy(float) - exp[column].to_numpy(float)).max()
            assert gap < 1e-12, f"{g}: {column} differs by {gap}"
        assert (got["N_bg"] == record["results"]["motif_enrichment"]["background_regions"]).all()
    return record


region_table = m / "regions.tsv"
e1 = enrichment("enrichment_meme", ["--enrichment-compat", "snapatac2", "--enrichment-regions", region_table, "--motifs", m / "motifs.meme"])
rec = check_enrichment(e1, lambda g: m / f"motif_enrichment_{g}.tsv")
assert rec["results"]["groups"] == 3 and rec["results"]["regions"] == 68
assert "tl.motif_enrichment" in rec["params"]["resolved"]["enrichment_compat_reference"]
assert len(rec["params"]["resolved"]["enrichment_compat_not_reproduced"]) >= 5
# count matrices: the conversion of the reference chain (six decimals), and the quotients themselves
e2 = enrichment("enrichment_jaspar", ["--enrichment-compat", "snapatac2", "--enrichment-regions", region_table, "--motifs",
                                      ref / "motifs.jaspar"])
check_enrichment(e2, lambda g: ref / f"motif_enrichment_six_decimals_{g}.tsv")
e3 = enrichment("enrichment_exact", ["--enrichment-compat", "snapatac2", "--enrichment-regions", region_table, "--motifs",
                                     ref / "motifs.jaspar", "--enrichment-probabilities", "exact"])
rec = check_enrichment(e3, lambda g: ref / f"motif_enrichment_exact_{g}.tsv")
assert any("--enrichment-probabilities exact" in item for item in rec["params"]["resolved"]["enrichment_compat_not_reproduced"])
# (on these motifs the two conversions find the same sites; the thresholds are not the same numbers)
thresholds = [table(e / "tables" / "motif_thresholds.tsv")["threshold"].to_numpy() for e in (e2, e3)]
assert (thresholds[0] != thresholds[1]).any() and np.abs(thresholds[0] - thresholds[1]).max() < 1e-3
# the value is its single options; four threads give the files of one
for name, extra, threads in (("enrichment_single", ["--enrichment", "snapatac2", "--motif-pvalue", "0.00001",
                                                    "--enrichment-probabilities", "six-decimals"], 1),
                             ("enrichment_threads4", ["--enrichment-compat", "snapatac2"], 4)):
    other = enrichment(name, extra + ["--enrichment-regions", region_table, "--motifs", ref / "motifs.jaspar"], threads=threads)
    for f_ in sorted(p.name for p in (e2 / "tables").iterdir()):
        assert (e2 / "tables" / f_).read_bytes() == (other / "tables" / f_).read_bytes(), f"{f_} differs: {name}"
# the chain's MEME file of the same matrices, read as snap.read_motifs reads it: the tables of the conversion
e5 = enrichment("enrichment_chain_meme", ["--enrichment-compat", "snapatac2", "--enrichment-regions", region_table, "--motifs",
                                          ref / "motifs_six_decimals.meme"])
for f_ in sorted(p.name for p in (e2 / "tables").iterdir()):
    assert (e2 / "tables" / f_).read_bytes() == (e5 / "tables" / f_).read_bytes(), f"{f_} differs: the MEME file against the count matrices"
# A valid marker table can contain no discoveries. SnapATAC2 2.8.0 returns {} for
# regions={}, so the CLI completes with no group tables and records zero regions.
empty_regions = out / "empty_regions.tsv"
empty_regions.write_text("group\tpeak\n")
empty = enrichment("enrichment_no_regions", ["--enrichment-compat", "snapatac2", "--enrichment-regions", empty_regions,
                                            "--motifs", m / "motifs.meme"])
empty_record = json.loads((empty / "run_record.json").read_text())
assert empty_record["results"]["groups"] == 0 and empty_record["results"]["regions"] == 0
assert empty_record["results"]["enrichment_status"] == "no_regions"
empty_result = empty_record["results"]["motif_enrichment"]
assert empty_result["background_regions"] == 0 and empty_result["region_motif_pairs_with_a_site"] == 0
assert empty_result["per_group"] == {} and empty_result["tables"] == []
assert not list((empty / "tables").glob("motif_enrichment_*.tsv"))
assert (table(empty / "tables" / "motif_thresholds.tsv")["regions_with_a_site"] == 0).all()
invalid_regions = out / "invalid_regions.tsv"
for invalid_case, (contents, expected_error) in enumerate((("", "empty table of regions"),
                                                        ("wrong\theader\n", "needs the columns"),
                                                        ("group\tpeak\ng0\t\n", "empty group or peak"))):
    invalid_regions.write_text(contents)
    message = enrichment(f"enrichment_invalid_regions_{invalid_case}", ["--enrichment-compat", "snapatac2", "--enrichment-regions", invalid_regions,
                                                       "--motifs", m / "motifs.meme"], ok=False)
    assert expected_error in message, (expected_error, message[-300:])
# the regions beside --input: the marker regions of the joint clusters of the run above (the object is not opened)
e4 = enrichment("enrichment_from_run", ["--enrichment-compat", "snapatac2", "--input", d / "analysis.h5mu", "--motifs", m / "motifs.meme"],
                ok=False)
assert "outside the sequences" in e4, e4[-300:]      # the run's regions are on other sequences than this genome: they were read
for extra, text in (
        (["--input", "x.h5mu", "--motifs", m / "motifs.meme", "--enrichment-regions", region_table], "is read by --enrichment snapatac2"),
        (["--enrichment-compat", "snapatac2", "--enrichment", "suite", "--input", "x.h5mu"], "takes no compatibility value"),
        (["--enrichment-compat", "snapatac2", "--motifs", m / "motifs.meme"], "needs --enrichment-regions"),
        (["--enrichment-compat", "snapatac2", "--enrichment-regions", region_table, "--motifs", m / "motifs.meme", "--links", "yes"],
         "unknown regulatory option: links"),
        (["--enrichment-compat", "snapatac2", "--enrichment-regions", region_table, "--motifs", m / "motifs.meme",
          "--enrichment-probabilities", "exact"], "a MEME file holds probabilities"),
        (["--enrichment-compat", "homer", "--input", "x.h5mu"], "--enrichment-compat must be")):
    message = enrichment("enrichment_refused", extra, ok=False)
    assert text in message, (extra, message[-400:])

# ======================================================================================================================
# differential --method snapatac2-lr
# ======================================================================================================================
k = steps / "markers"
peaks = lines(k / "peaks.txt")
labels = lines(k / "groups.txt")
t = table(k / "peak_matrix.tsv")
x = sparse.csr_matrix((t.iloc[:, 2].to_numpy(np.float32), (t.iloc[:, 0].to_numpy(), t.iloc[:, 1].to_numpy())),
                      shape=(len(labels), len(peaks)))
ad.AnnData(x, obs=pd.DataFrame({"group": labels}, index=[f"CELL{i:03d}" for i in range(len(labels))]),
           var=pd.DataFrame(index=peaks)).write_h5ad(out / "peak_matrix.h5ad")
assert np.array_equal(np.flatnonzero(np.array(labels) == "0"), np.loadtxt(k / "group1.tsv", dtype=np.int64))


def differential(name, extra, ok=True, threads=1):
    args = [exe, "differential", "--method", "snapatac2-lr", "--input", out / "peak_matrix.h5ad", "--modality", "atac", "--layer", "X",
            "--group-column", "group", "--treatment", "0", "--control", "1", "--out-dir", out / name, "--threads", threads] + extra
    message = command(name, args, ok)
    return message if not ok else out / name


def check_difftest(d_, expected):
    got, exp = table(d_ / "tables" / "snapatac2-lr.tsv"), table(expected)
    assert list(got.columns) == list(exp.columns), "the columns of the function's table"
    assert len(exp) > 0 and set(got["feature name"]) == set(exp["feature name"]), "tested features"
    j = exp.merge(got, on="feature name", suffixes=("_s", "_l"))
    assert np.abs(j["log2(fold_change)_l"] - j["log2(fold_change)_s"]).max() < 1e-12, "fold changes"
    for column in ("p-value", "adjusted p-value"):
        gap = (np.abs(j[column + "_l"] - j[column + "_s"]) / j[column + "_s"]).max()
        assert gap < 1e-6, f"{column} differs by {gap} (relative)"
    assert (np.diff(got["adjusted p-value"].to_numpy()) >= 0).all(), "rows by adjusted P value"
    return json.loads((d_ / "run_record.json").read_text())


d1 = differential("difftest", ["--write-object", "no"])
rec = check_difftest(d1, k / "difftest.tsv")
assert rec["results"]["features_given"] == len(peaks) and rec["results"]["fits_at_the_iteration_limit"] == 0
assert "tl.diff_test" in rec["params"]["resolved"]["call"] and not (d1 / "analysis.h5mu").exists()
(out / "even.txt").write_text("\n".join(peaks[0::2]) + "\n")
d2 = differential("difftest_positive_even", ["--write-object", "no", "--da-direction", "positive", "--features-file", out / "even.txt"])
check_difftest(d2, k / "difftest_positive_even.tsv")
d3 = differential("difftest_list", ["--da-direction", "positive", "--features", ",".join(peaks[0::2]), "--test-id", "even", "--da-min-log-fc",
                                    "0.25", "--da-min-pct", "0.05"], threads=4)
assert (d3 / "tables" / "even.tsv").read_bytes() == (d2 / "tables" / "snapatac2-lr.tsv").read_bytes(), "a list of features; four threads"
with h5py.File(d3 / "analysis.h5mu", "r") as f:
    assert "even" in f["uns/analysis/differential"], "the table in the object"
for extra, text in ((["--covariates", "depth"], "unmapped/unused differential option: --covariates"),
                    (["--da-direction", "up"], "--da-direction must be"),
                    (["--features", "nowhere:1-2"], "requested feature missing"),
                    (["--features", peaks[0], "--features-file", out / "even.txt"], "not both")):
    message = differential("difftest_refused", extra, ok=False)
    assert text in message, (extra, message[-400:])
print("snapatac2_later_steps: ok")
