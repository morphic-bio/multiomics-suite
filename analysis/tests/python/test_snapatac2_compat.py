"""Check the library's SnapATAC2-style ATAC chain (include/msa/snapatac2_atac.hpp and the peak
caller's options of include/msa/peaks.hpp) through the probe msa_snapatac2_compat_probe.

The reference files in snapatac2_compat/ are what SnapATAC2 2.8.0 (MACS3 3.0.4, numpy 1.26.4,
scipy 1.17.1) returns for the made-up fragment file and annotation in the same directory, every
function at its defaults; validation/snapatac2_compat/make_reference.py wrote both.

Reproduced exactly (every value equal): the cells import_fragments keeps and their order,
n_fragment, frac_dup, frac_mito, tsse, the library's TSS profile and enrichment, the fragment
size distribution, filter_cells, the tiles select_features selects (many tiles have equal sums
here; they stand in the order numpy's sort leaves them), the neighbour matrix and its distances
on SnapATAC2's embedding,
the gene matrix, merge_peaks on SnapATAC2's calls, the per-group calls of tl.macs3 with their
summits, the merged peaks and the peak matrix.
Reproduced to rounding (tolerances below): the spectral embedding and the joint embedding
(eigenvalues and vectors of a converged decomposition; the sign of a component is not defined by
the package and is aligned here), the scores of the calls (the caller's file has six digits).
"""
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd

probe, out = sys.argv[1], Path(sys.argv[2])
ref = Path(__file__).resolve().parent / "snapatac2_compat"
out.mkdir(parents=True, exist_ok=False)


def run(name, *args):
    p = subprocess.run([probe, f"out={out / name}"] + [str(a) for a in args], capture_output=True, text=True)
    assert p.returncode == 0, (name, p.stderr[-2000:])
    return out / name


def lines(path):
    return [l for l in Path(path).read_text().split("\n") if l]


def raw_csr(triplets, n_rows, value, prefix):
    counts = np.bincount(triplets.iloc[:, 0].to_numpy(), minlength=n_rows)
    np.concatenate([[0], np.cumsum(counts)]).astype(np.int64).tofile(f"{prefix}_indptr.i64")
    triplets.iloc[:, 1].to_numpy().astype(np.int32).tofile(f"{prefix}_indices.i32")
    triplets[value].to_numpy().astype(np.float32).tofile(f"{prefix}_data.f32")


def read_triplets(d, name):
    indptr = np.fromfile(d / f"{name}_indptr.i64", dtype=np.int64)
    rows = np.repeat(np.arange(indptr.size - 1), np.diff(indptr))
    return rows, np.fromfile(d / f"{name}_indices.i32", dtype=np.int32), np.fromfile(d / f"{name}_data.f32", dtype=np.float32)


def aligned(a, b):
    s = np.sign((a * b).sum(0))
    s[s == 0] = 1.0
    return np.abs(a - s * b).max()


kept = lines(ref / "cells_kept.txt")
n = len(kept)
other = pd.read_csv(ref / "other_modality.tsv", sep="\t", float_precision="round_trip")
raw_csr(other, n, "value", str(out / "other"))
d = run("chain", "mode=chain", f"fragments={ref / 'fragments.tsv.gz'}", f"cells={ref / 'input_cells.txt'}",
        f"chrom_sizes={ref / 'chrom_sizes.tsv'}", f"gtf={ref / 'genes.gtf'}", f"groups={ref / 'groups.tsv'}",
        f"joint_first={out / 'other'}", "joint_first_cols=40", "steps=qc,tiles,spectral,knn,genes,peaks")
record = json.loads((d / "record.json").read_text())
expected = json.loads((ref / "reference.json").read_text())

# ---- import_fragments, tsse, filter_cells ----------------------------------------------------
q = pd.read_csv(d / "qc.tsv", sep="\t", float_precision="round_trip").set_index("barcode")
r = pd.read_csv(ref / "qc.tsv", sep="\t", float_precision="round_trip").set_index("barcode")
assert sorted(q.index[q["imported"] == 1]) == sorted(r.index), "imported cells"
assert lines(d / "import_order.txt") == list(r.index), "order of the imported cells"
for column in ("n_fragment", "frac_dup", "frac_mito", "tsse"):
    a, b = q.loc[r.index, column].to_numpy(dtype=np.float64), r[column].to_numpy(dtype=np.float64)
    assert np.array_equal(a, b), f"{column}: {int((a != b).sum())} cells differ, by up to {np.abs(a - b).max()}"
assert np.array_equal(q.loc[r.index, "pass"].to_numpy(), r["pass"].to_numpy()), "filter_cells"
assert int(q["pass"].sum()) == n and not q.loc[[c for c in q.index if c not in set(r.index)], "pass"].any()
assert lines(d / "cells_kept.txt") == kept, "kept cells in the order of the input"
assert np.array_equal(np.loadtxt(d / "tss_profile.tsv"), np.loadtxt(ref / "tss_profile.tsv")), "TSS profile"
assert np.array_equal(np.loadtxt(d / "fragment_size_distribution.tsv"), np.loadtxt(ref / "fragment_size_distribution.tsv"))
library = dict(l.split("\t") for l in lines(d / "qc_library.tsv"))
assert float(library["library_tsse"]) == float(expected["library_tsse"])
assert float(library["frac_overlap_TSS"]) == float(expected["frac_overlap_TSS"])

# ---- select_features -------------------------------------------------------------------------
selected = np.fromfile(d / "selected_tile_indices.i64", dtype=np.int64)
assert record["tiles"] == expected["tiles"]
assert np.array_equal(selected, np.loadtxt(ref / "selected_tiles.txt", dtype=np.int64)), "selected tiles"

# ---- spectral, multi_spectral ----------------------------------------------------------------
for name, key in (("spectral", "spectral"), ("joint", "joint")):
    ev_r = np.atleast_1d(np.loadtxt(ref / f"{name}_eigenvalues.tsv"))
    e_r = np.loadtxt(ref / f"{name}_embedding.tsv", ndmin=2)
    ev = np.fromfile(d / f"{key}_eigenvalues.f64")
    e = np.fromfile(d / f"{key}_embedding.f64").reshape(n, -1)
    assert record[key]["converged"], name
    assert ev.size == ev_r.size == expected[f"{name}_components"], f"{name}: {ev.size} components, the package {ev_r.size}"
    assert np.max(np.abs(ev - ev_r) / np.abs(ev_r)) < 1e-11, (name, ev, ev_r)
    assert aligned(e_r, e) < 1e-10, (name, aligned(e_r, e))
    # every kept eigenvalue is above 0; the values computed and dropped are not
    all_ev = np.fromfile(d / f"{key}_all_eigenvalues.f64")
    assert all_ev.size == 30 and (all_ev[:ev.size] > 0).all() and (all_ev[ev.size:] <= 0).all()

# ---- knn -------------------------------------------------------------------------------------
idx_r = np.loadtxt(ref / "knn_indices.tsv", dtype=np.int32)
dist_r = np.loadtxt(ref / "knn_dist.tsv")
idx = np.fromfile(d / "knn_indices.i32", dtype=np.int32).reshape(n, 50)
dist = np.fromfile(d / "knn_dist.f64").reshape(n, 50)
assert np.array_equal(idx, idx_r), "neighbours from the library's own embedding"
assert np.max(np.abs(dist - dist_r) / dist_r) < 1e-8
np.loadtxt(ref / "spectral_embedding.tsv", ndmin=2).astype(np.float64).tofile(out / "snap_embedding.f64")
k = run("knn", "mode=knn", f"emb={out / 'snap_embedding.f64'}", f"n={n}", f"d={expected['spectral_components']}")
assert np.array_equal(np.fromfile(k / "knn_indices.i32", dtype=np.int32).reshape(n, 50), idx_r)
assert np.array_equal(np.fromfile(k / "knn_dist.f64").reshape(n, 50), dist_r), "distances on the package's embedding"
assert np.array_equal(np.fromfile(k / "knn_indptr.i64", dtype=np.int64), np.arange(0, 50 * n + 1, 50))
assert json.loads((k / "record.json").read_text())["knn"]["edges"] == 50 * n

# ---- make_gene_matrix ------------------------------------------------------------------------
assert lines(d / "gene_names.txt") == lines(ref / "gene_names.txt"), "gene names and their order"
g = pd.read_csv(ref / "gene_matrix.tsv", sep="\t", float_precision="round_trip")
rows, cols, vals = read_triplets(d, "gene_matrix")
assert np.array_equal(rows, g["cell"].to_numpy()) and np.array_equal(cols, g["gene"].to_numpy()), "gene matrix entries"
assert np.array_equal(vals, g["value"].to_numpy().astype(np.float32)), "gene matrix values"

# ---- macs3 per group, merge_peaks, the peak matrix -------------------------------------------
groups = sorted(p.stem.split("_", 1)[1] for p in (ref / "macs3").glob("group_*.tsv"))
m = run("merge", "mode=merge", f"peaks={ref / 'macs3'}", f"groups={','.join(groups)}", f"chrom_sizes={ref / 'chrom_sizes.tsv'}")
merged_r = pd.read_csv(ref / "merged_peaks.tsv", sep="\t", float_precision="round_trip")
for name, directory in (("the package's calls", m), ("the library's calls", d)):
    merged = pd.read_csv(directory / "merged_peaks.tsv", sep="\t", float_precision="round_trip")
    assert list(merged["Peaks"]) == list(merged_r["Peaks"]), f"merged peaks from {name}"
    for group in groups:
        assert np.array_equal(merged[group].to_numpy(), merged_r[group].to_numpy()), f"group column {group} from {name}"
assert record["merged_peaks"] == expected["merged_peaks"]
for group in groups:
    a = pd.read_csv(d / "macs3" / f"group_{group}.tsv", sep="\t", float_precision="round_trip")
    b = pd.read_csv(ref / "macs3" / f"group_{group}.tsv", sep="\t", float_precision="round_trip")
    assert len(a) == len(b) == expected["macs3_calls"][group], f"calls of {group}"
    for column in ("chrom", "start", "end", "peak", "score"):
        assert np.array_equal(a[column].to_numpy(), b[column].to_numpy()), f"{group}: {column}"
    for column in ("signal_value", "p_value", "q_value"):
        assert np.max(np.abs(a[column] - b[column]) / np.abs(b[column])) < 1e-5, f"{group}: {column}"
    assert (a["signal_value"] >= 1.0).all()
p = pd.read_csv(ref / "peak_matrix.tsv", sep="\t", float_precision="round_trip")
rows, cols, vals = read_triplets(d, "peak_matrix")
assert np.array_equal(rows, p["cell"].to_numpy()) and np.array_equal(cols, p["peak"].to_numpy()), "peak matrix entries"
assert np.array_equal(vals, p["value"].to_numpy().astype(np.float32)), "peak matrix values"

# ---- the floor on the fold enrichment ---------------------------------------------------------
# No call of these data is below SnapATAC2's floor of 1, so the filter is exercised with a floor of 12
# (no call has a fold enrichment within 0.2 of it): the calls left are the package's calls at or above 12.
f = run("fold", "mode=chain", f"fragments={ref / 'fragments.tsv.gz'}", f"cells={ref / 'input_cells.txt'}",
        f"chrom_sizes={ref / 'chrom_sizes.tsv'}", f"gtf={ref / 'genes.gtf'}", f"groups={ref / 'groups.tsv'}",
        "steps=peaks", "peak_min_fold=12")
dropped = 0
for group in groups:
    a = pd.read_csv(f / "macs3" / f"group_{group}.tsv", sep="\t", float_precision="round_trip")
    b = pd.read_csv(ref / "macs3" / f"group_{group}.tsv", sep="\t", float_precision="round_trip")
    kept_calls = b[b["signal_value"] >= 12.0]
    dropped += len(b) - len(kept_calls)
    assert len(a) == len(kept_calls), f"{group}: calls at or above the floor"
    for column in ("chrom", "start", "end", "peak"):
        assert np.array_equal(a[column].to_numpy(), kept_calls[column].to_numpy()), f"{group}: {column} with the floor"
assert dropped > 10
rf = json.loads((f / "record.json").read_text())
assert sum(v["calls_below_min_fold"] for v in rf["macs3"].values()) == dropped

# ---- the same on four threads ----------------------------------------------------------------
t = run("chain4", "mode=chain", f"fragments={ref / 'fragments.tsv.gz'}", f"cells={ref / 'input_cells.txt'}",
        f"chrom_sizes={ref / 'chrom_sizes.tsv'}", f"gtf={ref / 'genes.gtf'}", f"groups={ref / 'groups.tsv'}",
        f"joint_first={out / 'other'}", "joint_first_cols=40", "steps=qc,tiles,spectral,knn,genes,peaks", "threads=4")
for name in ("qc.tsv", "selected_tile_indices.i64", "spectral_embedding.f64", "spectral_eigenvalues.f64", "joint_embedding.f64",
             "knn_indices.i32", "knn_dist.f64", "gene_matrix_data.f32", "gene_matrix_indices.i32", "merged_peaks.tsv",
             "peak_matrix_data.f32", "peak_matrix_indices.i32"):
    assert (d / name).read_bytes() == (t / name).read_bytes(), f"{name} differs between one thread and four"
print("snapatac2_compat: ok")
