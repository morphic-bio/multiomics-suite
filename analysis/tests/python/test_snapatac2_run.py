"""Check the SnapATAC2 values of the run stage (--qc-compat, --atac-compat, --peak-compat and --joint-compat
snapatac2) and the single options behind them, through the run stage.

Inputs: the made-up fragment file and annotation of snapatac2_compat/ and the made-up RNA counts of
snapatac2_run/rna_counts.tsv. The reference files were written by SnapATAC2 2.8.0 (igraph 1.0.0, MACS3 3.0.4) and
scanpy 1.11.5 with every function at its defaults and the seed of this test
(validation/snapatac2_compat/make_reference.py and make_reference_run.py).

Equal value for value: the cells that pass filter_cells, n_fragment, frac_dup, frac_mito and tsse, the selected
tiles, the neighbour lists of the ATAC and of the joint embedding, the ATAC and the joint clusters cell by cell with
their numbers, the calls of tl.macs3 per cluster (interval, summit, score), the merged peaks in their row order with
their group columns, the peak matrix in that column order, the gene matrix, the genes of the joint RNA input.
Equal to rounding: the two embeddings (the sign of a component is not defined by the package and is aligned here),
the scores of the calls (the caller's file has six digits).
Also: the values equal their single options given one by one; four threads give the files of one thread; options
given beside a value replace what it sets.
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

exe, out = sys.argv[1], Path(sys.argv[2])
here = Path(__file__).resolve().parent
src, ref = here / "snapatac2_compat", here / "snapatac2_run"
out.mkdir(parents=True, exist_ok=False)
reference = json.loads((ref / "reference.json").read_text())
assert reference["versions"]["snapatac2"] == "2.8.0" and reference["versions"]["igraph"] == "1.0.0"
SEED = reference["seed"]


def lines(path):
    return [l for l in Path(path).read_text().split("\n") if l]


input_cells = lines(src / "input_cells.txt")
kept = lines(src / "cells_kept.txt")
n = len(kept)
t = pd.read_csv(ref / "rna_counts.tsv", sep="\t")
counts = sparse.csr_matrix((t["value"].to_numpy(np.float32), (t["cell"].to_numpy(), t["gene"].to_numpy())),
                           shape=(len(input_cells), reference["n_genes"]))
ad.AnnData(counts, obs=pd.DataFrame(index=input_cells),
           var=pd.DataFrame(index=[f"gene{j}" for j in range(reference["n_genes"])])).write_h5ad(out / "counts.h5ad")

base = [exe, "run", "--input-h5ad", out / "counts.h5ad", "--fragments", src / "fragments.tsv.gz", "--chrom-sizes",
        src / "chrom_sizes.tsv", "--gtf", src / "genes.gtf", "--doublets", "none", "--umap", "no", "--seed", SEED,
        # the RNA side is not this test's: no RNA criterion, a small decomposition, no marker tables
        "--min-rna-counts", "0", "--min-rna-genes", "0", "--rna-n-pcs", "10", "--rna-n-hvg", "100", "--markers", "none",
        "--atac-markers", "none"]
# the RNA input of the joint step: fewer genes than the tutorial's 3,000 (the made-up counts have 400)
values = ["--qc-compat", "snapatac2", "--atac-compat", "snapatac2", "--peak-compat", "snapatac2", "--joint-compat", "snapatac2",
          "--joint-rna-n-hvg", reference["n_top_genes"]]
# what the four values set, one option at a time
single = ["--atac-sequences", "primary", "--atac-sequence-order", "bytes", "--atac-import-min-fragments", "200",
          "--qc-fragment-count", "nuclear", "--qc-tsse", "snapatac2", "--min-atac-fragments", "1000", "--min-tsse", "5",
          "--max-nucleosome-signal", "none",
          "--tile-matrix", "yes", "--tile-size", "500", "--tile-counting", "paired-insertion", "--atac-reduction-input", "tiles",
          "--atac-features", "snapatac2", "--atac-feature-value", "500000", "--atac-reduction", "spectral-arpack",
          "--atac-n-comps", "30"]
for prefix in ("atac", "joint"):
    single += [f"--{prefix}-knn-k", "50", f"--{prefix}-knn-method", "snapatac2", f"--{prefix}-graph", "distances",
               f"--{prefix}-leiden-engine", "igraph", f"--{prefix}-leiden-iterations", "until-stable",
               f"--{prefix}-cluster-weights", "unit", f"--{prefix}-leiden-generator", "python",
               f"--{prefix}-leiden-numbering", "size", f"--{prefix}-leiden-min-cluster-size", "5"]
single += ["--peak-calling", "cluster", "--peak-groups", "atac-leiden", "--peak-pileup", "shifted-tag", "--peak-tag-ends", "both",
           "--peak-keep-dup", "all", "--peak-call-summits", "yes", "--peak-min-fold", "1", "--peak-qvalue", "0.05",
           "--peak-gsize", "table", "--peak-min-length", "200", "--peak-max-gap", "30", "--peak-mito-fragments", "include",
           "--peak-merge", "snapatac2", "--peak-half-width", "250", "--peak-matrix-order", "merge", "--peak-counting",
           "paired-insertion", "--gene-activity", "snapatac2", "--gene-activity-upstream", "2000",
           "--gene-activity-downstream", "0", "--gene-activity-counting", "paired-insertion", "--gene-types", "all",
           "--joint", "multi-spectral", "--joint-n-comps", "30", "--joint-rna-target-sum", "10000",
           "--joint-rna-n-hvg", reference["n_top_genes"]]


def run(name, extra, threads=1, ok=True):
    args = base + ["--threads", threads, "--out-dir", out / name] + extra
    p = subprocess.run([str(a) for a in args], capture_output=True, text=True)
    assert (p.returncode == 0) == ok, (name, p.stderr[-3000:])
    if not ok:
        return p.stderr
    record = json.loads((out / name / "run_record.json").read_text())
    return {"dir": out / name, "resolved": record["params"]["resolved"], "results": record["results"],
            "cells": pd.read_csv(out / name / "tables" / "cells.tsv", sep="\t", dtype=str, keep_default_na=False)}


def csr(group):
    m = sparse.csr_matrix((group["data"][()], group["indices"][()], group["indptr"][()]), shape=tuple(group.attrs["shape"]))
    m.sort_indices()
    return m


def names(group):
    return [v.decode() if isinstance(v, bytes) else v for v in group[group.attrs["_index"]][()]]


def triplets(m):
    c = m.tocoo()
    o = np.lexsort((c.col, c.row))
    return c.row[o], c.col[o], c.data[o]


def aligned(a, b):
    s = np.sign((a * b).sum(0))
    s[s == 0] = 1.0
    return np.abs(a - s * b).max()


def neighbour_lists(path):
    t_ = pd.read_csv(path, sep="\t")
    return t_["neighbor"].to_numpy().reshape(n, -1)


r = run("values", values)
d = r["dir"]

# ---- import_fragments, tsse, filter_cells ---------------------------------------------------------------------------
assert list(r["cells"]["barcode"]) == kept, "the cells filter_cells keeps, in the order of the input"
q = pd.read_csv(d / "tables" / "atac_qc_snapatac2.tsv", sep="\t", float_precision="round_trip").set_index("barcode")
qr = pd.read_csv(src / "qc.tsv", sep="\t", float_precision="round_trip").set_index("barcode")
assert sorted(q.index[q["imported"]]) == sorted(qr.index), "imported cells"
for column in ("n_fragment", "frac_dup", "frac_mito", "tsse"):
    a, b = q.loc[qr.index, column].to_numpy(np.float64), qr[column].to_numpy(np.float64)
    assert np.array_equal(a, b), f"{column}: {int((a != b).sum())} cells differ"
before = pd.read_csv(d / "tables" / "cells_before_qc.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("barcode")
assert list(before.index[before["pass_qc"] == "True"]) == kept
assert (before.loc[[c for c in input_cells if c not in set(qr.index)], "atac_imported"] == "False").all()
library = dict(l.split("\t") for l in lines(d / "tables" / "atac_qc_snapatac2_library.tsv"))
expected = json.loads((src / "reference.json").read_text())
assert float(library["library_tsse"]) == float(expected["library_tsse"])
assert float(library["frac_overlap_TSS"]) == float(expected["frac_overlap_TSS"])
profile = pd.read_csv(d / "tables" / "tss_profile_snapatac2.tsv", sep="\t")["insertions"].to_numpy(np.float64)
assert np.array_equal(profile, np.loadtxt(src / "tss_profile.tsv")), "TSS profile"
assert r["results"]["atac_sequences"]["names"] == ["chr1", "chr2", "chrM"], "sequences in byte order"

# ---- select_features, spectral, knn, leiden -------------------------------------------------------------------------
tiles = pd.read_csv(d / "tables" / "atac_tile_features.tsv", sep="\t")
assert np.array_equal(tiles["index"].to_numpy(), np.loadtxt(src / "selected_tiles.txt", dtype=np.int64)), "selected tiles"
assert r["results"]["tile_matrix"]["n_tiles"] == reference["tiles"]


def check_embedding(name, table, key):
    e = pd.read_csv(d / "tables" / f"{table}.tsv", sep="\t", float_precision="round_trip").set_index("barcode")
    ev = np.atleast_1d(np.loadtxt(d / "tables" / f"{table}_eigenvalues.tsv"))
    e_r = np.loadtxt(ref / f"{name}_embedding.tsv", ndmin=2)
    ev_r = np.atleast_1d(np.loadtxt(ref / f"{name}_eigenvalues.tsv"))
    assert list(e.index) == kept
    assert e.shape[1] == ev.size == ev_r.size == reference[key], f"{name}: {e.shape[1]} components, the package {ev_r.size}"
    assert np.max(np.abs(ev - ev_r) / np.abs(ev_r)) < 1e-11, (name, ev, ev_r)
    assert aligned(e_r, e.to_numpy(np.float64)) < 1e-10, (name, aligned(e_r, e.to_numpy(np.float64)))


check_embedding("spectral", "atac_spectral", "spectral_components")
assert np.array_equal(neighbour_lists(d / "tables" / "atac_neighbors.tsv"), np.loadtxt(ref / "knn_indices.tsv", dtype=np.int64)), \
    "neighbours of the ATAC embedding"
atac_r = pd.read_csv(ref / "atac_clusters.tsv", sep="\t", dtype=str)
assert list(atac_r["barcode"]) == kept
assert list(r["cells"]["atac_leiden"]) == list(atac_r["cluster"]), "ATAC clusters, cell by cell"
call = r["resolved"]["atac_cluster_call"]
assert "SnapATAC2 2.8.0 snap.tl.leiden" in call["leiden_call"] and "igraph 1.0.0" in call["leiden_call"]
assert call["graph"] == "distances" and call["knn_k"] == 50
with h5py.File(d / "analysis.h5mu", "r") as f:
    stored = csr(f["mod/atac/obsp/distances"])
    assert stored.shape == (n, n) and (np.diff(stored.indptr) == 50).all(), "the neighbour matrix of the object"
    assert "connectivities" not in f["mod/atac/obsp"]
    peak_counts = csr(f["mod/atac/layers/counts"])
    peak_names = names(f["mod/atac/var"])
    gene_counts = csr(f["mod/gene_activity/layers/counts"])
    gene_names = names(f["mod/gene_activity/var"])
    joint_stored = csr(f["obsp/joint_distances"])
    joint_emb = f["obsm/X_joint"][()]
assert joint_stored.shape == (n, n) and joint_emb.shape == (n, reference["joint_components"])

# ---- macs3 per cluster, merge_peaks, the peak matrix, the gene matrix -----------------------------------------------
groups = sorted(reference["macs3_calls"], key=int)
assert r["results"]["peaks"]["genome_size"] == reference["genome_size"]
for g in groups:
    a = pd.read_csv(d / "peaks" / "calls" / f"atac_cluster_{g}.tsv", sep="\t", float_precision="round_trip")
    b = pd.read_csv(ref / "macs3" / f"group_{g}.tsv", sep="\t", float_precision="round_trip")
    assert len(a) == len(b) == reference["macs3_calls"][g], f"calls of cluster {g}: {len(a)}, the package {len(b)}"
    for column in ("chrom", "start", "end", "peak", "score"):
        assert np.array_equal(a[column].to_numpy(), b[column].to_numpy()), f"cluster {g}: {column}"
    for column in ("signal_value", "p_value", "q_value"):
        assert np.max(np.abs(a[column] - b[column]) / np.abs(b[column])) < 1e-5, f"cluster {g}: {column}"
merged = pd.read_csv(d / "peaks" / "merged_peaks_groups.tsv", sep="\t", dtype=str)
merged_r = pd.read_csv(ref / "merged_peaks.tsv", sep="\t", dtype=str)
assert list(merged["Peaks"]) == list(merged_r["Peaks"]) and len(merged) == reference["merged_peaks"], "merged peaks and their order"
for g in groups:
    assert list(merged[f"atac_cluster_{g}"]) == list(merged_r[g]), f"group column {g}"
assert peak_names == list(merged_r["Peaks"]), "columns of the peak matrix in the row order of merge_peaks"
p = pd.read_csv(ref / "peak_matrix.tsv", sep="\t")
rows, cols, vals = triplets(peak_counts)
assert np.array_equal(rows, p["cell"].to_numpy()) and np.array_equal(cols, p["peak"].to_numpy()), "peak matrix entries"
assert np.array_equal(vals, p["value"].to_numpy(np.float32)), "peak matrix values"
assert gene_names == lines(src / "gene_names.txt"), "gene names and their order"
g_r = pd.read_csv(src / "gene_matrix.tsv", sep="\t")
rows, cols, vals = triplets(gene_counts)
assert np.array_equal(rows, g_r["cell"].to_numpy()) and np.array_equal(cols, g_r["gene"].to_numpy()), "gene matrix entries"
assert np.array_equal(vals, g_r["value"].to_numpy(np.float32)), "gene matrix values"

# ---- the joint step -------------------------------------------------------------------------------------------------
joint_genes = pd.read_csv(d / "tables" / "joint_rna_genes.tsv", sep="\t")
assert list(joint_genes["gene"]) == lines(ref / "joint_rna_genes.txt"), "genes of the joint RNA input"
check_embedding("joint", "joint_spectral", "joint_components")
assert np.array_equal(neighbour_lists(d / "tables" / "joint_neighbors.tsv"),
                      np.loadtxt(ref / "joint_knn_indices.tsv", dtype=np.int64)), "neighbours of the joint embedding"
joint_r = pd.read_csv(ref / "joint_clusters.tsv", sep="\t", dtype=str)
assert list(r["cells"]["joint_leiden"]) == list(joint_r["cluster"]), "joint clusters, cell by cell"

# ---- the record -----------------------------------------------------------------------------------------------------
for key, text in (("qc_compat_reference", "pp.import_fragments"), ("atac_compat_reference", "tl.spectral"),
                  ("peak_compat_reference", "tl.merge_peaks"), ("joint_compat_reference", "tl.multi_spectral")):
    assert text in r["resolved"][key] and "SnapATAC2 2.8.0" in r["resolved"][key], key
    assert len(r["resolved"][key.replace("_reference", "_not_reproduced")]) >= 6, key
assert r["resolved"]["joint_cluster_call"]["leiden_min_cluster_size"] == 5

# ---- the values are their single options; four threads give the files of one ----------------------------------------
compared = ["tables/cells.tsv", "tables/atac_qc_snapatac2.tsv", "tables/atac_tile_features.tsv", "tables/atac_spectral.tsv",
            "tables/atac_neighbors.tsv", "tables/joint_spectral.tsv", "tables/joint_neighbors.tsv", "tables/joint_rna_genes.tsv",
            "peaks/merged_peaks_groups.tsv", "peaks/merged_peaks.bed", "tables/peaks.tsv"] + \
           [f"peaks/calls/atac_cluster_{g}.tsv" for g in groups]
for name, extra, threads in (("single", single, 1), ("threads4", values, 4)):
    other = run(name, extra, threads)
    for f_ in compared:
        assert (d / f_).read_bytes() == (other["dir"] / f_).read_bytes(), f"{f_} differs: {name}"
    with h5py.File(other["dir"] / "analysis.h5mu", "r") as f:
        for path, mine in (("mod/atac/layers/counts", peak_counts), ("mod/gene_activity/layers/counts", gene_counts)):
            assert (csr(f[path]) != mine).nnz == 0, (name, path)

# ---- options given beside a value ------------------------------------------------------------------------------------
o = run("position", values + ["--peak-matrix-order", "position"])
with h5py.File(o["dir"] / "analysis.h5mu", "r") as f:
    by_position = csr(f["mod/atac/layers/counts"])
    position_names = names(f["mod/atac/var"])
# On this small input every cluster of windows leaves one peak, so the row order of merge_peaks is the order by
# position (the unit cases of merge_peaks and the runs on real data cover an order that differs).
assert sorted(position_names) == sorted(peak_names)
where = {name: j for j, name in enumerate(position_names)}
assert (by_position.tocsc()[:, [where[name] for name in peak_names]] != peak_counts.tocsc()).nnz == 0
assert any("--peak-matrix-order position" in item for item in o["resolved"]["peak_compat_not_reproduced"])
o = run("numbering", values + ["--atac-leiden-numbering", "library", "--atac-leiden-min-cluster-size", "0", "--peak-calling", "none",
                               "--gene-activity", "none"])
theirs = np.array(atac_r["cluster"])
mine = o["cells"]["atac_leiden"].to_numpy()
pairs = set(zip(theirs, mine))
assert len(pairs) == len(set(theirs)) == len(set(mine)), "the same partition under igraph's own numbers"
assert any("--atac-leiden-numbering" in item for item in o["resolved"]["atac_compat_not_reproduced"])
o = run("own_groups", ["--qc-compat", "snapatac2", "--atac-compat", "snapatac2", "--peak-compat", "snapatac2", "--peak-groups",
                       "rna-leiden", "--gene-activity", "none", "--joint", "none"])
assert "RNA clusters" in o["results"]["peaks"]["groups_from"] and "joint_leiden" not in o["cells"].columns
# the default command still runs beside the new tables' absence
o = run("default", ["--peak-calling", "none", "--gene-activity", "none", "--tile-matrix", "no", "--cell-filter", "none"])
assert not (o["dir"] / "tables" / "atac_qc_snapatac2.tsv").exists() and "atac_imported" not in o["cells"].columns

# ---- what does not combine -------------------------------------------------------------------------------------------
for extra, text in (
        (["--joint", "multi-spectral"], "--atac-reduction-input tiles"),
        (["--peak-merge", "snapatac2"], "--atac-sequence-order bytes"),
        (["--atac-compat", "snapatac2", "--atac-leiden-engine", "gve"], "distances"),
        (["--peak-groups", "atac-leiden"], "--atac-reduction-input tiles"),
        (["--atac-features", "snapatac2"], "--atac-reduction-input tiles"),
        (["--joint-knn-k", "50"], "--joint multi-spectral")):
    message = run("refused", extra, ok=False)
    assert text in message, (extra, message[-400:])
print("snapatac2_run: ok")
