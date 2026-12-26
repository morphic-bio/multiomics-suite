#!/usr/bin/env python
"""Writes analysis/tests/python/snapatac2_run/: what SnapATAC2 2.8.0 and scanpy 1.11.5 return, every function at
its defaults, for the steps the run stage reaches through --qc-compat, --atac-compat, --peak-compat and
--joint-compat snapatac2, on the made-up fragment file and annotation of analysis/tests/python/snapatac2_compat/
(make_reference.py) and on made-up RNA counts written here. The test `snapatac2_run`
(analysis/tests/python/test_snapatac2_run.py) runs the run stage on the same inputs with the same seed.

The calls, in the order of the Python reference chain: import_fragments (the cells of the list as whitelist),
metrics.tsse, filter_cells, the cells put in the order of the input, add_tile_matrix, select_features, tl.spectral,
pp.knn, tl.leiden, tl.macs3(groupby = the clusters), tl.merge_peaks, pp.make_peak_matrix, pp.make_gene_matrix;
for the joint step scanpy's highly_variable_genes(flavor = "seurat_v3", n_top_genes), normalize_total(target_sum
= 1e4) and log1p on the RNA counts, tl.multi_spectral of that matrix and the selected tiles, pp.knn and tl.leiden.
No doublet step.

usage: make_reference_run.py SNAPATAC2_COMPAT_DIR OUT_DIR
"""
import importlib.metadata as md
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import snapatac2 as snap

src = Path(sys.argv[1])
out = Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
(out / "macs3").mkdir(exist_ok=True)
SEED = 3
N_GENES, N_TOP = 400, 120

cells = (src / "input_cells.txt").read_text().split()
sizes = {}
for line in (src / "chrom_sizes.tsv").read_text().splitlines():
    name, length = line.split("\t")
    sizes[name] = int(length)

# ---- made-up RNA counts of the input cells: the groups of the fragment file's cells, some genes without counts -----
rs = np.random.RandomState(20261014)
group_of = dict(line.split("\t") for line in (src / "groups.tsv").read_text().splitlines()[1:])
labels = sorted(set(group_of.values()))
group = np.array([labels.index(group_of[c]) if c in group_of else rs.randint(0, len(labels)) for c in cells])
base = rs.gamma(0.4, 1.5, size=N_GENES)
lift = np.ones((len(labels), N_GENES))
for k in range(len(labels)):
    lift[k, rs.choice(N_GENES, 40, replace=False)] = rs.uniform(3, 10, 40)
depth = rs.uniform(0.6, 1.8, size=len(cells))
x = rs.poisson(depth[:, None] * base[None, :] * lift[group]).astype(np.float32)
x[:, 7] = 0
x[:, 150] = 0
x[:, 31] = x[:, 30]
counts = sp.csr_matrix(x)
counts.sort_indices()
genes = [f"gene{j}" for j in range(N_GENES)]
coo = counts.tocoo()
order = np.lexsort((coo.col, coo.row))
pd.DataFrame({"cell": coo.row[order], "gene": coo.col[order], "value": coo.data[order].astype(np.int64)}).to_csv(
    out / "rna_counts.tsv", sep="\t", index=False)

# ---- ATAC as the chain runs it --------------------------------------------------------------------------------------
atac = snap.pp.import_fragments(str(src / "fragments.tsv.gz"), chrom_sizes=sizes, sorted_by_barcode=False, whitelist=cells)
snap.metrics.tsse(atac, str(src / "genes.gtf"))
snap.pp.filter_cells(atac)
passing = set(atac.obs_names)
kept = [c for c in cells if c in passing]
assert kept == (src / "cells_kept.txt").read_text().split(), "the cells of the library test's reference"
atac = atac[kept].copy()
rna = ad.AnnData(X=counts, obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=genes))[kept].copy()
snap.pp.add_tile_matrix(atac)
snap.pp.select_features(atac)
selected = np.asarray(atac.var["selected"]).astype(bool)
assert np.array_equal(np.flatnonzero(selected), np.loadtxt(src / "selected_tiles.txt", dtype=np.int64))
tile = sp.csr_matrix(atac.X)
snap.tl.spectral(atac, random_state=SEED)
snap.pp.knn(atac, random_state=SEED)
lab = np.asarray(snap.tl.leiden(atac, random_state=SEED, inplace=False)).astype(str)
atac.obs["leiden"] = pd.Categorical(lab)
pd.DataFrame({"barcode": kept, "cluster": lab}).to_csv(out / "atac_clusters.tsv", sep="\t", index=False)
np.savetxt(out / "spectral_embedding.tsv", np.asarray(atac.obsm["X_spectral"]), fmt="%.17g", delimiter="\t")
np.savetxt(out / "spectral_eigenvalues.tsv", np.asarray(atac.uns["spectral_eigenvalue"]), fmt="%.17g")
d = sp.csr_matrix(atac.obsp["distances"])
d.sort_indices()
k = int(np.diff(d.indptr).max())
assert (np.diff(d.indptr) == k).all()
np.savetxt(out / "knn_indices.tsv", d.indices.reshape(len(kept), k), fmt="%d", delimiter="\t")

snap.tl.macs3(atac, groupby="leiden", n_jobs=1)
calls = {}
for g, df in atac.uns["macs3"].items():
    df = df if isinstance(df, pd.DataFrame) else df.to_pandas()
    df.to_csv(out / "macs3" / f"group_{g}.tsv", sep="\t", index=False, float_format="%.9g")
    calls[str(g)] = int(len(df))
merged = snap.tl.merge_peaks(atac.uns["macs3"], sizes).to_pandas()
group_columns = sorted([c for c in merged.columns if c != "Peaks"], key=lambda s: int(s))
merged[["Peaks"] + group_columns].to_csv(out / "merged_peaks.tsv", sep="\t", index=False)
peak_mat = snap.pp.make_peak_matrix(atac, use_rep=merged["Peaks"])
assert list(peak_mat.var_names) == list(merged["Peaks"]) and list(peak_mat.obs_names) == kept
pm = sp.csr_matrix(peak_mat.X).tocoo()
order = np.lexsort((pm.col, pm.row))
pd.DataFrame({"cell": pm.row[order], "peak": pm.col[order], "value": pm.data[order].astype(np.int64)}).to_csv(
    out / "peak_matrix.tsv", sep="\t", index=False)
gene_matrix = snap.pp.make_gene_matrix(atac, str(src / "genes.gtf"))
assert list(gene_matrix.var_names) == (src / "gene_names.txt").read_text().split(), "the genes of the library test's reference"

# ---- the joint step: the RNA input of SnapATAC2's tutorial, multi_spectral, knn, leiden ------------------------------
rna_j = ad.AnnData(X=rna.X.copy(), obs=pd.DataFrame(index=kept), var=pd.DataFrame(index=genes))
sc.pp.highly_variable_genes(rna_j, flavor="seurat_v3", n_top_genes=N_TOP)
(out / "joint_rna_genes.txt").write_text("\n".join(rna_j.var_names[rna_j.var.highly_variable]) + "\n")
rna_j = rna_j[:, rna_j.var.highly_variable].copy()
sc.pp.normalize_total(rna_j, target_sum=1e4)
sc.pp.log1p(rna_j)
atac_j = ad.AnnData(X=tile[:, selected].copy(), obs=pd.DataFrame(index=kept))
evals, emb = snap.tl.multi_spectral([rna_j, atac_j], features=None, random_state=SEED)
joint = ad.AnnData(X=sp.csr_matrix((len(kept), 1), dtype=np.float32), obs=pd.DataFrame(index=kept))
joint.obsm["X_joint"] = np.asarray(emb)
np.savetxt(out / "joint_embedding.tsv", np.asarray(emb), fmt="%.17g", delimiter="\t")
np.savetxt(out / "joint_eigenvalues.tsv", np.asarray(evals), fmt="%.17g")
snap.pp.knn(joint, use_rep="X_joint", random_state=SEED)
jd = sp.csr_matrix(joint.obsp["distances"])
jd.sort_indices()
np.savetxt(out / "joint_knn_indices.tsv", jd.indices.reshape(len(kept), k), fmt="%d", delimiter="\t")
jlab = np.asarray(snap.tl.leiden(joint, random_state=SEED, inplace=False)).astype(str)
pd.DataFrame({"barcode": kept, "cluster": jlab}).to_csv(out / "joint_clusters.tsv", sep="\t", index=False)

reference = {
    "seed": SEED, "n_genes": N_GENES, "n_top_genes": N_TOP, "input_cells": len(cells), "kept": len(kept),
    "versions": {p: md.version(p) for p in ("snapatac2", "scanpy", "igraph", "MACS3", "numpy", "scipy", "anndata")},
    "tiles": int(atac.n_vars), "tiles_selected": int(selected.sum()),
    "spectral_components": int(atac.obsm["X_spectral"].shape[1]), "joint_components": int(np.asarray(emb).shape[1]),
    "neighbours": k, "atac_clusters": {str(v): int(c) for v, c in zip(*np.unique(lab, return_counts=True))},
    "joint_clusters": {str(v): int(c) for v, c in zip(*np.unique(jlab, return_counts=True))},
    "macs3_calls": calls, "merged_peaks": int(len(merged)), "genome_size": int(sum(sizes.values())),
    "peak_matrix_entries": int(pm.nnz), "joint_rna_genes": int(rna_j.n_vars),
}
(out / "reference.json").write_text(json.dumps(reference, indent=1) + "\n")
print(json.dumps(reference))
