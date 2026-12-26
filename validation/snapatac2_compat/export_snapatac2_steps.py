#!/usr/bin/env python
"""Inputs and SnapATAC2 outputs of single steps, for the comparisons on identical inputs.

Reads one run of the Python reference chain (its `export` and `reference` directories; the run must have been
made with save_tile_matrix) and writes, under OUT:
  chrom_sizes.tsv                         the sequence table the chain gave import_fragments
  tile_common_{indptr.i64,indices.i32,data.f32}   the tile matrix select_features read (cells passing QC)
  tile_selected_*                         kept cells x selected tiles: the input of tl.spectral
  spectral_embedding.f64, spectral_eigenvalues.f64   SnapATAC2's result in the run (float64, row-major)
  knn_{indptr,indices,dist}.npy           pp.knn (SnapATAC2, run here) on that embedding, full precision
  joint_rna_*, joint_atac_*               the two matrices the chain gave tl.multi_spectral
  joint_embedding.f64, joint_eigenvalues.f64   tl.multi_spectral run here on them (checked against the run's export)
  steps.json                              shapes, checks and the seed

usage: export_snapatac2_steps.py RUN_DIR OUT [steps]
steps: comma list of tiles,spectral,knn,joint (default all)
"""
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import snapatac2 as snap

run = Path(sys.argv[1])
out = Path(sys.argv[2])
steps = set((sys.argv[3] if len(sys.argv) > 3 else "tiles,spectral,knn,joint").split(","))
out.mkdir(parents=True, exist_ok=True)
EXP, REF = run / "export", run / "reference"
cfg = json.loads((run / "config.json").read_text())
seed = int(cfg["seed"])
rec = {"run": str(run.name), "seed": seed, "snapatac2": snap.__version__}


def write_csr(m, prefix):
    m = sp.csr_matrix(m)
    m.sort_indices()
    m.indptr.astype(np.int64).tofile(f"{prefix}_indptr.i64")
    m.indices.astype(np.int32).tofile(f"{prefix}_indices.i32")
    m.data.astype(np.float32).tofile(f"{prefix}_data.f32")
    assert np.array_equal(m.data.astype(np.float32).astype(m.data.dtype), m.data), "values are not single precision"
    return {"shape": list(m.shape), "nnz": int(m.nnz)}


chrom_sizes = dict(snap.genome.hg38.chrom_sizes)
with open(out / "chrom_sizes.tsv", "w") as f:
    for k, v in chrom_sizes.items():
        f.write(f"{k}\t{v}\n")
rec["chrom_sizes"] = {"sequences": len(chrom_sizes), "total": int(sum(chrom_sizes.values()))}

if "tiles" in steps:
    common = sp.load_npz(REF / "tile_matrix_cells_passing_qc.npz")
    rec["tile_common"] = write_csr(common, out / "tile_common")
    sel = np.load(EXP / "04_atac" / "selected_tile_indices.npy")
    sel.astype(np.int64).tofile(out / "selected_tile_indices.i64")
    rec["selected_tiles"] = int(sel.size)
    del common

selected = sp.load_npz(REF / "tile_matrix_selected.npz")
if "spectral" in steps or "tiles" in steps:
    rec["tile_selected"] = write_csr(selected, out / "tile_selected")
emb = pd.read_csv(EXP / "04_atac" / "spectral_embedding.tsv", sep="\t", float_precision="round_trip", index_col=0)
kept = list(emb.index)
(out / "cells_kept.txt").write_text("\n".join(kept) + "\n")
E = np.ascontiguousarray(emb.to_numpy(dtype=np.float64))
E.tofile(out / "spectral_embedding.f64")
np.loadtxt(EXP / "04_atac" / "spectral_eigenvalues.tsv").astype(np.float64).tofile(out / "spectral_eigenvalues.f64")
rec["spectral"] = {"cells": int(E.shape[0]), "components": int(E.shape[1])}

if "knn" in steps:
    adj = sp.csr_matrix(snap.pp.knn(E, inplace=False))   # defaults: 50 neighbours, kdtree
    np.save(out / "knn_indptr.npy", adj.indptr.astype(np.int64))
    np.save(out / "knn_indices.npy", adj.indices.astype(np.int32))
    np.save(out / "knn_dist.npy", adj.data.astype(np.float64))
    src, tgt = adj.nonzero()
    np.save(out / "knn_edge_source.npy", src.astype(np.int32))
    np.save(out / "knn_edge_target.npy", tgt.astype(np.int32))
    rec["knn"] = {"entries": int(adj.nnz), "per_row": sorted(set(np.diff(adj.indptr).tolist())),
                  "indices_sorted": bool(adj.has_sorted_indices), "edges": int(src.size)}

if "joint" in steps:
    # the two matrices as the chain builds them (py_chain.py, stage joint_multi_spectral)
    rna = ad.read_h5ad(REF / "rna_counts_kept.h5ad")
    assert list(rna.obs_names) == kept
    rna_j = ad.AnnData(X=sp.csr_matrix(rna.X).copy(), obs=pd.DataFrame(index=rna.obs_names), var=pd.DataFrame(index=rna.var_names))
    sc.pp.highly_variable_genes(rna_j, flavor="seurat_v3", n_top_genes=3000)
    jh = pd.read_csv(EXP / "05_joint" / "joint_rna_hvg_table.tsv", sep="\t", float_precision="round_trip")
    assert np.array_equal(jh["highly_variable"].to_numpy(), rna_j.var["highly_variable"].to_numpy()), "variable genes differ from the run"
    rna_j = rna_j[:, rna_j.var.highly_variable].copy()
    sc.pp.normalize_total(rna_j, target_sum=1e4)
    sc.pp.log1p(rna_j)
    rec["joint_rna"] = write_csr(rna_j.X, out / "joint_rna")
    rec["joint_atac"] = write_csr(selected, out / "joint_atac")
    atac_j = ad.AnnData(X=selected.copy(), obs=pd.DataFrame(index=kept))
    jevals, jemb = snap.tl.multi_spectral([rna_j, atac_j], features=None, random_state=seed)
    jemb = np.ascontiguousarray(np.asarray(jemb, dtype=np.float64))
    jemb.tofile(out / "joint_embedding.f64")
    np.asarray(jevals, dtype=np.float64).tofile(out / "joint_eigenvalues.f64")
    ref = pd.read_csv(EXP / "05_joint" / "joint_embedding.tsv", sep="\t", float_precision="round_trip", index_col=0).to_numpy(dtype=np.float64)
    same_shape = ref.shape == jemb.shape
    rec["joint"] = {"cells": int(jemb.shape[0]), "components": int(jemb.shape[1]),
                    "same_shape_as_the_run": bool(same_shape),
                    "largest_difference_from_the_run": float(np.abs(ref - jemb).max()) if same_shape else None,
                    "identical_to_the_run": bool(same_shape and np.array_equal(ref, jemb))}

(out / "steps.json").write_text(json.dumps(rec, indent=1) + "\n")
print(json.dumps(rec, indent=1))
