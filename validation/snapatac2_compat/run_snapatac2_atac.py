#!/usr/bin/env python
"""SnapATAC2's ATAC steps at their defaults on one fragment file, with every intermediate written at full
precision, for the comparisons with the library on another data set (no doublet step, no clustering:
the cells of the later steps are the cells filter_cells keeps).

usage: run_snapatac2_atac.py CONFIG.json
  CONFIG: {"fragments": ..., "gtf": ..., "cells": FILE or "matrix_h5": 10x-style HDF5 with matrix/barcodes,
           "output": DIR, "seed": 1, "threads": 1, "steps": "qc,tiles,spectral,knn,genes,joint"}
Output (the file names of export_snapatac2_steps.py where they overlap):
  input_cells.txt (byte order), chrom_sizes.tsv, qc.tsv, import_order.txt, cells_kept.txt,
  tss_profile.tsv, fragment_size_distribution.tsv, selected_tile_indices.i64, tile_selected_*,
  spectral_embedding.f64, spectral_eigenvalues.f64, knn_*.npy, gene_matrix_*, gene_names.txt,
  joint_m1_* (the gene matrix, genes with a count), joint_m2_* (the selected tiles), joint_embedding.f64,
  joint_eigenvalues.f64, steps.json
"""
import json
import os
import sys
import time
from pathlib import Path

cfg = json.loads(Path(sys.argv[1]).read_text())
THREADS = int(cfg.get("threads", 1))
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS", "RAYON_NUM_THREADS",
          "POLARS_MAX_THREADS"):
    assert os.environ.get(v) == str(THREADS), f"{v} must be {THREADS} in the environment (launcher)"

import anndata as ad  # noqa: E402
import h5py  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402
import snapatac2 as snap  # noqa: E402

out = Path(cfg["output"])
out.mkdir(parents=True, exist_ok=True)
seed = int(cfg.get("seed", 1))
steps = set(cfg.get("steps", "qc,tiles,spectral,knn,genes,joint").split(","))
rec = {"config": cfg, "snapatac2": snap.__version__, "seconds": {},
       "environment": {v: os.environ.get(v) for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS",
                                                       "NUMBA_NUM_THREADS", "OPENBLAS_CORETYPE")},
       "cpu_affinity": sorted(os.sched_getaffinity(0))}
t0 = time.time()


def lap(name):
    global t0
    rec["seconds"][name] = round(time.time() - t0, 1)
    t0 = time.time()
    (out / "steps.json").write_text(json.dumps(rec, indent=1) + "\n")


def write_csr(m, prefix):
    m = sp.csr_matrix(m)
    m.sort_indices()
    m.indptr.astype(np.int64).tofile(f"{prefix}_indptr.i64")
    m.indices.astype(np.int32).tofile(f"{prefix}_indices.i32")
    m.data.astype(np.float32).tofile(f"{prefix}_data.f32")
    return {"shape": [int(x) for x in m.shape], "nnz": int(m.nnz)}


if "cells" in cfg:
    cells = [l.strip() for l in open(cfg["cells"]) if l.strip()]
else:
    with h5py.File(cfg["matrix_h5"], "r") as f:
        cells = [b.decode() for b in f["matrix/barcodes"][:]]
cells = sorted(set(cells), key=lambda s: s.encode())
(out / "input_cells.txt").write_text("\n".join(cells) + "\n")
chrom_sizes = dict(snap.genome.hg38.chrom_sizes)
with open(out / "chrom_sizes.tsv", "w") as f:
    for k, v in chrom_sizes.items():
        f.write(f"{k}\t{v}\n")
rec["input_cells"] = len(cells)

atac = snap.pp.import_fragments(cfg["fragments"], chrom_sizes=chrom_sizes, sorted_by_barcode=False, whitelist=cells,
                                n_jobs=THREADS)
lap("import_fragments")
snap.metrics.tsse(atac, cfg["gtf"], n_jobs=THREADS)
snap.metrics.frag_size_distr(atac, n_jobs=THREADS)
lap("tsse")
np.savetxt(out / "tss_profile.tsv", np.asarray(atac.uns["TSS_profile"]), fmt="%d")
np.savetxt(out / "fragment_size_distribution.tsv", np.asarray(atac.uns["frag_size_distr"]), fmt="%d")
rec["library_tsse"] = float(atac.uns["library_tsse"])
rec["frac_overlap_TSS"] = float(atac.uns["frac_overlap_TSS"])
imported = list(atac.obs_names)
(out / "import_order.txt").write_text("\n".join(imported) + "\n")
obs = atac.obs.copy()
snap.pp.filter_cells(atac, n_jobs=THREADS)
kept = list(atac.obs_names)
(out / "cells_kept.txt").write_text("\n".join(kept) + "\n")
q = pd.DataFrame({"barcode": imported, "n_fragment": np.asarray(obs["n_fragment"]), "frac_dup": np.asarray(obs["frac_dup"]),
                  "frac_mito": np.asarray(obs["frac_mito"]), "tsse": np.asarray(obs["tsse"])})
q["pass"] = q["barcode"].isin(set(kept)).astype(int)
q.to_csv(out / "qc.tsv", sep="\t", index=False, float_format="%.17g")
rec["cells_imported"] = len(imported)
rec["cells_kept"] = len(kept)
lap("filter_cells")

if "tiles" in steps:
    snap.pp.add_tile_matrix(atac, n_jobs=THREADS)
    snap.pp.select_features(atac, n_jobs=THREADS)
    selected = np.asarray(atac.var["selected"]).astype(bool)
    np.flatnonzero(selected).astype(np.int64).tofile(out / "selected_tile_indices.i64")
    tile = sp.csr_matrix(atac.X)
    rec["tiles"] = int(atac.n_vars)
    rec["tile_matrix"] = {"shape": [int(x) for x in tile.shape], "nnz": int(tile.nnz)}
    sel = tile[:, selected].tocsr()
    rec["tile_selected"] = write_csr(sel, out / "tile_selected")
    lap("tiles_select_features")

if "spectral" in steps:
    snap.tl.spectral(atac, random_state=seed)
    E = np.ascontiguousarray(np.asarray(atac.obsm["X_spectral"], dtype=np.float64))
    E.tofile(out / "spectral_embedding.f64")
    np.asarray(atac.uns["spectral_eigenvalue"], dtype=np.float64).tofile(out / "spectral_eigenvalues.f64")
    rec["spectral"] = {"cells": int(E.shape[0]), "components": int(E.shape[1])}
    lap("spectral")
    if "knn" in steps:
        snap.pp.knn(atac, random_state=seed)
        adj = sp.csr_matrix(atac.obsp["distances"])
        np.save(out / "knn_indptr.npy", adj.indptr.astype(np.int64))
        np.save(out / "knn_indices.npy", adj.indices.astype(np.int32))
        np.save(out / "knn_dist.npy", adj.data.astype(np.float64))
        src, tgt = adj.nonzero()
        np.save(out / "knn_edge_source.npy", src.astype(np.int32))
        np.save(out / "knn_edge_target.npy", tgt.astype(np.int32))
        rec["knn"] = {"entries": int(adj.nnz), "edges": int(src.size)}
        lap("knn")

if "genes" in steps:
    gm = snap.pp.make_gene_matrix(atac, cfg["gtf"])
    g = sp.csr_matrix(gm.X)
    rec["gene_matrix"] = write_csr(g, out / "gene_matrix")
    (out / "gene_names.txt").write_text("\n".join(gm.var_names) + "\n")
    lap("gene_matrix")
    if "joint" in steps:
        # two modalities of the same cells for the joint embedding: the gene matrix (genes with a count)
        # and the selected tiles
        has = np.asarray(g.sum(0)).ravel() > 0
        m1 = ad.AnnData(X=g[:, has].tocsr().astype(np.float32), obs=pd.DataFrame(index=kept))
        m2 = ad.AnnData(X=sel.copy(), obs=pd.DataFrame(index=kept))
        rec["joint_m1"] = write_csr(m1.X, out / "joint_m1")
        rec["joint_m2"] = write_csr(m2.X, out / "joint_m2")
        jevals, jemb = snap.tl.multi_spectral([m1, m2], features=None, random_state=seed)
        np.ascontiguousarray(np.asarray(jemb, dtype=np.float64)).tofile(out / "joint_embedding.f64")
        np.asarray(jevals, dtype=np.float64).tofile(out / "joint_eigenvalues.f64")
        rec["joint"] = {"cells": int(jemb.shape[0]), "components": int(jemb.shape[1])}
        lap("multi_spectral")

if "peaks" in steps:
    # no clustering here: the kept cells are dealt into `peak_groups` groups in turn (cell i to group i mod n),
    # which is enough to check the calls and their merge on another data set
    n_groups = int(cfg.get("peak_groups", 4))
    groups = [f"g{i % n_groups}" for i in range(len(kept))]
    pd.DataFrame({"barcode": kept, "cluster": groups}).to_csv(out / "peak_groups.tsv", sep="\t", index=False)
    peaks = snap.tl.macs3(atac, groupby=groups, n_jobs=1, inplace=False)
    lap("macs3")
    (out / "export" / "03_peaks" / "macs3").mkdir(parents=True, exist_ok=True)
    import polars as pl
    rec["macs3_calls"] = {}
    for name, df in peaks.items():
        df = df if isinstance(df, pd.DataFrame) else df.to_pandas()
        df.to_csv(out / "export" / "03_peaks" / "macs3" / f"group_{name}.tsv", sep="\t", index=False, float_format="%.9g")
        rec["macs3_calls"][name] = int(len(df))
    merged = snap.tl.merge_peaks({k: (v if isinstance(v, pl.DataFrame) else pl.from_pandas(v)) for k, v in peaks.items()}, chrom_sizes)
    mp = merged.to_pandas()
    mp[["Peaks"] + sorted(c for c in mp.columns if c != "Peaks")].to_csv(out / "export" / "03_peaks" / "merged_peaks.tsv", sep="\t", index=False)
    rec["merged_peaks"] = int(len(mp))
    lap("merge_peaks")

rec["status"] = "complete"
(out / "steps.json").write_text(json.dumps(rec, indent=1) + "\n")
print(json.dumps({k: v for k, v in rec.items() if k != "config"}, indent=1))
