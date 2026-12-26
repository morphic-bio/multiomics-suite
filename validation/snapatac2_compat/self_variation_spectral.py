#!/usr/bin/env python
"""tl.spectral and tl.multi_spectral of SnapATAC2 on one fixed input, for several seeds, in this process:
what a seed, a repeat in another process, the thread count and the BLAS kernel setting change when the
input is the same. The thread counts and OPENBLAS_CORETYPE come from the environment (the launcher).

usage: self_variation_spectral.py STEPS_DIR OUT_DIR TAG SEEDS [spectral]
  STEPS_DIR  a directory of export_snapatac2_steps.py (tile_selected_*, joint_rna_*, steps.json) or of
             run_snapatac2_atac.py (tile_selected_* only: give `spectral` to leave multi_spectral out)
  writes OUT_DIR/TAG_spectral_seed{S}_{eigenvalues,embedding}.npy, TAG_joint_seed{S}_*.npy, TAG.json
"""
import json
import os
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp
import snapatac2 as snap
from threadpoolctl import threadpool_info

steps, out, tag = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
seeds = [int(s) for s in sys.argv[4].split(",")]
out.mkdir(parents=True, exist_ok=True)
info = json.loads((steps / "steps.json").read_text())


def read_csr(name, shape):
    indptr = np.fromfile(steps / f"{name}_indptr.i64", dtype=np.int64)
    indices = np.fromfile(steps / f"{name}_indices.i32", dtype=np.int32)
    data = np.fromfile(steps / f"{name}_data.f32", dtype=np.float32)
    return sp.csr_matrix((data, indices, indptr), shape=tuple(shape))


only_spectral = len(sys.argv) > 5 and sys.argv[5] == "spectral"
tiles = read_csr("tile_selected", info["tile_selected"]["shape"]).astype(np.uint32)
rna = None if only_spectral else read_csr("joint_rna", info["joint_rna"]["shape"])
rec = {"tag": tag, "seeds": seeds,
       "environment": {v: os.environ.get(v) for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS",
                                                       "NUMBA_NUM_THREADS", "OPENBLAS_CORETYPE")},
       "cpu_affinity": sorted(os.sched_getaffinity(0)),
       "threadpools": [{k: t.get(k) for k in ("user_api", "internal_api", "version", "num_threads", "architecture")}
                       for t in threadpool_info()]}
for s in seeds:
    a = ad.AnnData(X=tiles.copy())
    ev, emb = snap.tl.spectral(a, features=None, random_state=s, inplace=False)
    np.save(out / f"{tag}_spectral_seed{s}_eigenvalues.npy", np.asarray(ev, dtype=np.float64))
    np.save(out / f"{tag}_spectral_seed{s}_embedding.npy", np.asarray(emb, dtype=np.float64))
    knn = sp.csr_matrix(snap.pp.knn(np.asarray(emb, dtype=np.float64), inplace=False))
    np.save(out / f"{tag}_spectral_seed{s}_knn_indices.npy", knn.indices.astype(np.int32))
    if only_spectral:
        continue
    jev, jemb = snap.tl.multi_spectral([ad.AnnData(X=rna.copy()), ad.AnnData(X=tiles.copy())], features=None, random_state=s)
    np.save(out / f"{tag}_joint_seed{s}_eigenvalues.npy", np.asarray(jev, dtype=np.float64))
    np.save(out / f"{tag}_joint_seed{s}_embedding.npy", np.asarray(jemb, dtype=np.float64))
    jknn = sp.csr_matrix(snap.pp.knn(np.asarray(jemb, dtype=np.float64), inplace=False))
    np.save(out / f"{tag}_joint_seed{s}_knn_indices.npy", jknn.indices.astype(np.int32))
(out / f"{tag}.json").write_text(json.dumps(rec, indent=1) + "\n")
print(json.dumps(rec, indent=1))
