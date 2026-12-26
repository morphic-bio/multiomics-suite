#!/usr/bin/env python
"""SnapATAC2's tl.diff_test at its defaults on the peak matrix of one run of the Python reference chain, between
the two largest JOINT clusters, every peak given (features = None), and the same matrix as an object the
differential command reads (--method snapatac2-lr).

Writes OUT/peak_matrix.h5ad (X = the chain's peak matrix, obs joint_leiden and leiden as text), OUT/difftest.tsv
(the function's table, 17 significant digits) and OUT/difftest.json (the two groups and the counts).

usage: export_diff_test_joint.py RUN_DIR OUT [object-only]
"""
import json
import sys
import time
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
import snapatac2 as snap

run = Path(sys.argv[1])
out = Path(sys.argv[2])
object_only = len(sys.argv) > 3 and sys.argv[3] == "object-only"
out.mkdir(parents=True, exist_ok=True)
ex = run / "export"
with h5py.File(ex / "03_peaks/peak_matrix.h5", "r") as f:
    x = sp.csr_matrix((f["data"][:], f["indices"][:], f["indptr"][:]), shape=tuple(f.attrs["shape"]))
    cells = [c.decode() for c in f["cells"][:]]
    peaks = [c.decode() for c in f["features"][:]]
x.sort_indices()
joint = pd.read_csv(ex / "05_joint/joint_clusters.tsv", sep="\t", dtype=str).set_index("barcode").cluster.reindex(cells)
atac = pd.read_csv(ex / "04_atac/atac_clusters.tsv", sep="\t", dtype=str).set_index("barcode").cluster.reindex(cells)
peak_mat = ad.AnnData(X=x, obs=pd.DataFrame({"joint_leiden": joint.to_numpy(), "leiden": atac.to_numpy()}, index=cells),
                      var=pd.DataFrame(index=peaks))
stored = ad.AnnData(X=sp.csr_matrix(x, dtype=np.float32), obs=peak_mat.obs.copy(), var=peak_mat.var.copy())
assert (stored.X != x).nnz == 0, "a count is not a single-precision number"
stored.write_h5ad(out / "peak_matrix.h5ad")
sizes = joint[joint != "-1"].value_counts()
g1, g2 = sizes.index[0], sizes.index[1]
m1, m2 = (joint == g1).to_numpy(), (joint == g2).to_numpy()
rec = {"run": str(run), "snapatac2": snap.__version__, "groups": [str(g1), str(g2)], "cells": [int(m1.sum()), int(m2.sum())],
       "peaks": len(peaks)}
if not object_only:
    t0 = time.time()
    res = snap.tl.diff_test(peak_mat, cell_group1=m1, cell_group2=m2)
    df = res.to_pandas()
    df.to_csv(out / "difftest.tsv", sep="\t", index=False, float_format="%.17g")
    rec.update({"features_tested": int(len(df)), "adjusted_p_below_0.01": int((df["adjusted p-value"] < 0.01).sum()),
                "seconds": round(time.time() - t0, 1)})
(out / "difftest.json").write_text(json.dumps(rec, indent=1) + "\n")
print(json.dumps(rec))
