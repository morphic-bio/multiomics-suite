#!/usr/bin/env python
"""SnapATAC2's tl.marker_regions and tl.diff_test on the peak matrix of one run of the Python reference chain,
with the inputs as raw files for the probe and every intermediate at full precision.

marker_regions(peak_mat, groupby, pvalue=0.01) for the chain's two groupings (joint clusters, ATAC clusters): the
summed and normalized counts (tl.aggregate_X(normalize="RPKM")), the z-scores and the tail probabilities are
recomputed with the calls the function makes, and the function's own result is written and compared with the
chain's export.

diff_test at its defaults as the reference chain's stage calls it (diff_test_stage.py): the two largest ATAC
clusters as the two groups and, as features, the peaks called in either. For the first `follow` tested peaks the
two logistic fits are repeated one by one and their coefficients, iterations and log-likelihoods written.

usage: export_marker_steps.py RUN_DIR OUT [steps] [follow] [limit]
  steps: comma list of matrix,markers,difftest (default matrix,markers); follow: default 400
  limit: give diff_test only the first `limit` of its features (short runs under several settings)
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
from scipy.stats import chi2, norm, zscore
from snapatac2.tools._misc import aggregate_X

run = Path(sys.argv[1])
out = Path(sys.argv[2])
steps = set((sys.argv[3] if len(sys.argv) > 3 else "matrix,markers").split(","))
follow = int(sys.argv[4]) if len(sys.argv) > 4 else 400
limit = int(sys.argv[5]) if len(sys.argv) > 5 else 0
out.mkdir(parents=True, exist_ok=True)
ex = run / "export"
rec = {"run": str(run.name), "snapatac2": snap.__version__}
recp = out / "marker_steps.json"
if recp.exists():
    rec = dict(json.loads(recp.read_text()), **rec)

with h5py.File(ex / "03_peaks/peak_matrix.h5", "r") as f:
    x = sp.csr_matrix((f["data"][:], f["indices"][:], f["indptr"][:]), shape=tuple(f.attrs["shape"]))
    cells = [c.decode() for c in f["cells"][:]]
    peaks = [c.decode() for c in f["features"][:]]
x.sort_indices()
labels = {
    "joint_leiden": pd.read_csv(ex / "05_joint/joint_clusters.tsv", sep="\t", dtype=str).set_index("barcode").cluster.reindex(cells).to_numpy(),
    "leiden": pd.read_csv(ex / "04_atac/atac_clusters.tsv", sep="\t", dtype=str).set_index("barcode").cluster.reindex(cells).to_numpy(),
}
rec["peak_matrix"] = {"shape": [int(v) for v in x.shape], "nnz": int(x.nnz), "dtype": str(x.dtype), "largest_value": float(x.data.max())}

if "matrix" in steps:
    x.indptr.astype(np.int64).tofile(out / "peak_matrix_indptr.i64")
    x.indices.astype(np.int32).tofile(out / "peak_matrix_indices.i32")
    x.data.astype(np.float32).tofile(out / "peak_matrix_data.f32")
    assert np.array_equal(x.data.astype(np.float32).astype(x.data.dtype), x.data)
    (out / "peaks.txt").write_text("\n".join(peaks) + "\n")
    (out / "cells.txt").write_text("\n".join(cells) + "\n")
    for g, lab in labels.items():
        (out / f"groups_{g}.txt").write_text("\n".join(lab) + "\n")

peak_mat = ad.AnnData(X=x, obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=peaks))
for g, lab in labels.items():
    peak_mat.obs[g] = lab

if "markers" in steps:
    for g in labels:
        t0 = time.time()
        count = aggregate_X(peak_mat, g, normalize="RPKM")
        order = [str(v) for v in count.obs_names]
        z = zscore(np.log2(1 + count.X), axis=0)
        sf = norm.sf(z)
        (out / f"markers_{g}_groups.txt").write_text("\n".join(order) + "\n")
        np.ascontiguousarray(count.X, dtype=np.float64).tofile(out / f"markers_{g}_rpkm.f64")
        np.ascontiguousarray(z, dtype=np.float64).tofile(out / f"markers_{g}_z.f64")
        np.ascontiguousarray(sf, dtype=np.float64).tofile(out / f"markers_{g}_sf.f64")
        mr = snap.tl.marker_regions(peak_mat, groupby=g, pvalue=0.01)
        rows = [(str(k), str(p)) for k, ps in mr.items() for p in list(ps)]
        t = pd.DataFrame(rows, columns=["group", "peak"])
        t.to_csv(out / f"markers_{g}.tsv", sep="\t", index=False)
        chain = ex / "08_markers" / f"marker_regions_by_{g}.tsv"
        same = None
        if chain.exists():
            same = bool(pd.read_csv(chain, sep="\t", dtype=str).equals(t.astype(str)))
        again = [(order[i], peaks[j]) for i in range(z.shape[0]) for j in np.flatnonzero(sf[i] < 0.01)]
        rec[f"markers_{g}"] = {"groups": order, "aggregate_dtype": str(count.X.dtype), "rows": len(rows), "groups_with_markers": len(mr),
                               "peaks_with_nan_z": int(np.isnan(z).all(0).sum()), "equal_to_the_chain_export": same,
                               "rows_from_the_recomputed_z": len(again), "recomputed_equal": bool(again == rows),
                               "seconds": round(time.time() - t0, 1)}
        print(g, json.dumps(rec[f"markers_{g}"])[:400], flush=True)
    recp.write_text(json.dumps(rec, indent=1) + "\n")

if "difftest" in steps:
    t0 = time.time()
    cl = pd.Series(labels["leiden"], index=cells)
    mp = pd.read_csv(ex / "03_peaks/merged_peaks.tsv", sep="\t")
    assert list(mp["Peaks"]) == peaks
    sizes = cl[cl != "-1"].value_counts()
    g1, g2 = sizes.index[0], sizes.index[1]
    m1, m2 = (cl == g1).to_numpy(), (cl == g2).to_numpy()
    selected = np.logical_or(mp[str(g1)].to_numpy(bool), mp[str(g2)].to_numpy(bool))
    if limit:
        selected[np.flatnonzero(selected)[limit:]] = False
    np.flatnonzero(m1).astype(np.int64).tofile(out / "difftest_group1.i64")
    np.flatnonzero(m2).astype(np.int64).tofile(out / "difftest_group2.i64")
    np.flatnonzero(selected).astype(np.int64).tofile(out / "difftest_features.i64")
    res = snap.tl.diff_test(peak_mat, cell_group1=m1, cell_group2=m2, features=selected)
    df = res.to_pandas()
    df.to_csv(out / "difftest.tsv", sep="\t", index=False, float_format="%.17g")
    rec["difftest"] = {"groups": [str(g1), str(g2)], "cells": [int(m1.sum()), int(m2.sum())], "features_given": int(selected.sum()),
                       "features_tested": int(len(df)), "adjusted_p_below_0.01": int((df["adjusted p-value"] < 0.01).sum()) if len(df) else 0,
                       "seconds": round(time.time() - t0, 1)}
    print("difftest", json.dumps(rec["difftest"]), flush=True)
    recp.write_text(json.dumps(rec, indent=1) + "\n")

    # the two fits of the first tested peaks (in the order of the features), one by one
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import log_loss
    idx = {p: i for i, p in enumerate(peaks)}
    tested = sorted(idx[p] for p in df["feature name"])[:follow]
    rows_ix = list(np.flatnonzero(m1)) + list(np.flatnonzero(m2))
    sub = x[rows_ix, :].tocsc()
    X0 = np.asarray(np.log1p(np.sum(sub, axis=1)))
    zvar = np.array([0] * int(m1.sum()) + [1] * int(m2.sum())).reshape((-1, 1))
    X1 = np.concatenate((X0, zvar), axis=1)
    lines = []
    for j in tested:
        y = np.asarray(np.ravel((sub[:, j] != 0).todense())).astype(np.float64)
        row = {"feature": peaks[j], "index": j, "ones": int(y.sum())}
        ll = {}
        for name, X in (("reduced", X0), ("full", X1)):
            m = LogisticRegression(penalty=None, random_state=0, n_jobs=1, solver="lbfgs", warm_start=False, max_iter=1000).fit(X, y)
            ll[name] = -log_loss(y, m.predict_proba(X), normalize=False)
            row[f"{name}_iterations"] = int(m.n_iter_[0])
            row[f"{name}_intercept"] = float(m.intercept_[0])
            for c, v in enumerate(m.coef_.ravel()):
                row[f"{name}_coef{c}"] = float(v)
            row[f"{name}_loglik"] = float(ll[name])
        row["chi"] = float(-2 * (ll["reduced"] - ll["full"]))
        row["p"] = float(chi2.sf(row["chi"], 1))
        lines.append(row)
    pd.DataFrame(lines).to_csv(out / "difftest_followed.tsv", sep="\t", index=False, float_format="%.17g")
    X0.astype(np.float64).tofile(out / "difftest_covariate.f64")
    rec["difftest"]["followed"] = len(lines)
    rec["difftest"]["seconds_with_followed"] = round(time.time() - t0, 1)
    recp.write_text(json.dumps(rec, indent=1) + "\n")
    print("followed", len(lines), flush=True)
