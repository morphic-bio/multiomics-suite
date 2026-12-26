#!/usr/bin/env python
"""What multi_spectral's norm is: tries the readings of `np.power(X @ X.T, 2).sum()` and of the row sample
against the eigenvalues SnapATAC2 returned. usage: joint_norm_check.py SNAP_DIR PROBE_DIR"""
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, eigsh

snap_dir, probe = Path(sys.argv[1]), Path(sys.argv[2])


def read_csr(prefix, n_cols):
    indptr = np.fromfile(f"{prefix}_indptr.i64", dtype=np.int64)
    indices = np.fromfile(f"{prefix}_indices.i32", dtype=np.int32)
    data = np.fromfile(f"{prefix}_data.f32", dtype=np.float32).astype(np.float64)
    return sp.csr_matrix((data, indices, indptr), shape=(indptr.size - 1, n_cols))


def unit_rows(x):
    n = x.shape[0]
    c = np.bincount(x.indices, minlength=x.shape[1]).astype(np.float64)
    if np.all(c == c[0]):
        w = np.ones_like(c)
    else:
        c[c == 0] = 1.0
        c[c == n] = n - 1.0
        w = np.log(n / c)
    y = x @ sp.diags(w)
    norm = np.sqrt(np.asarray(y.multiply(y).sum(1)).ravel())
    return sp.diags(1.0 / norm) @ y


rna = unit_rows(read_csr(snap_dir / "joint_rna", 3000)).tocsr()
atac = unit_rows(read_csr(snap_dir / "joint_atac", 500000)).tocsr()
sample = np.fromfile(probe / "joint_sample.i64", dtype=np.int64)
print("suite norms", np.fromfile(probe / "joint_norm.f64"), "scale", np.fromfile(probe / "joint_scale.f64"), "sample head", sample[:8])

small = sp.csr_matrix(np.array([[1.0, 2.0, 0.0], [0.0, 1.0, 3.0]]))
g = small @ small.T
print("type of X @ X.T:", type(g).__name__, "; np.power(g, 2):", type(np.power(g, 2)).__name__)
print(" np.power(g,2).sum() =", np.power(g, 2).sum(), "; elementwise =", (g.toarray() ** 2).sum(), "; matrix power =", (g.toarray() @ g.toarray()).sum())


def norms(x, rows):
    xs = x[rows]
    g = (xs @ xs.T).toarray()
    return {"elementwise": np.sqrt((g ** 2).sum() - len(rows)), "matrix_power": np.sqrt((g @ g).sum() - len(rows))}


def eigenvalues(mats, ns, k=30):
    ws = np.array([1.0 / n for n in ns])
    ws = np.sqrt(ws / ws.sum())
    x = sp.hstack([m * w for m, w in zip(mats, ws)]).tocsr()
    d = 1.0 / (np.asarray(x @ np.asarray(x.sum(0)).ravel()).ravel() - 1.0)
    x = sp.diags(np.sqrt(d)) @ x
    op = LinearOperator((x.shape[0],) * 2, matvec=lambda v: x @ (x.T @ v) - d * v, dtype=np.float64)
    np.random.seed(1)
    ev = eigsh(op, k=k, v0=np.random.rand(x.shape[0]), return_eigenvectors=False)
    return np.sort(ev)[::-1]


ref = np.fromfile(snap_dir / "joint_eigenvalues.f64")
allrows = np.arange(rna.shape[0])
for rows_name, rows in (("suite sample", sample), ("all rows", allrows), ("sorted suite sample", np.sort(sample)),
                        ("first 2000", allrows[:2000])):
    for kind in ("elementwise", "matrix_power"):
        ns = [norms(rna, rows)[kind], norms(atac, rows)[kind]]
        ev = eigenvalues([rna, atac], ns)
        print(f"{rows_name:20s} {kind:13s} norms {ns[0]:.6f} {ns[1]:.6f}  largest relative eigenvalue difference from SnapATAC2 {np.max(np.abs(ev - ref) / np.abs(ref)):.3e}")
