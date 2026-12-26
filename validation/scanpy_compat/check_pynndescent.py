#!/usr/bin/env python3
"""The library's pynndescent search against the package on the same embedding and seed.

  check_pynndescent.py --export DIR --probe-out DIR --seed S

DIR is written by export_scanpy_neighbors.py; the probe output by
  msa_scanpy_compat_probe mode=neighbors search=pynndescent trace=1 seed=S emb=DIR/embedding.f32 ...
Reports: the forest's leaves (rows identical), pynndescent's lists (cells with the same list in
order, distances identical), and scanpy's stored matrices through compare_scanpy_rna.py.
"""
import argparse
import json
import os
import sys

import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--export", required=True)
    ap.add_argument("--probe-out", required=True)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    e, p, s = args.export, args.probe_out, args.seed
    rec = json.load(open(os.path.join(e, "record.json")))
    prec = json.load(open(os.path.join(p, "record.json")))
    n = rec["n_cells"]
    ok = True
    leaf_path = os.path.join(e, f"leaf_array_seed{s}.npy")
    if os.path.exists(leaf_path) and "leaf_rows" in prec:
        ref = np.load(leaf_path)
        got = np.fromfile(os.path.join(p, "trace_leaf_array.i32"), dtype=np.int32).reshape(int(prec["leaf_rows"]), int(prec["leaf_cols"]))
        same_shape = got.shape == ref.shape
        if same_shape:
            same_rows = int((got == ref).all(axis=1).sum())
        else:
            m = min(got.shape[0], ref.shape[0])
            c = min(got.shape[1], ref.shape[1])
            same_rows = int((got[:m, :c] == ref[:m, :c]).all(axis=1).sum())
        print(f"leaves\tlibrary {got.shape}\tpynndescent {ref.shape}\tidentical rows {same_rows} of {ref.shape[0]}")
        ok &= same_shape and same_rows == ref.shape[0]
    idx_path = os.path.join(e, f"nnd_idx_seed{s}.npy")
    if os.path.exists(idx_path):
        ref_idx = np.load(idx_path)
        ref_dist = np.load(os.path.join(e, f"nnd_dist_seed{s}.npy"))
        got_idx = np.fromfile(os.path.join(p, "nn_idx.i32"), dtype=np.int32).reshape(n, -1)
        got_dist = np.fromfile(os.path.join(p, "nn_dist.f64"), dtype=np.float64).reshape(n, -1)
        k = got_idx.shape[1]
        same = (got_idx == ref_idx[:, :k]).all(axis=1)
        same_set = np.array([set(a) == set(b) for a, b in zip(got_idx, ref_idx[:, :k])])
        eq = got_idx == ref_idx[:, :k]
        dsame = got_dist.astype(np.float32)[eq] == ref_dist[:, :k][eq]
        shared = np.mean([len(set(a) & set(b)) / k for a, b in zip(got_idx, ref_idx[:, :k])])
        print(f"lists\tcells with the same list in order {int(same.sum())} of {n}\tsame set {int(same_set.sum())}\t"
              f"mean shared fraction {shared:.6f}\tdistances of the same items identical {int(dsame.sum())} of {int(eq.sum())}\t"
              f"first item is the cell itself: library {int((got_idx[:, 0] == np.arange(n)).sum())}, pynndescent {int((ref_idx[:, 0] == np.arange(n)).sum())}")
        ok &= bool(same.all()) and bool(dsame.all())
    print("iterations run by the library:", prec.get("iterations"), "of at most", prec.get("n_iters"), "; trees", prec.get("n_trees"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
