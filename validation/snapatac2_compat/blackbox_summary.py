#!/usr/bin/env python
"""Compact print of blackbox_points.json and a test of candidate tie rules for the k-d tree search.
usage: blackbox_summary.py OUT_DIR
"""
import json
import sys
from pathlib import Path

import numpy as np

out = Path(sys.argv[1])
res = json.loads((out / "blackbox_points.json").read_text())
g = res["gene_matrix"]
print("gene matrix: cells", g["cells"])
for j, name in enumerate(g["genes"]):
    print("  ", name, [row[j] for row in g["X"]])
t = res["transcript_matrix"]
print("transcript matrix")
for j, name in enumerate(t["transcripts"]):
    print("  ", name, [row[j] for row in t["X"]])
print("merge_peaks")
for name, c in res["merge_peaks"].items():
    print("  ", name, "->", c["peaks"], c["columns"])

print("knn ties")
for name in res["knn_ties"]:
    p = np.load(out / f"knn_{name}_points.npy")
    n = p.shape[0]
    d2 = ((p[:, None, :] - p[None, :, :]) ** 2).sum(-1)
    for k in (1, 2, 3, 5):
        indptr = np.load(out / f"knn_{name}_k{k}_indptr.npy")
        indices = np.load(out / f"knn_{name}_k{k}_indices.npy")
        data = np.load(out / f"knn_{name}_k{k}_data.npy")
        rules = {"lowest index": 0, "highest index": 0}
        dist_ok = 0
        rows_with_tie = 0
        sizes = set()
        for i in range(n):
            got = set(indices[indptr[i]:indptr[i + 1]].tolist())
            sizes.add(len(got))
            others = [j for j in range(n) if j != i]
            dd = d2[i, others]
            kth = np.sort(dd)[k - 1]
            tie = (dd == kth).sum() > 1 and (dd <= kth).sum() > k
            rows_with_tie += tie
            lo = sorted(others, key=lambda j: (d2[i, j], j))[:k]
            hi = sorted(others, key=lambda j: (d2[i, j], -j))[:k]
            rules["lowest index"] += got == set(lo)
            rules["highest index"] += got == set(hi)
            want = np.sort(np.sqrt(np.sort(dd)[:k]))
            dist_ok += np.array_equal(np.sort(data[indptr[i]:indptr[i + 1]]), want)
        print(f"   {name} k={k}: rows {n}, rows with a tie at the k-th place {rows_with_tie}, entries per row {sorted(sizes)}, "
              f"distances equal {dist_ok}, same set as 'lowest index' {rules['lowest index']}, 'highest index' {rules['highest index']}")
