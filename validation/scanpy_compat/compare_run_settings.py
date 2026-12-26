"""Two run stages of the same command and seed under two settings (threads, BLAS kernel): every table byte for byte
(the timing table apart), and the RNA modality of the object value for value: the embedding, the neighbour distances,
the graph, the cluster labels. usage: compare_run_settings.py RUN_A RUN_B OUT.json"""
import hashlib
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score

a, b, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
out.parent.mkdir(parents=True, exist_ok=True)
res = {"a": a.name, "b": b.name}
names = sorted(p.name for p in (a / "tables").iterdir() if p.name != "stage_timings.tsv")
differ = [n for n in names if not (b / "tables" / n).is_file()
          or hashlib.sha256((a / "tables" / n).read_bytes()).digest() != hashlib.sha256((b / "tables" / n).read_bytes()).digest()]
res["tables"] = {"compared": len(names), "byte_identical": len(names) - len(differ), "differ": differ}


def read(run):
    with h5py.File(run / "analysis.h5mu", "r") as f:
        m = f["mod/rna"]
        g = {}
        for key in ("connectivities", "distances"):
            c = m["obsp"][key]
            x = sp.csr_matrix((c["data"][()], c["indices"][()], c["indptr"][()]), shape=tuple(c.attrs["shape"]))
            x.sort_indices()
            g[key] = x
        return m["obsm/X_pca"][()], g, m["obs/leiden/codes"][()], m["X/data"][()]


pa, ga, la, xa = read(a)
pb, gb, lb, xb = read(b)
res["normalized_values_identical"] = bool(np.array_equal(xa, xb))
d = pa != pb
res["embedding"] = {"values": int(d.size), "values_that_differ": int(d.sum()),
                    "largest_absolute_difference": float(np.abs(pa.astype(np.float64) - pb.astype(np.float64)).max())}
for key in ("distances", "connectivities"):
    x, y = ga[key], gb[key]
    same_entries = x.nnz == y.nnz and np.array_equal(x.indptr, y.indptr) and np.array_equal(x.indices, y.indices)
    r = {"entries": [int(x.nnz), int(y.nnz)], "same_entries": bool(same_entries)}
    if same_entries:
        r["values_that_differ"] = int((x.data != y.data).sum())
        r["largest_absolute_difference"] = float(np.abs(x.data.astype(np.float64) - y.data.astype(np.float64)).max()) if x.nnz else 0.0
    else:
        r["entries_only_in_a_or_b"] = int((x.astype(bool) != y.astype(bool)).nnz)
    res[key] = r
t = np.zeros((la.max() + 1, lb.max() + 1), dtype=np.int64)
np.add.at(t, (la, lb), 1)
rr, cc = linear_sum_assignment(-t)
res["clusters"] = {"a": int(la.max() + 1), "b": int(lb.max() + 1), "labels_identical_cell_by_cell": bool(np.array_equal(la, lb)),
                   "cells_in_another_cluster_under_best_matching": int(len(la) - t[rr, cc].sum()),
                   "adjusted_rand_index": float(adjusted_rand_score(la, lb))}
res["identical"] = bool(not differ and res["embedding"]["values_that_differ"] == 0 and res["clusters"]["labels_identical_cell_by_cell"]
                        and all(res[k]["same_entries"] and res[k]["values_that_differ"] == 0 for k in ("distances", "connectivities")))
out.write_text(json.dumps(res, indent=1) + "\n")
print(json.dumps({"b": b.name, "identical": res["identical"], "tables_differ": differ, "embedding_differ": res["embedding"]["values_that_differ"],
                  "embedding_max": res["embedding"]["largest_absolute_difference"],
                  "graph": res["connectivities"], "clusters": res["clusters"]}))
