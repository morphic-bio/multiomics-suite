"""scanpy's leiden() on the graphs an export of validation/scanpy_compat/export_scanpy_rna.py holds, through scanpy's
public interface only (leidenalg and igraph are black boxes): for each seed, on that seed's own graph, the function
default (the leidenalg backend) and the tutorial's call (flavor="igraph", n_iterations=2), both with random_state=seed.
The export is that of export_scanpy_rna.py. Writes leiden_leidenalg_seedS.npy and leiden_igraph2_seedS.npy (labels as text) and the versions.
usage: export_scanpy_leiden_labels.py EXPORT_DIR SEEDS(comma separated)
"""
import json
import sys
import warnings
from importlib import metadata
from pathlib import Path

import anndata as ad
import numpy as np
import scanpy as sc
import scipy.sparse as sp

warnings.simplefilter("ignore")
e = Path(sys.argv[1])
seeds = [int(s) for s in sys.argv[2].split(",")]
res = {"seeds": seeds, "versions": {p: metadata.version(p) for p in ("scanpy", "leidenalg", "igraph")}, "clusters": {}}
for seed in seeds:
    indptr = np.load(e / f"connectivities_indptr_seed{seed}.npy")
    n = len(indptr) - 1
    conn = sp.csr_matrix((np.load(e / f"connectivities_data_seed{seed}.npy"), np.load(e / f"connectivities_indices_seed{seed}.npy"), indptr), shape=(n, n))
    a = ad.AnnData(X=sp.csr_matrix((n, 1), dtype=np.float32))
    sc.tl.leiden(a, adjacency=conn, random_state=seed, key_added="default")
    sc.tl.leiden(a, adjacency=conn, random_state=seed, key_added="tutorial", flavor="igraph", n_iterations=2)
    for name, key in (("leidenalg", "default"), ("igraph2", "tutorial")):
        labels = a.obs[key].astype(str).to_numpy()
        np.save(e / f"leiden_{name}_seed{seed}.npy", labels)
        res["clusters"][f"{name}_seed{seed}"] = int(len(set(labels)))
(e / "leiden_labels.json").write_text(json.dumps(res, indent=1) + "\n")
print(json.dumps(res))
