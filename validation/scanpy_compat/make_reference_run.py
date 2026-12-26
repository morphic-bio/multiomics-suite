#!/usr/bin/env python3
"""Reference files of the test scanpy_run_compat that the library test does not have: scanpy's
chain on the constructed counts of analysis/tests/python/scanpy_compat_inputs.py

  without scale (the route of the package's current tutorial): normalize_total, log1p,
  highly_variable_genes, pca(n_comps=10, random_state=seed) for seeds 0 and 3, neighbors for seed 0
  -> pca_noscale.tsv, neighbors_noscale.tsv

  with scale(max_value=3) (a clip, as the legacy tutorial's max_value=10; 3 so that the small
  matrix has clipped values: 358 above 3, none below -3): the same steps -> pca_clip.tsv,
  neighbors_clip.tsv

and run_reference.tsv with the numbers of clipped values and the versions.

  NUMBA_NUM_THREADS=1 python make_reference_run.py ../../analysis/tests/python/scanpy_compat
"""
import json
import os
import sys
import warnings

import numpy as np
import pandas as pd

CLIP = 3.0


def main():
    out = sys.argv[1]
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "analysis", "tests", "python"))
    import scanpy_compat_inputs as inputs
    import anndata as ad
    import numba
    import scanpy as sc

    warnings.simplefilter("ignore")
    counts, _ = inputs.counts()
    n, g = counts.shape
    base = ad.AnnData(X=counts.copy(), obs=pd.DataFrame(index=[f"cell{i}" for i in range(n)]),
                      var=pd.DataFrame(index=[f"gene{j}" for j in range(g)]))
    sc.pp.normalize_total(base)
    sc.pp.log1p(base)
    sc.pp.highly_variable_genes(base)
    record = {"numba_threads": int(numba.get_num_threads()), "clip": CLIP, "n_comps": inputs.N_COMPS, "n_neighbors": inputs.N_NEIGHBORS,
              "versions": {m.__name__: m.__version__ for m in (sc, ad, np, numba, __import__("scipy"), __import__("sklearn"))}}
    for tag in ("noscale", "clip"):
        b = base.copy()
        if tag == "clip":
            sc.pp.scale(b, max_value=CLIP)
            scaled = np.asarray(b.X[:, b.var["highly_variable"].to_numpy()])
            record["clip_values_at_upper"] = int((scaled == CLIP).sum())
            record["clip_values_at_lower"] = int((scaled == -CLIP).sum())
            record["clip_scaled_dtype"] = str(b.X.dtype)
        else:
            record["noscale_matrix"] = f"{type(b.X).__name__} {b.X.dtype}"
        table = {}
        for seed in (0, 3):
            c = b.copy()
            sc.pp.pca(c, n_comps=inputs.N_COMPS, random_state=seed)
            emb = c.obsm["X_pca"]
            assert emb.dtype == np.float32
            for k in range(inputs.N_COMPS):
                table[f"seed{seed}_pc{k + 1}"] = [repr(float(v)) for v in emb[:, k]]
            if seed == 0:
                sc.pp.neighbors(c, n_neighbors=inputs.N_NEIGHBORS, random_state=seed)
                dist = c.obsp["distances"]
                assert np.all(np.diff(dist.indptr) == inputs.N_NEIGHBORS - 1)
                np.savetxt(os.path.join(out, f"neighbors_{tag}.tsv"), dist.indices.reshape(n, -1), fmt="%d", delimiter="\t")
        pd.DataFrame(table).to_csv(os.path.join(out, f"pca_{tag}.tsv"), sep="\t", index=False)
    versions = record.pop("versions")
    with open(os.path.join(out, "run_reference.tsv"), "w") as f:
        for key, value in list(record.items()) + [("version:" + k, v) for k, v in versions.items()]:
            f.write(f"{key}\t{value}\n")
    record["versions"] = versions
    print(json.dumps(record))


if __name__ == "__main__":
    sys.exit(main())
