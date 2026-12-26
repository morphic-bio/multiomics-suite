"""Inputs of the run-stage comparisons against a run of the Python reference chain (read-only): as
make_run_inputs.py, for a run whose configuration is the file CHAIN_DIR.json beside its directory and whose input cells
may be a part of the packaged object's (drop_cells).
usage: make_run_inputs_from_config.py CHAIN_RUN_DIR OUT_DIR"""
import json
import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

run = Path(sys.argv[1])
out = Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
cfg = json.loads(Path(str(run) + ".json").read_text())
input_cells = (run / "reference/input_cells.txt").read_text().split()
if cfg.get("matrix_h5"):
    with h5py.File(cfg["matrix_h5"], "r") as f:
        m = f["matrix"]
        shape = tuple(m["shape"][:])
        x = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=shape).T.tocsr()
        barcodes = list(m["barcodes"].asstr()[:])
        ids = m["features/id"].asstr()[:]
        types = m["features/feature_type"].asstr()[:]
    keep = types == "Gene Expression"
    x = x[:, keep]
    genes = list(ids[keep])
    cells = barcodes
else:
    with h5py.File(cfg["h5mu"], "r") as f:
        a = f["mod/rna"]
        g = a["layers/counts"] if "layers/counts" in a else a["X"]
        x = sp.csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g.attrs["shape"]))
        genes = list(a[f"var/{a['var'].attrs['_index']}"].asstr()[:])
        cells = list(a[f"obs/{a['obs'].attrs['_index']}"].asstr()[:])
    cells = [c[:-2] + "-1" if c.endswith("-1") else c + "-1" for c in cells]
at = {c: i for i, c in enumerate(cells)}
assert all(c in at for c in input_cells)
x = sp.csr_matrix(x[[at[c] for c in input_cells]], dtype=np.float32)
x.sort_indices()
target = out / "input.h5ad"
ad.AnnData(X=x, obs=pd.DataFrame(index=pd.Index(input_cells)), var=pd.DataFrame(index=pd.Index(genes))).write_h5ad(target)
ex = run / "export/01_doublets_qc"
q = pd.read_csv(ex / "cells_pre_qc.tsv", sep="\t")
assert list(q.barcode) == input_cells
passing = (ex / "cells_passing_qc.txt").read_text().split()
kept = (ex / "cells_kept.txt").read_text().split()
removed = q.pass_both & ~q.kept
calls = pd.DataFrame({"barcode": q.barcode, "class": np.where(removed, "doublet", "singlet"),
                      "score": q.atac_scrublet_probability.fillna(0.0).clip(0.0, 1.0)})
calls.to_csv(out / "doublet_calls.tsv", sep="\t", index=False, float_format="%.17g")
(out / "cells_passing_qc.txt").write_text("\n".join(passing) + "\n")
info = {"reference_run": str(run), "sample": cfg["sample"], "seed": int(cfg["seed"]), "input_h5ad": str(target),
        "fragments": cfg["fragments"], "gtf": cfg["gtf"], "chrom_sizes": cfg["fasta"] + ".fai", "input_cells": len(input_cells),
        "cells_passing_qc": len(passing), "cells_kept": len(kept), "removed_by_the_doublet_step": int(removed.sum())}
(out / "inputs.json").write_text(json.dumps(info, indent=1) + "\n")
print(json.dumps(info))
