#!/usr/bin/env python
"""The RNA matrix the Python reference chain gave tl.multi_spectral, rebuilt from a run's kept counts
with the chain's own calls (py_chain.py, stage joint_multi_spectral), as the raw matrix files the probe
reads (rows: the kept cells; 3,000 columns).

usage: export_joint_rna.py RUN_DIR OUT_PREFIX
"""
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

run, prefix = Path(sys.argv[1]), sys.argv[2]
Path(prefix).parent.mkdir(parents=True, exist_ok=True)
rna = ad.read_h5ad(run / "reference" / "rna_counts_kept.h5ad")
kept = [l for l in (run / "export" / "01_doublets_qc" / "cells_kept.txt").read_text().split("\n") if l]
assert list(rna.obs_names) == kept
rna_j = ad.AnnData(X=sp.csr_matrix(rna.X).copy(), obs=pd.DataFrame(index=rna.obs_names), var=pd.DataFrame(index=rna.var_names))
sc.pp.highly_variable_genes(rna_j, flavor="seurat_v3", n_top_genes=3000)
jh = pd.read_csv(run / "export" / "05_joint" / "joint_rna_hvg_table.tsv", sep="\t", float_precision="round_trip")
same = bool(np.array_equal(jh["highly_variable"].to_numpy(), rna_j.var["highly_variable"].to_numpy()))
assert same, "the variable genes differ from the run's"
rna_j = rna_j[:, rna_j.var.highly_variable].copy()
sc.pp.normalize_total(rna_j, target_sum=1e4)
sc.pp.log1p(rna_j)
m = sp.csr_matrix(rna_j.X)
m.sort_indices()
m.indptr.astype(np.int64).tofile(prefix + "_indptr.i64")
m.indices.astype(np.int32).tofile(prefix + "_indices.i32")
m.data.astype(np.float32).tofile(prefix + "_data.f32")
print(json.dumps({"run": run.name, "shape": [int(x) for x in m.shape], "nnz": int(m.nnz), "variable_genes_as_in_the_run": same}))
