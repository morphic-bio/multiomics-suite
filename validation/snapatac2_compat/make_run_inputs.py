"""Inputs of the run-stage comparisons against one run of the Python reference chain (read-only).

usage: make_inputs.py REFERENCE_RUN_DIR OUT_ROOT
Writes OUT_ROOT/<sample>/input.h5ad once per sample: the RNA counts of every input cell and every gene, cells and genes
named as the chain names them (X only), read as the chain reads them (the packaged object's RNA modality, or the
gene-expression features of the feature-barcode matrix). And OUT_ROOT/<sample>/seed<N>/:
  cells_input.txt         the chain's input cells, input order
  cells_passing_qc.txt    the cells that passed both of the chain's filters (the cells its feature selection and its
                          doublet steps read), input order
  cells_kept.txt          the cells its doublet step kept
  doublet_calls.tsv       barcode, class, score for every input cell: class doublet for the cells that passed both
                          filters and that SnapATAC2's filter_doublets removed, singlet for every other cell; the score
                          is SnapATAC2's doublet probability (0 where it has none). For --doublets supplied.
  inputs.json             paths and counts
"""
import json
import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

run = Path(sys.argv[1])
out_root = Path(sys.argv[2])
cfg = json.loads((run / "config.json").read_text())
sample = cfg["sample"]
seed = int(cfg["seed"])
sample_dir = out_root / sample
out = sample_dir / f"seed{seed}"
out.mkdir(parents=True, exist_ok=True)

input_cells = (run / "reference/input_cells.txt").read_text().split()
target = sample_dir / "input.h5ad"
if not target.exists():
    if cfg.get("matrix_h5"):
        with h5py.File(cfg["matrix_h5"], "r") as f:
            m = f["matrix"]
            shape = tuple(m["shape"][:])
            x = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=shape).T.tocsr()
            barcodes = m["barcodes"].asstr()[:]
            ids = m["features/id"].asstr()[:]
            types = m["features/feature_type"].asstr()[:]
        keep = types == "Gene Expression"
        x = x[:, keep]
        genes = list(ids[keep])
        cells = list(barcodes)
    else:
        with h5py.File(cfg["h5mu"], "r") as f:
            a = f["mod/rna"]
            g = a["layers/counts"] if "layers/counts" in a else a["X"]
            x = sp.csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g.attrs["shape"]))
            genes = list(a[f"var/{a['var'].attrs['_index']}"].asstr()[:])
            cells = list(a[f"obs/{a['obs'].attrs['_index']}"].asstr()[:])
        cells = [c[:-2] + "-1" if c.endswith("-1") else c + "-1" for c in cells]
    assert cells == input_cells, "the input cells are not those of the chain, in its order"
    x = sp.csr_matrix(x, dtype=np.float32)
    x.sort_indices()
    ad.AnnData(X=x, obs=pd.DataFrame(index=pd.Index(cells)), var=pd.DataFrame(index=pd.Index(genes))).write_h5ad(target)

ex = run / "export/01_doublets_qc"
q = pd.read_csv(ex / "cells_pre_qc.tsv", sep="\t")
assert list(q.barcode) == input_cells
passing = (ex / "cells_passing_qc.txt").read_text().split()
kept = (ex / "cells_kept.txt").read_text().split()
assert list(q.barcode[q.pass_both]) == passing and list(q.barcode[q.kept]) == kept
(out / "cells_input.txt").write_text("\n".join(input_cells) + "\n")
(out / "cells_passing_qc.txt").write_text("\n".join(passing) + "\n")
(out / "cells_kept.txt").write_text("\n".join(kept) + "\n")
removed = q.pass_both & ~q.kept
calls = pd.DataFrame({"barcode": q.barcode, "class": np.where(removed, "doublet", "singlet"),
                      "score": q.atac_scrublet_probability.fillna(0.0).clip(0.0, 1.0)})
calls.to_csv(out / "doublet_calls.tsv", sep="\t", index=False, float_format="%.17g")
info = {"reference_run": str(run), "sample": sample, "seed": seed, "input_h5ad": str(target),
        "fragments": cfg["fragments"], "gtf": cfg["gtf"], "chrom_sizes": cfg["fasta"] + ".fai",
        "input_cells": len(input_cells), "cells_passing_qc": len(passing), "cells_kept": len(kept),
        "removed_by_the_doublet_step": int(removed.sum())}
(out / "inputs.json").write_text(json.dumps(info, indent=1) + "\n")
print(json.dumps(info))
