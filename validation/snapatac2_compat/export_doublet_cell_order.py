#!/usr/bin/env python
"""SnapATAC2's doublet step on the cells of one run of the Python reference chain in the order of its fragment
import (byte order of the barcodes) instead of the chain's order (the RNA count matrix's), for the check of
run --doublet-cell-order barcodes. The steps before it as the chain runs them: import_fragments (the input cells as
whitelist), metrics.tsse, filter_cells, the cells that pass scanpy's filter_cells(min_genes = 100) as well, the tile
matrix and select_features; then pp.scrublet(features = the selected tiles, random_state = seed).

Writes OUT/doublets_barcode_order.tsv (barcode, doublet_score, doublet_probability; 17 digits) and OUT/summary.json.
usage: export_doublet_cell_order.py CHAIN_RUN_DIR CONFIG_JSON OUT
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import snapatac2 as snap

run, cfg_path, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
out.mkdir(parents=True, exist_ok=True)
cfg = json.loads(cfg_path.read_text())
seed = int(cfg["seed"])
ex = run / "export/01_doublets_qc"
input_cells = (run / "reference/input_cells.txt").read_text().split()
passing = (ex / "cells_passing_qc.txt").read_text().split()       # both filters, the chain's order
q = pd.read_csv(ex / "cells_pre_qc.tsv", sep="\t").set_index("barcode")
atac = snap.pp.import_fragments(cfg["fragments"], chrom_sizes=dict(snap.genome.hg38.chrom_sizes), sorted_by_barcode=False,
                                whitelist=input_cells)
snap.metrics.tsse(atac, cfg["gtf"])
snap.pp.filter_cells(atac)
keep = set(passing)
order = [c for c in atac.obs_names if c in keep]                    # the import's order: byte order of the barcodes
assert sorted(order) == order and set(order) == keep
atac = atac[order].copy()
snap.pp.add_tile_matrix(atac)
snap.pp.select_features(atac)
selected = np.asarray(atac.var["selected"]).astype(bool)
snap.pp.scrublet(atac, features=selected, random_state=seed)
p = np.asarray(atac.obs["doublet_probability"])
pd.DataFrame({"barcode": order, "doublet_score": np.asarray(atac.obs["doublet_score"]), "doublet_probability": p}).to_csv(
    out / "doublets_barcode_order.tsv", sep="\t", index=False, float_format="%.17g")
chain_calls = set(q.index[q["pass_both"] & ~q["kept"]])
calls = set(np.asarray(order)[p > 0.5])
summary = {"seed": seed, "cells": len(order), "calls_barcode_order": len(calls), "calls_chain_order": len(chain_calls),
           "in_both": len(calls & chain_calls), "snapatac2": snap.__version__}
(out / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
print(json.dumps(summary))
