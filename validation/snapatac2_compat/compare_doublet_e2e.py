#!/usr/bin/env python
"""End to end from the fragment file: the cells the library's doublet step keeps (its own import, QC, tile matrix,
feature selection, simulated pairs, embedding, neighbours, scores and mixture) against the cells the Python
reference chain kept for the same seed.

usage: compare_doublet_e2e.py CHAIN_PROBE_DIR SCRUBLET_PROBE_DIR RUN_DIR OUT.json
  CHAIN_PROBE_DIR: msa_snapatac2_compat_probe mode=chain steps=qc,tiles write_matrix=yes (cells_common.txt)
  SCRUBLET_PROBE_DIR: msa_snapatac2_steps_probe mode=scrublet on that directory's tile matrix
  RUN_DIR: the run of the reference chain for the seed
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

chain_probe, scr, run, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])


def lines(p):
    return [l for l in Path(p).read_text().split("\n") if l]


common_lib = lines(chain_probe / "cells_common.txt")
ex = run / "export" / "01_doublets_qc"
common_chain = lines(ex / "cells_passing_qc.txt")
kept_chain = lines(ex / "cells_kept.txt")
keep = np.fromfile(scr / "kept.u8", dtype=np.uint8).astype(bool)
prob = np.fromfile(scr / "probability.f64")
score = np.fromfile(scr / "score_obs.f64")
kept_lib = [c for c, k in zip(common_lib, keep) if k]
q = pd.read_csv(ex / "cells_pre_qc.tsv", sep="\t", float_precision="round_trip", index_col=0)
res = {"run": str(run), "cells_before_the_doublet_step": [len(common_lib), len(common_chain)],
       "the_same_cells_in_the_same_order": common_lib == common_chain,
       "kept": [len(kept_lib), len(kept_chain)], "kept_in_both": len(set(kept_lib) & set(kept_chain)),
       "kept_identical_in_order": kept_lib == kept_chain}
if common_lib == common_chain:
    p_chain = q.loc[common_chain, "atac_scrublet_probability"].to_numpy()
    s_chain = q.loc[common_chain, "atac_scrublet_score"].to_numpy()
    sim_chain = np.loadtxt(ex / "atac_scrublet_simulated_scores.tsv")
    sim = np.fromfile(scr / "score_sim.f64")
    res["cell_scores_that_differ"] = int((s_chain != score).sum())
    res["simulated_scores_that_differ"] = int((sim_chain != sim).sum())
    res["probabilities_bit_identical"] = int((p_chain == prob).sum())
    res["largest_probability_difference"] = float(np.abs(p_chain - prob).max())
    res["calls_that_differ"] = int(((p_chain > 0.5) != (prob > 0.5)).sum())
out.write_text(json.dumps(res, indent=1) + "\n")
print(json.dumps(res))
