#!/usr/bin/env python
"""How SnapATAC2 behaves against itself, step by step, from finished runs of the Python reference chain:
one row per step and pair of runs (the repeat, another thread count, another BLAS kernel setting, another seed).
Each step is compared as the chain ran it, on that run's own upstream results; where the two runs' cells
or groups differ the row says so and compares on the shared cells.

usage: self_variation_runs.py RUNS_DIR OUT.tsv LABEL=RUN_A:RUN_B [LABEL=RUN_A:RUN_B ...]
"""
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.metrics import adjusted_rand_score

runs = Path(sys.argv[1])
out = Path(sys.argv[2])
pairs = [(a.split("=")[0], *a.split("=")[1].split(":")) for a in sys.argv[3:]]


def lines(p):
    return [l for l in p.read_text().split("\n") if l]


def embedding(run, sub):
    t = pd.read_csv(runs / run / "export" / f"{sub}_embedding.tsv", sep="\t", float_precision="round_trip", index_col=0)
    ev = np.loadtxt(runs / run / "export" / f"{sub}_eigenvalues.tsv")
    return t, ev


def compare_embedding(a, b, sub):
    (ta, ea), (tb, eb) = embedding(a, sub), embedding(b, sub)
    shared = [c for c in ta.index if c in set(tb.index)]
    same_cells = list(ta.index) == list(tb.index)
    k = min(ea.size, eb.size)
    x, y = ta.loc[shared].to_numpy()[:, :k], tb.loc[shared].to_numpy()[:, :k]
    s = np.sign((x * y).sum(0))
    s[s == 0] = 1
    r = [abs(float(np.corrcoef(x[:, c], y[:, c])[0, 1])) for c in range(k)]
    d = {"components": f"{ea.size} / {eb.size}", "same cells": same_cells,
         "eigenvalue max rel diff": f"{np.max(np.abs(ea[:k] - eb[:k]) / np.abs(ea[:k])):.3g}",
         "lowest |r| of same-numbered components": f"{min(r):.6g}", "components with the other sign": int((s < 0).sum())}
    if same_cells:
        d["bit-identical"] = bool(ta.shape == tb.shape and np.array_equal(ta.to_numpy(), tb.to_numpy()))
        d["largest difference, signs aligned"] = f"{np.abs(x - s * y).max():.3g}"
    return d


def neighbour_lists(run, sub):
    return pd.read_csv(runs / run / "export" / f"{sub}_nn_lists_ordered.tsv", sep="\t", float_precision="round_trip", header=None).to_numpy()


def compare_lists(a, b, sub, cells_a, cells_b):
    if cells_a != cells_b:
        return {"same cells": False}
    la, lb = neighbour_lists(a, sub), neighbour_lists(b, sub)
    same = sum(set(x) == set(y) for x, y in zip(la.tolist(), lb.tolist()))
    return {"same cells": True, "cells with the same 50 neighbours": f"{same} of {len(la)}"}


def clusters(run, rel):
    return pd.read_csv(runs / run / "export" / rel, sep="\t", float_precision="round_trip", dtype=str).set_index("barcode")["cluster"]


def matrix(run, rel):
    with h5py.File(runs / run / "export" / rel, "r") as f:
        m = sp.csr_matrix((f["data"][:], f["indices"][:], f["indptr"][:]), shape=tuple(int(x) for x in f.attrs["shape"]))
        return m, [x.decode() for x in f["cells"][:]], [x.decode() for x in f["features"][:]]


rows = []
for label, a, b in pairs:
    def add(step, d):
        rows.append({"comparison": label, "runs": f"{a} vs {b}", "step": step,
                     "result": "; ".join(f"{k}: {v}" for k, v in d.items())})

    qa = pd.read_csv(runs / a / "export" / "01_doublets_qc" / "cells_pre_qc.tsv", sep="\t", float_precision="round_trip").set_index("barcode")
    qb = pd.read_csv(runs / b / "export" / "01_doublets_qc" / "cells_pre_qc.tsv", sep="\t", float_precision="round_trip").set_index("barcode")
    d = {"imported cells": f"{int(qa['atac_in_import'].sum())} / {int(qb['atac_in_import'].sum())}"}
    for c in ("atac_n_fragment", "atac_frac_dup", "atac_frac_mito", "atac_tsse"):
        x, y = qa[c].to_numpy(dtype=float), qb[c].to_numpy(dtype=float)
        both = ~np.isnan(x) & ~np.isnan(y)
        d[c.replace("atac_", "") + " cells differing"] = int((x[both] != y[both]).sum())
    add("import_fragments, tsse", d)
    add("filter_cells", {"cells kept": f"{int(qa['pass_atac_filter_cells'].sum())} / {int(qb['pass_atac_filter_cells'].sum())}",
                         "decisions differing": int((qa["pass_atac_filter_cells"] != qb["pass_atac_filter_cells"]).sum())})
    sa_, sb_ = (np.load(runs / r / "export" / "04_atac" / "selected_tile_indices.npy") for r in (a, b))
    add("select_features", {"selected": f"{sa_.size} / {sb_.size}", "identical": bool(np.array_equal(sa_, sb_))})
    ka, kb = lines(runs / a / "export" / "01_doublets_qc" / "cells_kept.txt"), lines(runs / b / "export" / "01_doublets_qc" / "cells_kept.txt")
    add("scrublet, filter_doublets (not this task's)", {"cells kept": f"{len(ka)} / {len(kb)}", "in both": len(set(ka) & set(kb)),
                                                        "identical": ka == kb})
    add("spectral", compare_embedding(a, b, "04_atac/spectral"))
    add("knn", compare_lists(a, b, "04_atac/atac", ka, kb))
    ca, cb = clusters(a, "04_atac/atac_clusters.tsv"), clusters(b, "04_atac/atac_clusters.tsv")
    sh = [c for c in ca.index if c in set(cb.index)]
    same_clusters = ka == kb and bool((ca == cb).all())
    add("leiden on the ATAC graph (not this task's)", {"clusters": f"{ca.nunique()} / {cb.nunique()}",
                                                      "ARI on shared cells": f"{adjusted_rand_score(ca.loc[sh], cb.loc[sh]):.4f}",
                                                      "identical": same_clusters})
    has_peaks = all((runs / r / "export" / "03_peaks" / "peaks.bed.tsv").exists() for r in (a, b))
    has_genes = all((runs / r / "export" / "06_gene_activity" / "gene_matrix.h5").exists() for r in (a, b))
    if not has_peaks:
        pass   # the run stopped before the peak calls
    elif same_clusters:
        n_rows, n_same = 0, 0
        worst = 0.0
        for f in sorted((runs / a / "export" / "03_peaks" / "macs3").glob("group_*.tsv")):
            ta = pd.read_csv(f, sep="\t", float_precision="round_trip")
            tb = pd.read_csv(runs / b / "export" / "03_peaks" / "macs3" / f.name, sep="\t", float_precision="round_trip")
            n_rows += len(ta)
            key = ["chrom", "start", "end", "peak"]
            if len(ta) == len(tb) and (ta[key].to_numpy() == tb[key].to_numpy()).all():
                n_same += len(ta)
                worst = max(worst, float(np.abs(ta["p_value"] - tb["p_value"]).max()))
            else:
                n_same += len(ta.merge(tb, on=key))
        add("macs3 per group", {"calls": n_rows, "identical interval and summit": n_same, "largest difference of -log10 P": f"{worst:.3g}"})
    else:
        add("macs3 per group", {"groups differ": True})
    if has_peaks:
        pa, pb = (lines(runs / r / "export" / "03_peaks" / "peaks.bed.tsv")[1:] for r in (a, b))
        add("merge_peaks", {"peaks": f"{len(pa)} / {len(pb)}", "in both": len(set(pa) & set(pb)), "identical in order": pa == pb})
        ma, mb = (json.loads((runs / r / "export" / "03_peaks" / "peak_matrix_summary.json").read_text()) for r in (a, b))
        add("make_peak_matrix", {"total": f"{ma['total']:.0f} / {mb['total']:.0f}", "identical": ma["sha256_csr"] == mb["sha256_csr"]})
    if has_genes:
        ga, cells_a, genes_a = matrix(a, "06_gene_activity/gene_matrix.h5")
        gb, cells_b, genes_b = matrix(b, "06_gene_activity/gene_matrix.h5")
        ia, ib = {c: i for i, c in enumerate(cells_a)}, {c: i for i, c in enumerate(cells_b)}
        sh = [c for c in cells_a if c in ib]
        diff = (ga[[ia[c] for c in sh]].astype(np.float64) - gb[[ib[c] for c in sh]].astype(np.float64)).tocsr()
        diff.eliminate_zeros()
        add("make_gene_matrix", {"shared cells": len(sh), "entries differing on them": int(diff.nnz), "gene names identical": genes_a == genes_b})
    add("multi_spectral", compare_embedding(a, b, "05_joint/joint"))
    add("knn on the joint embedding", compare_lists(a, b, "05_joint/joint", ka, kb))
    ja, jb = clusters(a, "05_joint/joint_clusters.tsv"), clusters(b, "05_joint/joint_clusters.tsv")
    sh = [c for c in ja.index if c in set(jb.index)]
    add("leiden on the joint graph (not this task's)", {"clusters": f"{ja.nunique()} / {jb.nunique()}",
                                                       "ARI on shared cells": f"{adjusted_rand_score(ja.loc[sh], jb.loc[sh]):.4f}"})

df = pd.DataFrame(rows)
out.parent.mkdir(parents=True, exist_ok=True)
df.to_csv(out, sep="\t", index=False)
pd.set_option("display.width", 250, "display.max_colwidth", 200, "display.max_rows", 500)
print(df.to_string(index=False))
