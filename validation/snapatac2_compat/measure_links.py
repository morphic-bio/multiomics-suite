#!/usr/bin/env python
"""What SnapATAC2's network functions give for peak-to-gene links at their defaults, on one run of the Python
reference chain (its peak matrix and its RNA counts of the kept cells). A measurement: no library code follows
from it.

The calls a user would make (snapatac2.tl, version 2.8.0):
  network = init_network_from_annotation(peak_mat.var_names, GTF)   upstream=250000, downstream=250000,
                                                                    id_type="gene_name", coding_gene_only=True
  add_cor_scores(network, gene_mat=rna, peak_mat=peak_mat)          Spearman correlation per region -> gene edge
  add_regr_scores(network, peak_mat=peak_mat, gene_mat=rna)         method="elastic_net", alpha=1.0, l1_ratio=0.5
(method="gb_tree" needs xgboost.) The package's tutorial value for the annotation is its own hg38 object, which
downloads a GENCODE file; the run's annotation file is passed here instead.

usage: measure_links.py RUN_DIR OUT_DIR [signac=TESTED_PAIRS.tsv] [signac_links=LINKS.tsv] [suite=PEAK_GENE_LINKS.tsv]
Output: links_summary.json, snapatac2_edges.tsv.gz (region, gene, distance, cor_score on counts, cor_score on
log-normalized values, regr_score)
"""
import json
import sys
import time
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import snapatac2 as snap

run, out = Path(sys.argv[1]), Path(sys.argv[2])
extra = dict(a.split("=", 1) for a in sys.argv[3:])
out.mkdir(parents=True, exist_ok=True)
cfg = json.loads((run / "config.json").read_text())
ex = run / "export"
rec = {"run": str(run.name), "snapatac2": snap.__version__, "seconds": {}}

with h5py.File(ex / "03_peaks/peak_matrix.h5", "r") as f:
    x = sp.csr_matrix((f["data"][:], f["indices"][:], f["indptr"][:]), shape=tuple(f.attrs["shape"]))
    cells = [c.decode() for c in f["cells"][:]]
    peaks = [c.decode() for c in f["features"][:]]
rna = ad.read_h5ad(run / "reference" / "rna_counts_kept.h5ad")
assert list(rna.obs_names) == cells
ids = np.asarray(rna.var_names)
sym = np.asarray(rna.var["gene_symbols"].astype(str)) if "gene_symbols" in rna.var else ids
id_to_symbol = dict(zip(ids, sym))
first = ~pd.Series(sym).duplicated().to_numpy()
rec["rna"] = {"genes": int(rna.n_vars), "gene_names_used_once": int(first.sum()), "dtype": str(rna.X.dtype)}
gene_counts = ad.AnnData(X=sp.csr_matrix(rna.X)[:, first].copy(), obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=sym[first]))
peak_mat = ad.AnnData(X=x, obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=peaks))
rec["peak_matrix"] = {"cells": len(cells), "peaks": len(peaks), "dtype": str(x.dtype)}


def edges_of(network):
    rows = []
    for fr, to, data in network.edge_index_map().values():
        rows.append((network[fr].id, network[to].id, data.distance, data.cor_score, data.regr_score))
    return pd.DataFrame(rows, columns=["region", "gene", "distance", "cor_score", "regr_score"])


def build():
    return snap.tl.init_network_from_annotation(peaks, cfg["gtf"])


t0 = time.time()
net = build()
rec["seconds"]["init_network_from_annotation"] = round(time.time() - t0, 1)
kinds = pd.Series([net[i].type for i in net.node_indices()]).value_counts().to_dict()
e0 = edges_of(net)
rec["network"] = {"nodes": {k: int(v) for k, v in kinds.items()}, "edges": int(net.num_edges()),
                  "regions_of_the_peak_matrix_without_a_gene": int(len(peaks) - kinds.get("region", 0)),
                  "genes_per_region_median_max": [float(e0.groupby("region").size().median()), int(e0.groupby("region").size().max())],
                  "regions_per_gene_median_max": [float(e0.groupby("gene").size().median()), int(e0.groupby("gene").size().max())],
                  "distance_min_median_max": [int(e0.distance.min()), float(e0.distance.median()), int(e0.distance.max())]}
names_upper = {s.upper() for s in gene_counts.var_names}
rec["network"]["genes_with_expression_values"] = int(sum(g in names_upper for g in e0.gene.unique()))
rec["network"]["genes_without_expression_values"] = int(sum(g not in names_upper for g in e0.gene.unique()))

# ---- add_cor_scores: as the matrices are, then with floating-point matrices if the call refuses them ----------
attempts = {}
t0 = time.time()
try:
    snap.tl.add_cor_scores(net, gene_mat=gene_counts, peak_mat=peak_mat)
    attempts["matrices_as_stored"] = "ran"
except BaseException as e:  # noqa: BLE001  (a Rust panic arrives as BaseException)
    attempts["matrices_as_stored"] = f"{type(e).__name__}: {str(e)[:300]}"
    net = build()
    peak_mat = ad.AnnData(X=x.astype(np.float64), obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=peaks))
    gene_counts = ad.AnnData(X=gene_counts.X.astype(np.float64), obs=pd.DataFrame(index=cells), var=gene_counts.var.copy())
    t0 = time.time()
    snap.tl.add_cor_scores(net, gene_mat=gene_counts, peak_mat=peak_mat)
    attempts["matrices_as_float64"] = "ran"
rec["add_cor_scores_attempts"] = attempts
rec["seconds"]["add_cor_scores"] = round(time.time() - t0, 1)
e = edges_of(net)
c = pd.to_numeric(e.cor_score, errors="coerce")
rec["cor_score_counts"] = {"edges_with_a_score": int(c.notna().sum()), "edges_without": int(e.cor_score.isna().sum()),
                           "nan_scores": int(np.isnan(c.to_numpy(dtype=float)).sum() - e.cor_score.isna().sum()),
                           "quantiles": {q: float(c.quantile(float(q))) for q in ("0.001", "0.01", "0.25", "0.5", "0.75", "0.99", "0.999")},
                           "above_0.05": int((c > 0.05).sum()), "below_-0.05": int((c < -0.05).sum()),
                           "above_0.1": int((c > 0.1).sum()), "below_-0.1": int((c < -0.1).sum())}

# a second network in the same process: the same scores?
net2 = build()
snap.tl.add_cor_scores(net2, gene_mat=gene_counts, peak_mat=peak_mat)
e2 = edges_of(net2)
m = e.merge(e2, on=["region", "gene"], suffixes=("", "_2"))
a_, b_ = pd.to_numeric(m.cor_score, errors="coerce").to_numpy(float), pd.to_numeric(m.cor_score_2, errors="coerce").to_numpy(float)
rec["repeat_in_the_same_process"] = {"edges": [len(e), len(e2)], "the_same_edges": len(m) == len(e) == len(e2),
                                     "scores_bit_identical": int(((a_ == b_) | (np.isnan(a_) & np.isnan(b_))).sum()),
                                     "edge_order_the_same": bool(list(zip(e.region, e.gene)) == list(zip(e2.region, e2.gene)))}

# the same on log-normalized expression (scanpy normalize_total and log1p): ranks change with the cell's depth
gene_norm = gene_counts.copy()
sc.pp.normalize_total(gene_norm)
sc.pp.log1p(gene_norm)
net3 = build()
snap.tl.add_cor_scores(net3, gene_mat=gene_norm, peak_mat=peak_mat)
e3 = edges_of(net3).rename(columns={"cor_score": "cor_score_lognorm"})
e = e.merge(e3[["region", "gene", "cor_score_lognorm"]], on=["region", "gene"])
ok = e.cor_score.notna() & e.cor_score_lognorm.notna()
ca, cb = pd.to_numeric(e.cor_score[ok]).to_numpy(float), pd.to_numeric(e.cor_score_lognorm[ok]).to_numpy(float)
fin = np.isfinite(ca) & np.isfinite(cb)
rec["counts_against_lognormalized_expression"] = {"correlation_of_the_scores": float(np.corrcoef(ca[fin], cb[fin])[0, 1]),
                                                  "largest_difference": float(np.abs(ca[fin] - cb[fin]).max())}

# ---- add_regr_scores at its defaults --------------------------------------------------------------------------
t0 = time.time()
regr_attempts = {}
try:
    try:
        snap.tl.add_regr_scores(net, peak_mat=peak_mat, gene_mat=gene_counts)
        regr_attempts["sparse_matrices"] = "ran"
    except BaseException as err:  # noqa: BLE001
        regr_attempts["sparse_matrices"] = f"{type(err).__name__}: {str(err)[:300]}"
        # the same call with dense matrices (the peaks of the network only, to bound the memory)
        keep = np.isin(np.asarray(peaks), e.region.unique())
        dense_peaks = ad.AnnData(X=np.asarray(x[:, keep].todense(), dtype=np.float64), obs=pd.DataFrame(index=cells),
                                 var=pd.DataFrame(index=np.asarray(peaks)[keep]))
        dense_genes = ad.AnnData(X=np.asarray(gene_counts.X.todense(), dtype=np.float64), obs=pd.DataFrame(index=cells), var=gene_counts.var.copy())
        t0 = time.time()
        snap.tl.add_regr_scores(net, peak_mat=dense_peaks, gene_mat=dense_genes)
        regr_attempts["dense_matrices"] = "ran"
        del dense_peaks, dense_genes
    er = edges_of(net)
    r = pd.to_numeric(er.regr_score, errors="coerce")
    fit = [net[i].regr_fitness for i in net.node_indices() if net[i].type == "gene" and net[i].regr_fitness is not None]
    rec["regr_score_elastic_net"] = {"edges_with_a_score": int(r.notna().sum()), "nonzero": int((r != 0).sum() - r.isna().sum()),
                                     "positive": int((r > 0).sum()), "negative": int((r < 0).sum()),
                                     "genes_fitted": len(fit), "r2_median": float(np.median(fit)) if fit else None,
                                     "genes_with_r2_above_0.01": int(sum(v > 0.01 for v in fit))}
    e = e.merge(er[["region", "gene", "regr_score"]].rename(columns={"regr_score": "regr"}), on=["region", "gene"])
    e["regr_score"] = e["regr"]
    e = e.drop(columns=["regr"])
except BaseException as err:  # noqa: BLE001
    rec["regr_score_elastic_net"] = {"error": f"{type(err).__name__}: {str(err)[:300]}"}
rec["add_regr_scores_attempts"] = regr_attempts
rec["seconds"]["add_regr_scores"] = round(time.time() - t0, 1)
try:
    import xgboost  # noqa: F401
    rec["gb_tree"] = "xgboost is installed"
except ImportError:
    rec["gb_tree"] = "method='gb_tree' cannot run in this environment: xgboost is not installed"
e.to_csv(out / "snapatac2_edges.tsv.gz", sep="\t", index=False, float_format="%.9g")


# ---- beside Signac's default call and the suite's link stage (other cells and other peaks: pairs are matched by
#      gene name and overlapping interval) ------------------------------------------------------------------------
def intervals(names, sep_a, sep_b):
    p = pd.Series(names).str.extract(rf"^(.+){sep_a}(\d+){sep_b}(\d+)$")
    return p[0].to_numpy(), p[1].astype(np.int64).to_numpy(), p[2].astype(np.int64).to_numpy()


def match(other, score_col, label):
    """other: DataFrame with chrom, start, end, gene (upper-case name) and a score; the SnapATAC2 edges that share
    the gene and overlap the peak."""
    chrom, start, end = intervals(e.region, ":", "-")
    mine = pd.DataFrame({"chrom": chrom, "start": start, "end": end, "gene": e.gene, "cor": pd.to_numeric(e.cor_score, errors="coerce")})
    j = other.merge(mine, on=["chrom", "gene"], suffixes=("_o", "_s"))
    j = j[(j.start_o < j.end_s) & (j.start_s < j.end_o)]
    j = j.dropna(subset=["cor", score_col])
    best = j.sort_values("cor", key=np.abs, ascending=False).drop_duplicates(["chrom", "start_o", "end_o", "gene"])
    r = {"pairs": int(len(other)), "pairs_with_a_snapatac2_edge_of_the_same_gene_and_an_overlapping_peak": int(len(best))}
    if len(best) > 10:
        r["pearson_correlation_of_the_two_scores"] = float(np.corrcoef(best[score_col], best["cor"])[0, 1])
        r["spearman_correlation_of_the_two_scores"] = float(pd.Series(best[score_col]).corr(best["cor"], method="spearman"))
        r["the_same_sign"] = float((np.sign(best[score_col]) == np.sign(best["cor"])).mean())
    rec[label] = r
    return best


if "signac" in extra:
    t = pd.read_csv(extra["signac"], sep="\t")
    chrom, start, end = intervals(t.peak, "-", "-")
    o = pd.DataFrame({"chrom": chrom, "start": start, "end": end, "gene": [str(id_to_symbol.get(g, g)).upper() for g in t.gene],
                      "score": t.score, "pvalue": t.pvalue})
    rec["signac_tested_pairs_file"] = {"rows": int(len(t)), "genes": int(t.gene.nunique()), "peaks": int(t.peak.nunique()),
                                       "links_at_p_below_0.05": int((t.pvalue < 0.05).sum())}
    best = match(o, "score", "signac_tested_pairs")
    sig = best[best.pvalue < 0.05]
    rec["signac_links_at_the_default_cutoff"] = {
        "matched": int(len(sig)), "the_same_sign": float((np.sign(sig.score) == np.sign(sig.cor)).mean()) if len(sig) else None,
        "snapatac2_score_median_absolute": float(sig.cor.abs().median()) if len(sig) else None,
        "with_snapatac2_score_above_0.05_in_absolute_value": int((sig.cor.abs() > 0.05).sum())}
if "suite" in extra:
    t = pd.read_csv(extra["suite"], sep="\t")
    chrom, start, end = intervals(t.peak, ":", "-")
    o = pd.DataFrame({"chrom": chrom, "start": start, "end": end, "gene": t.gene.astype(str).str.upper(), "score": t.correlation,
                      "pvalue": t.pval, "padj": t.padj if "padj" in t else np.nan})
    rec["suite_link_table"] = {"rows": int(len(t)), "genes": int(t.gene.nunique()), "peaks": int(t.peak.nunique()),
                               "pairs_at_p_below_0.05": int((t.pval < 0.05).sum()),
                               "pairs_at_adjusted_p_below_0.05": int((t.padj < 0.05).sum()) if "padj" in t else None}
    match(o, "score", "suite_pairs")
(out / "links_summary.json").write_text(json.dumps(rec, indent=1) + "\n")
print(json.dumps(rec, indent=1))
