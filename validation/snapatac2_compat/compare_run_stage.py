"""One run stage on the Python path against one run of the Python reference chain, stage by stage, same seed.

usage: compare_run_stage.py REFERENCE_RUN SUITE_RUN OUT.json
With SnapATAC2's doublet step in the run (--doublets snapatac2) also the scores, probabilities and calls of the step
cell by cell (tables/doublets_snapatac2.tsv, 17 digits, against the chain's cells_pre_qc.tsv and simulated scores);
with --atac-markers rpkm-zscore the marker regions of both groupings; the marker table of the gene matrix; a gene
matrix after --gene-activity-min-cells on the genes it keeps.
Every number of the reference is read from its export at the precision it was written with (17 significant digits
for double-precision values, 9 for single precision and for the neighbour distances and MACS3's values); the suite's
from its full-precision tables (tables/atac_qc_snapatac2.tsv, tables/*_spectral.tsv, tables/*_neighbors.tsv,
peaks/calls, peaks/merged_peaks_groups.tsv) and from analysis.h5mu (counts, labels, single-precision values).
For each stage: identical, or the first quantity that differs and its size.
"""
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

ref = Path(sys.argv[1])
run = Path(sys.argv[2])
ex = ref / "export"
res = {"reference": str(ref), "suite_run": str(run)}
rows = []


def add(stage, verdict, detail):
    rows.append((stage, verdict, detail))
    res[stage] = {"verdict": verdict, "detail": detail}


def read_table(path, **kw):
    return pd.read_csv(path, float_precision="round_trip", **kw)


def ari(a, b):
    a = pd.factorize(np.asarray(a))[0]
    b = pd.factorize(np.asarray(b))[0]
    t = pd.crosstab(a, b).to_numpy().astype(np.float64)
    c2 = lambda x: x * (x - 1) / 2.0  # noqa: E731
    s = c2(t).sum()
    sa, sb = c2(t.sum(1)).sum(), c2(t.sum(0)).sum()
    n = c2(t.sum())
    e = sa * sb / n
    return float((s - e) / (0.5 * (sa + sb) - e)) if 0.5 * (sa + sb) != e else 1.0


def read_h5_csr(group):
    shape = tuple(group.attrs["shape"])
    return sp.csr_matrix((group["data"][:], group["indices"][:], group["indptr"][:]), shape=shape)


def index_of(group):
    return list(group[group.attrs.get("_index", "_index")].asstr()[:])


record = json.loads((run / "run_record.json").read_text())
results = record["results"]
cells_tsv = read_table(run / "tables/cells.tsv", sep="\t", dtype=str, keep_default_na=False)
suite_cells = list(cells_tsv.barcode)
kept = (ex / "01_doublets_qc/cells_kept.txt").read_text().split()
res["cells"] = {"reference_kept": len(kept), "suite_final": len(suite_cells), "same_cells_same_order": suite_cells == kept}
same_cells = suite_cells == kept

# ---- QC metrics per cell --------------------------------------------------------------------------------------------
q = read_table(ex / "01_doublets_qc/cells_pre_qc.tsv", sep="\t").set_index("barcode")
s = read_table(run / "tables/atac_qc_snapatac2.tsv", sep="\t").set_index("barcode")
common = [c for c in s.index if c in q.index]
qs, ss = q.loc[common], s.loc[common]
imp_ref = qs.atac_in_import.to_numpy(bool)
imp_suite = (ss.imported.astype(str) == "True").to_numpy()
detail = {"cells_compared": len(common), "imported_reference": int(imp_ref.sum()), "imported_suite": int(imp_suite.sum()),
          "imported_flag_differs": int((imp_ref != imp_suite).sum())}
both = imp_ref & imp_suite
worst = 0
for col_ref, col_suite in (("atac_n_fragment", "n_fragment"), ("atac_frac_dup", "frac_dup"), ("atac_frac_mito", "frac_mito"),
                           ("atac_tsse", "tsse")):
    a = qs[col_ref].to_numpy(float)[both]
    b = ss[col_suite].to_numpy(float)[both]
    d = int((a != b).sum())
    detail[col_suite + "_cells_differing"] = d
    detail[col_suite + "_largest_difference"] = float(np.abs(a - b).max()) if len(a) else 0.0
    worst += d
add("qc_metrics_per_cell", "identical" if worst == 0 and detail["imported_flag_differs"] == 0 else "differs", detail)
# the cell table's own columns (what the filter reads), from the table before the filter (8 significant digits)
before = read_table(run / "tables/cells_before_qc.tsv", sep="\t").set_index("barcode").loc[common]
d = {}
for col_ref, col_suite in (("atac_n_fragment", "atac_n_fragment"), ("atac_frac_dup", "atac_frac_dup"),
                           ("atac_frac_mito", "atac_frac_mito"), ("atac_tsse", "atac_tsse")):
    a = qs[col_ref].to_numpy(float)[both]
    b = before[col_suite].to_numpy(float)[both]
    rel = np.abs(a - b) / np.maximum(np.abs(a), 1e-300)
    d[col_suite + "_largest_relative_difference_at_8_digits"] = float(np.nanmax(rel)) if len(a) else 0.0
ok = all(v < 5e-8 for v in d.values())
add("qc_columns_of_the_cell_table", "equal to the 8 digits of the table" if ok else "differs", d)
lib = {r.split("\t")[0]: float(r.split("\t")[1]) for r in (run / "tables/atac_qc_snapatac2_library.tsv").read_text().split("\n") if r}
ref_rec = json.loads((ref / "reference/record.json").read_text())
prof_ref = np.loadtxt(ex / "01_doublets_qc/tss_profile.tsv")
prof = read_table(run / "tables/tss_profile_snapatac2.tsv", sep="\t").insertions.to_numpy(float)
size_ref = np.loadtxt(ex / "01_doublets_qc/fragment_size_distribution.tsv")
size = read_table(run / "tables/fragment_size_distribution_snapatac2.tsv", sep="\t").fragments.to_numpy(float)
detail = {"library_tsse": [ref_rec.get("library_tsse"), lib["library_tsse"]],
          "frac_overlap_TSS": [ref_rec.get("frac_overlap_TSS"), lib["frac_overlap_TSS"]],
          "tss_profile_positions_differing": int((prof_ref != prof).sum()) if len(prof_ref) == len(prof) else -1,
          "fragment_size_bins_differing": int((size_ref != size).sum()) if len(size_ref) == len(size) else -1}
ok = (detail["library_tsse"][0] == detail["library_tsse"][1] and detail["frac_overlap_TSS"][0] == detail["frac_overlap_TSS"][1]
      and detail["tss_profile_positions_differing"] == 0 and detail["fragment_size_bins_differing"] == 0)
add("qc_library_level", "identical" if ok else "differs (these are over the imported cells of the run: equal only from the input cells)", detail)

# ---- cell filter (meaningful from the input cells) ------------------------------------------------------------------
passing_ref = set((ex / "01_doublets_qc/cells_passing_qc.txt").read_text().split())
bq = read_table(run / "tables/cells_before_qc.tsv", sep="\t", dtype=str, keep_default_na=False)
passing_suite = set(bq.barcode[bq.pass_qc == "True"])
detail = {"cells_before_the_filter": len(bq), "passing_reference": len(passing_ref), "passing_suite": len(passing_suite),
          "in_both": len(passing_ref & passing_suite), "only_reference": len(passing_ref - passing_suite),
          "only_suite": len(passing_suite - passing_ref)}
add("cells_passing_the_filters", "identical" if passing_ref == passing_suite else "differs", detail)

# ---- the doublet step (SnapATAC2's own, when the run made it: --doublets snapatac2) ---------------------------------
dt = run / "tables/doublets_snapatac2.tsv"
if dt.exists():
    d = read_table(dt, sep="\t", dtype={"predicted_doublet": str}).set_index("barcode")
    order_ref = (ex / "01_doublets_qc/cells_passing_qc.txt").read_text().split()
    detail = {"cells_reference": len(order_ref), "cells_suite": int(len(d)), "same_cells_in_the_same_order": list(d.index) == order_ref,
              "positions_are_the_order_of_the_table": bool((d.position.to_numpy() == np.arange(len(d))).all())}
    if detail["same_cells_in_the_same_order"]:
        pr = q.loc[order_ref, "atac_scrublet_probability"].to_numpy(float)
        sr = q.loc[order_ref, "atac_scrublet_score"].to_numpy(float)
        cr = pr > 0.5
        ps, ss = d.doublet_probability.to_numpy(float), d.doublet_score.to_numpy(float)
        cs = (d.predicted_doublet == "True").to_numpy()
        sim_ref = np.loadtxt(ex / "01_doublets_qc/atac_scrublet_simulated_scores.tsv")
        sim = read_table(run / "tables/doublets_snapatac2_simulated.tsv", sep="\t")
        sim_s = sim.doublet_score.to_numpy(float)
        detail.update({
            "simulated_reference": int(len(sim_ref)), "simulated_suite": int(len(sim_s)),
            "simulated_scores_differing": int((sim_ref != sim_s).sum()) if len(sim_ref) == len(sim_s) else -1,
            "cell_scores_differing": int((sr != ss).sum()),
            "probabilities_bit_identical": int((pr == ps).sum()),
            "largest_difference_of_a_probability": float(np.abs(pr - ps).max()),
            "closest_probability_to_the_threshold_reference": float(np.abs(pr - 0.5).min()),
            "calls_reference": int(cr.sum()), "calls_suite": int(cs.sum()), "calls_differing": int((cr != cs).sum()),
            "pairs_of_a_cell_with_itself": int((sim.position_1 == sim.position_2).sum()),
            "rows_with_a_tie_at_the_last_place": results["doublets"].get("rows_with_a_tie_at_the_last_place"),
            "kept_reference": len(kept), "kept_suite": len(suite_cells), "same_cells_kept": suite_cells == kept})
        if detail["calls_differing"] == 0 and detail["same_cells_kept"]:
            exact = detail["simulated_scores_differing"] == 0 and detail["cell_scores_differing"] == 0
            verdict = ("same calls and kept cells; every score identical; probabilities to "
                       f"{detail['largest_difference_of_a_probability']:.1e}" if exact else
                       f"same calls and kept cells; {detail['cell_scores_differing']} cell and {detail['simulated_scores_differing']} "
                       f"simulated scores differ; probabilities to {detail['largest_difference_of_a_probability']:.1e}")
        else:
            verdict = "differs"
    else:
        verdict = "differs"
    add("doublet_step", verdict, detail)

# ---- selected tiles -------------------------------------------------------------------------------------------------
sel_ref = np.load(ex / "04_atac/selected_tile_indices.npy")
sel = read_table(run / "tables/atac_tile_features.tsv", sep="\t")["index"].to_numpy(np.int64)
detail = {"reference": int(len(sel_ref)), "suite": int(len(sel)), "in_both": int(len(np.intersect1d(sel_ref, sel))),
          "tiles_of_the_matrix_suite": results["tile_matrix"]["n_tiles"], "tiles_reference": ref_rec["counts"].get("tiles")}
add("selected_tiles", "identical" if np.array_equal(sel_ref, sel) and detail["tiles_of_the_matrix_suite"] == detail["tiles_reference"] else "differs", detail)


# ---- embeddings -----------------------------------------------------------------------------------------------------
def embedding(stage, ref_emb, ref_eig, suite_emb, suite_eig):
    a = read_table(ref_emb, sep="\t").set_index("barcode")
    b = read_table(suite_emb, sep="\t").set_index("barcode")
    ea = np.loadtxt(ref_eig, ndmin=1)
    eb = np.loadtxt(suite_eig, ndmin=1)
    detail = {"components_reference": int(a.shape[1]), "components_suite": int(b.shape[1]), "cells": int(a.shape[0])}
    if list(a.index) != list(b.index) or a.shape != b.shape:
        add(stage, "differs", {**detail, "note": "other cells or another number of components"})
        return
    x, y = a.to_numpy(float), b.to_numpy(float)
    sign = np.sign((x * y).sum(0))
    sign[sign == 0] = 1
    detail["components_with_the_other_sign"] = int((sign < 0).sum())
    detail["largest_difference_signs_aligned"] = float(np.abs(x - y * sign).max())
    detail["eigenvalues_largest_relative_difference"] = float(np.abs(ea - eb).max() / np.abs(ea).max()) if len(ea) == len(eb) else None
    cor = [float(np.corrcoef(x[:, j], y[:, j] * sign[j])[0, 1]) for j in range(x.shape[1])]
    detail["lowest_correlation_of_a_component"] = min(cor)
    detail["bit_identical"] = bool(np.array_equal(x, y))
    add(stage, "identical" if detail["bit_identical"] else "equal to rounding (signs are this command's)" if detail["largest_difference_signs_aligned"] < 1e-11 else "differs", detail)


def neighbours(stage, ref_idx, ref_dist, suite_tsv):
    a = read_table(ref_idx, sep="\t", header=None).to_numpy(np.int64)
    da = read_table(ref_dist, sep="\t", header=None).to_numpy(float)
    b = read_table(suite_tsv, sep="\t")
    n, k = a.shape
    detail = {"cells": int(n), "neighbours_per_cell": int(k), "suite_entries": int(len(b))}
    if len(b) != n * k:
        add(stage, "differs", {**detail, "note": "another number of entries"})
        return
    bi = b.neighbor.to_numpy(np.int64).reshape(n, k)
    bd = b.distance.to_numpy(float).reshape(n, k)
    order = np.argsort(a, axis=1)
    a_sorted = np.take_along_axis(a, order, 1)
    da_sorted = np.take_along_axis(da, order, 1)
    same = (a_sorted == bi).all(1)
    detail["cells_with_the_same_neighbours"] = int(same.sum())
    rel = np.abs(da_sorted[same] - bd[same]) / np.maximum(np.abs(da_sorted[same]), 1e-300)
    detail["distances_largest_relative_difference_(reference_has_9_digits)"] = float(rel.max()) if same.any() else None
    add(stage, "identical lists" + (", distances equal to the 9 digits of the reference" if same.all() and rel.max() < 5e-9 else "") if same.all() else "differs", detail)


def clusters(stage, ref_tsv, column):
    a = read_table(ref_tsv, sep="\t", dtype=str).set_index("barcode")
    if column not in cells_tsv:
        add(stage, "missing", {"note": f"no column {column}"})
        return
    b = cells_tsv.set_index("barcode")[column]
    shared = [c for c in a.index if c in b.index]
    x, y = a.loc[shared, "cluster"].to_numpy(), b.loc[shared].to_numpy()
    detail = {"cells_reference": int(len(a)), "cells_suite": int(len(b)), "cells_compared": len(shared),
              "clusters_reference": int(a.cluster.nunique()), "clusters_suite": int(pd.Series(y).nunique()),
              "cells_with_the_same_label": int((x == y).sum()), "adjusted_rand_index": ari(x, y)}
    add(stage, "identical" if len(shared) == len(a) == len(b) and (x == y).all() else "differs", detail)


embedding("atac_spectral_embedding", ex / "04_atac/spectral_embedding.tsv", ex / "04_atac/spectral_eigenvalues.tsv",
          run / "tables/atac_spectral.tsv", run / "tables/atac_spectral_eigenvalues.tsv")
neighbours("atac_neighbours", ex / "04_atac/atac_nn_lists_ordered.tsv", ex / "04_atac/atac_nn_lists_ordered_dist.tsv",
           run / "tables/atac_neighbors.tsv")
clusters("atac_clusters", ex / "04_atac/atac_clusters.tsv", "atac_leiden")

# ---- peaks ----------------------------------------------------------------------------------------------------------
if (ex / "03_peaks/merged_peaks.tsv").exists() and (run / "peaks/calls").exists():
    tot = {"groups": 0, "calls_reference": 0, "calls_suite": 0, "same_interval_summit_score": 0, "only_reference": 0, "only_suite": 0,
           "largest_difference_fold": 0.0, "largest_difference_neglog10p": 0.0, "largest_difference_neglog10q": 0.0,
           "largest_difference_note": "relative, over the calls with the same interval, summit and score",
           "summit_one_base_later_in_the_suite": 0}
    per_group = {}
    for f in sorted((ex / "03_peaks/macs3").glob("group_*.tsv")):
        g = f.stem.split("_", 1)[1]
        sf = run / f"peaks/calls/atac_cluster_{g}.tsv"
        a = read_table(f, sep="\t")
        if not sf.exists():
            per_group[g] = {"note": "no such group in the suite run", "calls_reference": int(len(a))}
            tot["calls_reference"] += len(a)
            continue
        b = read_table(sf, sep="\t")
        key = ["chrom", "start", "end", "peak", "score"]
        m = a.merge(b, on=key, how="outer", suffixes=("_r", "_s"), indicator=True)
        both_ = m[m._merge == "both"]
        only_r, only_s = m[m._merge == "left_only"], m[m._merge == "right_only"]
        # a call whose summit is one base later in the suite, the interval the same
        later = only_r.merge(only_s.assign(peak=only_s.peak - 1), on=["chrom", "start", "end", "peak"], how="inner")
        d = {"calls_reference": int(len(a)), "calls_suite": int(len(b)), "same_interval_summit_score": int(len(both_)),
             "only_reference": int(len(only_r)), "only_suite": int(len(only_s)), "summit_one_base_later_in_the_suite": int(len(later))}
        for name, col in (("fold", "signal_value"), ("neglog10p", "p_value"), ("neglog10q", "q_value")):
            v = float((np.abs(both_[col + "_r"] - both_[col + "_s"]) / np.abs(both_[col + "_r"]).clip(lower=1e-300)).max()) if len(both_) else 0.0
            d["largest_relative_difference_" + name] = v
            tot["largest_difference_" + name] = max(tot["largest_difference_" + name], v)
        per_group[g] = d
        tot["groups"] += 1
        for k_ in ("calls_reference", "calls_suite", "same_interval_summit_score", "only_reference", "only_suite",
                   "summit_one_base_later_in_the_suite"):
            tot[k_] += d[k_]
    tot["per_group"] = per_group
    add("peak_calls_per_cluster", "identical" if tot["only_reference"] == 0 and tot["only_suite"] == 0 else "differs", tot)

    a = read_table(ex / "03_peaks/merged_peaks.tsv", sep="\t", dtype=str)
    b = read_table(run / "peaks/merged_peaks_groups.tsv", sep="\t", dtype=str)
    b.columns = [c.replace("atac_cluster_", "") for c in b.columns]
    n = min(len(a), len(b))
    same_row = (a.Peaks.to_numpy()[:n] == b.Peaks.to_numpy()[:n])
    shared = set(a.Peaks) & set(b.Peaks)
    detail = {"peaks_reference": int(len(a)), "peaks_suite": int(len(b)), "same_interval_at_the_same_row": int(same_row.sum()),
              "intervals_in_both": len(shared)}
    if len(a) == len(b):
        cols = [c for c in a.columns if c != "Peaks"]
        if set(cols) == set(c for c in b.columns if c != "Peaks"):
            eq = (a[cols].to_numpy()[same_row] == b[cols].to_numpy()[same_row])
            detail["group_entries_differing_on_those_rows"] = int((~eq).sum())
        # how far apart the rows that differ are
        diff = np.flatnonzero(~same_row)
        far = []
        for i in diff:
            ca, ra = a.Peaks[i].split(":")
            cb, rb = b.Peaks[i].split(":")
            far.append(abs(int(ra.split("-")[0]) - int(rb.split("-")[0])) if ca == cb else -1)
        detail["start_differences_of_the_other_rows"] = sorted(far)
    add("merged_peaks", "identical" if len(a) == len(b) and same_row.all() and detail.get("group_entries_differing_on_those_rows", 1) == 0 else "differs", detail)

    with h5py.File(ex / "03_peaks/peak_matrix.h5", "r") as f, h5py.File(run / "analysis.h5mu", "r") as m:
        pa = sp.csr_matrix((f["data"][:], f["indices"][:], f["indptr"][:]), shape=tuple(f.attrs["shape"]))
        cells_a = [c.decode() for c in f["cells"][:]]
        feats_a = [c.decode() for c in f["features"][:]]
        g = m["mod/atac"]
        pb = read_h5_csr(g["layers/counts"])
        cells_b = index_of(g["obs"])
        feats_b = index_of(g["var"])
    detail = {"shape_reference": list(pa.shape), "shape_suite": list(pb.shape), "same_cells": cells_a == cells_b,
              "same_columns_in_the_same_order": feats_a == feats_b}
    if cells_a == cells_b:
        ia = {n_: i for i, n_ in enumerate(feats_a)}
        shared_cols = [n_ for n_ in feats_b if n_ in ia]
        ca = pa.tocsc()[:, [ia[n_] for n_ in shared_cols]]
        ib = {n_: i for i, n_ in enumerate(feats_b)}
        cb = pb.tocsc()[:, [ib[n_] for n_ in shared_cols]]
        dd = (ca != cb)
        detail["columns_in_both"] = len(shared_cols)
        detail["entries_differing_in_those_columns"] = int(dd.nnz)
        detail["stored_entries_reference"] = int(pa.nnz)
        order_same = [n_ for n_ in feats_a if n_ in ib] == shared_cols
        detail["shared_columns_in_the_same_relative_order"] = order_same
    add("peak_matrix", "identical" if detail.get("same_columns_in_the_same_order") and detail.get("entries_differing_in_those_columns") == 0 else "differs", detail)

with h5py.File(run / "analysis.h5mu", "r") as m:
    suite_has_gene_matrix = "gene_activity" in m["mod"]
if (ex / "06_gene_activity/gene_matrix.h5").exists() and suite_has_gene_matrix:
    with h5py.File(ex / "06_gene_activity/gene_matrix.h5", "r") as f, h5py.File(run / "analysis.h5mu", "r") as m:
        ga = sp.csr_matrix((f["data"][:], f["indices"][:], f["indptr"][:]), shape=tuple(f.attrs["shape"]))
        cells_a = [c.decode() for c in f["cells"][:]]
        feats_a = [c.decode() for c in f["features"][:]]
        g = m["mod/gene_activity"]
        gb = read_h5_csr(g["layers/counts"])
        cells_b = index_of(g["obs"])
        feats_b = index_of(g["var"])
    detail = {"shape_reference": list(ga.shape), "shape_suite": list(gb.shape), "same_cells": cells_a == cells_b,
              "same_gene_names_in_the_same_order": feats_a == feats_b, "stored_entries_reference": int(ga.nnz)}
    if ga.shape == gb.shape:
        detail["entries_differing"] = int((ga != gb).nnz)
        add("gene_matrix", "identical" if detail["same_cells"] and detail["same_gene_names_in_the_same_order"] and detail.get("entries_differing") == 0 else "differs", detail)
    else:
        # the suite's matrix after --gene-activity-min-cells: the reference's genes with counts in that many cells
        min_cells = results.get("gene_activity", {}).get("gene_filter")
        where = {n_: i for i, n_ in enumerate(feats_a)}
        in_ref = [n_ for n_ in feats_b if n_ in where]
        cells_with = np.diff(ga.tocsc().indptr)
        detail["gene_filter_of_the_suite"] = min_cells
        detail["suite_genes_in_the_reference"] = len(in_ref)
        detail["suite_genes_in_the_order_of_the_reference"] = [where[n_] for n_ in in_ref] == sorted(where[n_] for n_ in in_ref)
        ok = detail["same_cells"] and len(in_ref) == len(feats_b) and detail["suite_genes_in_the_order_of_the_reference"]
        if ok:
            sub = ga.tocsc()[:, [where[n_] for n_ in feats_b]]
            detail["entries_differing_in_the_genes_of_the_suite"] = int((sub != gb.tocsc()).nnz)
            for k_ in (1, 3, 5, 10):
                if int((cells_with >= k_).sum()) == len(feats_b) and [n_ for n_, c_ in zip(feats_a, cells_with) if c_ >= k_] == feats_b:
                    detail["the_suite_genes_are_the_reference_genes_with_counts_in_at_least"] = k_
            ok = detail["entries_differing_in_the_genes_of_the_suite"] == 0 and "the_suite_genes_are_the_reference_genes_with_counts_in_at_least" in detail
        add("gene_matrix", "identical in the genes kept by the gene filter" if ok else "differs", detail)

# ---- joint ----------------------------------------------------------------------------------------------------------
if (run / "tables/joint_spectral.tsv").exists():
    a = read_table(ex / "05_joint/joint_rna_hvg_table.tsv", sep="\t")
    b = read_table(run / "tables/joint_rna_genes.tsv", sep="\t")
    ga_, gb_ = list(a.gene[a.highly_variable]), list(b.gene)
    ra = a.set_index("gene").loc[gb_] if set(gb_) <= set(a.gene) else None
    detail = {"genes_reference": len(ga_), "genes_suite": len(gb_), "same_genes_in_the_same_order": ga_ == gb_}
    if ra is not None and ga_ == gb_:
        detail["ranks_differing"] = int((ra.highly_variable_rank.to_numpy(float) != b.highly_variable_rank.to_numpy(float)).sum())
        detail["variances_norm_largest_relative_difference"] = float(
            (np.abs(ra.variances_norm.to_numpy(float) - b.variances_norm.to_numpy(float)) / np.abs(ra.variances_norm.to_numpy(float))).max())
    add("joint_rna_input_genes", "identical" if ga_ == gb_ and detail.get("ranks_differing") == 0 else "differs", detail)
    embedding("joint_embedding", ex / "05_joint/joint_embedding.tsv", ex / "05_joint/joint_eigenvalues.tsv",
              run / "tables/joint_spectral.tsv", run / "tables/joint_spectral_eigenvalues.tsv")
    neighbours("joint_neighbours", ex / "05_joint/joint_nn_lists_ordered.tsv", ex / "05_joint/joint_nn_lists_ordered_dist.tsv",
               run / "tables/joint_neighbors.tsv")
    clusters("joint_clusters", ex / "05_joint/joint_clusters.tsv", "joint_leiden")

# ---- RNA (scanpy's values, as already wired) ------------------------------------------------------------------------
with h5py.File(run / "analysis.h5mu", "r") as m:
    g = m["mod/rna"]
    genes_b = index_of(g["var"])
    cells_b = index_of(g["obs"])
    pca_b = g["obsm/X_pca"][:]
    dist_b = read_h5_csr(g["obsp/distances"])
    conn_b = read_h5_csr(g["obsp/connectivities"])
genes_a = (ex / "02_rna/genes_after_filter.txt").read_text().split()
add("rna_genes_after_filter", "identical" if genes_a == genes_b else "differs",
    {"genes_reference": len(genes_a), "genes_suite": len(genes_b), "in_both": len(set(genes_a) & set(genes_b))})
hv_a = (ex / "02_rna/hvg_ordered.txt").read_text().split()
gt = read_table(run / "tables/rna_genes.tsv", sep="\t", dtype=str)
hv_b = list(gt.gene[gt.highly_variable == "True"])
add("rna_variable_genes", "identical" if hv_a == hv_b else "differs",
    {"reference": len(hv_a), "suite": len(hv_b), "in_both": len(set(hv_a) & set(hv_b))})
pa_ = read_table(ex / "02_rna/pca_embedding.tsv", sep="\t").set_index("barcode")
if list(pa_.index) == cells_b and pa_.shape == pca_b.shape:
    # both sides hold the embedding in single precision; the reference prints nine digits, which name one such number
    x, y = pa_.to_numpy(np.float32), pca_b.astype(np.float32)
    sign = np.sign((x.astype(float) * y.astype(float)).sum(0)).astype(np.float32)
    sign[sign == 0] = 1
    d = np.abs(x.astype(float) - (y * sign).astype(float))
    detail = {"components": int(x.shape[1]), "components_with_the_other_sign": int((sign < 0).sum()),
              "largest_difference_signs_aligned": float(d.max()), "values_differing": int((d > 0).sum()), "values": int(d.size),
              "largest_difference_first_10_components": float(d[:, :10].max())}
    add("rna_pca_embedding", "identical" if detail["values_differing"] == 0 else "differs", detail)
else:
    add("rna_pca_embedding", "differs", {"note": "other cells or components", "reference": list(pa_.shape), "suite": list(pca_b.shape)})
na = read_table(ex / "02_rna/rna_nn_lists_ordered.tsv", sep="\t", header=None).to_numpy(np.int64)
if dist_b.shape[0] == na.shape[0]:
    same = 0
    shared_n = 0
    # the reference lists are nearest first; after its approximate search scanpy stores the cell itself and one cell
    # more than the suite's --knn-k, so the suite's cells are compared with as many of the reference's nearest others
    listed = int(np.diff(dist_b.indptr).max())
    for i in range(na.shape[0]):
        mine = set(dist_b.indices[dist_b.indptr[i]:dist_b.indptr[i + 1]].tolist())
        theirs = set([j for j in na[i].tolist() if j != i][:listed])
        same += mine == theirs
        shared_n += len(mine & theirs)
    add("rna_neighbours", "identical lists" if same == na.shape[0] else "differs",
        {"cells": int(na.shape[0]), "neighbours_per_cell_reference": int(na.shape[1]), "neighbours_per_cell_suite": listed,
         "cells_with_the_same_neighbours": int(same), "mean_shared_neighbours": shared_n / na.shape[0]})
    ga_ = read_table(ex / "02_rna/rna_connectivities_graph.tsv", sep="\t")
    ca = sp.csr_matrix((ga_.weight.to_numpy(np.float32), (ga_.i.to_numpy(), ga_.j.to_numpy())), shape=conn_b.shape)
    dd = (ca != conn_b)
    add("rna_graph", "identical" if dd.nnz == 0 else "differs",
        {"entries_reference": int(ca.nnz), "entries_suite": int(conn_b.nnz), "entries_differing": int(dd.nnz)})
clusters("rna_clusters", ex / "02_rna/rna_clusters.tsv", "rna_leiden")

for grouping, table in (("joint_leiden", "markers_rna.tsv"),):
    rf = ex / f"08_markers/rna_markers_by_{grouping}.tsv"
    sf = run / "tables" / table
    if rf.exists() and sf.exists() and res.get("joint_clusters", {}).get("verdict") == "identical" and genes_a == genes_b:
        a = read_table(rf, sep="\t", dtype={"group": str})
        b = read_table(sf, sep="\t", dtype={"group": str})
        detail = {"rows_reference": int(len(a)), "rows_suite": int(len(b))}
        if len(a) == len(b):
            # the reference lists the groups as text ("0", "1", "10", "2"), the suite by number: rows are compared group by group
            same_order = all(list(a.feature[a.group == g_]) == list(b.feature[b.group == g_]) for g_ in a.group.unique())
            detail["same_rows_in_the_same_order_within_each_group"] = bool(same_order)
            m_ = a.merge(b, on=["group", "feature"], suffixes=("_r", "_s"))
            detail["scores_differing_at_9_digits"] = int((np.abs(m_.scores - m_.z) > 5e-9 * np.maximum(np.abs(m_.scores), 1e-30)).sum())
            detail["logfoldchanges_differing_at_9_digits"] = int((np.abs(m_.logfoldchanges - m_.logfc) > 5e-9 * np.maximum(np.abs(m_.logfoldchanges), 1e-30)).sum())
            rel = np.abs(m_.pvals - m_.pval) / np.maximum(np.abs(m_.pvals), 1e-300)
            detail["pvals_largest_relative_difference_(reference_has_9_digits)"] = float(np.nanmax(rel))
            ok = same_order and detail["scores_differing_at_9_digits"] == 0 and detail["logfoldchanges_differing_at_9_digits"] == 0
            add("rna_markers_by_joint_clusters", "equal to the 9 digits of the reference" if ok else "differs", detail)
        else:
            add("rna_markers_by_joint_clusters", "differs", detail)

# ---- the gene-matrix marker table (scanpy's rank_genes_groups on the gene matrix, by joint cluster) -----------------
rf = ex / "08_markers/gene_matrix_markers_by_joint_leiden.tsv"
sf = run / "tables/markers_gene_activity.tsv"
if rf.exists() and sf.exists():
    a = read_table(rf, sep="\t", dtype={"group": str})
    b = read_table(sf, sep="\t", dtype={"group": str})
    m_ = a.merge(b, on=["group", "feature"], suffixes=("_r", "_s"))
    detail = {"rows_reference": int(len(a)), "rows_suite": int(len(b)), "rows_in_both": int(len(m_)),
              "genes_reference": int(a.feature.nunique()), "genes_suite": int(b.feature.nunique())}
    if len(m_):
        detail["scores_differing_at_9_digits"] = int((np.abs(m_.scores - m_.z) > 5e-9 * np.maximum(np.abs(m_.scores), 1e-30)).sum())
        detail["logfoldchanges_differing_at_9_digits"] = int((np.abs(m_.logfoldchanges - m_.logfc) > 5e-9 * np.maximum(np.abs(m_.logfoldchanges), 1e-30)).sum())
        detail["largest_difference_of_a_score"] = float(np.abs(m_.scores - m_.z).max())
        detail["correlation_of_the_scores"] = float(np.corrcoef(m_.scores, m_.z)[0, 1])
    same_order = len(a) == len(b) and all(list(a.feature[a.group == g_]) == list(b.feature[b.group == g_]) for g_ in a.group.unique())
    detail["same_rows_in_the_same_order_within_each_group"] = bool(same_order)
    ok = same_order and detail.get("scores_differing_at_9_digits") == 0 and detail.get("logfoldchanges_differing_at_9_digits") == 0
    add("gene_matrix_markers_by_joint_clusters", "equal to the 9 digits of the reference" if ok else "differs", detail)

# ---- marker regions (tl.marker_regions), both groupings --------------------------------------------------------------
suite_peaks = None
for grouping_ref, name in (("joint_leiden", "joint"), ("leiden", "atac")):
    rf = ex / f"08_markers/marker_regions_by_{grouping_ref}.tsv"
    sf = run / f"tables/marker_regions_by_{name}.tsv"
    if not (rf.exists() and sf.exists()):
        continue
    a = read_table(rf, sep="\t", dtype=str)
    b = read_table(sf, sep="\t", dtype={"group": str, "peak": str})
    ra, rb = list(zip(a.group, a.peak)), list(zip(b.group, b.peak))
    sa, sb = set(ra), set(rb)
    if suite_peaks is None:
        with h5py.File(run / "analysis.h5mu", "r") as m:
            suite_peaks = set(index_of(m["mod/atac/var"]))
        ref_peaks = set(read_table(ex / "03_peaks/merged_peaks.tsv", sep="\t", dtype=str, usecols=["Peaks"]).Peaks)
    only_r, only_s = sa - sb, sb - sa
    detail = {"rows_reference": len(ra), "rows_suite": len(rb), "identical_in_order": ra == rb, "rows_in_both": len(sa & sb),
              "only_reference": len(only_r), "only_suite": len(only_s),
              "only_reference_whose_peak_is_not_a_peak_of_the_suite": sum(1 for g_, p_ in only_r if p_ not in suite_peaks),
              "only_suite_whose_peak_is_not_a_peak_of_the_reference": sum(1 for g_, p_ in only_s if p_ not in ref_peaks),
              "groups_reference": int(a.group.nunique()), "groups_suite": int(b.group.nunique()),
              "shared_rows_in_the_same_relative_order": [r_ for r_ in ra if r_ in sb] == [r_ for r_ in rb if r_ in sa]}
    add(f"marker_regions_by_{name}_clusters", "identical" if ra == rb else "differs", detail)

Path(sys.argv[3]).write_text(json.dumps(res, indent=1) + "\n")
for stage, verdict, detail in rows:
    short = {k: v for k, v in detail.items() if k != "per_group"}
    print(f"{stage}\t{verdict}\t{json.dumps(short)}")
