#!/usr/bin/env python
"""Compare the library's SnapATAC2-style steps (msa_snapatac2_compat_probe) with SnapATAC2's own output.

usage: compare_snapatac2_steps.py WHAT PROBE_DIR REFERENCE OUT.json
  WHAT       qc | select | spectral | knn | genes | peaks | merge | joint | peakmatrix (comma list)
  PROBE_DIR  the probe's output directory
  REFERENCE  qc, genes, peaks, merge, peakmatrix: a run directory of the Python reference chain;
             select, spectral, knn, joint: a directory written by export_snapatac2_steps.py
Prints a table and writes OUT.json. Nothing here decides a test: the figures are reported as they are.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

what = sys.argv[1].split(",")
probe = Path(sys.argv[2])
ref = Path(sys.argv[3])
out_json = Path(sys.argv[4])
res = {"probe": str(probe), "reference": str(ref)}


def sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        a = np.ascontiguousarray(a)
        h.update(str(a.dtype).encode())
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def read_csr(prefix, n_cols):
    indptr = np.fromfile(f"{prefix}_indptr.i64", dtype=np.int64)
    indices = np.fromfile(f"{prefix}_indices.i32", dtype=np.int32)
    data = np.fromfile(f"{prefix}_data.f32", dtype=np.float32)
    return sp.csr_matrix((data, indices, indptr), shape=(indptr.size - 1, n_cols))


def embedding_table(a, b):
    """a, b: cells x components; per component of the shared number: correlation and the largest
    absolute difference after the sign of b's column is set to that of a's."""
    k = min(a.shape[1], b.shape[1])
    rows = []
    for c in range(k):
        x, y = a[:, c], b[:, c]
        s = 1.0 if np.dot(x, y) >= 0 else -1.0
        r = float(np.corrcoef(x, y)[0, 1]) if np.std(x) > 0 and np.std(y) > 0 else float("nan")
        rows.append({"component": c + 1, "abs_r": abs(r), "sign_flipped": bool(s < 0),
                     "max_abs_diff": float(np.abs(x - s * y).max()), "span": float(np.abs(x).max())})
    return rows


if "qc" in what:
    q = pd.read_csv(probe / "qc.tsv", sep="\t", float_precision="round_trip").set_index("barcode")
    r = pd.read_csv(ref / "export" / "01_doublets_qc" / "cells_pre_qc.tsv", sep="\t", float_precision="round_trip").set_index("barcode")
    assert list(q.index) == list(r.index)
    rec = json.loads((ref / "reference" / "record.json").read_text())
    prec = json.loads((probe / "record.json").read_text())
    imp_s, imp_r = q["imported"].to_numpy().astype(bool), r["atac_in_import"].to_numpy().astype(bool)
    both = imp_s & imp_r
    d = {"input_cells": int(len(q)), "imported_suite": int(imp_s.sum()), "imported_snapatac2": int(imp_r.sum()),
         "imported_differs": int((imp_s != imp_r).sum())}
    for col_s, col_r in (("n_fragment", "atac_n_fragment"), ("frac_dup", "atac_frac_dup"), ("frac_mito", "atac_frac_mito"),
                         ("tsse", "atac_tsse")):
        a = q.loc[both, col_s].to_numpy(dtype=np.float64)
        b = r.loc[both, col_r].to_numpy(dtype=np.float64)
        d[col_s] = {"cells_compared": int(both.sum()), "cells_differing": int((a != b).sum()),
                    "max_abs_diff": float(np.abs(a - b).max())}
    ps, pr = q["pass"].to_numpy().astype(bool), r["pass_atac_filter_cells"].to_numpy().astype(bool)
    d["filter_cells"] = {"pass_suite": int(ps.sum()), "pass_snapatac2": int(pr.sum()), "cells_differing": int((ps != pr).sum())}
    order = [l for l in (probe / "import_order.txt").read_text().split("\n") if l]
    d["import_order_identical"] = sha(np.array(order, dtype="S")) == rec.get("atac_import_order_sha256")
    prof_s = np.loadtxt(probe / "tss_profile.tsv")
    prof_r = np.loadtxt(ref / "export" / "01_doublets_qc" / "tss_profile.tsv")
    d["tss_profile_positions_differing"] = int((prof_s != prof_r).sum())
    fs_s = np.loadtxt(probe / "fragment_size_distribution.tsv")
    fs_r = np.loadtxt(ref / "export" / "01_doublets_qc" / "fragment_size_distribution.tsv")
    d["fragment_size_bins_differing"] = int((fs_s != fs_r).sum())
    lib = dict(l.split("\t") for l in (probe / "qc_library.tsv").read_text().split("\n") if l)
    for k in ("library_tsse", "frac_overlap_TSS"):
        d[k] = {"suite": float(lib[k]), "snapatac2": rec[k], "equal": float(lib[k]) == rec[k]}
    d["fragments_dropped_by_the_store_(zero_or_over_65535_bp)"] = prec["store"].get("records_longer_than_65535bp")
    res["qc"] = d

if "qcsteps" in what:   # against a directory of run_snapatac2_atac.py
    q = pd.read_csv(probe / "qc.tsv", sep="\t", float_precision="round_trip").set_index("barcode")
    r = pd.read_csv(ref / "qc.tsv", sep="\t", float_precision="round_trip").set_index("barcode")
    rec = json.loads((ref / "steps.json").read_text())
    imp_s = set(q.index[q["imported"] == 1])
    d = {"input_cells": int(len(q)), "imported_suite": len(imp_s), "imported_snapatac2": int(len(r)),
         "imported_differs": len(imp_s ^ set(r.index))}
    both = [c for c in r.index if c in imp_s]
    for col in ("n_fragment", "frac_dup", "frac_mito", "tsse"):
        a, b = q.loc[both, col].to_numpy(dtype=np.float64), r.loc[both, col].to_numpy(dtype=np.float64)
        d[col] = {"cells_compared": len(both), "cells_differing": int((a != b).sum()), "max_abs_diff": float(np.abs(a - b).max())}
    ps, pr = q.loc[both, "pass"].to_numpy().astype(bool), r.loc[both, "pass"].to_numpy().astype(bool)
    d["filter_cells"] = {"pass_suite": int(q["pass"].sum()), "pass_snapatac2": int(r["pass"].sum()), "cells_differing": int((ps != pr).sum())}
    order = [l for l in (probe / "import_order.txt").read_text().split("\n") if l]
    d["import_order_identical"] = order == list(r.index)
    d["tss_profile_positions_differing"] = int((np.loadtxt(probe / "tss_profile.tsv") != np.loadtxt(ref / "tss_profile.tsv")).sum())
    d["fragment_size_bins_differing"] = int((np.loadtxt(probe / "fragment_size_distribution.tsv") !=
                                             np.loadtxt(ref / "fragment_size_distribution.tsv")).sum())
    lib = dict(l.split("\t") for l in (probe / "qc_library.tsv").read_text().split("\n") if l)
    for k in ("library_tsse", "frac_overlap_TSS"):
        d[k] = {"suite": float(lib[k]), "snapatac2": rec[k], "equal": float(lib[k]) == rec[k]}
    d["fragments_dropped_by_the_store_(zero_or_over_65535_bp)"] = json.loads((probe / "record.json").read_text())["store"].get("records_longer_than_65535bp")
    res["qc"] = d

if "genessteps" in what:
    genes = [l for l in (probe / "gene_names.txt").read_text().split("\n") if l]
    r_genes = [l for l in (ref / "gene_names.txt").read_text().split("\n") if l]
    d = {"genes_suite": len(genes), "genes_snapatac2": len(r_genes), "gene_names_identical_in_order": genes == r_genes}
    if genes == r_genes:
        s, r = read_csr(probe / "gene_matrix", len(genes)), read_csr(ref / "gene_matrix", len(genes))
        d["cells_identical_in_order"] = s.shape == r.shape
        if s.shape == r.shape:
            diff = (s.astype(np.float64) - r.astype(np.float64)).tocsr()
            diff.eliminate_zeros()
            d.update({"stored_entries_suite": int(s.nnz), "stored_entries_snapatac2": int(r.nnz), "entries_differing": int(diff.nnz),
                      "identical": bool(diff.nnz == 0)})
    res["genes"] = d

if "select" in what:
    s = np.fromfile(probe / "selected_tile_indices.i64", dtype=np.int64)
    if (ref / "selected_tile_indices.i64").exists():
        r = np.fromfile(ref / "selected_tile_indices.i64", dtype=np.int64)
    else:
        r = np.load(ref / "export" / "04_atac" / "selected_tile_indices.npy")
    res["select"] = {"selected_suite": int(s.size), "selected_snapatac2": int(r.size),
                     "in_both": int(np.intersect1d(s, r).size), "identical": bool(np.array_equal(s, r))}

if "spectral" in what or "joint" in what:
    for name, key in (("spectral", "spectral"), ("joint", "joint")):
        if name not in what:
            continue
        ev_s = np.fromfile(probe / f"{key}_eigenvalues.f64")
        ev_all = np.fromfile(probe / f"{key}_all_eigenvalues.f64")
        n = int(json.loads((probe / "record.json").read_text())[key]["cells"])
        e_s = np.fromfile(probe / f"{key}_embedding.f64").reshape(n, -1)
        if (ref / f"{name}_embedding.f64").exists():
            ev_r = np.fromfile(ref / f"{name}_eigenvalues.f64")
            e_r = np.fromfile(ref / f"{name}_embedding.f64").reshape(n, -1)
        else:   # a run of the reference chain: its tables, written with 17 significant digits
            sub = "04_atac/spectral" if name == "spectral" else "05_joint/joint"
            ev_r = np.loadtxt(ref / "export" / f"{sub}_eigenvalues.tsv")
            t = pd.read_csv(ref / "export" / f"{sub}_embedding.tsv", sep="\t", float_precision="round_trip", index_col=0)
            cells = [l for l in (probe / "cells_kept.txt").read_text().split("\n") if l]
            assert list(t.index) == cells, "the cells of the two embeddings differ"
            e_r = t.to_numpy(dtype=np.float64)
        k = min(ev_s.size, ev_r.size)
        table = embedding_table(e_r, e_s)
        res[name] = {
            "cells": n, "components_suite": int(ev_s.size), "components_snapatac2": int(ev_r.size),
            "computed_suite": int(ev_all.size), "negative_among_computed": int((ev_all <= 0).sum()),
            "eigenvalue_max_rel_diff": float(np.max(np.abs(ev_s[:k] - ev_r[:k]) / np.abs(ev_r[:k]))),
            "eigenvalue_max_abs_diff": float(np.max(np.abs(ev_s[:k] - ev_r[:k]))),
            "lowest_abs_r": float(min(t["abs_r"] for t in table)),
            "largest_abs_diff_signs_aligned": float(max(t["max_abs_diff"] for t in table)),
            "largest_rel_diff_signs_aligned": float(max(t["max_abs_diff"] / t["span"] for t in table)),
            "components_with_other_sign": int(sum(t["sign_flipped"] for t in table)),
            "per_component": table,
            "record": json.loads((probe / "record.json").read_text())[key],
        }

if "knn" in what:
    ip = np.fromfile(probe / "knn_indptr.i64", dtype=np.int64)
    ix = np.fromfile(probe / "knn_indices.i32", dtype=np.int32)
    dd = np.fromfile(probe / "knn_dist.f64")
    rp, rx, rd = np.load(ref / "knn_indptr.npy"), np.load(ref / "knn_indices.npy"), np.load(ref / "knn_dist.npy")
    n = ip.size - 1
    same_rows = 0
    shared = 0
    for i in range(n):
        a, b = ix[ip[i]:ip[i + 1]], rx[rp[i]:rp[i + 1]]
        same_rows += np.array_equal(a, b)
        shared += np.intersect1d(a, b).size
    d = {"cells": int(n), "entries_suite": int(ix.size), "entries_snapatac2": int(rx.size),
         "rows_with_the_same_neighbours": int(same_rows), "neighbours_shared": int(shared),
         "structure_identical": bool(np.array_equal(ip, rp) and np.array_equal(ix, rx))}
    if d["structure_identical"]:
        d["distances_bit_identical"] = bool(np.array_equal(dd, rd))
        d["distance_values_differing"] = int((dd != rd).sum())
        d["distance_max_abs_diff"] = float(np.abs(dd - rd).max())
        es, et = np.fromfile(probe / "knn_edge_source.i32", dtype=np.int32), np.fromfile(probe / "knn_edge_target.i32", dtype=np.int32)
        d["leiden_edge_list_identical"] = bool(np.array_equal(es, np.load(ref / "knn_edge_source.npy")) and
                                               np.array_equal(et, np.load(ref / "knn_edge_target.npy")))
    d["record"] = json.loads((probe / "record.json").read_text()).get("knn")
    res["knn"] = d

for name, prefix, sub in (("knnlists", "knn", "04_atac/atac"), ("jointknnlists", "joint_knn", "05_joint/joint")):
    # against the ordered neighbour lists a run of the reference chain exports (nearest first)
    if name not in what:
        continue
    ip = np.fromfile(probe / f"{prefix}_indptr.i64", dtype=np.int64)
    ix = np.fromfile(probe / f"{prefix}_indices.i32", dtype=np.int32)
    dd = np.fromfile(probe / f"{prefix}_dist.f64")
    lists = pd.read_csv(ref / "export" / f"{sub}_nn_lists_ordered.tsv", sep="\t", float_precision="round_trip", header=None).to_numpy()
    dists = pd.read_csv(ref / "export" / f"{sub}_nn_lists_ordered_dist.tsv", sep="\t", float_precision="round_trip", header=None).to_numpy()
    n = ip.size - 1
    same_rows, shared, worst = 0, 0, 0.0
    for i in range(n):
        a, b = ix[ip[i]:ip[i + 1]], np.sort(lists[i])
        same_rows += np.array_equal(a, b)
        shared += np.intersect1d(a, b).size
        if np.array_equal(a, b):
            mine = dict(zip(a.tolist(), dd[ip[i]:ip[i + 1]].tolist()))
            worst = max(worst, max(abs(mine[int(j)] - d) / d for j, d in zip(lists[i], dists[i]) if d > 0))
    res[name] = {"cells": int(n), "rows_with_the_same_neighbours": int(same_rows), "neighbours_shared": int(shared),
                 "neighbours_total": int(lists.size), "distance_max_rel_diff_(9_digits_exported)": float(worst),
                 "record": json.loads((probe / "record.json").read_text()).get(prefix)}

if "genes" in what:
    import h5py
    with h5py.File(ref / "export" / "06_gene_activity" / "gene_matrix.h5", "r") as f:
        shape = tuple(f.attrs["shape"])
        r = sp.csr_matrix((f["data"][:], f["indices"][:], f["indptr"][:]), shape=shape)
        r_cells = [x.decode() for x in f["cells"][:]]
        r_genes = [x.decode() for x in f["features"][:]]
    genes = [l for l in (probe / "gene_names.txt").read_text().split("\n") if l]
    cells = [l for l in (probe / "cells_kept.txt").read_text().split("\n") if l]
    s = read_csr(probe / "gene_matrix", len(genes))
    d = {"genes_suite": len(genes), "genes_snapatac2": len(r_genes), "gene_names_identical_in_order": genes == r_genes,
         "cells_identical_in_order": cells == r_cells}
    if d["gene_names_identical_in_order"] and d["cells_identical_in_order"]:
        diff = (s.astype(np.float64) - r.astype(np.float64)).tocsr()
        diff.eliminate_zeros()
        d.update({"stored_entries_suite": int(s.nnz), "stored_entries_snapatac2": int(r.nnz),
                  "total_suite": float(s.data.astype(np.float64).sum()), "total_snapatac2": float(r.data.astype(np.float64).sum()),
                  "entries_differing": int(diff.nnz), "columns_differing": int(np.unique(diff.indices).size),
                  "identical": bool(diff.nnz == 0)})
    res["genes"] = d

if "peaks" in what or "merge" in what:
    from natsort import natsorted
    rdir = ref / "export" / "03_peaks"
    d = {}
    if "peaks" in what:
        per = {}
        tot = {"rows_suite": 0, "rows_snapatac2": 0, "rows_same_interval_and_summit": 0}
        worst = {"signal_value": 0.0, "p_value": 0.0, "q_value": 0.0}
        score_diff = 0
        for f in natsorted((rdir / "macs3").glob("group_*.tsv")):
            g = f.stem.split("_", 1)[1]
            r = pd.read_csv(f, sep="\t", float_precision="round_trip")
            sfile = probe / "macs3" / f.name
            if not sfile.exists():
                per[g] = {"rows_snapatac2": int(len(r)), "rows_suite": None}
                continue
            s = pd.read_csv(sfile, sep="\t", float_precision="round_trip")
            key = ["chrom", "start", "end", "peak"]
            identical_rows = len(s) == len(r) and bool((s[key].to_numpy() == r[key].to_numpy()).all())
            m = s.merge(r, on=key, how="inner", suffixes=("_s", "_r"))
            e = {"rows_suite": int(len(s)), "rows_snapatac2": int(len(r)), "rows_in_both": int(len(m)),
                 "identical_rows_in_order": identical_rows}
            for c in ("signal_value", "p_value", "q_value"):
                rel = np.abs(m[c + "_s"] - m[c + "_r"]) / np.maximum(np.abs(m[c + "_r"]), 1e-300)
                e[c + "_max_rel_diff"] = float(rel.max()) if len(m) else None
                if len(m):
                    worst[c] = max(worst[c], float(rel.max()))
            e["score_differing"] = int((m["score_s"] != m["score_r"]).sum())
            score_diff += e["score_differing"]
            per[g] = e
            tot["rows_suite"] += len(s)
            tot["rows_snapatac2"] += len(r)
            tot["rows_same_interval_and_summit"] += len(m)
        d["macs3"] = {"groups": per, "total": tot, "largest_relative_differences": worst, "score_differing": score_diff,
                      "all_groups_identical_rows": all(v.get("identical_rows_in_order") for v in per.values())}
    r = pd.read_csv(rdir / "merged_peaks.tsv", sep="\t", float_precision="round_trip")
    s = pd.read_csv(probe / "merged_peaks.tsv", sep="\t", float_precision="round_trip")
    rs, ss = list(r["Peaks"]), list(s["Peaks"])
    m = {"rows_suite": len(ss), "rows_snapatac2": len(rs), "in_both": len(set(rs) & set(ss)),
         "identical_in_order": rs == ss}
    if rs == ss:
        cols = [c for c in r.columns if c != "Peaks"]
        m["group_columns_differing_entries"] = int(sum(int((r[c].astype(str).to_numpy() != s[str(c)].astype(str).to_numpy()).sum()) for c in cols))
    d["merge_peaks"] = m
    res["peaks"] = d

if "peakmatrix" in what:
    import h5py
    with h5py.File(ref / "export" / "03_peaks" / "peak_matrix.h5", "r") as f:
        shape = tuple(int(x) for x in f.attrs["shape"])
        r = sp.csr_matrix((f["data"][:], f["indices"][:], f["indptr"][:]), shape=shape)
    names_r = list(pd.read_csv(ref / "export" / "03_peaks" / "merged_peaks.tsv", sep="\t", float_precision="round_trip", usecols=["Peaks"])["Peaks"])
    names_s = list(pd.read_csv(probe / "merged_peaks.tsv", sep="\t", float_precision="round_trip", usecols=["Peaks"])["Peaks"])
    s = read_csr(probe / "peak_matrix", len(names_s))
    if names_s != names_r:
        # the columns of the peaks both sides have
        at_r = {p: i for i, p in enumerate(names_r)}
        shared = [p for p in names_s if p in at_r]
        cs = s.tocsc()[:, [i for i, p in enumerate(names_s) if p in at_r]]
        cr = r.tocsc()[:, [at_r[p] for p in shared]]
        diff = (cs.astype(np.float64) - cr.astype(np.float64)).tocsr()
        diff.eliminate_zeros()
        res["peakmatrix"] = {"peaks_suite": len(names_s), "peaks_snapatac2": len(names_r), "peaks_in_both": len(shared),
                             "entries_differing_in_the_shared_columns": int(diff.nnz),
                             "total_in_the_shared_columns_suite": float(cs.data.astype(np.float64).sum()),
                             "total_in_the_shared_columns_snapatac2": float(cr.data.astype(np.float64).sum()),
                             "identical": False}
    elif s.shape == r.shape:
        diff = (s.astype(np.float64) - r.astype(np.float64)).tocsr()
        diff.eliminate_zeros()
        res["peakmatrix"] = {"shape": list(shape), "entries_differing": int(diff.nnz),
                             "total_suite": float(s.data.astype(np.float64).sum()),
                             "total_snapatac2": float(r.data.astype(np.float64).sum()), "identical": bool(diff.nnz == 0)}
    else:
        res["peakmatrix"] = {"shape_suite": list(s.shape), "shape_snapatac2": list(r.shape)}

out_json.parent.mkdir(parents=True, exist_ok=True)
out_json.write_text(json.dumps(res, indent=1) + "\n")


def brief(v, depth=0):
    if isinstance(v, dict):
        return {k: brief(x, depth + 1) for k, x in v.items() if k not in ("per_component", "groups") or depth > 2}
    return v


print(json.dumps(brief(res), indent=1))
