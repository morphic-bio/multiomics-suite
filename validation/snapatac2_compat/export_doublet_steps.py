#!/usr/bin/env python
"""SnapATAC2's doublet step (pp.scrublet, pp.filter_doublets) on one tile matrix, piece by piece, with every
intermediate written at full precision for the comparisons with the library on identical inputs.

The pieces are the package's own functions called in the package's own order (snapatac2.preprocessing._scrublet:
simulate_doublets, tl.spectral on the stacked matrix, the k-d tree search, calculate_doublet_scores,
get_doublet_probability); the mixture fit is followed init by init through scikit-learn's own methods and checked
against one plain BayesianGaussianMixture.fit. Where a run of the Python reference chain exists for the seed, the
result is compared with the values that run exported (probability and score of every cell, simulated scores,
kept cells).

usage: export_doublet_steps.py CONFIG.json
  CONFIG: {"output": DIR, "seeds": [1, 2, ...], "threads": 1,
           "tile_npz": cells passing QC x tiles (scipy .npz) and "selected_npy": indices of the selected tiles,
           or "fragments", "input_cells", "common_cells": the fragment file, the whitelist and the cells of the
              tile matrix in their order (import_fragments, add_tile_matrix and select_features are then run here),
           "runs": {"1": RUN_DIR, ...}  (optional) reference-chain runs per seed,
           "record": RUN_DIR/reference/record.json (optional) for the checksums of the matrix,
           "public_call": [seeds] (optional) seeds for which snap.pp.scrublet itself is also called}
Output:
  tile_selected_{indptr.i64,indices.i32,data.f32}, shape.json     common cells x selected tiles
  seed{S}/pairs.i64                    the simulated pairs, row-major (n_sim x 2)
  seed{S}/merged_embedding.f64, merged_eigenvalues.f64   tl.spectral of the stacked matrix (n_comps 15)
  seed{S}/sim_neighbours.i64           simulated cells among the k_adj neighbours of every stacked row
  seed{S}/knn_{indptr.i64,indices.i32,dist.f64}          the neighbour matrix
  seed{S}/score_obs.f64, score_sim.f64, probability.f64, kept.u8
  seed{S}/kmeans_labels.u8             n_init x n_sim labels of the mixture's k-means starts
  seed{S}/mixture.json                 per start: k-means centres and iterations, the lower bound of every
                                       iteration, the parameters at the end; the start that is kept; the fit
  seed{S}/steps.json
"""
import hashlib
import json
import os
import sys
import time
from pathlib import Path

cfg = json.loads(Path(sys.argv[1]).read_text())
THREADS = int(cfg.get("threads", 1))
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS", "RAYON_NUM_THREADS",
          "POLARS_MAX_THREADS"):
    assert os.environ.get(v) == str(THREADS), f"{v} must be {THREADS} in the environment (launcher)"

import anndata as ad  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402
import sklearn  # noqa: E402
import snapatac2 as snap  # noqa: E402
import snapatac2._snapatac2 as internal  # noqa: E402
from sklearn import cluster  # noqa: E402
from sklearn.mixture import BayesianGaussianMixture  # noqa: E402
from sklearn.utils import check_random_state  # noqa: E402
from snapatac2.preprocessing import _scrublet as S  # noqa: E402
from snapatac2.tools._embedding import spectral  # noqa: E402
from threadpoolctl import threadpool_info  # noqa: E402

out = Path(cfg["output"])
out.mkdir(parents=True, exist_ok=True)
env = {v: os.environ.get(v) for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS", "NUMBA_NUM_THREADS",
                                      "OPENBLAS_CORETYPE")}
pools = [{k: t.get(k) for k in ("user_api", "internal_api", "version", "num_threads", "architecture")} for t in threadpool_info()]


def sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        a = np.ascontiguousarray(a)
        h.update(str(a.dtype).encode())
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def csr_sha(m):
    m = sp.csr_matrix(m)
    m.sort_indices()
    return sha(m.indptr.astype(np.int64), m.indices.astype(np.int64), m.data.astype(np.float64))


def write_csr(m, prefix):
    m = sp.csr_matrix(m)
    m.sort_indices()
    m.indptr.astype(np.int64).tofile(f"{prefix}_indptr.i64")
    m.indices.astype(np.int32).tofile(f"{prefix}_indices.i32")
    m.data.astype(np.float32).tofile(f"{prefix}_data.f32")
    assert np.array_equal(m.data.astype(np.float32).astype(m.data.dtype), m.data), "values are not single precision"
    return {"shape": [int(x) for x in m.shape], "nnz": int(m.nnz)}


# ---------------------------------------------------------------------------------------------------------------
# the tile matrix of the cells passing QC and the selected tiles
# ---------------------------------------------------------------------------------------------------------------
t0 = time.time()
top = {"snapatac2": snap.__version__, "scikit-learn": sklearn.__version__, "numpy": np.__version__, "environment": env,
       "threadpools": pools, "cpu_affinity": sorted(os.sched_getaffinity(0))}
if "tile_npz" in cfg:
    tile = sp.load_npz(cfg["tile_npz"]).tocsr()
    sel_idx = np.load(cfg["selected_npy"]).astype(np.int64)
    selected = np.zeros(tile.shape[1], dtype=bool)
    selected[sel_idx] = True
    top["tile_source"] = "the matrix a run of the reference chain saved"
else:
    whitelist = [l.strip() for l in open(cfg["input_cells"]) if l.strip()]
    common = [l.strip() for l in open(cfg["common_cells"]) if l.strip()]
    atac = snap.pp.import_fragments(cfg["fragments"], chrom_sizes=dict(snap.genome.hg38.chrom_sizes), sorted_by_barcode=False,
                                    whitelist=whitelist, n_jobs=THREADS)
    atac = atac[common].copy()
    assert list(atac.obs_names) == common
    snap.pp.add_tile_matrix(atac, n_jobs=THREADS)
    snap.pp.select_features(atac, n_jobs=THREADS)
    selected = np.asarray(atac.var["selected"]).astype(bool)
    tile = sp.csr_matrix(atac.X)
    (out / "cells_common.txt").write_text("\n".join(common) + "\n")
    top["tile_source"] = "import_fragments, add_tile_matrix and select_features run here on the chain's cells"
    del atac
top["tile_matrix"] = {"shape": [int(x) for x in tile.shape], "nnz": int(tile.nnz), "dtype": str(tile.dtype), "sha256_csr": csr_sha(tile),
                      "selected": int(selected.sum()), "selected_sha256": sha(np.flatnonzero(selected).astype(np.int64))}
if "record" in cfg:
    rec = json.loads(Path(cfg["record"]).read_text())
    top["tile_matrix"]["equal_to_the_chain_run"] = bool(rec["tile_matrix_before_doublet_filter"]["sha256_csr"] == top["tile_matrix"]["sha256_csr"])
    top["tile_matrix"]["selected_equal_to_the_chain_run"] = bool(rec["selected_tiles_sha256"] == top["tile_matrix"]["selected_sha256"])
    assert top["tile_matrix"]["equal_to_the_chain_run"] and top["tile_matrix"]["selected_equal_to_the_chain_run"]
count_matrix = tile[:, selected]          # what pp.scrublet reads: adata.X[:, features]
np.flatnonzero(selected).astype(np.int64).tofile(out / "selected_tile_indices.i64")
top["tile_selected"] = write_csr(count_matrix, out / "tile_selected")
top["seconds_input"] = round(time.time() - t0, 1)
(out / "shape.json").write_text(json.dumps(top, indent=1) + "\n")
print(json.dumps(top["tile_matrix"]), flush=True)

n_obs = count_matrix.shape[0]
N_COMPS, RATIO, RATE = 15, 2.0, 0.1       # the defaults of pp.scrublet
n_neighbors = int(round(0.5 * np.sqrt(n_obs)))


def mixture_trace(sim, seed):
    """BayesianGaussianMixture(n_components=2, n_init=10, max_iter=1000, random_state=seed).fit, followed start by
    start through the estimator's own methods (the loop of BaseMixture.fit_predict)."""
    X = sim.reshape((-1, 1))
    gmm = BayesianGaussianMixture(n_components=2, n_init=10, max_iter=1000, random_state=seed)
    gmm._check_parameters(X)
    rs = check_random_state(seed)
    starts, labels = [], []
    best, best_lb = None, -np.inf
    for init in range(gmm.n_init):
        km = cluster.KMeans(n_clusters=2, n_init=1, random_state=rs).fit(X)
        resp = np.zeros((X.shape[0], 2), dtype=X.dtype)
        resp[np.arange(X.shape[0]), km.labels_] = 1
        gmm._initialize(X, resp)
        lower, trace, converged = -np.inf, [], False
        for n_iter in range(1, gmm.max_iter + 1):
            prev = lower
            log_prob_norm, log_resp = gmm._e_step(X)
            gmm._m_step(X, log_resp)
            lower = gmm._compute_lower_bound(log_resp, log_prob_norm)
            trace.append(float(lower))
            if abs(lower - prev) < gmm.tol:
                converged = True
                break
        params = gmm._get_parameters()
        starts.append({"kmeans_centers": [float(v) for v in km.cluster_centers_.ravel()], "kmeans_iterations": int(km.n_iter_),
                       "kmeans_inertia": float(km.inertia_), "kmeans_label_1": int(km.labels_.sum()),
                       "iterations": n_iter, "converged": converged, "lower_bound": trace,
                       "weight_concentration": [[float(v) for v in params[0][0]], [float(v) for v in params[0][1]]],
                       "mean_precision": [float(v) for v in params[1]], "means": [float(v) for v in params[2].ravel()],
                       "degrees_of_freedom": [float(v) for v in params[3]], "covariances": [float(v) for v in params[4].ravel()],
                       "precisions_cholesky": [float(v) for v in params[5].ravel()]})
        labels.append(km.labels_.astype(np.uint8))
        if lower > best_lb or best_lb == -np.inf:
            best_lb, best = lower, init
    plain = BayesianGaussianMixture(n_components=2, n_init=10, max_iter=1000, random_state=seed).fit(X)
    rec = {"mean_prior": [float(v) for v in gmm.mean_prior_], "covariance_prior": [float(v) for v in np.ravel(gmm.covariance_prior_)],
           "weight_concentration_prior": float(gmm.weight_concentration_prior_), "starts": starts, "kept_start": best,
           "fit": {"means": [float(v) for v in plain.means_.ravel()], "lower_bound": float(plain.lower_bound_),
                   "iterations": int(plain.n_iter_), "converged": bool(plain.converged_),
                   "weights": [float(v) for v in plain.weights_], "covariances": [float(v) for v in plain.covariances_.ravel()],
                   "precisions_cholesky": [float(v) for v in plain.precisions_cholesky_.ravel()],
                   "mean_precision": [float(v) for v in plain.mean_precision_],
                   "degrees_of_freedom": [float(v) for v in plain.degrees_of_freedom_],
                   "weight_concentration": [[float(v) for v in plain.weight_concentration_[0]],
                                            [float(v) for v in plain.weight_concentration_[1]]]},
           "followed_fit_equals_plain_fit": bool(starts[best]["means"] == [float(v) for v in plain.means_.ravel()]
                                                 and starts[best]["lower_bound"][-1] == float(plain.lower_bound_)
                                                 and starts[best]["iterations"] == int(plain.n_iter_))}
    return rec, np.vstack(labels), plain


for seed in cfg["seeds"]:
    seed = int(seed)
    d = out / f"seed{seed}"
    d.mkdir(exist_ok=True)
    t0 = time.time()
    rec = {"seed": seed, "cells": int(n_obs), "n_neighbors": n_neighbors, "seconds": {}}
    total = count_matrix.sum(1).A.squeeze()
    cm_sim, _, pair_ix = S.simulate_doublets(count_matrix, total, RATIO, 1.0, seed)
    pair_ix.astype(np.int64).tofile(d / "pairs.i64")
    n_sim = cm_sim.shape[0]
    rec["simulated"] = int(n_sim)
    rec["pairs_of_one_cell"] = int((pair_ix[:, 0] == pair_ix[:, 1]).sum())
    merged = sp.vstack([count_matrix, cm_sim])
    rec["stacked_matrix"] = {"shape": [int(x) for x in merged.shape], "nnz": int(merged.nnz), "dtype": str(merged.dtype)}
    del cm_sim
    evals, evecs = spectral(ad.AnnData(X=merged), features=None, n_comps=N_COMPS, inplace=False)
    del merged
    manifold = np.ascontiguousarray(np.asanyarray(evecs), dtype=np.float64)
    manifold.tofile(d / "merged_embedding.f64")
    np.asarray(evals, dtype=np.float64).tofile(d / "merged_eigenvalues.f64")
    rec["embedding"] = {"rows": int(manifold.shape[0]), "components": int(manifold.shape[1])}
    rec["seconds"]["simulate_spectral"] = round(time.time() - t0, 1)
    t0 = time.time()

    k_adj = int(round(n_neighbors * (1 + n_sim / float(n_obs))))
    knn = internal.nearest_neighbour_graph(manifold, k_adj)
    knn = sp.csr_matrix(knn)
    knn.indptr.astype(np.int64).tofile(d / "knn_indptr.i64")
    knn.indices.astype(np.int32).tofile(d / "knn_indices.i32")
    knn.data.astype(np.float64).tofile(d / "knn_dist.f64")
    assert (np.diff(knn.indptr) == k_adj).all()
    neighbours = knn.indices.reshape((-1, k_adj))
    sim_neigh = (neighbours >= n_obs).sum(1).astype(np.int64)
    sim_neigh.tofile(d / "sim_neighbours.i64")
    rec["k_adj"] = k_adj
    rec["stored_zero_distances"] = int((knn.data == 0).sum())
    obs, sim = S.calculate_doublet_scores(manifold[:n_obs], manifold[n_obs:], k=n_neighbors, exp_doub_rate=RATE, random_state=seed)
    np.asarray(obs, dtype=np.float64).tofile(d / "score_obs.f64")
    np.asarray(sim, dtype=np.float64).tofile(d / "score_sim.f64")
    rec["distinct_scores"] = {"observed": int(np.unique(obs).size), "simulated": int(np.unique(sim).size)}
    rec["seconds"]["knn_scores"] = round(time.time() - t0, 1)
    t0 = time.time()

    probs = S.get_doublet_probability(sim, obs, seed)
    np.asarray(probs, dtype=np.float64).tofile(d / "probability.f64")
    keep = ~(probs > 0.5)                       # filter_doublets(probability_threshold=0.5)
    keep.astype(np.uint8).tofile(d / "kept.u8")
    rec["removed"] = int((~keep).sum())
    rec["kept"] = int(keep.sum())
    rec["doublet_rate"] = float(np.mean(~keep))
    mix, labels, plain = mixture_trace(np.asarray(sim, dtype=np.float64), seed)
    labels.tofile(d / "kmeans_labels.u8")
    i = int(np.argmax(plain.means_))
    again = plain.predict_proba(np.asarray(obs).reshape((-1, 1)))[:, i]
    mix["component_of_the_larger_mean"] = i
    mix["probability_of_followed_call_equals_get_doublet_probability"] = bool(np.array_equal(again, probs))
    (d / "mixture.json").write_text(json.dumps(mix, indent=1) + "\n")
    rec["mixture"] = {"kept_start": mix["kept_start"], "iterations": mix["fit"]["iterations"], "means": mix["fit"]["means"],
                      "followed_fit_equals_plain_fit": mix["followed_fit_equals_plain_fit"],
                      "probability_equal": mix["probability_of_followed_call_equals_get_doublet_probability"]}
    rec["seconds"]["mixture"] = round(time.time() - t0, 1)
    t0 = time.time()

    run = cfg.get("runs", {}).get(str(seed))
    if run:
        ex = Path(run) / "export" / "01_doublets_qc"
        q = pd.read_csv(ex / "cells_pre_qc.tsv", sep="\t", float_precision="round_trip", index_col=0)
        common = [l.strip() for l in open(ex / "cells_passing_qc.txt") if l.strip()]
        kept_chain = [l.strip() for l in open(ex / "cells_kept.txt") if l.strip()]
        sim_chain = np.loadtxt(ex / "atac_scrublet_simulated_scores.tsv")
        p_chain = q.loc[common, "atac_scrublet_probability"].to_numpy()
        s_chain = q.loc[common, "atac_scrublet_score"].to_numpy()
        rec["against_the_chain_run"] = {
            "run": str(Path(run).name), "cells": len(common),
            "probability_identical": bool(np.array_equal(p_chain, probs)), "score_identical": bool(np.array_equal(s_chain, obs)),
            "simulated_scores_identical": bool(np.array_equal(sim_chain, sim)),
            "largest_probability_difference": float(np.abs(p_chain - probs).max()),
            "kept_identical": bool(kept_chain == [c for c, k in zip(common, keep) if k]), "kept_in_the_chain": len(kept_chain)}
        (d / "cells_common.txt").write_text("\n".join(common) + "\n")
    if seed in [int(s) for s in cfg.get("public_call", [])]:
        a = ad.AnnData(X=tile.copy())
        snap.pp.scrublet(a, features=selected, random_state=seed, n_jobs=THREADS)
        rec["public_call"] = {
            "probability_identical": bool(np.array_equal(np.asarray(a.obs["doublet_probability"]), probs)),
            "score_identical": bool(np.array_equal(np.asarray(a.obs["doublet_score"]), obs)),
            "simulated_scores_identical": bool(np.array_equal(np.asarray(a.uns["scrublet_sim_doublet_score"]), sim))}
        rec["seconds"]["public_call"] = round(time.time() - t0, 1)
    (d / "steps.json").write_text(json.dumps(rec, indent=1) + "\n")
    print(json.dumps(rec), flush=True)
