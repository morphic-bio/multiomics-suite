#!/usr/bin/env python
"""Writes analysis/tests/python/snapatac2_steps/: small made-up inputs and what SnapATAC2 2.8.0 (with
scikit-learn 1.9.1, scipy 1.17.1, numpy 1.26.4) returns for them with every function at its defaults, for the
test `snapatac2_steps` (analysis/tests/python/test_snapatac2_steps.py), which runs the library on the same inputs.

  doublets/   a count matrix of 270 cells x 400 features (240 cells of three kinds and 30 sums of two cells of
              different kinds); pp.scrublet piece by piece for one seed: the simulated pairs, the embedding of
              the stacked matrix, the simulated rows among the neighbours, the scores, the mixture start by start
              (k-means labels, iterations, lower bounds, parameters), the probabilities, the cells kept
  markers/    a peak matrix of 128 cells x 48 peaks with eight groups named 0 to 6 and 10 (a z-score over G groups
              is at most sqrt(G - 1), so the default threshold 0.01 can only be met with seven groups or more);
              tl.marker_regions (group order, z-scores, tail probabilities, rows) and tl.diff_test of group 0
              against group 1
  motifs/     eight motifs in a MEME file, 72 sequences of 180 bp in a FASTA file (lower case and N included),
              three groups of regions; the sequences as pyfaidx returns them, which sequences each motif is found
              in, sites and scores on the forward strand, tl.motif_enrichment
  numeric/    values of scipy.special.digamma, numpy sums, scipy.stats.hypergeom.cdf, snapatac2's _p_adjust_bh
              and one LogisticRegression fit, for the unit cases

usage: make_reference_steps.py OUT_DIR
"""
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import snapatac2 as snap
import snapatac2._snapatac2 as internal
from scipy.special import digamma
from scipy.stats import hypergeom, norm, zscore
from sklearn import cluster
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import log_loss
from sklearn.mixture import BayesianGaussianMixture
from sklearn.utils import check_random_state
from snapatac2.preprocessing import _scrublet as S
from snapatac2.tools._diff import _p_adjust_bh
from snapatac2.tools._embedding import spectral
from snapatac2.tools._misc import aggregate_X

out = Path(sys.argv[1])
rs = np.random.RandomState(20261014)
G17 = "%.17g"


def triplets(m, path):
    m = sp.coo_matrix(sp.csr_matrix(m))
    o = np.lexsort((m.col, m.row))
    pd.DataFrame({"row": m.row[o], "col": m.col[o], "value": m.data[o].astype(np.int64)}).to_csv(path, sep="\t", index=False)


# ---- doublets ---------------------------------------------------------------------------------------------
d = out / "doublets"
d.mkdir(parents=True, exist_ok=True)
n_single, n_true, n_feat = 240, 30, 400
per = n_single // 3
kind = np.repeat([0, 1, 2], per)
rate = np.full((3, n_feat), 0.015)
for k in range(3):
    rate[k, k * 120:(k + 1) * 120] = 0.3
    rate[k, 360:] = 0.1
counts = rs.poisson(rate[kind])
pairs_true = [(int(rs.randint(0, per)), int(per + rs.randint(0, per))) if i % 3 == 0 else
              (int(per + rs.randint(0, per)), int(2 * per + rs.randint(0, per))) if i % 3 == 1 else
              (int(rs.randint(0, per)), int(2 * per + rs.randint(0, per))) for i in range(n_true)]
counts = np.vstack([counts] + [counts[a] + counts[b] for a, b in pairs_true]).astype(np.uint32)
n_cells = n_single + n_true
x = sp.csr_matrix(counts)
triplets(x, d / "counts.tsv")
N_COMPS, RATIO, RATE = 15, 2.0, 0.1
seed = None
for candidate in range(1, 50):      # a seed without a pair of one cell with itself
    np.random.seed(candidate)
    p = np.random.randint(0, n_cells, size=(int(n_cells * RATIO), 2))
    if (p[:, 0] != p[:, 1]).all():
        seed = candidate
        break
total = x.sum(1).A.squeeze()
cm_sim, _, pair_ix = S.simulate_doublets(x, total, RATIO, 1.0, seed)
merged = sp.vstack([x, cm_sim])
evals, evecs = spectral(ad.AnnData(X=merged), features=None, n_comps=N_COMPS, inplace=False)
manifold = np.ascontiguousarray(np.asanyarray(evecs), dtype=np.float64)
k = int(round(0.5 * np.sqrt(n_cells)))
n_sim = cm_sim.shape[0]
k_adj = int(round(k * (1 + n_sim / float(n_cells))))
knn = sp.csr_matrix(internal.nearest_neighbour_graph(manifold, k_adj))
sim_neigh = (knn.indices.reshape((-1, k_adj)) >= n_cells).sum(1)
obs, sim = S.calculate_doublet_scores(manifold[:n_cells], manifold[n_cells:], k=k, exp_doub_rate=RATE, random_state=seed)
probs = S.get_doublet_probability(sim, obs, seed)
a = ad.AnnData(X=x.copy())
snap.pp.scrublet(a, features=None, random_state=seed)
assert np.array_equal(np.asarray(a.obs["doublet_probability"]), probs) and np.array_equal(np.asarray(a.obs["doublet_score"]), obs)
keep = snap.pp.filter_doublets(a, inplace=False)
assert np.array_equal(keep, ~(probs > 0.5))
np.savetxt(d / "pairs.tsv", pair_ix, fmt="%d", delimiter="\t")
np.savetxt(d / "embedding.tsv", manifold, fmt=G17, delimiter="\t")
np.savetxt(d / "eigenvalues.tsv", np.asarray(evals), fmt=G17)
np.savetxt(d / "sim_neighbours.tsv", sim_neigh, fmt="%d")
np.savetxt(d / "score_obs.tsv", obs, fmt=G17)
np.savetxt(d / "score_sim.tsv", sim, fmt=G17)
np.savetxt(d / "probability.tsv", probs, fmt=G17)
np.savetxt(d / "kept.tsv", keep.astype(int), fmt="%d")
X = np.asarray(sim, dtype=np.float64).reshape((-1, 1))
gmm = BayesianGaussianMixture(n_components=2, n_init=10, max_iter=1000, random_state=seed)
gmm._check_parameters(X)
state = check_random_state(seed)
starts, labels, best, best_lb = [], [], None, -np.inf
for init in range(10):
    km = cluster.KMeans(n_clusters=2, n_init=1, random_state=state).fit(X)
    resp = np.zeros((X.shape[0], 2))
    resp[np.arange(X.shape[0]), km.labels_] = 1
    gmm._initialize(X, resp)
    lower = -np.inf
    for n_iter in range(1, 1001):
        prev = lower
        lpn, lr = gmm._e_step(X)
        gmm._m_step(X, lr)
        lower = gmm._compute_lower_bound(lr, lpn)
        if abs(lower - prev) < gmm.tol:
            break
    par = gmm._get_parameters()
    starts.append({"kmeans_iterations": int(km.n_iter_), "kmeans_centers": [float(v) for v in km.cluster_centers_.ravel()],
                   "iterations": n_iter, "lower_bound": float(lower), "means": [float(v) for v in par[2].ravel()],
                   "covariances": [float(v) for v in par[4].ravel()]})
    labels.append("".join(str(int(v)) for v in km.labels_))
    if lower > best_lb or best_lb == -np.inf:
        best_lb, best = lower, init
plain = BayesianGaussianMixture(n_components=2, n_init=10, max_iter=1000, random_state=seed).fit(X)
assert starts[best]["means"] == [float(v) for v in plain.means_.ravel()] and starts[best]["iterations"] == int(plain.n_iter_)
(d / "kmeans_labels.txt").write_text("\n".join(labels) + "\n")
(d / "reference.json").write_text(json.dumps({
    "seed": seed, "cells": n_cells, "features": n_feat, "simulated": int(n_sim), "n_neighbors": k, "k_adj": k_adj,
    "components": int(manifold.shape[1]), "removed": int((~keep).sum()), "true_doublets_are_the_last": n_true,
    "removed_among_the_true_doublets": int((~keep)[n_single:].sum()),
    "mixture": {"starts": starts, "kept_start": best, "iterations": int(plain.n_iter_), "lower_bound": float(plain.lower_bound_),
                "means": [float(v) for v in plain.means_.ravel()], "covariances": [float(v) for v in plain.covariances_.ravel()],
                "weights": [float(v) for v in plain.weights_], "mean_prior": float(gmm.mean_prior_[0]),
                "covariance_prior": float(np.ravel(gmm.covariance_prior_)[0]), "doublet_component": int(np.argmax(plain.means_))}},
    indent=1) + "\n")
print("doublets: seed", seed, "removed", int((~keep).sum()), "components", manifold.shape[1], "distinct simulated scores", np.unique(sim).size)

# ---- markers and diff_test --------------------------------------------------------------------------------
m = out / "markers"
m.mkdir(parents=True, exist_ok=True)
names = ["0", "1", "2", "3", "4", "5", "6", "10"]
group = np.array(["0"] * 30 + ["1"] * 28 + ["2"] * 14 + ["3"] * 12 + ["4"] * 12 + ["5"] * 10 + ["6"] * 10 + ["10"] * 12)
n_c, n_p = group.size, 48
base = rs.uniform(0.05, 0.6, size=n_p)
lam = np.tile(base, (n_c, 1))
for gi, g in enumerate(names):
    lam[group == g, gi * 5:(gi + 1) * 5] *= 6.0
depth = rs.uniform(0.6, 1.8, size=(n_c, 1))
pm = rs.poisson(lam * depth).astype(np.uint32)
pm[:, 44] = 0                       # a peak without counts: no z-score
pm[:, 45] = 0
pm[group == "2", 45] = 1            # a peak present in one group only
starts_ = np.cumsum(rs.randint(600, 3000, size=n_p))
lengths = rs.choice([300, 501, 501, 501, 800, 1200], size=n_p)
peaks = [f"chr{1 + i % 3}:{int(s)}-{int(s + l)}" for i, (s, l) in enumerate(zip(starts_, lengths))]
order = rs.permutation(n_c)         # cells of the groups interleaved
pm, group = pm[order], group[order]
cells = [f"CELL{i:03d}" for i in range(n_c)]
xm = sp.csr_matrix(pm)
triplets(xm, m / "peak_matrix.tsv")
(m / "peaks.txt").write_text("\n".join(peaks) + "\n")
(m / "groups.txt").write_text("\n".join(group) + "\n")
peak_mat = ad.AnnData(X=xm, obs=pd.DataFrame({"group": group}, index=cells), var=pd.DataFrame(index=peaks))
count = aggregate_X(peak_mat, "group", normalize="RPKM")
z = zscore(np.log2(1 + count.X), axis=0)
sf = norm.sf(z)
mr = snap.tl.marker_regions(peak_mat, groupby="group", pvalue=0.01)
(m / "marker_groups.txt").write_text("\n".join(str(v) for v in count.obs_names) + "\n")
np.savetxt(m / "marker_z.tsv", z, fmt=G17, delimiter="\t")
np.savetxt(m / "marker_sf.tsv", sf, fmt=G17, delimiter="\t")
pd.DataFrame([(str(g), str(p)) for g, ps in mr.items() for p in list(ps)], columns=["group", "peak"]).to_csv(m / "markers.tsv", sep="\t", index=False)
# a second table at another threshold
mr2 = snap.tl.marker_regions(peak_mat, groupby="group", pvalue=0.2)
pd.DataFrame([(str(g), str(p)) for g, ps in mr2.items() for p in list(ps)], columns=["group", "peak"]).to_csv(m / "markers_p0.2.tsv", sep="\t", index=False)
m1, m2 = group == "0", group == "1"
res = snap.tl.diff_test(peak_mat, cell_group1=m1, cell_group2=m2)
res.to_pandas().to_csv(m / "difftest.tsv", sep="\t", index=False, float_format=G17)
res_pos = snap.tl.diff_test(peak_mat, cell_group1=m1, cell_group2=m2, features=[bool(i % 2 == 0) for i in range(n_p)], direction="positive")
res_pos.to_pandas().to_csv(m / "difftest_positive_even.tsv", sep="\t", index=False, float_format=G17)
np.savetxt(m / "group1.tsv", np.flatnonzero(m1), fmt="%d")
np.savetxt(m / "group2.tsv", np.flatnonzero(m2), fmt="%d")
print("markers: rows", sum(len(v) for v in mr.values()), "at 0.2:", sum(len(v) for v in mr2.values()), "diff_test rows", len(res), "positive/even", len(res_pos),
      "peaks without z", int(np.isnan(z).all(0).sum()))

# ---- motifs -----------------------------------------------------------------------------------------------
t = out / "motifs"
t.mkdir(parents=True, exist_ok=True)
widths = [6, 8, 9, 10, 11, 12, 14, 7]
pwms = []
with open(t / "motifs.meme", "w") as f:
    f.write("MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\nBackground letter frequencies\nA 0.25 C 0.25 G 0.25 T 0.25\n\n")
    for i, w in enumerate(widths):
        p = rs.dirichlet([0.35] * 4, size=w)
        p[p < 0.02] = 0.0               # exact zeros, as count matrices give
        p = p / p.sum(1, keepdims=True)
        f.write(f"MOTIF M{i:02d}.1 NAME{i}\n\nletter-probability matrix: alength= 4 w= {w} nsites= 20 E= 0\n")
        for r in p:
            f.write(" ".join(f"{v:.6f}" for v in r) + "\n")
        f.write("\n")
        pwms.append(p)
n_seq, length = 72, 180
seqs = []
for s in range(n_seq):
    letters = rs.choice(list("ACGT"), size=length, p=[0.3, 0.2, 0.2, 0.3])
    for i, p in enumerate(pwms):        # planted sites: more of motif i in the sequences of group i % 3
        if rs.rand() < (0.55 if (s % 3) == (i % 3) else 0.12):
            at = int(rs.randint(0, length - len(p)))
            site = [("ACGT")[int(np.argmax(r))] if rs.rand() < 0.9 else rs.choice(list("ACGT")) for r in p]
            if rs.rand() < 0.5:
                site = [{"A": "T", "C": "G", "G": "C", "T": "A"}[c] for c in reversed(site)]
            letters[at:at + len(p)] = site
    if s % 9 == 0:
        letters[20:26] = list("NNNNNN")
    seq = "".join(letters)
    if s % 4 == 0:
        seq = seq[:60] + seq[60:120].lower() + seq[120:]
    seqs.append(seq)
with open(t / "genome.fa", "w") as f:
    f.write(">chrT\n")
    whole = "".join(seqs)
    for i in range(0, len(whole), 60):
        f.write(whole[i:i + 60] + "\n")
region = [f"chrT:{i * length}-{(i + 1) * length}" for i in range(n_seq)]
groups = {"g0": [region[i] for i in range(n_seq) if i % 3 == 0], "g1": [region[i] for i in range(n_seq) if i % 3 == 1],
          "g10": [region[i] for i in range(n_seq) if i % 3 == 2][:20]}
pd.DataFrame([(g, p) for g, ps in groups.items() for p in ps], columns=["group", "region"]).to_csv(t / "regions.tsv", sep="\t", index=False)
motifs = snap.read_motifs(str(t / "motifs.meme"))
from pyfaidx import Fasta  # noqa: E402
from snapatac2._utils import fetch_seq  # noqa: E402
genome = Fasta(str(t / "genome.fa"), one_based_attributes=False)
all_regions = sorted(set(p for ps in groups.values() for p in ps))
fetched = [fetch_seq(genome, r) for r in all_regions]
with open(t / "sequences.tsv", "w") as f:
    for r, s in zip(all_regions, fetched):
        f.write(f"{r}\t{s}\n")
bound = np.array([mt.with_nucl_prob().exists(fetched) for mt in motifs], dtype=int)
np.savetxt(t / "bound.tsv", bound, fmt="%d", delimiter="")
rows = []
for i, mt in enumerate(motifs):
    sc = mt.with_nucl_prob()
    for j, s in enumerate(fetched):
        for pos, score in sc.find(s):
            rows.append((i, j, pos, score))
pd.DataFrame(rows, columns=["motif", "sequence", "start", "score"]).to_csv(t / "sites.tsv", sep="\t", index=False, float_format=G17)
res = snap.tl.motif_enrichment(motifs=motifs, regions=groups, genome_fasta=str(t / "genome.fa"))
for g, df in res.items():
    df.to_pandas().to_csv(t / f"motif_enrichment_{g}.tsv", sep="\t", index=False, float_format=G17)
(t / "genome.fa.fai").unlink(missing_ok=True)
print("motifs:", len(motifs), "sequences with a site per motif", bound.sum(1).tolist(), "forward sites", len(rows))

# ---- numeric ----------------------------------------------------------------------------------------------
u = out / "numeric"
u.mkdir(parents=True, exist_ok=True)
xs = np.array([0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.25, 7.5, 9.999, 10.0, 10.5, 37.0, 151.0, 2809.5, 5618.0, 23516.25, 1e6])
pd.DataFrame({"x": xs, "digamma": digamma(xs)}).to_csv(u / "digamma.tsv", sep="\t", index=False, float_format=G17)
sums = []
for n in (1, 7, 8, 9, 100, 128, 129, 300, 1000, 5618):
    v = np.random.RandomState(n).rand(n) * 3 - 1
    sums.append((n, float(np.sum(v))))
pd.DataFrame(sums, columns=["n", "sum"]).to_csv(u / "numpy_sums.tsv", sep="\t", index=False, float_format=G17)
cases = [(3, 50, 10, 12), (0, 50, 10, 12), (10, 50, 10, 12), (5, 1000, 100, 60), (20, 1000, 100, 60), (2, 13674, 300, 1200), (60, 13674, 300, 1200),
         (150, 13674, 2000, 900), (0, 660, 0, 60), (7, 660, 40, 60), (40, 100000, 5000, 400), (1, 72, 30, 24), (12, 72, 30, 24), (23, 72, 30, 24)]
pd.DataFrame([(k_, M, n, N, float(hypergeom.cdf(k_, M, n, N))) for k_, M, n, N in cases], columns=["k", "M", "n", "N", "cdf"]).to_csv(
    u / "hypergeom.tsv", sep="\t", index=False, float_format=G17)
pv = np.concatenate([rs.rand(30), [0.0, 1.0, 0.5, 0.5, 1e-12, 3e-5, 3e-5]])
pd.DataFrame({"p": pv, "adjusted": _p_adjust_bh(pv)}).to_csv(u / "bh.tsv", sep="\t", index=False, float_format=G17)
nl = 60
cov = np.log1p(rs.randint(200, 4000, size=nl).astype(float))
grp = (np.arange(nl) >= 34).astype(float)
yl = (rs.rand(nl) < 1 / (1 + np.exp(-(-6.0 + 0.7 * cov + 1.1 * grp)))).astype(float)
fits = {}
for name, Xl in (("reduced", cov.reshape((-1, 1))), ("full", np.column_stack([cov, grp]))):
    mdl = LogisticRegression(penalty=None, random_state=0, n_jobs=1, solver="lbfgs", warm_start=False, max_iter=1000).fit(Xl, yl)
    fits[name] = {"coef": [float(v) for v in mdl.coef_.ravel()], "intercept": float(mdl.intercept_[0]), "iterations": int(mdl.n_iter_[0]),
                  "loglik": float(-log_loss(yl, mdl.predict_proba(Xl), normalize=False))}
pd.DataFrame({"covariate": cov, "group": grp, "y": yl}).to_csv(u / "logistic.tsv", sep="\t", index=False, float_format=G17)
(u / "logistic.json").write_text(json.dumps(fits, indent=1) + "\n")
print("numeric written; logistic", fits)
