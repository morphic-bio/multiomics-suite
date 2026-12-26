"""Check the library's SnapATAC2 steps after the ATAC chain (include/msa/snapatac2_doublets.hpp,
snapatac2_markers.hpp, snapatac2_motifs.hpp, sklearn_mixture.hpp, sklearn_logistic.hpp) through the
probe msa_snapatac2_steps_probe.

The reference files in snapatac2_steps/ are what SnapATAC2 2.8.0 (scikit-learn 1.9.1, scipy 1.17.1,
numpy 1.26.4) returns for the made-up inputs in the same directory, every function at its
defaults; validation/snapatac2_compat/make_reference_steps.py wrote both.

Reproduced exactly (every value equal): the simulated pairs; the simulated rows among the
neighbours and the scores, on SnapATAC2's embedding and on the library's own; the k-means labels,
the iterations and the kept start of the mixture; the cells filter_doublets keeps; the order of
the groups and the rows of marker_regions; the features diff_test tests and their fold changes;
which sequences every motif is found in; the fold changes of motif_enrichment.
Reproduced to rounding (tolerances below): the embedding, the parameters of the mixture and the
probabilities (three sums of every iteration come from the BLAS in scikit-learn), the z-scores and
tail probabilities, the P values of diff_test (scikit-learn's fit stops at a tolerance, so its
log-likelihood depends on the path of the iteration, which is followed), the P values of
motif_enrichment.
"""
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd

probe, out = sys.argv[1], Path(sys.argv[2])
ref = Path(__file__).resolve().parent / "snapatac2_steps"
out.mkdir(parents=True, exist_ok=False)


def run(name, *args):
    p = subprocess.run([probe, f"out={out / name}"] + [str(a) for a in args], capture_output=True, text=True)
    assert p.returncode == 0, (name, p.stderr[-2000:])
    return out / name


def lines(path):
    return [l for l in Path(path).read_text().split("\n") if l]


def table(path):
    return pd.read_csv(path, sep="\t", float_precision="round_trip")


def raw_csr(path, n_rows, prefix):
    t = table(path)
    counts = np.bincount(t["row"].to_numpy(), minlength=n_rows)
    np.concatenate([[0], np.cumsum(counts)]).astype(np.int64).tofile(f"{prefix}_indptr.i64")
    t["col"].to_numpy().astype(np.int32).tofile(f"{prefix}_indices.i32")
    t["value"].to_numpy().astype(np.float32).tofile(f"{prefix}_data.f32")


def f64(path):
    return np.fromfile(path, dtype=np.float64)


def rel(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return float(np.max(np.abs(a - b) / np.maximum(np.abs(b), 1e-300)))


# ---- the doublet step ------------------------------------------------------------------------
d = ref / "doublets"
R = json.loads((d / "reference.json").read_text())
n, n_sim, seed = R["cells"], R["simulated"], R["seed"]
raw_csr(d / "counts.tsv", n, str(out / "counts"))
pairs = np.loadtxt(d / "pairs.tsv", dtype=np.int64)
got = np.fromfile(run("pairs", "mode=pairs", f"n={n}", f"seed={seed}") / "pairs.i64", dtype=np.int64).reshape((-1, 2))
assert np.array_equal(got, pairs), "simulated pairs"

emb = np.loadtxt(d / "embedding.tsv")
np.ascontiguousarray(emb).tofile(out / "embedding.f64")
sim_neigh = np.loadtxt(d / "sim_neighbours.tsv", dtype=np.int64)
obs, sim = np.loadtxt(d / "score_obs.tsv"), np.loadtxt(d / "score_sim.tsv")
s = run("scores", "mode=scores", f"emb={out / 'embedding.f64'}", f"n={n + n_sim}", f"d={emb.shape[1]}", f"n_obs={n}")
rec = json.loads((s / "record.json").read_text())["scores"]
assert rec["n_neighbors"] == R["n_neighbors"] and rec["k_adj"] == R["k_adj"], rec
assert np.array_equal(np.fromfile(s / "sim_neighbours.i64", dtype=np.int64), sim_neigh), "simulated rows among the neighbours"
assert np.array_equal(f64(s / "score_obs.f64"), obs) and np.array_equal(f64(s / "score_sim.f64"), sim), "scores"

prob = np.loadtxt(d / "probability.tsv")
kept = np.loadtxt(d / "kept.tsv", dtype=np.uint8)
obs.tofile(out / "score_obs.f64")
sim.tofile(out / "score_sim.f64")


def check_mixture(m, exact_scores):
    st = table(m / "mixture_starts.tsv")
    labels = np.fromfile(m / "kmeans_labels.u8", dtype=np.uint8).reshape((len(st), -1))
    expected_labels = lines(d / "kmeans_labels.txt")
    mix = R["mixture"]
    tol = 1e-9 if exact_scores else 1e-6
    for i, e in enumerate(mix["starts"]):
        assert "".join(str(int(v)) for v in labels[i]) == expected_labels[i], f"k-means labels of start {i}"
        assert int(st.loc[i, "kmeans_iterations"]) == e["kmeans_iterations"], f"k-means iterations of start {i}"
        assert int(st.loc[i, "iterations"]) == e["iterations"], f"iterations of start {i}: {st.loc[i, 'iterations']} vs {e['iterations']}"
        assert abs(st.loc[i, "lower_bound"] - e["lower_bound"]) < 1e-7, f"lower bound of start {i}"
        assert rel([st.loc[i, "mean_0"], st.loc[i, "mean_1"]], e["means"]) < tol, f"means of start {i}"
        assert rel([st.loc[i, "covariance_0"], st.loc[i, "covariance_1"]], e["covariances"]) < tol, f"covariances of start {i}"
    fit = {l.split("\t")[0]: [float(v) for v in l.split("\t")[1:]] for l in lines(m / "mixture_fit.tsv")}
    record = json.loads((m / "record.json").read_text())["mixture"]
    assert record["kept_start"] == mix["kept_start"] and record["iterations"] == mix["iterations"], record
    assert record["component_of_the_larger_mean"] == mix["doublet_component"]
    assert rel(fit["means"], mix["means"]) < tol and rel(fit["covariances"], mix["covariances"]) < tol and rel(fit["weights"], mix["weights"]) < tol
    assert rel(fit["mean_prior"], [mix["mean_prior"]]) < 1e-13 and rel(fit["covariance_prior"], [mix["covariance_prior"]]) < 1e-12
    p = f64(m / "probability.f64")
    assert np.abs(p - prob).max() < tol, f"probabilities differ by {np.abs(p - prob).max()}"
    assert np.array_equal(np.fromfile(m / "kept.u8", dtype=np.uint8), kept), "cells kept"


check_mixture(run("mixture", "mode=mixture", f"sim={out / 'score_sim.f64'}", f"obs={out / 'score_obs.f64'}", f"seed={seed}"), True)

w = run("whole", "mode=scrublet", f"x={out / 'counts'}", f"n_cols={R['features']}", f"seed={seed}")
assert np.array_equal(np.fromfile(w / "pairs.i64", dtype=np.int64).reshape((-1, 2)), pairs)
ev = f64(w / "merged_eigenvalues.f64")
assert ev.size == R["components"], f"components {ev.size}"
assert rel(ev, np.loadtxt(d / "eigenvalues.tsv")) < 1e-10, "eigenvalues of the stacked matrix"
E = f64(w / "merged_embedding.f64").reshape((-1, ev.size))
sign = np.sign((E * emb).sum(0))
assert np.abs(E * sign - emb).max() < 1e-9, f"embedding differs by {np.abs(E * sign - emb).max()}"
assert np.array_equal(np.fromfile(w / "sim_neighbours.i64", dtype=np.int64), sim_neigh), "neighbours on the library's own embedding"
assert np.array_equal(f64(w / "score_obs.f64"), obs) and np.array_equal(f64(w / "score_sim.f64"), sim)
check_mixture(w, True)
assert int((kept == 0).sum()) == R["removed"] and R["removed"] > 0
w4 = run("whole_threads4", "mode=scrublet", f"x={out / 'counts'}", f"n_cols={R['features']}", f"seed={seed}", "threads=4")
for name in ("probability.f64", "kept.u8", "sim_neighbours.i64", "merged_embedding.f64"):
    assert (w4 / name).read_bytes() == (w / name).read_bytes(), f"four threads: {name} differs"

# ---- marker_regions --------------------------------------------------------------------------
m = ref / "markers"
groups = lines(m / "groups.txt")
peaks = lines(m / "peaks.txt")
raw_csr(m / "peak_matrix.tsv", len(groups), str(out / "peak_matrix"))
mk = run("markers", "mode=markers", f"x={out / 'peak_matrix'}", f"n_cols={len(peaks)}", f"peaks={m / 'peaks.txt'}", f"groups={m / 'groups.txt'}")
order = lines(m / "marker_groups.txt")
assert lines(mk / "groups.txt") == order, "order of the groups"
z = f64(mk / "z.f64").reshape((len(order), -1))
z_ref = np.loadtxt(m / "marker_z.tsv")
assert np.array_equal(np.isnan(z), np.isnan(z_ref)) and np.isnan(z_ref).any(), "features without a z-score"
ok = ~np.isnan(z_ref)
assert np.abs(z[ok] - z_ref[ok]).max() < 1e-12, f"z-scores differ by {np.abs(z[ok] - z_ref[ok]).max()}"
sf = f64(mk / "sf.f64").reshape((len(order), -1))
assert rel(sf[ok], np.loadtxt(m / "marker_sf.tsv")[ok]) < 1e-12, "tail probabilities"
expected = pd.read_csv(m / "markers.tsv", sep="\t", dtype=str)
assert len(expected) > 0 and pd.read_csv(mk / "markers.tsv", sep="\t", dtype=str).equals(expected), "marker rows"
mk2 = run("markers_p0.2", "mode=markers", f"x={out / 'peak_matrix'}", f"n_cols={len(peaks)}", f"peaks={m / 'peaks.txt'}",
          f"groups={m / 'groups.txt'}", "pvalue=0.2")
assert pd.read_csv(mk2 / "markers.tsv", sep="\t", dtype=str).equals(pd.read_csv(m / "markers_p0.2.tsv", sep="\t", dtype=str)), "marker rows at 0.2"

# ---- diff_test -------------------------------------------------------------------------------
np.loadtxt(m / "group1.tsv", dtype=np.int64).tofile(out / "group1.i64")
np.loadtxt(m / "group2.tsv", dtype=np.int64).tofile(out / "group2.i64")


def check_difftest(name, expected_file, *extra):
    dt = run(name, "mode=difftest", f"x={out / 'peak_matrix'}", f"n_cols={len(peaks)}", f"group1={out / 'group1.i64'}",
             f"group2={out / 'group2.i64'}", f"names={m / 'peaks.txt'}", *extra)
    got_t, exp_t = table(dt / "difftest.tsv"), table(expected_file)
    assert len(exp_t) > 0 and set(got_t["feature name"]) == set(exp_t["feature name"]), f"{name}: tested features"
    j = exp_t.merge(got_t, on="feature name", suffixes=("_s", "_l"))
    assert np.abs(j["log2(fold_change)_l"] - j["log2(fold_change)_s"]).max() < 1e-12, f"{name}: fold changes"
    assert rel(j["p-value_l"], j["p-value_s"]) < 1e-6, f"{name}: P values differ by {rel(j['p-value_l'], j['p-value_s'])} (relative)"
    assert rel(j["adjusted p-value_l"], j["adjusted p-value_s"]) < 1e-6, f"{name}: adjusted P values"
    assert (got_t["status_reduced"] == 0).all() and (got_t["status_full"] == 0).all(), f"{name}: a fit did not converge"
    return dt


check_difftest("difftest", m / "difftest.tsv")
np.arange(0, len(peaks), 2, dtype=np.int64).tofile(out / "even.i64")
check_difftest("difftest_positive_even", m / "difftest_positive_even.tsv", f"features={out / 'even.i64'}", "direction=positive")
t4 = run("difftest_threads4", "mode=difftest", f"x={out / 'peak_matrix'}", f"n_cols={len(peaks)}", f"group1={out / 'group1.i64'}",
         f"group2={out / 'group2.i64'}", f"names={m / 'peaks.txt'}", "threads=4")
assert (t4 / "difftest.tsv").read_bytes() == (out / "difftest" / "difftest.tsv").read_bytes(), "diff_test on four threads"

# ---- the motif scanner and motif_enrichment --------------------------------------------------
t = ref / "motifs"
mo = run("motifs", "mode=motifs", f"meme={t / 'motifs.meme'}", f"seqs={t / 'sequences.tsv'}", f"regions={t / 'regions.tsv'}")
bound_ref = np.array([[int(c) for c in l] for l in lines(t / "bound.tsv")], dtype=bool)
n_motifs, n_seq = bound_ref.shape
bound = np.unpackbits(np.fromfile(mo / "bound.u8", dtype=np.uint8).reshape((n_motifs, -1)), axis=1)[:, :n_seq].astype(bool)
assert np.array_equal(bound, bound_ref) and bound_ref.any(), f"sequences with a site: {int((bound != bound_ref).sum())} entries differ"
thr = f64(mo / "thresholds.f64")
sites = table(t / "sites.tsv")
assert len(sites) > 0 and (sites["score"].to_numpy() >= thr[sites["motif"].to_numpy()]).all(), "a site of SnapATAC2 is below the threshold"
n_tables = 0
for path in sorted(t.glob("motif_enrichment_*.tsv")):
    e, g = table(path), table(mo / path.name)
    assert [i.split(" ")[0] for i in e["id"]] == [i.split(" ")[0] for i in g["id"]]
    fa, fb = g["log2(fold change)"].to_numpy(float), e["log2(fold change)"].to_numpy(float)
    # equal bit for bit with the C library the reference was written with; one unit in the last place is
    # allowed for another library's log2
    finite = np.isfinite(fa) & np.isfinite(fb)
    assert np.array_equal(fa[~finite], fb[~finite]), f"{path.name}: infinite fold changes"
    assert np.all(np.abs(fa[finite] - fb[finite]) <= 4e-16 * np.abs(fb[finite])), f"{path.name}: fold changes"
    pa, pb = g["p-value"].to_numpy(float), e["p-value"].to_numpy(float)
    assert np.all(np.abs(pa - pb) <= 1e-13 + 1e-10 * pb), f"{path.name}: P values differ by {np.abs(pa - pb).max()}"
    qa, qb = g["adjusted p-value"].to_numpy(float), e["adjusted p-value"].to_numpy(float)
    assert np.all(np.abs(qa - qb) <= 1e-12 + 1e-10 * qb), f"{path.name}: adjusted P values"
    n_tables += 1
assert n_tables == 3
mo4 = run("motifs_threads4", "mode=motifs", f"meme={t / 'motifs.meme'}", f"seqs={t / 'sequences.tsv'}", f"regions={t / 'regions.tsv'}", "threads=4")
for path in sorted(mo.glob("*")):
    if path.name != "record.json":
        assert (mo4 / path.name).read_bytes() == path.read_bytes(), f"motifs on four threads: {path.name}"

# ---- small pieces against the packages' values -----------------------------------------------
u = ref / "numeric"
dg = table(u / "digamma.tsv")
dg["x"].to_numpy(float).tofile(out / "digamma_x.f64")
assert rel(f64(run("digamma", "mode=digamma", f"x={out / 'digamma_x.f64'}") / "digamma.f64"), dg["digamma"]) < 5e-15, "digamma"
for _, row in table(u / "numpy_sums.tsv").iterrows():
    k = int(row["n"])
    (np.random.RandomState(k).rand(k) * 3 - 1).tofile(out / f"sum_{k}.f64")
    assert f64(run(f"sum_{k}", "mode=sum", f"x={out / f'sum_{k}.f64'}") / "sum.f64")[0] == row["sum"], f"numpy's sum of {k} values"
hg = table(u / "hypergeom.tsv")
hg[["k", "M", "n", "N"]].to_csv(out / "hypergeom_cases.tsv", sep=" ", index=False, header=False)
hgo = pd.read_csv(run("hypergeom", "mode=hypergeom", f"cases={out / 'hypergeom_cases.tsv'}") / "hypergeom.tsv", sep="\t", header=None,
                  float_precision="round_trip")
assert np.all(np.abs(hgo[4].to_numpy() - hg["cdf"].to_numpy()) <= 1e-15 + 1e-12 * hg["cdf"].to_numpy()), "hypergeometric distribution function"
bh = table(u / "bh.tsv")
bh["p"].to_numpy(float).tofile(out / "bh_p.f64")
assert np.array_equal(f64(run("bh", "mode=bh", f"p={out / 'bh_p.f64'}") / "bh.f64"), bh["adjusted"].to_numpy(float)), "Benjamini-Hochberg"
lg = table(u / "logistic.tsv")
fits = json.loads((u / "logistic.json").read_text())
lg["y"].to_numpy(float).tofile(out / "logistic_y.f64")
for name, columns in (("reduced", ["covariate"]), ("full", ["covariate", "group"])):
    np.ascontiguousarray(lg[columns].to_numpy(float)).tofile(out / f"logistic_{name}.f64")
    o = dict(l.split("\t") for l in lines(run(f"logistic_{name}", "mode=logistic", f"x={out / f'logistic_{name}.f64'}", f"p={len(columns)}",
                                              f"y={out / 'logistic_y.f64'}") / "logistic.tsv"))
    e = fits[name]
    assert int(o["iterations"]) == e["iterations"], f"logistic {name}: iterations {o['iterations']} vs {e['iterations']}"
    assert rel([float(o[f"coef{k}"]) for k in range(len(columns))] + [float(o["intercept"])], e["coef"] + [e["intercept"]]) < 1e-8, f"logistic {name}"
    assert abs(float(o["loglik"]) - e["loglik"]) < 1e-9, f"logistic {name}: log-likelihood"
print("snapatac2_steps: ok")
