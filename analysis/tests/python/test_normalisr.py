"""Full RNA pipeline, including a correlated adjustment target that is never tested.

Pass --reference to check every eligible pair with Normalisr 1.0.0 installed.
Use --r-reference as well to compare against ordinary R and limma QR fits.
The standard suite test needs no Normalisr installation.
"""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
from scipy import sparse

exe, base = sys.argv[1:3]
Path(base).mkdir(parents=True, exist_ok=True)
md.set_options(pull_on_update=False)


def reference(counts, groups, batch, numeric, joint):
    from normalisr.normalisr import lcpm, scaling_factor, normcov, compute_var, normvar, de
    raw = counts.T.astype(np.int64)
    t, _, _, tech = lcpm(raw, nth=1)
    c = normcov(np.vstack([numeric, batch, tech]))
    w = compute_var(t, c)
    y, z = normvar(t, c, w, scaling_factor(raw), nth=1)
    p, beta, *_ = de(groups, y, z, single=4 if joint else 0, nth=1)
    if "--r-reference" in sys.argv:
        np.savetxt(root / "design.tsv", np.vstack([z, groups]).T)
        np.savetxt(root / "expression.tsv", y.T)
        subprocess.run(["Rscript", "--vanilla", Path(__file__).with_name("normalisr_ols_reference.R"),
                        root, "covariate" if joint else "ignore"], check=True)
    return beta, p


with tempfile.TemporaryDirectory(dir=base) as tmp:
    root = Path(tmp)
    rng = np.random.default_rng(102)
    n = 192
    cells = [f"c{i}" for i in range(n)]
    genes = ["A"] + [f"G{i}" for i in range(1, 24)]
    numeric = rng.normal(size=n)
    batch = (np.arange(n) % 3 == 0).astype(float)
    a1, a2, nt = rng.random((3, n)) < .26
    a = a1 | a2
    b = rng.random(n) < np.where(a, .72, .19)
    groups = np.array([a, b, nt], dtype=float)
    ids = ["a1", "a2", "b", "nt", "unused"]
    calls = ["|".join(i for i, flag in zip(ids, row) if flag) for row in zip(a1, a2, b, nt)]
    intensity = np.exp(.31 * numeric + .28 * batch)[:, None] * np.linspace(.4, 3., len(genes))
    intensity[:, 0] *= np.exp(.8 * a)
    intensity[:, 1] *= np.exp(.9 * b)
    counts = rng.poisson(intensity)
    rna = ad.AnnData(sparse.csr_matrix(np.column_stack([counts, np.zeros(n)]).astype(np.float32)),
                     obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=genes + ["empty"]))
    rna.layers["counts"] = rna.X.copy()
    guide = ad.AnnData(sparse.csr_matrix((n, len(ids)), dtype=np.float32),
                       obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=ids))
    m = md.MuData({"rna": rna, "guide": guide})
    labels = ["|".join(i for i, flag in zip(["A", "B", "NT"], row) if flag) for row in groups.T]
    m.obs = pd.DataFrame({"guide_call": calls, "guide_target": labels,
                          "guide_count": [len(c.split("|")) if c else 0 for c in calls],
                          "capture": np.where(batch, "Y", "X"),
                          "numeric": numeric}, index=cells)
    source = root / "data.h5mu"
    m.write_h5mu(source)
    guides, targets = root / "guides.tsv", root / "targets.tsv"
    guides.write_text("id\ttarget\tnon_targeting\na1\tA\t0\na2\tA\t0\nb\tB\t0\nnt\tNT\t1\nunused\tU\t0\n")
    targets.write_text("target\tkind\nA\tdiscovery\nNT\tnegative\n")

    def run(name, *extra, command="association", fail=None, moi="high", threads=2):
        out = root / name
        args = ["--targets", targets] if command == "association" else ["--modality", "rna", "--guide-calls-column", "guide_call"]
        proc = subprocess.run([exe, command, "--input", source, "--guides", guides, "--out-dir", out,
                               "--method", "normalisr", "--moi", moi, "--covariates", "numeric",
                               "--threads", str(threads), *args, *extra], capture_output=True, text=True)
        if fail:
            assert proc.returncode and fail in proc.stderr, proc.stderr
        else:
            assert proc.returncode == 0, proc.stderr
            return out

    def tables(out):
        return pd.concat([pd.read_csv(out / name / "tables" / (name + ".tsv"), sep="\t")
                          for name in ["association_rna", "association_rna_positive"]], ignore_index=True)

    for mode in ("covariate", "ignore"):
        joint = mode == "covariate"
        dest = run(mode, *([] if joint else ["--normalisr-mode", mode]))
        record = json.loads((dest / "association_rna/run_record.json").read_text())
        params = record["params"]["resolved"]
        assert params["normalisr"]["mode"] == mode and params["batch_covariate"] == "capture"
        assert params["normalisr"]["variable_targets"] == ["A", "B", "NT"]
        assert params["normalisr"]["constant_targets_excluded"] == ["U"]
        assert params["normalisr"]["normalization_features"] == len(genes)
        results = tables(dest)
        assert len(results) == 2 * len(genes) and results.test_valid.all()
        assert (results.draws == 0).all() and (results.n_cells == n).all()
        assert (results.kind == "positive").sum() == 1
        for _, family in results.groupby("kind"):
            ordered = family.sort_values("p_value")
            raw = ordered.p_value.to_numpy() * len(ordered) / np.arange(1, len(ordered) + 1)
            np.testing.assert_allclose(ordered.p_adj_bh, np.minimum.accumulate(raw[::-1])[::-1])
        # Frozen Normalisr 1.0.0 results for three main pairs and the positive control.
        frozen = ([[.5643870569310989, .04621316753213623], [.1435207942453852, .5375499692983357],
                   [.19020562566258065, .3876971620953884], [.3849034301169687, .19726516584887416]]
                  if joint else
                  [[.6665071010960204, .0213545450908595], [.5190994232670058, .008360107302092244],
                   [.2863238389381955, .20550618931994025], [.750281448363075, .002982714553003629]])
        sample = results.set_index(["target", "feature_id"]).loc[[("NT", "A"), ("A", "G1"), ("NT", "G1"), ("A", "A")]]
        np.testing.assert_allclose(sample[["coefficient", "p_value"]], frozen, rtol=1e-7, atol=1e-10)
        if "--reference" in sys.argv or "--r-reference" in sys.argv:
            beta, p = reference(counts, groups, batch, numeric, joint)
            observed = results[["coefficient", "p_value"]].to_numpy()
            expected = []
            for row in results.itertuples():
                j, k = (0 if row.target == "A" else 2), genes.index(row.feature_id)
                expected.append([beta[j, k], p[j, k]])
            print(mode, "Normalisr max abs differences in coefficient and P", np.abs(observed - expected).max(axis=0))
            np.testing.assert_allclose(observed, expected, rtol=1e-7, atol=1e-10)
            if "--r-reference" in sys.argv:
                r_expected = np.loadtxt(root / "ols.tsv")
                rows = results.set_index(["target", "feature_id"]).loc[
                    pd.MultiIndex.from_product([["A", "NT"], genes])]
                actual = rows[["coefficient", "standard_error", "p_value"]].to_numpy()
                print(mode, "R and limma max abs differences in coefficient, SE and P",
                      np.abs(actual - r_expected).max(axis=0))
                np.testing.assert_allclose(actual, r_expected, rtol=1e-7, atol=1e-10)
        if joint:
            repeated = run("serial", "--normalisr-mode", mode, threads=1)
            pd.testing.assert_frame_equal(results, tables(repeated), check_exact=True)
            joint_rows = results
    # Exercise the report using the same cells and actual stage output.
    (root / "covariate").rename(root / "association")
    subprocess.run([exe, "run", "--input-h5mu", source, "--out-dir", root / "run",
                    "--cell-filter", "none", "--doublets", "none", "--threads", "1", "--seed", "3"],
                   check=True, stdout=subprocess.DEVNULL)
    subprocess.run([exe, "report", "--analysis-dir", root, "--out-dir", root / "report"],
                   check=True, stdout=subprocess.DEVNULL)
    html = (root / "report/index.html").read_text()
    assert "Normalisr coefficient in log2 units" in html
    assert "conditional resampling" not in html and "log2 ratio of mean counts" not in html
    pairs = root / "pairs.tsv"
    pairs.write_text("feature\ttarget\tkind\nG1\tA\tdiscovery\nempty\tA\tdiscovery\nmissing\tA\tdiscovery\n")
    out = run("list", "--pairs", pairs, command="differential")
    df = pd.read_csv(out / "tables/normalisr.tsv", sep="\t")
    assert df.fit_status.tolist() == ["ok", "failed_pair_qc", "missing_feature"]
    assert df.p_adj_bh.isna().tolist() == [False, True, True]
    assert df.p_value[0] == df.p_adj_bh[0] == joint_rows.query("target == 'A' and feature_id == 'G1'").p_value.iloc[0]
    assert (out / "analysis.h5mu").exists()
    run("low", moi="low", fail="high MOI")
    run("atac", "--modalities", "atac", fail="RNA only")
    run("bad", "--normalisr-mode", "anything", fail="covariate or ignore")
    run("other", "--association-compat", "sceptre", fail="SCEPTRE preset")

    # Duplicate an adjustment target, then the tested one. A duplicate nuisance
    # should leave the estimate intact. An unidentifiable effect must be flagged.
    guides.write_text(guides.read_text().replace("unused\tU\t0", "unused\tD\t0"))
    for copy_name, mask in [("nuisance", b), ("target", a)]:
        m.obs["guide_call"] = [call + ("|unused" if on else "") for call, on in zip(calls, mask)]
        source = root / (copy_name + ".h5mu")
        m.write_h5mu(source)
        out = run(copy_name, "--pairs", pairs, command="differential")
        aliased = pd.read_csv(out / "tables/normalisr.tsv", sep="\t")
        if copy_name == "nuisance":
            np.testing.assert_allclose(aliased.loc[0, ["p_value", "coefficient", "standard_error"]].astype(float),
                                       df.loc[0, ["p_value", "coefficient", "standard_error"]].astype(float),
                                       rtol=1e-7, atol=1e-10)
        else:
            assert aliased.fit_status[0] == "aliased_target" and not aliased.test_valid[0]
            assert np.isnan(aliased.p_value[0]) and aliased.p_adj_bh[0] == 1
