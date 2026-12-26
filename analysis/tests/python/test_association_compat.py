"""--association-compat sceptre: the settings it resolves, one set of resamples per target, results
that do not depend on the thread count, single options over the set, the refusals, and an
unchanged default."""
import hashlib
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


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


with tempfile.TemporaryDirectory(dir=base) as temporary:
    root = Path(temporary)
    rng = np.random.default_rng(47)
    n = 500
    cells = [f"c{i}" for i in range(n)]
    calls = ["a1"] * 120 + ["b1"] * 100 + ["nt1"] * 140 + ["nt2"] * 100 + [""] * 40
    has_a = np.array([c == "a1" for c in calls])
    genes = ["A", "G1", "G2", "DUP1", "DUP2"]
    x = rng.poisson(5, size=(n, len(genes))).astype(np.float32)
    x[:, 0] = rng.poisson(np.where(has_a, 1.5, 5))  # the knockdown of A's own gene
    x[:, 4] = x[:, 3]                               # two features with the same counts
    rna = ad.AnnData(sparse.csr_matrix(x), obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=genes))
    rna.layers["counts"] = rna.X.copy()
    guide_ids = ["a1", "b1", "nt1", "nt2"]
    guide_counts = np.zeros((n, len(guide_ids)), dtype=np.float32)
    for i, call in enumerate(calls):
        if call:
            guide_counts[i, guide_ids.index(call)] = 3 + i % 7
    guide = ad.AnnData(sparse.csr_matrix(guide_counts), obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=guide_ids))
    m = md.MuData({"rna": rna, "guide": guide})
    m.obs = pd.DataFrame({"guide_call": calls, "arm": ["t" if c == "a1" else "c" for c in calls]}, index=cells)
    source = root / "input.h5mu"
    m.write_h5mu(source)
    zero_guide = ad.AnnData(sparse.csr_matrix((n, len(guide_ids)), dtype=np.float32),
                            obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=guide_ids))
    without_counts = md.MuData({"rna": rna, "guide": zero_guide})
    without_counts.obs = m.obs.copy()
    without_counts.write_h5mu(root / "zero_guides.h5mu")
    # High MOI: some cells carry two guides.
    high_calls = list(calls)
    high_counts = guide_counts.copy()
    for i in range(0, 200, 2):
        second = "nt1" if calls[i] != "nt1" else "b1"
        high_calls[i] = calls[i] + "|" + second
        high_counts[i, guide_ids.index(second)] = 4
    high_guide = ad.AnnData(sparse.csr_matrix(high_counts), obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=guide_ids))
    high_object = md.MuData({"rna": rna, "guide": high_guide})
    high_object.obs = pd.DataFrame({"guide_call": high_calls}, index=cells)
    high_object.write_h5mu(root / "high.h5mu")
    guides = root / "guides.tsv"
    guides.write_text("id\ttarget\tnon_targeting\na1\tA\t0\nb1\tB\t0\nnt1\tNT1\t1\nnt2\tNT2\t1\n")
    targets = root / "targets.tsv"
    targets.write_text("target\tkind\nA\tdiscovery\nB\tdiscovery\nNT1\tnegative\nNT2\tnegative\n")

    def association(name, *extra, expect_error=None, data=source):
        p = subprocess.run([exe, "association", "--input", str(data), "--guides", str(guides), "--targets", str(targets),
                            "--out-dir", str(root / name), "--seed", "3", *extra], capture_output=True, text=True)
        if expect_error:
            assert p.returncode != 0 and expect_error in p.stderr, p.stderr
            return None
        assert p.returncode == 0, p.stderr
        return json.loads((root / name / "run_record.json").read_text())

    def differential(name, *extra, expect_error=None, data=source):
        p = subprocess.run([exe, "differential", "--input", str(data), "--out-dir", str(root / name), "--method", "sceptre",
                            "--test-id", "t", "--modality", "rna", "--guides", str(guides), "--guide-calls-column", "guide_call",
                            "--targets", str(targets), "--write-object", "no", "--seed", "3", "--threads", "2", *extra],
                           capture_output=True, text=True)
        if expect_error:
            assert p.returncode != 0 and expect_error in p.stderr, p.stderr
            return None
        assert p.returncode == 0, p.stderr
        return json.loads((root / name / "run_record.json").read_text())["params"]["resolved"]["sceptre"], \
            json.loads((root / name / "run_record.json").read_text())["params"]["resolved"]

    table = lambda name: root / name / "association_rna/tables/association_rna.tsv"

    # The default: no key of the set in the record, independent draws, the strict check.
    default = association("default", "--moi", "low", "--threads", "2")
    par = default["params"]["resolved"]
    assert "association_compat" not in par and "reuse_draws" not in par and par["fit_check"] == "strict"
    inner = json.loads((root / "default/association_rna/run_record.json").read_text())["params"]["resolved"]
    assert "association_compat" not in inner["sceptre"] and inner["sceptre"]["reuse_draws"] is False
    assert inner["design_columns"] == ["intercept", "log_depth"]
    assert "--association-compat" not in default["results"]["tests"]["association_rna"]["argv"]
    assert default["results"]["tests"]["association_rna_positive"]["fixed_budgets"] is True
    # An explicit none is the default's table.
    none = association("none", "--moi", "low", "--threads", "2", "--association-compat", "none")
    assert none["params"]["resolved"]["association_compat"] == "none"
    assert digest(table("default")) == digest(table("none"))

    # The set at low MOI, for every family.
    legacy = association("sceptre", "--moi", "low", "--threads", "2", "--association-compat", "sceptre")
    par = legacy["params"]["resolved"]
    assert par["association_compat"] == "sceptre" and par["reuse_draws"] is True and par["fit_check"] == "ks"
    assert par["confirmation_rule"].startswith("none") and par["positive_family"] == "the settings of the other families"
    summary = json.loads((root / "sceptre/association_summary.json").read_text())
    assert summary["association_compat"] == "sceptre" and summary["reuse_draws"] is True
    for name in ("association_rna", "association_rna_positive"):
        test = legacy["results"]["tests"][name]
        assert test["fixed_budgets"] is False and "--approximation" not in test["argv"] and "--fit-check" not in test["argv"]
        assert test["argv"][test["argv"].index("--association-compat") + 1] == "sceptre"
        resolved = json.loads((root / "sceptre" / name / "run_record.json").read_text())["params"]["resolved"]
        s = resolved["sceptre"]
        assert s["association_compat"] == "sceptre" and s["reuse_draws"] is True and s["null_model"] == "sceptre"
        assert s["fit_check"] == "ks" and s["confirm_draws"] == 0 and s["screen"] == 0
        assert s["sequential_screen"] is False and s["early_stop_p"] == 0 and s["approximation"] is True
        assert s["side"] == "both" and s["integration"] == "union" and s["alpha"] == 0.1 and s["min_nonzero"] == 7
        assert resolved["design_columns"] == ["intercept", "log_depth", "log_detected"]

    # One set of resamples per target: two features with the same counts get the same p-value
    # against a target under the set, and not with independent draws.
    def duplicates(name):
        t = pd.read_csv(table(name), sep="\t").set_index(["target", "feature_id"])
        return [(t.loc[(k, "DUP1"), "p_value"], t.loc[(k, "DUP2"), "p_value"]) for k in ("A", "B", "NT1", "NT2")]
    assert all(a == b for a, b in duplicates("sceptre"))
    assert any(a != b for a, b in duplicates("default"))

    # Repeats and thread counts.
    association("sceptre_again", "--moi", "low", "--threads", "2", "--association-compat", "sceptre")
    association("sceptre_t1", "--moi", "low", "--threads", "1", "--association-compat", "sceptre")
    association("sceptre_t4", "--moi", "low", "--threads", "4", "--association-compat", "sceptre")
    for name in ("sceptre_again", "sceptre_t1", "sceptre_t4"):
        assert digest(table("sceptre")) == digest(table(name)), name

    # High MOI: complement controls, conditional resampling, the guide covariates.
    high = association("high", "--moi", "high", "--threads", "2", "--association-compat", "sceptre", data=root / "high.h5mu")
    resolved = json.loads((root / "high/association_rna/run_record.json").read_text())["params"]["resolved"]
    assert resolved["sceptre"]["crt"] is True and resolved["sceptre"]["reuse_draws"] is True and "draw_cache_bytes" in resolved["sceptre"]
    assert resolved["design_columns"] == ["intercept", "log_depth", "log_detected", "log_guide_detected", "log_guide_depth"]
    assert high["results"]["pairs_tested"] > 0
    assert "design_columns_left_out" not in resolved
    association("high_t1", "--moi", "high", "--threads", "1", "--association-compat", "sceptre", data=root / "high.h5mu")
    assert digest(table("high")) == digest(table("high_t1"))
    # With at most one guide per cell the number of guides is constant: that column is left out.
    association("high_constant", "--moi", "high", "--threads", "2", "--association-compat", "sceptre")
    resolved = json.loads((root / "high_constant/association_rna/run_record.json").read_text())["params"]["resolved"]
    assert resolved["design_columns"] == ["intercept", "log_depth", "log_detected", "log_guide_depth"]
    assert resolved["design_columns_left_out"] == ["log_guide_detected"]
    # With the same count for every call, guide UMIs are the number of guides plus a constant.
    flat_calls = [c or "nt2" for c in high_calls]
    flat_counts = (high_counts > 0).astype(np.float32) * 5
    flat_counts[[i for i, c in enumerate(high_calls) if not c], guide_ids.index("nt2")] = 5
    flat = md.MuData({"rna": rna, "guide": ad.AnnData(sparse.csr_matrix(flat_counts),
                                                      obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=guide_ids))})
    flat.obs = pd.DataFrame({"guide_call": flat_calls}, index=cells)
    flat.write_h5mu(root / "flat.h5mu")
    association("high_flat", "--moi", "high", "--threads", "2", "--association-compat", "sceptre", data=root / "flat.h5mu")
    resolved = json.loads((root / "high_flat/association_rna/run_record.json").read_text())["params"]["resolved"]
    assert resolved["design_columns"] == ["intercept", "log_depth", "log_detected", "log_guide_detected"]
    assert resolved["design_columns_left_out"] == ["log_guide_depth"]
    association("high_zero", "--moi", "high", "--association-compat", "sceptre", data=root / "zero_guides.h5mu",
                expect_error="needs guide counts")

    # A single option given with the set wins.
    s, r = differential("single", "--moi", "low", "--association-compat", "sceptre", "--fit-check", "strict", "--screen", "0.02",
                        "--reuse-draws", "no", "--log-detected", "no")
    assert s["fit_check"] == "strict" and s["screen"] == 0.02 and s["reuse_draws"] is False
    assert s["confirm_draws"] == 0 and s["null_model"] == "sceptre" and r["design_columns"] == ["intercept", "log_depth"]
    s, _ = differential("reuse_only", "--moi", "low", "--reuse-draws", "yes")
    assert s["reuse_draws"] is True and s["fit_check"] == "strict" and s["screen"] == 0.02 and "association_compat" not in s

    # Several captures: the capture is the batch term of the set, and only of the set.
    def with_obs(name, **columns):
        x = md.MuData({"rna": rna, "guide": guide})
        x.obs = m.obs.assign(**columns)
        x.write_h5mu(root / name)
        return root / name
    two = with_obs("two_captures.h5mu", capture=[f"c{i % 2}" for i in range(n)], lane=[f"l{i % 3 == 0}" for i in range(n)])
    one = with_obs("one_capture.h5mu", capture=["c0"] * n)
    pooled = association("pooled", "--moi", "low", "--threads", "2", "--association-compat", "sceptre", data=two)
    inner = json.loads((root / "pooled/association_rna/run_record.json").read_text())["params"]["resolved"]
    assert inner["batch_covariate"] == "capture" and inner["factor_reference_levels"]["capture"] == "c0"
    assert inner["design_columns"] == ["intercept", "capture=c1", "log_depth", "log_detected"]
    association("pooled_t1", "--moi", "low", "--threads", "1", "--association-compat", "sceptre", data=two)
    assert digest(table("pooled")) == digest(table("pooled_t1"))
    _, explicit = differential("pooled_explicit", "--moi", "low", "--association-compat", "sceptre", "--factor-covariates", "capture", data=two)
    _, automatic = differential("pooled_automatic", "--moi", "low", "--association-compat", "sceptre", data=two)
    assert "batch_covariate" not in explicit and automatic["batch_covariate"] == "capture"
    assert explicit["design_columns"] == automatic["design_columns"]
    assert digest(root / "pooled_explicit/tables/t.tsv") == digest(root / "pooled_automatic/tables/t.tsv")
    _, replaced = differential("pooled_replaced", "--moi", "low", "--association-compat", "sceptre", "--factor-covariates", "lane", data=two)
    assert "batch_covariate" not in replaced and replaced["design_columns"] == ["intercept", "lane=lTrue", "log_depth", "log_detected"]
    association("one_capture", "--moi", "low", "--threads", "2", "--association-compat", "sceptre", data=one)
    inner = json.loads((root / "one_capture/association_rna/run_record.json").read_text())["params"]["resolved"]
    assert "batch_covariate" not in inner and inner["design_columns"] == ["intercept", "log_depth", "log_detected"]
    assert digest(table("one_capture")) == digest(table("sceptre"))
    association("pooled_default", "--moi", "low", "--threads", "2", data=two)
    inner = json.loads((root / "pooled_default/association_rna/run_record.json").read_text())["params"]["resolved"]
    assert "batch_covariate" not in inner and inner["design_columns"] == ["intercept", "log_depth"]
    assert digest(table("pooled_default")) == digest(table("default"))

    # Refusals.
    differential("no_nt_crt", "--moi", "low", "--resampling-mechanism", "crt", "--association-compat", "sceptre",
                 expect_error="cannot share draws")
    differential("no_nt_crt2", "--moi", "low", "--resampling-mechanism", "crt", "--reuse-draws", "yes",
                 expect_error="cannot share draws")
    differential("bad", "--moi", "low", "--association-compat", "r", expect_error="--association-compat must be")
    association("bad_association", "--moi", "low", "--association-compat", "r", expect_error="--association-compat must be")
    p = subprocess.run([exe, "differential", "--input", str(source), "--out-dir", str(root / "regression"), "--method", "regression",
                        "--modality", "rna", "--group-column", "arm", "--treatment", "t", "--control", "c",
                        "--association-compat", "sceptre"], capture_output=True, text=True)
    assert p.returncode != 0 and "association-compat" in p.stderr, p.stderr
print("association compatibility set: ok")
