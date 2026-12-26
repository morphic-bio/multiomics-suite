"""Exercise the native RapidGLM adapter, output contract and failure paths on controlled data."""
import json
import os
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
max_test_threads = max(1, min(16, int(os.environ.get('MSA_TEST_MAX_THREADS', '16'))))
rapidglm_pin = json.loads((Path(__file__).resolve().parents[3] / "compatibility_manifest.json").read_text())["analysis_components"]["rapidglm"]
Path(base).mkdir(parents=True, exist_ok=True)
md.set_options(pull_on_update=False)

def output_directory(base, keep_name):
    """A temporary directory, or with MSA_KEEP_TEST_OUTPUT=1 a fixed, fresh one kept for comparison."""
    import contextlib, os, shutil
    if os.environ.get('MSA_KEEP_TEST_OUTPUT') == '1':
        fixed = Path(base) / keep_name
        if fixed.exists():
            shutil.rmtree(fixed)
        fixed.mkdir(parents=True)
        return contextlib.nullcontext(str(fixed))
    return tempfile.TemporaryDirectory(dir=base)

with output_directory(base, 'kept') as temporary:
    root = Path(temporary)
    rng = np.random.default_rng(174)
    n = 320
    treatment = np.tile(np.repeat([0, 1], n // 8), 4)
    reps = np.repeat(["r1", "r2", "r3", "r4"], n // 4)
    x = rng.poisson(8, size=(n, 32)).astype(np.float32)
    x[:, 0] = rng.poisson(np.where(treatment, 2, 8))
    x[:, 1] = 0
    # For pair QC: f3 has counts in ten control cells only, f4 in ten treated cells only.
    x[:, 3:5] = 0
    x[np.flatnonzero(treatment == 0)[:10], 3] = 3
    x[np.flatnonzero(treatment == 1)[:10], 4] = 3
    obs = pd.DataFrame({"group": np.where(treatment, "KO", "NTC"), "replicate": reps,
                        "bad_covariate": np.arange(n, dtype=float)}, index=[f"c{i}" for i in range(n)])
    rna = ad.AnnData(sparse.csr_matrix(x), obs=obs.copy(), var=pd.DataFrame(index=[f"f{i}" for i in range(32)]))
    rna.layers["counts"] = rna.X.copy()
    guide = ad.AnnData(sparse.csr_matrix(np.c_[treatment, 1 - treatment], dtype=np.float32),
                      obs=pd.DataFrame({"feature_call": np.where(treatment, "ko1", "nt1")}, index=obs.index),
                      var=pd.DataFrame({"target_gene": ["KO", "NTC"]}, index=["ko1", "nt1"]))
    m = md.MuData({"rna": rna, "guide": guide})
    m.obs = obs.copy()
    source = root / "input.h5mu"
    m.write_h5mu(source)
    pairs = root / "pairs.tsv"
    pairs.write_text("feature\ttarget\tkind\nf0\tKO\tdiscovery\nf1\tKO\tdiscovery\nMISSING\tKO\tdiscovery\n")
    common = [exe, "differential", "--input", str(source), "--modality", "rna", "--seed", "5"]
    compare = ["--group-column", "group", "--treatment", "KO", "--control", "NTC", "--features", "f0,f1,f2"]

    def run(name, extra, expect_error=None):
        extra = list(extra)
        if '--threads' not in extra:
            extra += ['--threads', str(min(8, max_test_threads))]
        p = subprocess.run(common + ["--out-dir", str(root / name)] + extra, capture_output=True, text=True)
        if expect_error:
            assert p.returncode != 0 and expect_error in p.stderr, p.stderr
            assert not (root / name / "analysis.h5mu").exists()
            return
        assert p.returncode == 0, p.stderr
        rec = json.loads((root / name / "run_record.json").read_text())
        key = extra[extra.index("--method") + 1]
        table = pd.read_csv(root / name / "tables" / f"{key}.tsv", sep="\t")
        mu = md.read_h5mu(root / name / "analysis.h5mu")
        stored = mu.uns["analysis"]["differential"][key]["table"]
        assert np.allclose(table.p_value, stored["p_value"], equal_nan=True)
        assert list(mu["rna"].obs_names) == list(obs.index)
        assert rec["build"]["dependencies"]["rapidglm"] == "revision " + rapidglm_pin["commit"]
        assert rec["params"]["resolved"]["rapidglm_revision"] == rapidglm_pin["commit"]
        assert rec["params"]["resolved"]["rapidglm_tag"] == (rapidglm_pin["tag"] or "untagged")
        assert rec["params"]["resolved"]["blas_internal_threads"] == 1
        return table.set_index("feature_id"), rec

    for method in ("regression", "da-lr", "pseudobulk-nb"):
        extra = ["--method", method] + compare
        if method == "regression":
            extra += ["--family", "poisson"]
        elif method == "pseudobulk-nb":
            extra += ["--replicate-column", "replicate", "--factor-covariates", "replicate"]
        t, rec = run(method, extra)
        assert t.loc["f0", "coefficient"] < 0 and t.loc["f0", "p_adj_bh"] < 0.05
        assert len(t) == 3 and not t.loc["f1", "test_valid"]
        if method == "da-lr":
            assert t.log2fc.isna().all()
        if method == "pseudobulk-nb":
            assert rec["params"]["resolved"]["design_rows"] == 8
            assert len(rec["params"]["resolved"]["offset"]) == 8
    extra = ["--method", "sceptre", "--pairs", str(pairs), "--moi", "low", "--non-targeting-prefix", "NTC",
             "--family", "poisson", "--budgets", "99", "--approximation", "no",
             "--sequential-screen", "no", "--early-stop-p", "0", "--effect-fits", "all"]
    tables = []
    for threads in sorted({1, min(4, max_test_threads), max_test_threads}):
        t, rec = run(f"sceptre_{threads}", extra + ["--threads", str(threads)])
        tables.append(t)
        assert t.loc["f0", "log2fc"] < 0 and t.loc["f0", "p_value"] <= 0.02
        assert t.loc["f1", "fit_status"] == "failed_pair_qc"
        assert t.loc["MISSING", "fit_status"] == "missing_feature"
        assert t.coefficient_boundary.isna().all()
        assert len(t) == 3
        # The default family is the pairs that pass pair QC; the others have no adjusted p-value.
        assert t.loc["f0", "p_adj_bh"] == t.loc["f0", "p_value"]
        assert np.isnan(t.loc["f1", "p_adj_bh"]) and np.isnan(t.loc["MISSING", "p_adj_bh"])
        assert rec["params"]["resolved"]["sceptre"]["stream_keys"] == "identity"
        assert rec["params"]["resolved"]["sceptre"]["adjustment_family"] == "tested"
        assert rec["params"]["resolved"]["sceptre"]["request"] == "a list of pairs"
        assert rec["results"]["pairs_requested"] == {"discovery": 3, "negative": 0, "positive": 0}
        assert rec["results"]["pairs_passing_pair_qc"]["discovery"] == 1
        assert rec["results"]["family_size"] == {"discovery": 1, "negative": 0, "positive": 0}
        assert not list((root / f"sceptre_{threads}" / "tables").glob("*.tally.tsv"))
        assert rec["params"]["resolved"]["sceptre"]["cell_qc"] is False
        assert rec["params"]["resolved"]["sceptre"]["response_storage"] == "CountMatrix"
        assert rec["params"]["resolved"]["sceptre"]["fit_check"] == "strict"
        assert rec["params"]["resolved"]["sceptre"]["confirm_draws"] == 0
    for t in tables[1:]:
        pd.testing.assert_frame_equal(tables[0], t, check_exact=True)
    # An approximated tail uses the strict check and confirmation by default. Check both
    # default and changed budgets against explicit confirmation; fixed-budget controls above
    # deliberately have no approximation and no confirmation.
    approximate = [a for key, value in zip(extra[::2], extra[1::2])
                   if key not in ("--budgets", "--approximation") for a in (key, value)]
    for name, budgets, confirmation in (("default", [], 199999), ("short", ["--budgets", "49,99"], 999)):
        implicit, rec = run(f"strict_{name}", approximate + budgets)
        sampling = rec["params"]["resolved"]["sceptre"]
        assert sampling["fit_check"] == "strict" and sampling["approximation"] is True
        assert sampling["confirm_draws"] == confirmation
        assert 0 < implicit.loc["f0", "draws"] <= confirmation
        explicit, _ = run(f"strict_{name}_explicit", approximate + budgets +
                          ["--fit-check", "strict", "--confirm-draws", str(confirmation)])
        pd.testing.assert_frame_equal(implicit, explicit, check_exact=True)
    # The keys and family of RapidGLM before 1.3.0: every listed pair is in the family, a
    # failed or missing one with p = 1.
    before, rec = run("sceptre_position_listed", extra + ["--stream-keys", "position", "--adjustment-family", "listed"])
    assert np.isclose(before.loc["f0", "p_adj_bh"], 3 * before.loc["f0", "p_value"])
    assert before.loc["f1", "p_adj_bh"] == 1 and before.loc["MISSING", "p_adj_bh"] == 1
    assert rec["params"]["resolved"]["sceptre"]["stream_keys"] == "position"
    assert rec["params"]["resolved"]["sceptre"]["adjustment_family"] == "listed"
    assert rec["results"]["family_size"]["discovery"] == 3
    # Identity keys: a pair's row does not depend on its place in the list.
    reordered = root / "pairs_reordered.tsv"
    reordered.write_text("feature\ttarget\tkind\nMISSING\tKO\tdiscovery\nf1\tKO\tdiscovery\nf0\tKO\tdiscovery\n")
    t, rec = run("sceptre_reordered", [str(reordered) if a == str(pairs) else a for a in extra])
    pd.testing.assert_frame_equal(tables[0].drop(columns="test_row").sort_index(), t.drop(columns="test_row").sort_index(),
                                  check_exact=True)

    # Targets against every feature, without a list. A feature needs a nonzero count in seven
    # cells to be requested (f1 has none); the pairs that pass pair QC get the rows a list of
    # them gets, and the others are counted by reason.
    names = [f"f{i}" for i in range(32)]
    def listed(features):
        path = root / f"pairs_{len(features)}.tsv"
        path.write_text("feature\ttarget\tkind\n" + "".join(f"{f}\tKO\tdiscovery\n" for f in features))
        return [str(path) if a == str(pairs) else a for a in extra]
    targets = root / "targets.tsv"
    targets.write_text("target\tkind\nKO\tdiscovery\n")
    grid = [a for a in extra if a not in ("--pairs", str(pairs))] + ["--targets", str(targets)]
    passing = [f for f in names if f not in ("f1", "f3", "f4")]
    for threads in sorted({1, min(12, max_test_threads)}):
        t, rec = run(f"grid_{threads}", grid + ["--threads", str(threads)])
        assert list(t.index) == passing and t.test_valid.all()
        assert (root / f"grid_{threads}/tables/sceptre.tally.tsv").read_text() == (
            "target\tkind\trequested\tpassing\tfew_treatment\tfew_control\nKO\tdiscovery\t31\t29\t1\t1\n")
        res = rec["results"]
        assert res["features_requested"] == 31 and res["pairs_left_out"] == 0 and res["n_tests"] == 29
        assert res["pairs_requested"]["discovery"] == 31 and res["pairs_passing_pair_qc"]["discovery"] == 29
        assert res["family_size"]["discovery"] == 29
        assert res["pairs_failed_pair_qc_by_reason"] == {"few_treatment": 1, "few_control": 1}
        assert rec["params"]["resolved"]["sceptre"]["request"].startswith("every target against every feature")
    by_list, _ = run("grid_as_list", listed(passing))
    pd.testing.assert_frame_equal(by_list, t, check_exact=True)
    # The listed family of a request is every requested pair, as when all of them are listed.
    t, rec = run("grid_listed", grid + ["--adjustment-family", "listed"])
    by_list, _ = run("grid_listed_as_list", listed([f for f in names if f != "f1"]) + ["--adjustment-family", "listed"])
    assert rec["results"]["family_size"]["discovery"] == 31 and list(t.index) == passing
    pd.testing.assert_frame_equal(by_list.loc[passing].drop(columns="test_row"), t.drop(columns="test_row"), check_exact=True)
    # Pairs left out of a request: one that passes, one of each reason, and two that were never
    # in it (a feature that is not requested, a feature that is not in the object).
    leave = root / "leave_out.tsv"
    leave.write_text("feature\ttarget\tkind\n" + "".join(f"{f}\tKO\tpositive\n" for f in ("f0", "f3", "f4", "f1", "MISSING")))
    t, rec = run("grid_leave_out", grid + ["--leave-out", str(leave)])
    assert (root / "grid_leave_out/tables/sceptre.tally.tsv").read_text().splitlines()[1] == "KO\tdiscovery\t28\t28\t0\t0"
    assert rec["results"]["pairs_left_out"] == 3 and rec["results"]["family_size"]["discovery"] == 28
    by_list, _ = run("grid_leave_out_as_list", listed(passing[1:]))
    pd.testing.assert_frame_equal(by_list, t, check_exact=True)
    run("grid_and_list", extra + ["--targets", str(targets)], "--pairs (a list of pairs) or --targets")
    run("grid_position", grid + ["--stream-keys", "position"], "--targets needs --stream-keys identity")
    run("grid_checkpoint", grid + ["--checkpoint-dir", str(root / "grid_checkpoint_tiles")], "--checkpoint-dir applies to --pairs")
    run("list_leave_out", extra + ["--leave-out", str(leave)], "--leave-out applies to --targets")
    run("bad_keys", extra + ["--stream-keys", "name"], "--stream-keys must be identity or position")
    run("bad_family", extra + ["--adjustment-family", "all"], "--adjustment-family must be tested or listed")
    # The pinned release's tile helper owns serialization, merging and resume.
    checkpoint = root / "checkpoint"
    tiled = extra + ["--checkpoint-dir", str(checkpoint), "--tile-responses", "1"]
    t, rec = run("tiled", tiled + ["--threads", "1"])
    pd.testing.assert_frame_equal(tables[0], t, check_exact=True)
    assert rec["results"]["checkpoint"]["computed"] == 2
    t, rec = run("resumed", tiled + ["--threads", str(max_test_threads)])
    pd.testing.assert_frame_equal(tables[0], t, check_exact=True)
    assert rec["results"]["checkpoint"]["computed"] == 0
    # An interrupted run can leave a completed prefix and an unpublished .tmp.
    tiles = sorted(checkpoint.glob("tile_*.tsv"))
    tiles[-1].unlink()
    Path(str(tiles[-1]) + ".tmp").write_text("incomplete")
    t, rec = run("partial_resume", tiled + ["--threads", str(min(4, max_test_threads))])
    pd.testing.assert_frame_equal(tables[0], t, check_exact=True)
    assert rec["results"]["checkpoint"]["computed"] == 1
    run("wrong_checkpoint_seed", tiled + ["--seed", "6"], "holds a run with other inputs")
    run("bad_confirm", extra + ["--confirm-draws", "999"], "confirm-draws")
    run("bad_screen", extra + ["--screen", "nan"], "must be in [0, 1)")
    run("bad_sampler", extra + ["--crt-draw", "unknown"], "crt-draw")
    run("bad_tile", extra + ["--tile-responses", "1"], "require --checkpoint-dir")
    run("unknown_flag", extra + ["--unknown-option", "yes"], "unmapped/unused")
    run("bad_controls", extra + ["--moi", "high", "--control-group", "nt_cells"], "high MOI requires complement")
    run("bad_budget", extra + ["--budgets", "99,10"], "budgets must be positive increasing")
    run("bad_pseudobulk", ["--method", "pseudobulk-nb"] + compare + ["--replicate-column", "replicate",
        "--covariates", "bad_covariate"], "constant within a pseudobulk unit")
    # Counts must be explicitly requested; normalized X cannot silently stand in for a missing layer.
    run("missing_counts", ["--method", "regression"] + compare + ["--layer", "missing"], "requested layer")
    # Missing guide cells must fail before any test table is published.
    guide = guide[:-1].copy()
    mm = md.MuData({"rna": rna, "guide": guide})
    mm.obs = obs.copy()
    mm.write_h5mu(source)
    run("misaligned", extra, "guide and response cell IDs/order differ")
print("Differential adapter checks passed")
