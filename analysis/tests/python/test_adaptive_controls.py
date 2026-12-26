"""CUDA integration check. Run with the analysis CLI and a scratch directory."""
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
from scipy.stats import false_discovery_control


def fixture(root, case="ordinary"):
    md.set_options(pull_on_update=False)
    rng = np.random.default_rng(484)
    n = 640
    cells = [f"c{i}" for i in range(n)]
    genes = [f"g{i}" for i in range(48)] + ["empty"]
    ids = ["a"] + [f"nt{i}" for i in range(12)]
    binary = rng.random((n, len(ids))) < .23
    x = rng.poisson(5, size=(n, len(genes))).astype(np.float32)
    # Guarantee usable upper tails in both held-out folds.
    for i in range(len(ids)):
        x[:, i] = rng.poisson(np.where(binary[:, i], 8, 4))
    batch = np.repeat([0., 1.], n // 2)
    if case == "guide":
        binary[batch == 1, ids.index("nt4")] = False
    if case == "gene":
        x[batch == 1, 47] = 0
    x[:, -1] = 0
    rna = ad.AnnData(sparse.csr_matrix(x), obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=genes))
    rna.layers["counts"] = rna.X.copy()
    guide = ad.AnnData(sparse.csr_matrix(binary.astype(np.float32)),
                       obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=ids))
    data = md.MuData({"rna": rna, "guide": guide})
    data.obs = pd.DataFrame({"guide_call": ["|".join(np.array(ids)[row]) for row in binary]}, index=cells)
    if case != "ordinary":
        data.obs["batch"] = batch
    data.write_h5mu(root / "input.h5mu")
    (root / "guides.tsv").write_text("id\ttarget\tnon_targeting\na\tA\t0\n" + "".join(
        f"{g}\t{g}\t1\n" for g in ids[1:]))
    (root / "targets.tsv").write_text("target\tkind\nA\tdiscovery\n")
    (root / "pairs.tsv").write_text("feature\ttarget\tkind\n" + "".join(
        f"{g}\tA\tdiscovery\n" for g in genes))


def check(exe, root):
    fixture(root)
    out = root / "output"
    cmd = [exe, "association", "--input", root / "input.h5mu", "--guides", root / "guides.tsv",
           "--targets", root / "targets.tsv", "--pairs", root / "pairs.tsv", "--out-dir", out,
           "--moi", "high", "--modalities", "rna", "--device", "cuda", "--threads", "2",
           "--approximation", "no", "--sequential-screen", "no", "--early-stop-p", "0",
           "--confirm-draws", "0", "--alpha", "0.1", "--min-nonzero", "7",
           "--adaptive-empirical", "yes", "--seed", "1", "--prior-m", "49", "--prior-r", "1",
           "--confirmation-seed", "0", "--tail-calibration", "non-targeting", "--calibration-folds", "2"]
    subprocess.run(cmd, check=True)
    part = out / "association_rna"
    result = json.loads((part / "run_record.json").read_text())["results"]
    meta = result["tail_calibration"]
    assert meta["training_seed"] == 0 and meta["training_draws"] == 199999 and meta["fallback"] == "counted"
    read = lambda name: pd.read_table(part / "tables" / name, float_precision="round_trip")
    held = read("adaptive.held.tsv").set_index(["guide", "feature"], verify_integrity=True).sort_index()
    fixed = read("tail_controls.tsv").set_index(["guide", "feature"], verify_integrity=True).sort_index()
    assert held.index.equals(fixed.index) and len(held) == 48 * 12 == meta["family_size"]
    assert held.groupby(level=0).fold.nunique().eq(1).all() and held.fold.nunique() == 2
    np.testing.assert_allclose(held.p_value, fixed.held_out_p, rtol=1e-12)
    fallback = held.pareto_status.str.endswith("_fallback")
    assert fallback.sum() == meta["adaptive_recounts"]
    assert (held.loc[fallback, "adaptive_p"] == held.loc[fallback, "confirmation_p"]).all()
    assert (held.loc[~fallback, "adaptive_p"] == held.loc[~fallback, "p_value"]).all()
    for p, q, field in [("p_value", "fixed_q", "fixed_held_out_bh"), ("adaptive_p", "adaptive_q", "held_out_bh")]:
        np.testing.assert_allclose(false_discovery_control(held[p]), held[q], rtol=1e-12)
        assert (held[q] <= .1).sum() == meta[field]
    rows = read("association_rna.tsv")
    eligible = rows.loc[rows.fit_status != "failed_pair_qc"]
    assert len(eligible) == result["family_size"]["discovery"] == 48
    assert 0 < eligible.test_valid.sum() < len(eligible)
    np.testing.assert_allclose(false_discovery_control(eligible.p_value.fillna(1)), eligible.p_adj_bh, rtol=1e-12)
    # The named-family path is also used by the count command.
    named = root / "named"
    scoped = list(cmd)
    scoped[scoped.index(out)] = named
    i = scoped.index("--modalities")
    scoped[i:i + 2] = ["--tests", "rna", "--rna-feature-key", "index"]
    for key in ("pairs", "adaptive-empirical", "prior-m", "prior-r", "confirmation-seed",
                "tail-calibration", "calibration-folds"):
        scoped[scoped.index("--" + key)] = "--rna-" + key
    bad = list(scoped)
    bad[bad.index("--rna-confirmation-seed") + 1] = "1"
    failure = subprocess.run(bad, text=True, capture_output=True)
    assert failure.returncode and "independent confirmation seed" in failure.stderr, failure.stderr
    for kind in ("positive", "negative"):
        mixed = root / (kind + ".tsv")
        mixed.write_text((root / "pairs.tsv").read_text() + f"g1\tA\t{kind}\n")
        invalid = list(scoped)
        invalid[invalid.index("--rna-pairs") + 1] = mixed
        failure = subprocess.run(invalid, text=True, capture_output=True)
        assert failure.returncode and "discovery pairs only" in failure.stderr, failure.stderr
        assert not (named / "rna").exists()
    subprocess.run(scoped, check=True)
    summary = json.loads((named / "association_summary.json").read_text())
    item = summary["tests"]["rna"]["tests"]["association_rna"]
    assert item["confirmed"] == int(eligible.test_valid.sum())
    assert item["screened_not_promoted"] + item["confirmed"] == 48
    assert item["adaptive_recounts"] == meta["adaptive_recounts"]
    assert summary["held_out_bh"] == meta["held_out_bh"]
    for name in ("adaptive.held.tsv", "association_rna.tsv"):
        assert (named / "rna" / part.name / "tables" / name).read_bytes() == (part / "tables" / name).read_bytes()
    assert item["prior_exceeded"] is False and summary["prior_exceeded"] is False
    assert "prior_warning" not in summary
    assert item["prior_m"] == 49 and item["prior_r"] == 1

    # A family in which every pair fails pair QC is reported as not evaluable.
    none = root / "none.tsv"
    none.write_text("feature\ttarget\tkind\nempty\tA\tdiscovery\n")
    dest = root / "no_pairs"
    request = [dest if x == named else x for x in scoped]
    request[request.index("--rna-pairs") + 1] = none
    subprocess.run(request[:request.index("--rna-tail-calibration")], check=True)
    item = json.loads((dest / "association_summary.json").read_text())["tests"]["rna"]["tests"]["association_rna"]
    assert item["status"] == "not_evaluable" and item["pairs_failed_by_status"] == {"failed_pair_qc": 1}

    # A late failure must leave the actual, complete discovery TSV in place.
    late = root / "late"
    failed = late / "rna" / part.name
    (failed / "tables/adaptive.held.tsv").mkdir(parents=True)
    failure = subprocess.run([late if x == named else x for x in scoped], text=True, capture_output=True)
    assert failure.returncode and "adaptive.held.tsv" in failure.stderr, failure.stderr
    discovery = "tables/association_rna.tsv"
    assert (failed / discovery).read_bytes() == (part / discovery).read_bytes()
    assert not (failed / (discovery + ".tmp")).exists()
    for folder in (failed, failed.parent, late):
        assert not (folder / "run_record.json").exists()
        assert not (folder / "association_summary.json").exists()

    # A planned family larger than the eligible family makes the pilot
    # threshold too small. Flag it even without held-out calibration.
    for calibrated in (True, False):
        dest = root / ("small_calibrated" if calibrated else "small")
        request = [dest if x == named else x for x in scoped]
        request[request.index("--rna-prior-m") + 1] = "100"
        if not calibrated:
            request = request[:request.index("--rna-tail-calibration")]
        subprocess.run(request, check=True)
        for folder in (dest, dest / "rna"):
            summary = json.loads((folder / "association_summary.json").read_text())
            record = json.loads((folder / "run_record.json").read_text())["results"]
            for obj in (summary, record):
                assert obj["prior_exceeded"] is True
                assert "rna" in obj["prior_warning"] and "prior_r" in obj["warning"]
                assert "missed discoveries" in obj["warning"]
                assert ("held-out controls" in obj["warning"]) == (calibrated and meta["held_out_bh"] > 0)
                child = obj["tests"]["association_rna" if folder != dest else "rna"]
                assert child["prior_exceeded"] is True
        detail = summary["tests"]["association_rna"]
        assert detail["prior_m"] == 100 and detail["prior_r"] == 1

    for case, status, removed in [("guide", "propensity_separation", 48),
                                  ("gene", "null_converged_boundary", 12)]:
        sub = root / case
        sub.mkdir()
        fixture(sub, case)
        new = [sub / c.name if isinstance(c, Path) else c for c in cmd]
        subprocess.run(new + ["--covariates", "batch"], check=True)
        part = sub / "output/association_rna"
        result = json.loads((part / "run_record.json").read_text())["results"]
        meta = result["tail_calibration"]
        assert meta["excluded_by_status"][status] == removed, meta["excluded_by_status"]
        assert meta["held_excluded"] == removed + 12  # the empty gene fails pair QC
        assert meta["family_size"] == 48 * 12 - removed
        fitted = pd.read_table(part / "tables/adaptive.held.tsv", float_precision="round_trip")
        assert len(fitted) == meta["family_size"] and fitted.adaptive_p.notna().all()
        np.testing.assert_allclose(false_discovery_control(fitted.adaptive_p), fitted.adaptive_q, rtol=1e-12)
        assert (part / "tables/association_rna.tsv").is_file()
    print("PASS held-out folds, model failures, counted confirmation and both adjustment families")


if __name__ == "__main__":
    Path(sys.argv[2]).mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=sys.argv[2]) as tmp:
        check(sys.argv[1], Path(tmp))
