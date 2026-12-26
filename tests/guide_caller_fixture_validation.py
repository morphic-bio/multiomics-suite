#!/usr/bin/env python3
"""Caller-only integration checks against frozen public fixtures and independent receipts.

Usage: python guide_caller_fixture_validation.py CLOUD_EXPERIMENT_ROOT PREFLIGHT_SCRIPT
The experiment root supplies candidate-call-features, fixtures/, and the previously
computed candidate-screen-v1/*.npz expectations. No GEX/ATAC processing is invoked.
"""
import csv
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from scipy import io, sparse


def calls(path, fixture):
    bars = (fixture / "filtered/barcodes.tsv").read_text().splitlines()
    features = [s.split("\t") for s in (fixture / "filtered/features.tsv").read_text().splitlines()]
    bi = {b: i for i, b in enumerate(bars)}
    gi = {a: i for i, f in enumerate(features) for a in f[:2]}
    rr, cc = [], []
    for row in csv.DictReader(path.open()):
        if row["feature_call"] in ("", "None", "NA"):
            continue
        for guide in row["feature_call"].split("|"):
            rr.append(gi[guide]); cc.append(bi[row["cell_barcode"]])
    return sparse.csr_matrix((np.ones(len(rr), dtype=np.int8), (rr, cc)), shape=(len(features), len(bars)))


def main(root, preflight):
    out = root / ("guard-validation-" + os.environ.get("GUIDE_VALIDATION_RUN", "v1"))
    out.mkdir(exist_ok=False)
    binary = root / "candidate-call-features"
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    receipts = []
    def command(name, argv, expected_exit):
        start = time.time()
        with (out / (name + ".log")).open("w") as log:
            r = subprocess.run(list(map(str, argv)), stdout=log, stderr=subprocess.STDOUT,
                               timeout=180, env=env)
        assert r.returncode == expected_exit, (name, r.returncode, expected_exit)
        receipts.append({"check": name, "exit": r.returncode, "seconds": time.time() - start})
    # Historical min-1 controls are explicitly labelled; they are not current
    # benchmark acceptance tests. They preserve evidence of the original defect.
    for name in ("zhao_2m", "catatac_2m", "zhao_1024cells"):
        fixture = root / "fixtures" / name
        for pseudo, reference in ((0, "ambient_legacy"), (.5, "ambient_smoothed_profile")):
            dest = out / ("legacy_regression_" + name + "_" + reference)
            command(dest.name, [binary, "--guide-caller", "ambient-fdr", "--raw-mex-dir", fixture / "raw",
                               "--guide-fdr-min-umi", 1, "--guide-fdr-pseudocount", pseudo,
                               fixture / "filtered", dest], 0)
            actual = calls(dest / "guide_fdr_calls_per_cell.csv", fixture)
            expected = sparse.load_npz(root / "candidate-screen-v1" / name / (reference + "_calls.npz"))
            assert (actual != expected).nnz == 0
            model = json.loads((dest / "guide_ambient_model.json").read_text())
            assert model["ambient_fraction_fitted"] is False
            if pseudo:
                assert model["zero_estimated_background_guides"] == 0
                assert model["called_pairs_at_zero_estimated_background"] == 0
        base = [sys.executable, preflight, "--caller-binary", binary, "--raw-mex", fixture / "raw",
                "--filtered-mex", fixture / "filtered", "--min-umi", 1]
        no_fallback = out / ("legacy_regression_" + name + "_no_fallback")
        command(no_fallback.name, base + ["--output", no_fallback], 0 if name == "catatac_2m" else 2)
        record = json.loads((no_fallback / "selection.json").read_text())
        if name != "catatac_2m":
            assert record["selected_calls"] is None and record["status"] == "failed"
        fallback = out / ("legacy_regression_" + name + "_guarded")
        command(fallback.name, base + ["--output", fallback, "--fallback", "gmm"], 0)
        selected = json.loads((fallback / "selection.json").read_text())
        method = "ambient_legacy" if name == "catatac_2m" else "gmm_min1"
        expected = sparse.load_npz(root / "candidate-screen-v1" / name / (method + "_calls.npz"))
        assert (calls(Path(selected["selected_calls"]), fixture) != expected).nnz == 0
        if name == "catatac_2m":
            assert selected["selected_caller"] == "ambient-fdr" and len(selected["attempts"]) == 1
            assert not (fallback / "fallback").exists()
        else:
            assert selected["selected_caller"] == "gmm" and selected["selected_fdr"] is None
            assert selected["status"] == "passed_with_explicit_fallback"
            assert selected["attempts"][0]["guard_failures"]
    for name in ("zhao_2m", "catatac_2m", "zhao_1024cells"):
        fixture = root / "fixtures" / name
        base = [sys.executable, preflight, "--caller-binary", binary, "--raw-mex", fixture / "raw",
                "--filtered-mex", fixture / "filtered", "--primary", "gmm"]
        # Force the coverage checks to fail so the override is exercised even on
        # a healthy fixture. The selected calls must still exactly equal the
        # independently archived three-UMI GMM calls.
        dest = out / (name + "_protocol_min3_override")
        command(dest.name, base + ["--output", dest, "--override-coverage-gates-min-umi", 3,
                                  "--min-assigned-fraction", 1, "--min-call-retention", 1], 0)
        selected = json.loads((dest / "selection.json").read_text())
        expected = sparse.load_npz(root / "candidate-screen-v1" / name / "gmm_min3_calls.npz")
        assert (calls(Path(selected["selected_calls"]), fixture) != expected).nnz == 0
        assert selected["min_umi"] == 3 and selected["coverage_override_used"]
        assert selected["status"] == "accepted_with_explicit_coverage_override"
        assert selected["overridden_gates"] and not selected["attempts"][0]["guard_passed"]
        assert selected["selected_fdr"] is None
        # An override cannot perturb calls when no coverage check fails.
        relaxed = out / (name + "_protocol_min3_no_override_needed")
        command(relaxed.name, base + ["--output", relaxed, "--override-coverage-gates-min-umi", 3,
                                      "--min-assigned-fraction", 1e-9, "--min-call-retention", 1e-9], 0)
        good = json.loads((relaxed / "selection.json").read_text())
        assert good["status"] == "passed" and not good["coverage_override_used"]
        assert (calls(Path(good["selected_calls"]), fixture) != expected).nnz == 0
    fixture = root / "fixtures/zhao_2m"
    rejected = out / "default_gmm_floor_rejected"
    command(rejected.name, [sys.executable, preflight, "--caller-binary", binary,
                           "--raw-mex", fixture / "raw", "--filtered-mex", fixture / "filtered",
                           "--output", rejected, "--fallback", "gmm"], 2)
    record = json.loads((rejected / "selection.json").read_text())
    assert len(record["attempts"]) == 2 and not record["attempts"][1]["guard_passed"]
    assert record["selected_calls"] is None
    accepted = out / "protocol_min3_explicit_fallback_override"
    command(accepted.name, [sys.executable, preflight, "--caller-binary", binary,
                           "--raw-mex", fixture / "raw", "--filtered-mex", fixture / "filtered",
                           "--output", accepted, "--fallback", "gmm",
                           "--override-coverage-gates-min-umi", 3], 0)
    selected = json.loads((accepted / "selection.json").read_text())
    assert selected["selected_caller"] == "gmm" and selected["selected_fdr"] is None
    assert selected["coverage_override_used"] and len(selected["attempts"]) == 2
    assert all(a["coverage"]["min_umi"] == 3 for a in selected["attempts"])
    assert (calls(Path(selected["selected_calls"]), fixture) !=
            sparse.load_npz(root / "candidate-screen-v1/zhao_2m/gmm_min3_calls.npz")).nnz == 0
    for kind in ("wrong_namespace", "fractional_counts"):
        altered = out / kind
        shutil.copytree(fixture / "filtered", altered)
        if kind == "wrong_namespace":
            p = altered / "barcodes.tsv"
            p.write_text("\n".join("WRONG_" + b for b in p.read_text().splitlines()) + "\n")
        else:
            matrix = io.mmread(altered / "matrix.mtx").tocoo().astype(float)
            matrix.data[0] += .5
            io.mmwrite(altered / "matrix.mtx", matrix)
        result = out / (kind + "_result")
        command(kind, [sys.executable, preflight, "--caller-binary", binary, "--raw-mex", fixture / "raw",
                       "--filtered-mex", altered, "--output", result, "--fallback", "gmm",
                       "--override-coverage-gates-min-umi", 3], 2)
        record = json.loads((result / "selection.json").read_text())
        assert not record["attempts"] and record["selected_calls"] is None
    for invalid in ("nan", "inf", "-1", "junk"):
        command("invalid_pseudocount_" + invalid, [binary, "--guide-caller", "ambient-fdr",
                "--guide-fdr-pseudocount", invalid, fixture / "filtered", out / "must_not_exist"], 1)
        assert not (out / "must_not_exist").exists()
    zero_bg = out / "zero_background_fixture"
    for label, counts, bars in (
            ("filtered", [[3, 4], [1, 1]], ["AAAAAAAAAAAAAAAA", "CCCCCCCCCCCCCCCC"]),
            ("raw", [[3, 4, 0], [1, 1, 20]], ["AAAAAAAAAAAAAAAA", "CCCCCCCCCCCCCCCC", "GGGGGGGGGGGGGGGG"])):
        d = zero_bg / label
        d.mkdir(parents=True)
        (d / "features.tsv").write_text("g1\tg1\tCRISPR Guide Capture\ng2\tg2\tCRISPR Guide Capture\n")
        (d / "barcodes.tsv").write_text("\n".join(bars) + "\n")
        io.mmwrite(d / "matrix.mtx", sparse.coo_matrix(np.array(counts, dtype=np.int64)))
    result = out / "zero_background_override_rejected"
    command(result.name, [sys.executable, preflight, "--caller-binary", binary,
                         "--raw-mex", zero_bg / "raw", "--filtered-mex", zero_bg / "filtered",
                         "--output", result, "--override-coverage-gates-min-umi", 3], 2)
    receipt = json.loads((result / "selection.json").read_text())
    assert receipt["selected_calls"] is None and not receipt["coverage_override_used"]
    assert "calls_depend_on_zero_estimated_background" in receipt["attempts"][0]["guard_failures"]
    for name, extra in (("zero_cutoff", ["--override-coverage-gates-min-umi", 0]),
                        ("negative_cutoff", ["--override-coverage-gates-min-umi", -1]),
                        ("conflicting_cutoffs", ["--min-umi", 1, "--override-coverage-gates-min-umi", 3])):
        command(name, [sys.executable, preflight, "--caller-binary", binary,
                       "--raw-mex", fixture / "raw", "--filtered-mex", fixture / "filtered",
                       "--output", out / "must_not_exist", *extra], 2)
        assert not (out / "must_not_exist").exists()
    summary = {"status": "passed", "checks": receipts,
               "protocol": {"guide_min_umi": 3, "legacy_min1_scope": "explicit regression controls only"},
               "scope": "Three-UMI caller checks, explicit coverage override, mandatory integrity checks, and labelled historical regressions"}
    (out / "COMPLETE.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
