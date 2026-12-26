#!/usr/bin/env python3
"""Run a standalone guide caller with explicit coverage guards and optional GMM fallback.

This operates on frozen guide MEX inputs only. It does not run alignment, cell
calling, or association. Coverage thresholds are operational acceptance checks,
not estimates of biological accuracy. GMM calls never receive ambient q-values.
"""
import argparse
import csv
import gzip
import hashlib
import json
import math
import subprocess
import time
from pathlib import Path

import numpy as np
from scipy import io


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def resolve(directory, name):
    path = directory / name
    return path if path.is_file() else directory / (name + ".gz")


def lines(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as stream:
        return [line.rstrip("\r\n") for line in stream]


def load_mex(directory):
    files = {name: resolve(directory, name) for name in ("matrix.mtx", "features.tsv", "barcodes.tsv")}
    features = [line.split("\t") for line in lines(files["features.tsv"])]
    bars = lines(files["barcodes.tsv"])
    if not features or not bars or any(len(f) < 3 or f[2] != "CRISPR Guide Capture" for f in features):
        raise ValueError("Use a nonempty guide-only MEX with explicit CRISPR Guide Capture types")
    if len(set(bars)) != len(bars) or len({f[0] for f in features}) != len(features):
        raise ValueError("Duplicate barcode or guide ID")
    matrix_file = files["matrix.mtx"]
    with (gzip.open(matrix_file, "rb") if matrix_file.suffix == ".gz" else matrix_file.open("rb")) as stream:
        matrix = io.mmread(stream).tocsr()
    if matrix.shape != (len(features), len(bars)):
        raise ValueError("MEX axes differ from matrix dimensions")
    if not np.all(np.isfinite(matrix.data)) or np.any(matrix.data < 0) or np.any(matrix.data != np.floor(matrix.data)):
        raise ValueError("Guide counts must be finite nonnegative integers")
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    return matrix, bars, features, {k: {"path": str(v), "sha256": digest(v)} for k, v in files.items()}


def inspect_calls(path, matrix, bars, features, min_umi):
    index = {b: i for i, b in enumerate(bars)}
    aliases = {}
    for i, row in enumerate(features):
        for name in row[:2]:
            if name in aliases and aliases[name] != i:
                raise ValueError("Ambiguous guide name: " + name)
            aliases[name] = i
    counts = matrix.tocsc()
    seen, pairs = set(), []
    with path.open() as stream:
        for row in csv.DictReader(stream):
            b = row["cell_barcode"]
            if b not in index or b in seen:
                raise ValueError("Unexpected or duplicate called-cell barcode: " + b)
            seen.add(b)
            guides = [] if row["feature_call"] in ("", "None", "NA") else row["feature_call"].split("|")
            if len(guides) != int(row["num_features"]) or len(set(guides)) != len(guides):
                raise ValueError("Inconsistent guide-call count")
            col = index[b]
            observed = dict(zip(counts.indices[counts.indptr[col]:counts.indptr[col + 1]],
                                counts.data[counts.indptr[col]:counts.indptr[col + 1]]))
            for guide in guides:
                if guide not in aliases or observed.get(aliases[guide], 0) < min_umi:
                    raise ValueError("Called guide violates the requested minimum UMI count: " + guide)
                pairs.append((col, aliases[guide]))
    if seen != set(bars):
        raise ValueError("Caller did not emit exactly one row per input cell")
    positive = len({cell for cell, _ in pairs})
    eligible = matrix.copy()
    eligible.data[eligible.data < min_umi] = 0
    eligible.eliminate_zeros()
    return pairs, {"cells": len(bars), "measured_positive_cells": int((matrix.getnnz(axis=0) > 0).sum()),
                   "min_umi": min_umi, "eligible_cells_at_min_umi": int((eligible.getnnz(axis=0) > 0).sum()),
                   "eligible_pairs_at_min_umi": eligible.nnz,
                   "called_cells": positive, "assignment_rate": positive / len(bars),
                   "detected_pairs": matrix.nnz, "called_pairs": len(pairs),
                   "call_retention": len(pairs) / matrix.nnz if matrix.nnz else 0}


def run(args):
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    record = {"schema": "guide-caller-preflight/2", "status": "running", "attempts": [],
              "acceptance_scope": "input integrity and configured coverage guards only",
              "biological_calibration": "not established by this preflight",
              "selected_caller": None, "selected_calls": None,
              "thresholds": {"min_assigned_fraction": args.min_assigned_fraction,
                             "min_call_retention": args.min_call_retention},
              "requested_primary": args.primary, "requested_fallback": args.fallback,
              "min_umi": args.min_umi,
              "coverage_override_min_umi": args.override_coverage_gates_min_umi,
              "coverage_override_used": False, "started_unix": time.time()}
    def save():
        temporary = out / "selection.json.tmp"
        temporary.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
        temporary.replace(out / "selection.json")
    save()
    def select(attempt, method, path, overridden=False):
        record.update(status=("accepted_with_explicit_coverage_override" if overridden else
                              "passed" if method == args.primary else "passed_with_explicit_fallback"),
                      selected_caller=method, selected_calls=str(path),
                      selected_calls_sha256=digest(path),
                      selected_fdr=args.fdr if method == "ambient-fdr" else None,
                      statistical_interpretation="ambient-model q-values" if method == "ambient-fdr"
                      else "GMM assignments; no ambient q-values or 1% FDR claim",
                      coverage_override_used=overridden,
                      overridden_gates=attempt["guard_failures"] if overridden else [],
                      ended_unix=time.time())
        save()
        return 0
    try:
        matrix, bars, features, hashes = load_mex(args.filtered_mex.resolve())
        raw, rawbars, rawfeatures, rawhashes = load_mex(args.raw_mex.resolve())
        if [f[0] for f in rawfeatures] != [f[0] for f in features]:
            raise ValueError("Raw and filtered guide axes must match exactly")
        rawindex = {b: i for i, b in enumerate(rawbars)}
        if not all(b in rawindex for b in bars):
            raise ValueError("Filtered barcode missing from raw MEX; check barcode namespace")
        if (raw[:, [rawindex[b] for b in bars]] != matrix).nnz:
            raise ValueError("Filtered guide counts differ from their raw MEX columns")
        record["inputs"] = {"raw": rawhashes, "filtered": hashes}
        binary = args.caller_binary.resolve()
        record["binary"] = {"path": str(binary), "sha256": digest(binary)}
        override_candidate = None
        for method in [args.primary] + ([args.fallback] if args.fallback else []):
            attempt_dir = out / ("primary" if not record["attempts"] else "fallback")
            attempt_dir.mkdir()
            argv = [str(binary), "--guide-caller", method]
            if method == "ambient-fdr":
                argv += ["--raw-mex-dir", str(args.raw_mex.resolve()), "--guide-fdr", str(args.fdr),
                         "--guide-fdr-pseudocount", str(args.ambient_pseudocount),
                         "--guide-fdr-min-umi", str(args.min_umi)]
                call_name = "guide_fdr_calls_per_cell.csv"
            else:
                argv += ["--min_umi", str(args.min_umi)]
                call_name = "protospacer_calls_per_cell.csv"
            argv += [str(args.filtered_mex.resolve()), str(attempt_dir)]
            start = time.time()
            with (attempt_dir / "caller.log").open("w") as log:
                result = subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT, timeout=args.timeout)
            attempt = {"caller": method, "argv": argv, "exit_code": result.returncode,
                       "wall_seconds": time.time() - start, "guard_failures": []}
            record["attempts"].append(attempt)
            if result.returncode:
                raise ValueError("Caller execution failed; execution/input errors do not trigger fallback")
            pairs, metrics = inspect_calls(attempt_dir / call_name, matrix, bars, features, args.min_umi)
            attempt["coverage"] = metrics
            if metrics["assignment_rate"] < args.min_assigned_fraction:
                attempt["guard_failures"].append("guide_positive_cell_coverage_below_minimum")
            if metrics["call_retention"] < args.min_call_retention:
                attempt["guard_failures"].append("guide_assignment_retention_below_minimum")
            if not matrix.nnz:
                attempt["guard_failures"].append("no_measured_guides_not_evaluable")
            if method == "ambient-fdr":
                model = json.loads((attempt_dir / "guide_ambient_model.json").read_text())
                attempt["ambient_model"] = model
                if model["requires_zero_background_review"]:
                    attempt["guard_failures"].append("calls_depend_on_zero_estimated_background")
            attempt["guard_passed"] = not attempt["guard_failures"]
            overridable = {"guide_positive_cell_coverage_below_minimum",
                           "guide_assignment_retention_below_minimum"}
            attempt["coverage_override_eligible"] = bool(
                args.override_coverage_gates_min_umi is not None and attempt["guard_failures"]
                and set(attempt["guard_failures"]).issubset(overridable))
            save()
            if attempt["guard_passed"]:
                return select(attempt, method, attempt_dir / call_name)
            if attempt["coverage_override_eligible"]:
                # Try the requested fallback before accepting a coverage override.
                # Only the final attempted method may be selected under an override.
                override_candidate = (attempt, method, attempt_dir / call_name)
            else:
                override_candidate = None
        if override_candidate is not None:
            return select(*override_candidate, overridden=True)
        record.update(status="failed", error="No requested caller passed the acceptance guards")
    except Exception as error:
        # An unexpected parser/caller failure must not leave a misleading running receipt.
        record.update(status="failed", error_type=type(error).__name__, error=str(error))
    record["ended_unix"] = time.time()
    save()
    return 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("raw-mex", "filtered-mex", "caller-binary", "output"):
        parser.add_argument("--" + option, type=Path, required=True)
    parser.add_argument("--primary", choices=["ambient-fdr", "gmm"], default="ambient-fdr")
    parser.add_argument("--fallback", choices=["gmm"], help="Explicit opt-in; never selected silently")
    parser.add_argument("--min-umi", "--gmm-min-umi", dest="min_umi", type=int,
                        help="Minimum guide UMIs for BOTH callers (default: 3); legacy spelling is an alias")
    parser.add_argument("--override-coverage-gates-min-umi", type=int,
                        help="Apply this explicit UMI floor and allow low coverage; integrity/background gates remain mandatory")
    parser.add_argument("--fdr", type=float, default=.01)
    parser.add_argument("--ambient-pseudocount", type=float, default=0)
    parser.add_argument("--min-assigned-fraction", type=float, default=.25)
    parser.add_argument("--min-call-retention", type=float, default=.05)
    parser.add_argument("--timeout", type=float, default=180)
    args = parser.parse_args()
    if args.override_coverage_gates_min_umi is not None:
        if args.override_coverage_gates_min_umi < 1:
            parser.error("The coverage-override UMI cutoff must be positive")
        if args.min_umi is not None and args.min_umi != args.override_coverage_gates_min_umi:
            parser.error("Minimum UMI and coverage-override cutoffs must agree")
        args.min_umi = args.override_coverage_gates_min_umi
    if args.min_umi is None:
        args.min_umi = 3
    for key in ("fdr", "min_assigned_fraction", "min_call_retention"):
        if not math.isfinite(getattr(args, key)) or not 0 < getattr(args, key) <= 1:
            parser.error(key + " must be finite and in (0, 1]")
    if args.min_umi < 1 or not math.isfinite(args.ambient_pseudocount) or args.ambient_pseudocount < 0:
        parser.error("Require positive guide UMI floor and finite nonnegative ambient pseudocount")
    if not math.isfinite(args.timeout) or args.timeout <= 0 or args.primary == args.fallback:
        parser.error("Require positive timeout and distinct primary/fallback callers")
    return run(args)


if __name__ == "__main__":
    raise SystemExit(main())
