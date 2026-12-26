#!/usr/bin/env python3
"""Package a completed native five-arm lane with its final cells and conditions."""
from __future__ import annotations
import argparse
import contextlib
import json
from pathlib import Path
import shlex
import subprocess
import sys
import time
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def unique_match(paths, label):
    paths = list(paths)
    if len(paths) != 1:
        raise ValueError(f"Expected exactly one {label}; found {paths}")
    return paths[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--star-run-dir", type=Path, required=True)
    parser.add_argument("--lane", type=int, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--refs-dir", type=Path, default=ROOT / "manifests/dogmaplex/refs"
    )
    parser.add_argument(
        "--celltag-caller", choices=["dominant", "ambient-fdr"], default="ambient-fdr"
    )
    parser.add_argument("--skip-qc", action="store_true")
    parser.add_argument(
        "--engine",
        choices=["inprocess", "subprocess"],
        default="inprocess",
        help="inprocess (default): one pass over the combined MEX for all four "
        "feature types, parallel compression, and the MuData build in this "
        "process from the data just written, with the condition decode running "
        "alongside; subprocess: the original one-script-per-step sequence. Both "
        "write the same files and the same h5mu; rendered_commands.sh lists the "
        "equivalent per-step commands either way.",
    )
    parser.add_argument("--threads", type=int, help="Threads for compression (default: available CPUs)")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    if not 1 <= args.lane <= 28:
        parser.error("--lane must be 1..28")
    run, out = args.star_run_dir.resolve(), args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=False)
    if not args.dry_run:
        record = json.loads((run / "run_record.json").read_text())
        if record.get("status") != "complete" or record.get("lane") != args.lane:
            raise ValueError("STAR run is not complete or has a different lane")
        emptydrops = unique_match(
            (run / "Solo.out/GeneFull/filtered").glob("**/emptydrops_results.tsv*"),
            "EmptyDrops simple-cell table",
        )
        table = pd.read_csv(emptydrops, sep="\t")
        if not {"barcode", "is_simple_cell"} <= set(table):
            raise ValueError("EmptyDrops table lacks barcode/is_simple_cell")
        selected = (
            table["is_simple_cell"].astype(str).str.lower().isin(["1", "true", "yes"])
        )
        barcodes = table.loc[selected, "barcode"].astype(str)
        if not len(barcodes) or not barcodes.is_unique:
            raise ValueError("Invalid final cell set")
        (out / "simple_cells.tsv").write_text("\n".join(barcodes) + "\n")
        hash_assignments = unique_match(
            (
                p
                for p in (run / "cr_assign").glob("**/hash_demux_assignments.tsv")
                if f"hto_dp{args.lane:02d}" in p.parts
            ),
            "native HTO pair assignments",
        )
    else:
        hash_assignments = (
            run
            / f"cr_assign/Multiplexing_Capture/hto_dp{args.lane:02d}/hto/hash_demux_assignments.tsv"
        )
    call_root = run / f"outs/feature_analysis/celltag_dp{args.lane:02d}"
    calls = call_root / (
        "ambient_fdr/feature_fdr_calls_per_cell.csv"
        if args.celltag_caller == "ambient-fdr"
        else "feature_calls.csv"
    )
    commands = []
    extractions = (
        ("rna", "Gene Expression"),
        ("protein", "Antibody Capture"),
        ("hash", "Multiplexing Capture"),
        ("celltag", "CellTag"),
    )
    for mod, feature_type in extractions:
        commands.append(
            [
                sys.executable,
                str(ROOT / "scripts/extract_cr_feature_type_mex.py"),
                "--input-mex-dir",
                str(run / "outs/raw_feature_bc_matrix"),
                "--feature-type",
                feature_type,
                "--out-dir",
                str(out / f"{mod}_mex"),
            ]
        )
    conditions = out / "conditions.tsv"
    commands.append(
        [
            sys.executable,
            str(ROOT / "scripts/decode_dogmaplex_conditions.py"),
            "--hash-assignments",
            str(hash_assignments),
            "--celltag-calls",
            str(calls),
            "--celltag-reference",
            str(args.refs_dir / "celltag_feature_ref.csv"),
            "--lane",
            str(args.lane),
            "--barcodes",
            str(out / "simple_cells.tsv"),
            "--output",
            str(conditions),
        ]
    )
    output_h5mu = out / f"DP{args.lane:02d}.h5mu"
    build = [
        sys.executable,
        str(ROOT / "scripts/build_multiome_mudata.py"),
        "--rna-mex-dir",
        str(out / "rna_mex"),
        "--atac-mex-dir",
        str(run / "atac/peak_mex"),
        "--strip-barcode-suffix",
        "--filtered-barcodes",
        str(out / "simple_cells.tsv"),
        "--subset-to-filtered-barcodes",
        "--cell-join",
        "filtered",
        "--obs-table",
        str(conditions),
        "--cell-call-source",
        "STAR EmptyDrops is_simple_cell",
        "--per-barcode-metrics",
        str(run / "atac/atac_metrics.tsv"),
        "--protein-normalization",
        "clr",
        "--output-h5mu",
        str(output_h5mu),
    ]
    for mod, ref in (("protein", "adt"), ("hash", "hto"), ("celltag", "celltag")):
        build.extend(
            [
                f"--{mod}-mex-dir",
                str(out / f"{mod}_mex"),
                f"--{mod}-feature-ref",
                str(args.refs_dir / f"{ref}_feature_ref.csv"),
                f"--{mod}-source",
                "star_suite_process_features",
            ]
        )
    if args.celltag_caller == "ambient-fdr":
        build.extend(["--celltag-ambient-fdr-dir", str(call_root / "ambient_fdr")])
    commands.append(build)
    if not args.skip_qc:
        commands.append(
            [
                sys.executable,
                str(ROOT / "scripts/generate_four_factor_qc.py"),
                "--mudata",
                str(output_h5mu),
                "--condition-obs-column",
                "compound",
                "--dose-obs-column",
                "dose",
                "--no-png",
                "--output-prefix",
                str(out / "qc"),
            ]
        )
    receipt = {
        "lane": args.lane,
        "star_run": str(run),
        "commands": commands,
        "engine": args.engine,
        "status": "planned",
    }
    (out / "rendered_commands.sh").write_text(
        "#!/usr/bin/env bash\nset -euo pipefail\n"
        + "\n".join(shlex.join(cmd) for cmd in commands)
        + "\n"
    )
    try:
        if not args.dry_run:
            if args.engine == "subprocess":
                receipt["step_seconds"] = run_subprocess_steps(commands, out)
            else:
                receipt["step_seconds"] = run_inprocess_steps(
                    commands, out, run, extractions, args.threads
                )
            receipt["status"] = "complete"
    except BaseException:
        receipt["status"] = "failed"
        raise
    finally:
        (out / "packaging_record.json").write_text(json.dumps(receipt, indent=2) + "\n")


def run_subprocess_steps(commands, out):
    seconds = []
    for i, cmd in enumerate(commands):
        start = time.monotonic()
        with (out / f"step_{i}.log").open("w") as log:
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
        seconds.append(round(time.monotonic() - start, 3))
    return seconds


def run_inprocess_steps(commands, out, run, extractions, threads):
    """Run the same steps with the same outputs, faster.

    commands[0:4] (extraction) become one in-process pass; commands[4] (decode)
    runs as its own process while the extraction runs; commands[5] (MuData
    build) runs in this process on the extracted data. The QC step, if any,
    starts at the beginning with --warmup --wait-for-stdin, so numba compiles
    its embedding kernels while the other steps run, and reads the h5mu only
    after this process has written it and sent "go". Step logs keep their
    numbering.
    """
    sys.path.insert(0, str(ROOT / "scripts"))
    import build_multiome_mudata
    import extract_cr_feature_type_mex

    if len(extractions) != 4 or commands[4][1] != str(ROOT / "scripts/decode_dogmaplex_conditions.py") \
            or commands[5][1] != str(ROOT / "scripts/build_multiome_mudata.py"):
        raise AssertionError("unexpected packaging step layout")
    seconds = {}
    qc = None
    if len(commands) > 6:
        if len(commands) != 7 or commands[6][1] != str(ROOT / "scripts/generate_four_factor_qc.py"):
            raise AssertionError("unexpected packaging step layout")
        qc_log = (out / "step_6.log").open("w")
        qc = subprocess.Popen([*commands[6], "--warmup", "--wait-for-stdin"], stdin=subprocess.PIPE,
                              stdout=qc_log, stderr=subprocess.STDOUT, text=True)
        qc_log.close()
    try:
        seconds.update(_inprocess_extract_decode_build(commands, out, run, extractions, threads,
                                                       build_multiome_mudata, extract_cr_feature_type_mex))
        if qc is not None:
            start = time.monotonic()
            qc.stdin.write("go\n")
            qc.stdin.close()
            rc = qc.wait()
            seconds["qc_after_go"] = round(time.monotonic() - start, 3)
            if rc:
                raise subprocess.CalledProcessError(rc, commands[6])
    finally:
        if qc is not None and qc.poll() is None:
            if not qc.stdin.closed:
                qc.stdin.close()  # no "go": the QC step exits without reading the h5mu
            try:
                qc.wait(timeout=60)
            except subprocess.TimeoutExpired:
                qc.kill()
                qc.wait()
    return seconds


def _inprocess_extract_decode_build(commands, out, run, extractions, threads,
                                    build_multiome_mudata, extract_cr_feature_type_mex):
    seconds = {}
    start = time.monotonic()
    decode_log = (out / "step_4.log").open("w")
    decode = subprocess.Popen(commands[4], stdout=decode_log, stderr=subprocess.STDOUT)
    try:
        targets = [(feature_type, out / f"{mod}_mex") for mod, feature_type in extractions]
        with (out / "step_0.log").open("w") as log:
            results = extract_cr_feature_type_mex.extract_feature_types_fast(
                run / "outs/raw_feature_bc_matrix", targets, threads=threads, keep_in_memory=True
            )
            for (mod, feature_type), (_, target) in zip(extractions, targets):
                summary = {k: v for k, v in results[feature_type].items()
                           if k not in ("features_lines", "barcodes_lines", "matrix")}
                log.write(f"{mod}: feature_type={feature_type} out_dir={target} "
                          + " ".join(f"{k}={v}" for k, v in summary.items()) + "\n")
        for i in (1, 2, 3):
            (out / f"step_{i}.log").write_text("extracted in step 0 (single pass)\n")
        seconds["extract_all_types"] = round(time.monotonic() - start, 3)
    finally:
        rc = decode.wait()
        decode_log.close()
    seconds["decode_conditions_parallel"] = round(time.monotonic() - start, 3)
    if rc:
        raise subprocess.CalledProcessError(rc, commands[4])

    start = time.monotonic()
    build_multiome_mudata.PRELOADED_MEX.clear()
    for (mod, feature_type), (_, target) in zip(extractions, targets):
        build_multiome_mudata.PRELOADED_MEX[str(target.resolve())] = results[feature_type]
    try:
        with (out / "step_5.log").open("w") as log, contextlib.redirect_stdout(log), \
                contextlib.redirect_stderr(log):
            build_multiome_mudata.main(commands[5][2:])
    finally:
        build_multiome_mudata.PRELOADED_MEX.clear()
        results.clear()
    seconds["build_mudata"] = round(time.monotonic() - start, 3)
    return seconds


if __name__ == "__main__":
    main()
