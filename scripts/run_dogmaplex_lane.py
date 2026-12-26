#!/usr/bin/env python3
"""Render/run one native DOGMA-plex GEX + ATAC + ADT + HTO + CellTag lane."""
from __future__ import annotations
import argparse
import csv
import gzip
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
from contextlib import ExitStack
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[1]
STAR_ARGS = [
    "--runThreadN",
    "{threads}",
    "--genomeDir",
    "{genome_dir}",
    "--readFilesIn",
    "{gex_r2}",
    "{gex_r1}",
    "--outFileNamePrefix",
    "{run_dir}/",
    "--outTmpDir",
    "{run_dir}/tmp_star/",
    "--outSAMtype",
    "None",
    "--clipAdapterType",
    "CellRanger4",
    "--clip3pPolyG",
    "yes",
    "--alignEndsType",
    "Local",
    "--chimSegmentMin",
    "1000000",
    "--soloType",
    "CB_UMI_Simple",
    "--soloCBstart",
    "1",
    "--soloCBlen",
    "16",
    "--soloUMIstart",
    "17",
    "--soloUMIlen",
    "12",
    "--soloBarcodeReadLength",
    "0",
    "--soloCBwhitelist",
    "{gex_whitelist}",
    "--soloCBmatchWLtype",
    "1MM_multi_Nbase_pseudocounts",
    "--soloUMIfiltering",
    "MultiGeneUMI_CR",
    "--soloUMIdedup",
    "1MM_CR",
    "--soloMultiMappers",
    "Unique",
    "--soloCellFilter",
    "EmptyDrops_CR",
    "--soloCbUbRequireTogether",
    "no",
    "--soloStrand",
    "Forward",
    "--soloFeatures",
    "Gene",
    "GeneFull",
    "--soloCrGexFeature",
    "genefull",
    "--soloCrMultimapRescue",
    "yes",
    "--soloInlineHashMode",
    "no",
    "--pfMultiConfig",
    "{config}",
    "--crWhitelist",
    "{gex_whitelist}",
    "--crChemistry",
    "TRU",
    "--crOutputChemistry",
    "TRU",
    "--crMinUmi",
    "10",
    "--defaultCrCompat",
    "yes",
    "--dynamicThreadInterface",
    "1",
    "--dynamicThreadTelemetry",
    "1",
    "--crAssignConsumerThreads",
    "-1",
    "--crAssignSearchThreads",
    "1",
    "--chromapAtacEnable",
    "1",
    "--chromapAtacStartMode",
    "concurrent",
    "--chromapAtacReferenceFasta",
    "{chromap_fasta}",
    "--chromapAtacIndex",
    "{chromap_index}",
    "--chromapAtacRead1",
    "{atac_r1}",
    "--chromapAtacRead2",
    "{atac_r3}",
    "--chromapAtacBarcode",
    "{atac_r2}",
    "--chromapAtacReadFormat",
    "bc:8:23:-",
    "--chromapAtacBarcodeWhitelist",
    "{atac_whitelist}",
    "--chromapAtacBarcodeSampleLimit",
    "{atac_barcode_sample_limit}",
    "--chromapAtacBarcodeTranslate",
    "{atac2gex}",
    "--chromapAtacBarcodeTranslateFromFirst",
    "1",
    "--chromapAtacOutputFormat",
    "BAM",
    "--chromapAtacOutputFragments",
    "{run_dir}/atac_possorted.bam",
    "--chromapAtacSecondaryFragments",
    "{run_dir}/atac_fragments.bin",
    "--chromapAtacSortBam",
    "1",
    "--chromapAtacSummary",
    "{run_dir}/chromap_summary.csv",
    "--chromapAtacThreads",
    "{threads}",
    "--chromapAtacLowMem",
    "1",
    "--chromapAtacMacs3FragLowMem",
    "1",
    "--chromapAtacTempDir",
    "{run_dir}/tmp_chromap",
    "--chromapAtacTn5ShiftMode",
    "classical",
    "--multiomeAtacPeakMexInline",
    "yes",
    "--multiomeAtacPeakMetricsTsv",
    "{run_dir}/atac/atac_metrics.tsv",
    "--multiomeAtacPeakMexOutDir",
    "{run_dir}/atac/peak_mex",
    "--multiomeAtacPeakNarrowPeak",
    "{run_dir}/atac/atac_peaks.narrowPeak",
    "--multiomeAtacPeakSummits",
    "{run_dir}/atac/atac_summits.bed",
    "--multiomeAtacPeakThreads",
    "{threads}",
]
# Chromap's per-barcode mapping summary, written only on request
# (--chromap-summary); kept in the template so its position is stable.
CHROMAP_SUMMARY = ("--chromapAtacSummary", "{run_dir}/chromap_summary.csv")
# Options that exist only for the position-sorted ATAC BAM (--atac-output bam).
ATAC_BAM_ONLY = (
    ("--chromapAtacOutputFragments", "{run_dir}/atac_possorted.bam"),
    ("--chromapAtacSortBam", "1"),
)


SOLO_FEATURES = {
    # Default: exonic Gene counts beside GeneFull. GeneFull is the counting,
    # cell-calling and CR-compatible surface; Gene serves comparisons that
    # need exonic counts (see --solo-features).
    "gene-genefull": ("Gene", "GeneFull"),
    "genefull": ("GeneFull",),
}


def star_args(atac_output, solo_features="gene-genefull", chromap_summary=False):
    """STAR argv template for the chosen ATAC output and Solo features.

    bam: the production template (position-sorted BAM plus the AEV1 sidecar).
    sidecar: the AEV1 sidecar alone; the BAM path and BAM sorting are dropped
    and the sidecar, low-memory and inline peak/MEX options stay as they are.
    solo_features genefull drops Gene from --soloFeatures and changes nothing
    else; STAR then does not count Solo.out/Gene.
    chromap_summary keeps --chromapAtacSummary (chromap_summary.csv), which is
    dropped by default; nothing else changes.
    """
    args = list(STAR_ARGS)
    if not chromap_summary:
        i = args.index(CHROMAP_SUMMARY[0])
        if tuple(args[i : i + 2]) != CHROMAP_SUMMARY:
            raise AssertionError("Unexpected --chromapAtacSummary template value")
        del args[i : i + 2]
    if solo_features not in SOLO_FEATURES:
        raise ValueError(f"Unknown Solo features: {solo_features}")
    i = args.index("--soloFeatures")
    if tuple(args[i + 1 : i + 3]) != SOLO_FEATURES["gene-genefull"]:
        raise AssertionError("Unexpected --soloFeatures template value")
    args[i + 1 : i + 3] = SOLO_FEATURES[solo_features]
    if atac_output == "bam":
        return args
    if atac_output != "sidecar":
        raise ValueError(f"Unknown ATAC output: {atac_output}")
    for option, value in ATAC_BAM_ONLY:
        i = args.index(option)
        if args[i + 1] != value:
            raise AssertionError(f"Unexpected {option} template value")
        del args[i : i + 2]
    i = args.index("--chromapAtacOutputFormat")
    if args[i + 1] != "BAM":
        raise AssertionError("Unexpected --chromapAtacOutputFormat template value")
    args[i + 1] = "sidecar"
    return args


def downsample(sources, destinations, limit):
    """Copy synchronized complete records; fail on truncated or mismatched streams."""
    with ExitStack() as stack:
        readers = [stack.enter_context(gzip.open(path, "rt")) for path in sources]
        writers = [stack.enter_context(gzip.open(path, "wt")) for path in destinations]
        for i in range(limit):
            records = [[handle.readline() for _ in range(4)] for handle in readers]
            if all(not record[0] for record in records):
                return i
            if any(
                not record[0]
                or not record[3]
                or not record[2].startswith("+")
                or len(record[1].strip()) != len(record[3].strip())
                for record in records
            ):
                raise ValueError("Truncated or unequal FASTQ streams")
            keys = [re.sub(r"/[123]$", "", record[0].split()[0]) for record in records]
            if len(set(keys)) != 1:
                raise ValueError(f"FASTQ read IDs disagree: {keys}")
            for writer, record in zip(writers, records):
                writer.writelines(record)
    return limit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lane", type=int, required=True)
    parser.add_argument(
        "--fastq-root", type=Path, required=True, help="Parent of lane_NN directories"
    )
    parser.add_argument(
        "--output-root",
        type=Path,
        default=Path("/data/dogmaplex_gse309834/runs"),
    )
    parser.add_argument(
        "--run-id",
        default="dogmaplex_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ"),
    )
    parser.add_argument("--threads", type=int, default=32)
    parser.add_argument("--macs3-qvalue", type=float)
    parser.add_argument("--genome-dir", default="/data/autoindex_98_32/pe_index")
    parser.add_argument(
        "--gex-whitelist", default="/data/GEX_whitelist/737K-arc-v1.txt"
    )
    parser.add_argument(
        "--atac-whitelist",
        default="/data/atac-seq/benchmarks/pbmc_unsorted_3k_100k/chromap_index/737K-arc-v1_atac.txt",
    )
    parser.add_argument(
        "--atac2gex",
        default="/data/atac-seq/benchmarks/pbmc_unsorted_3k_100k/chromap_index/atac2gex.tsv",
    )
    parser.add_argument(
        "--chromap-fasta",
        default="/data/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa",
    )
    parser.add_argument(
        "--chromap-index",
        default="/data/catatac_gse288996/refs/GRCh38-arc.chromap.idx",
    )
    parser.add_argument(
        "--refs-dir", type=Path, default=ROOT / "manifests/dogmaplex/refs"
    )
    parser.add_argument(
        "--hash-pair-table",
        type=Path,
        default=ROOT / "manifests/dogmaplex/hash_pair_samples.tsv",
    )
    parser.add_argument(
        "--celltag-caller", choices=["dominant", "ambient-fdr"], default="ambient-fdr"
    )
    parser.add_argument("--celltag-fdr", type=float, default=0.01)
    parser.add_argument("--hash-min-pair-ratio", type=float, default=2.0)
    parser.add_argument("--atac-barcode-sample-limit", type=int, default=20000000)
    parser.add_argument(
        "--atac-output",
        choices=["bam", "sidecar"],
        default="bam",
        help="bam: position-sorted ATAC BAM plus the AEV1 sidecar (production "
        "default); sidecar: the AEV1 sidecar only, no ATAC BAM. Peaks, summits, "
        "peak MEX and metrics come from the sidecar in both modes.",
    )
    parser.add_argument(
        "--solo-features",
        choices=sorted(SOLO_FEATURES),
        default="gene-genefull",
        help="gene-genefull (default): count exonic Gene and intron-inclusive "
        "GeneFull; genefull: count GeneFull only (about half the Solo counting "
        "time). GeneFull outputs, cell calls, the CR-compatible outs/ and "
        "packaging are the same either way; only Solo.out/Gene is absent. Keep "
        "the default when a comparison needs exonic counts (the DOGMA-plex "
        "lane comparison reads Solo.out/Gene/raw).",
    )
    parser.add_argument(
        "--chromap-summary",
        action="store_true",
        help="Also write chromap_summary.csv, Chromap's per-barcode mapping "
        "summary (off by default; the benchmark recipe and comparisons that "
        "read it turn it on). No other output changes.",
    )
    parser.add_argument(
        "--max-reads",
        type=int,
        help="Materialize first N records per arm for a smoke run",
    )
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--skip-active-check", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    if (
        not 1 <= args.lane <= 28
        or args.threads < 1
        or args.atac_barcode_sample_limit < 0
    ):
        parser.error("Invalid lane, threads, or ATAC sample limit")
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.run_id):
        parser.error("--run-id must be a simple directory name")
    if args.max_reads is not None and args.max_reads < 1:
        parser.error("--max-reads must be positive")
    if not 0 < args.celltag_fdr <= 1 or not 1 <= args.hash_min_pair_ratio < float(
        "inf"
    ):
        parser.error("Invalid calling threshold")
    if args.macs3_qvalue is not None and not 0 < args.macs3_qvalue <= 1:
        parser.error("--macs3-qvalue must be in (0,1]")
    run_dir = args.output_root.resolve() / args.run_id
    lane_dir = args.fastq_root.resolve() / f"lane_{args.lane:02d}"
    if run_dir.exists():
        if not args.force or args.dry_run:
            raise ValueError(f"Use a fresh run directory: {run_dir}")
        # Preserve prior results even when explicitly replacing a run ID.
        run_dir.rename(
            run_dir.with_name(
                run_dir.name
                + ".previous_"
                + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
            )
        )
    if not args.dry_run:
        if (
            not args.skip_active_check
            and subprocess.run(
                ["pgrep", "-x", "STAR|multiomics"], stdout=subprocess.DEVNULL
            ).returncode
            == 0
        ):
            raise ValueError("STAR or multiomics is already running; serialize benchmark jobs")
        from run_multiomics import validate_binary

        MANIFEST = Path(os.environ.get("MULTIOMICS_MANIFEST", ROOT / "compatibility_manifest.json"))

        manifest = json.loads(MANIFEST.read_text())
        capability = manifest["components"]["star_suite"].get("capabilities", {})
        if not capability.get("hash_demux_pair") or (
            args.celltag_caller == "ambient-fdr"
            and not capability.get("feature_call_ambient_fdr_per_library")
        ):
            raise ValueError(
                "Selected composition does not provide DOGMA-plex engine capabilities"
            )
        if args.atac_output == "sidecar" and not manifest["integration"]["capabilities"].get(
            "atac_sidecar_output"
        ):
            raise ValueError(
                "Selected composition does not provide --atac-output sidecar "
                "(--chromapAtacOutputFormat sidecar)"
            )
        identity = validate_binary(
            manifest,
            Path(os.environ.get("MULTIOMICS_BIN", ROOT / "build/native/multiomics")),
            json.loads(Path(os.environ.get("MULTIOMICS_RECEIPT", ROOT / "build/receipt.json")).read_text()),
        )
        for value in (
            args.genome_dir,
            args.gex_whitelist,
            args.atac_whitelist,
            args.atac2gex,
            args.chromap_fasta,
            args.chromap_index,
            args.hash_pair_table,
        ):
            if not Path(value).exists():
                raise ValueError(f"Missing required input: {value}")
    run_dir.mkdir(parents=True)
    args.refs_dir = args.refs_dir.resolve()
    args.hash_pair_table = args.hash_pair_table.resolve()
    paths = {}
    materialization = {}
    for lib in ("gex", "atac", "adt", "hto", "ct"):
        roles = ("R1", "R2", "R3") if lib == "atac" else ("R1", "R2")
        sources = [
            lane_dir
            / lib
            / f"DP{args.lane:02d}_{lib.upper()}_S1_L001_{role}_001.fastq.gz"
            for role in roles
        ]
        if not args.dry_run and any(not path.is_file() for path in sources):
            raise ValueError(f"Missing {lib} FASTQs: {sources}")
        if args.max_reads:
            dest_dir = run_dir / "input_fastqs" / lib
            dest_dir.mkdir(parents=True)
            targets = [dest_dir / source.name for source in sources]
            if not args.dry_run:
                materialization[lib] = downsample(sources, targets, args.max_reads)
        else:
            targets = sources
        for role, target in zip(roles, targets):
            paths[lib + "_" + role.lower()] = str(target)
    config = run_dir / "pf_multi_config_five_arm.csv"
    fields = [
        "fastqs",
        "sample",
        "library_type",
        "feature_types",
        "star_chemistry",
        "star_library_id",
        "star_feature_ref",
        "star_whitelist",
        "star_max_hamming",
        "star_hash_demux",
        "star_hash_demux_method",
        "star_hash_sample_table",
        "star_hash_min_pair_ratio",
        "star_feature_caller",
        "star_feature_call_fdr",
        "star_feature_call_min_umi",
    ]
    with config.open("w") as handle:
        handle.write("[libraries]\n")
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for lib, kind, ftype in (
            ("gex", "Gene Expression", "Gene Expression"),
            ("adt", "Antibody Capture", "Antibody Capture"),
            ("hto", "Multiplexing Capture", "Multiplexing Capture"),
            ("ct", "Custom", "CellTag"),
        ):
            libid = "celltag" if lib == "ct" else lib
            row = dict(
                fastqs=str(Path(paths[lib + "_r1"]).parent),
                sample=f"DP{args.lane:02d}",
                library_type=kind,
                feature_types=ftype,
                star_chemistry="TRU",
                star_library_id=f"{libid}_dp{args.lane:02d}",
            )
            if lib != "gex":
                ref = args.refs_dir / f"{libid}_feature_ref.csv"
                if not ref.is_file():
                    raise ValueError(f"Missing feature reference: {ref}")
                row.update(
                    star_feature_ref=str(ref),
                    star_whitelist=args.gex_whitelist,
                    star_max_hamming=0 if lib == "ct" else 1,
                )
            if lib == "hto":
                row.update(
                    star_hash_demux="yes",
                    star_hash_demux_method="pair",
                    star_hash_sample_table=str(args.hash_pair_table),
                    star_hash_min_pair_ratio=args.hash_min_pair_ratio,
                )
            if lib == "ct":
                row.update(
                    star_feature_caller=args.celltag_caller, star_feature_call_min_umi=1
                )
                if args.celltag_caller == "ambient-fdr":
                    row["star_feature_call_fdr"] = args.celltag_fdr
            writer.writerow(row)
    values = {**vars(args), **paths, "run_dir": str(run_dir), "config": str(config)}
    cmd = [
        str(ROOT / "scripts/run_multiomics.py"),
        *[
            part.format(**values)
            for part in star_args(args.atac_output, args.solo_features, args.chromap_summary)
        ],
    ]
    if args.macs3_qvalue is not None:
        cmd.extend(["--chromapAtacMacs3FragQvalue", str(args.macs3_qvalue)])
    (run_dir / "rendered_star_command.txt").write_text(shlex.join(cmd) + "\n")
    record = {
        "input_digest": identity["input_digest"] if not args.dry_run else None,
        "binary_sha256": identity["binary_sha256"] if not args.dry_run else None,
        "lane": args.lane,
        "argv": cmd,
        "atac_output": args.atac_output,
        "atac_bam": (
            str(run_dir / "atac_possorted.bam") if args.atac_output == "bam" else None
        ),
        "atac_sidecar": str(run_dir / "atac_fragments.bin"),
        "status": "rendered",
        "materialized_reads": materialization,
        "condition_map_status": "inferred; supplementary confirmation pending",
    }
    (run_dir / "run_record.json").write_text(json.dumps(record, indent=2) + "\n")
    print(shlex.join(cmd), flush=True)
    if args.dry_run:
        return
    (run_dir / "tmp_chromap").mkdir()
    with (run_dir / "star.log").open("w") as log:
        result = subprocess.run(
            ["/usr/bin/time", "-v", "-o", str(run_dir / "time.log"), *cmd],
            stdout=log,
            stderr=subprocess.STDOUT,
        )
    record.update(
        status="complete" if result.returncode == 0 else "failed",
        exit_code=result.returncode,
    )
    if result.returncode == 0:
        calls = run_dir / f"outs/feature_analysis/celltag_dp{args.lane:02d}"
        calls /= (
            "ambient_fdr/feature_fdr_calls_per_cell.csv"
            if args.celltag_caller == "ambient-fdr"
            else "feature_calls.csv"
        )
        if not calls.is_file():
            record.update(
                status="failed",
                exit_code=1,
                error=f"CellTag caller produced no calls: {calls}. Check its summary (a shallow smoke may have no ambient pool).",
            )
    (run_dir / "run_record.json").write_text(json.dumps(record, indent=2) + "\n")
    if "error" in record:
        print(record["error"], flush=True)
    raise SystemExit(record["exit_code"])


if __name__ == "__main__":
    main()
