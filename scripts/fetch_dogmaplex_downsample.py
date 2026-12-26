#!/usr/bin/env python3
"""Extract a bounded real SRA lane, retaining its technical barcode reads.

This takes the first N spots per library for functional validation. It is not a
random sample or a biological/performance benchmark. Unlike full acquisition,
remote extraction does not require prefetching every complete SRA file first.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

from fetch_sra_10x_fastqs import map_read_roles, sample_fastq_length, select_runs


def fastq_records(path):
    lines = 0
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 << 20), b""):
            lines += chunk.count(b"\n")
    if lines % 4:
        raise ValueError(f"Truncated FASTQ: {path}")
    return lines // 4


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lane", type=int, default=1)
    parser.add_argument("--run-table", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--sra-cache", type=Path)
    parser.add_argument("--gex-spots", type=int, default=5_000_000)
    parser.add_argument("--atac-spots", type=int, default=5_000_000)
    parser.add_argument("--feature-spots", type=int, default=1_000_000)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    if min(args.gex_spots, args.atac_spots, args.feature_spots, args.threads) < 1:
        parser.error("Spot limits and thread count must be positive")
    runs = select_runs(args.run_table, args.lane)
    root = args.output_dir.resolve()
    root.mkdir(parents=True, exist_ok=False)
    lane = root / "fastq" / f"lane_{args.lane:02d}"
    lane.mkdir(parents=True)
    receipt = {"lane": args.lane, "status": "running", "sampling": "first N SRA spots per library",
               "purpose": "real-data functional validation; not a benchmark",
               "run_table_sha256": hashlib.sha256(args.run_table.read_bytes()).hexdigest(),
               "runs": []}
    record_path = root / "fetch_record.json"

    def save():
        tmp = record_path.with_suffix(".tmp")
        tmp.write_text(json.dumps(receipt, indent=2) + "\n")
        tmp.replace(record_path)

    save()
    try:
        for lib in ("GEX", "ATAC", "ADT", "HTO", "CT"):
            acc = runs[lib]["Run"]
            limit = {"GEX": args.gex_spots, "ATAC": args.atac_spots}.get(lib, args.feature_spots)
            local = args.sra_cache / acc / f"{acc}.sra" if args.sra_cache else None
            source = str(local) if local and local.is_file() else acc
            dump = root / "dump" / acc
            dump.mkdir(parents=True)
            metadata_cmd = ["vdb-dump", source, "-R", "1", "-C", "READ_LEN,READ_TYPE", "-f", "json"]
            command = ["fastq-dump", "-N", "1", "-X", str(limit), "--split-files", "-O", str(dump), source]
            entry = {"library": lib, "accession": acc, "source": source, "requested_spots": limit,
                     "metadata_command": metadata_cmd, "command": command, "status": "extracting", "files": []}
            receipt["runs"].append(entry)
            save()
            print(f"Extracting {lib}: {acc}, spots 1..{limit}", flush=True)
            metadata = json.loads(subprocess.check_output(metadata_cmd, text=True))[0]
            lengths = metadata["READ_LEN"]
            roles = map_read_roles(lib, lengths)
            entry["sra_read_layout"] = metadata
            # fastq-dump includes technical reads by default. --skip-technical
            # and --split-3 would discard required cell barcode reads.
            subprocess.run(command, check=True)
            expected = [dump / f"{acc}_{i}.fastq" for i in range(1, len(roles) + 1)]
            if set(dump.glob("*.fastq")) != set(expected):
                raise ValueError(f"Unexpected FASTQ files for {acc}")
            dest = lane / lib.lower()
            dest.mkdir()
            for path, length, role in zip(expected, lengths, roles):
                if sample_fastq_length(path) != length or fastq_records(path) != limit:
                    raise ValueError(f"Unexpected length/count: {path}")
                target = dest / f"DP{args.lane:02d}_{lib}_S1_L001_{role}_001.fastq.gz"
                with target.open("xb") as out:
                    subprocess.run(["pigz", "-p", str(args.threads), "-c", str(path)], stdout=out, check=True)
                digest = hashlib.sha256()
                with target.open("rb") as handle:
                    for chunk in iter(lambda: handle.read(8 << 20), b""):
                        digest.update(chunk)
                entry["files"].append({"role": role, "read_length": length, "records": limit,
                                       "path": str(target), "bytes": target.stat().st_size,
                                       "sha256": digest.hexdigest()})
                path.unlink()  # Only this invocation's validated compressed dump.
            entry["status"] = "complete"
            save()
        receipt["status"] = "complete"
    except BaseException as exc:
        receipt.update(status="failed", error=repr(exc))
        raise
    finally:
        save()


if __name__ == "__main__":
    main()
