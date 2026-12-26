#!/usr/bin/env python3
"""Acquire one DOGMA-plex lane serially and validate SRA technical read roles."""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
import shlex
import subprocess
from collections import Counter
from pathlib import Path

LAYOUTS = {
    "GEX": ([10, 10, 28, 90], ["I1", "I2", "R1", "R2"]),
    "ATAC": ([8, 50, 24, 50], ["I1", "R1", "R2", "R3"]),
    **{lib: ([8, 28, 90], ["I1", "R1", "R2"]) for lib in ("ADT", "HTO", "CT")},
}


def map_read_roles(library: str, lengths: list[int]) -> list[str]:
    """Unique lengths determine roles; ties require the verified SRA spot order.

    Equal-length ATAC mates and GEX indexes cannot be distinguished by length.
    For those libraries, require the complete documented ordered signature;
    never assume fasterq's _1 file is R1.
    """
    expected, roles = LAYOUTS[library]
    if Counter(expected) != Counter(lengths):
        raise ValueError(
            f"{library}: expected read lengths {expected}, observed {lengths}"
        )
    if len(set(expected)) != len(expected):
        if lengths != expected:
            raise ValueError(
                f"{library}: ambiguous equal-length reads; unverified SRA spot order {lengths}"
            )
        return roles.copy()
    return [roles[expected.index(length)] for length in lengths]


def select_runs(table: Path, lane: int):
    if not 1 <= lane <= 28:
        raise ValueError("Lane must be 1..28")
    result = {}
    with table.open() as handle:
        for row in csv.DictReader(handle):
            match = re.fullmatch(
                r"DOGMA-plex (GEX|ATAC|ADT|HTO|CT) library (\d+)",
                row.get("LibraryName", ""),
            )
            if not match or int(match[2]) != lane:
                continue
            if match[1] in result or not re.fullmatch(r"SRR\d+", row["Run"]):
                raise ValueError("Duplicate library or invalid SRA accession")
            if row.get("Consent") != "public":
                raise ValueError(f"Run {row['Run']} is not marked public")
            result[match[1]] = row
    if set(result) != set(LAYOUTS):
        raise ValueError(
            f"Lane {lane} must have exactly five libraries; found {sorted(result)}"
        )
    return result


def sample_fastq_length(path: Path, n=1000):
    opener = gzip.open if path.suffix == ".gz" else open
    lengths = set()
    with opener(path, "rt") as handle:
        for _ in range(n):
            header = handle.readline()
            if not header:
                break
            sequence, plus, quality = (
                handle.readline().strip(),
                handle.readline(),
                handle.readline().strip(),
            )
            if (
                not header.startswith("@")
                or not plus.startswith("+")
                or len(sequence) != len(quality)
            ):
                raise ValueError(f"Malformed FASTQ {path}")
            lengths.add(len(sequence))
    if len(lengths) != 1:
        raise ValueError(f"Empty or variable read lengths in {path}: {lengths}")
    return lengths.pop()


def edge_checksums(path):
    size = path.stat().st_size
    with path.open("rb") as handle:
        first = handle.read(1 << 20)
        handle.seek(max(0, size - (1 << 20)))
        last = handle.read(1 << 20)
    return {
        "bytes": size,
        "first_mib_sha256": hashlib.sha256(first).hexdigest(),
        "last_mib_sha256": hashlib.sha256(last).hexdigest(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-table", type=Path, required=True)
    parser.add_argument("--lane", type=int, required=True)
    parser.add_argument(
        "--output-dir",
        type=Path,
        required=True,
        help="External dataset root (sra/, fastq/, tmp/)",
    )
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    runs = select_runs(args.run_table, args.lane)
    root = args.output_dir.resolve()
    lane_dir = root / "fastq" / f"lane_{args.lane:02d}"
    if lane_dir.exists() and not args.dry_run:
        raise ValueError(f"Use a fresh output directory; {lane_dir} exists")
    if not args.dry_run:
        lane_dir.mkdir(parents=True)
    record = {
        "lane": args.lane,
        "run_table_sha256": hashlib.sha256(args.run_table.read_bytes()).hexdigest(),
        "status": "planned",
        "runs": [],
    }
    try:
        for lib in ("GEX", "ATAC", "ADT", "HTO", "CT"):
            acc = runs[lib]["Run"]
            dump = root / "tmp" / acc / "fastq"
            scratch = root / "tmp" / acc / "scratch"
            source = root / "sra" / acc / (acc + ".sra")
            commands = [
                ["prefetch", "--max-size", "u", "-O", str(root / "sra"), acc],
                [
                    "fasterq-dump",
                    "--split-files",
                    "--include-technical",
                    "-e",
                    str(args.threads),
                    "-t",
                    str(scratch),
                    "-O",
                    str(dump),
                    str(source),
                ],
            ]
            entry = {
                "accession": acc,
                "library": lib,
                "commands": commands,
                "files": [],
            }
            record["runs"].append(entry)
            for cmd in commands:
                print(shlex.join(cmd), flush=True)
            if args.dry_run:
                continue
            dump.mkdir(parents=True, exist_ok=False)
            scratch.mkdir()
            subprocess.run(commands[0], check=True)
            # Metadata binds file ordinal to spot layout, checked again against sequence lengths.
            metadata = json.loads(
                subprocess.check_output(
                    [
                        "vdb-dump",
                        str(source),
                        "-R",
                        "1",
                        "-C",
                        "READ_LEN,READ_TYPE",
                        "-f",
                        "json",
                    ],
                    text=True,
                )
            )[0]
            lengths = metadata["READ_LEN"]
            roles = map_read_roles(lib, lengths)
            entry["sra_read_layout"] = metadata
            subprocess.run(commands[1], check=True)
            expected_files = [
                dump / f"{acc}_{i}.fastq" for i in range(1, len(roles) + 1)
            ]
            if set(dump.glob("*.fastq")) != set(expected_files):
                raise ValueError(f"Unexpected FASTQ file set for {acc}")
            dest = lane_dir / lib.lower()
            dest.mkdir()
            for source_fastq, length, role in zip(expected_files, lengths, roles):
                if sample_fastq_length(source_fastq) != length:
                    raise ValueError(
                        f"FASTQ length disagrees with SRA metadata: {source_fastq}"
                    )
                target = dest / f"DP{args.lane:02d}_{lib}_S1_L001_{role}_001.fastq.gz"
                with target.open("xb") as out:
                    subprocess.run(
                        ["pigz", "-p", str(args.threads), "-c", str(source_fastq)],
                        stdout=out,
                        check=True,
                    )
                entry["files"].append(
                    {
                        "role": role,
                        "read_length": length,
                        "path": str(target),
                        **edge_checksums(target),
                    }
                )
                source_fastq.unlink()  # Only the newly materialized, successfully compressed dump.
            entry["status"] = "complete"
            record["sra_tools_version"] = subprocess.check_output(
                ["fasterq-dump", "--version"], text=True
            ).strip()
            (lane_dir / "fetch_record.json").write_text(
                json.dumps(record, indent=2) + "\n"
            )
        record["status"] = "planned" if args.dry_run else "complete"
    except BaseException:
        record["status"] = "failed"
        raise
    finally:
        if not args.dry_run:
            (lane_dir / "fetch_record.json").write_text(
                json.dumps(record, indent=2) + "\n"
            )


if __name__ == "__main__":
    main()
