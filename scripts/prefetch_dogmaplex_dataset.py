#!/usr/bin/env python3
"""Download complete DOGMA-plex SRA libraries without running FASTQ conversion.

Use --exclude-lanes 1 when the separate lane-1 acquisition already owns those
accessions. Resumable, verified prefetch jobs run independently of scientific
qualification. A single-process lock prevents competing queue owners.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, wait
from datetime import datetime, timezone
import fcntl
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import threading
import time

from fetch_sra_10x_fastqs import edge_checksums, select_runs


def inventory(table, excluded):
    if not set(excluded) <= set(range(1, 29)):
        raise ValueError("Excluded lanes must be within 1..28")
    jobs = []
    seen = set()
    # Validate every lane, including lanes acquired by another process.
    for lane in range(1, 29):
        runs = select_runs(table, lane)
        for library in ("GEX", "ATAC", "ADT", "HTO", "CT"):
            row = runs[library]
            if row["Run"] in seen:
                raise ValueError(f"Repeated accession: {row['Run']}")
            seen.add(row["Run"])
            if lane not in excluded:
                jobs.append(dict(accession=row["Run"], lane=lane, library=library,
                                 reported_size_mb=int(row["size_MB"])))
    return jobs


def completed_file_matches(entry, path):
    return (entry.get("status") == "complete" and path.is_file()
            and entry.get("file") == edge_checksums(path))


class Queue:
    def __init__(self, args, jobs):
        self.args = args
        self.root = args.output_dir.resolve()
        self.path = self.root / "bulk_prefetch.json"
        self.mutex = threading.RLock()
        checksum = hashlib.sha256(args.run_table.read_bytes()).hexdigest()
        old = json.loads(self.path.read_text()) if self.path.exists() else {}
        if old and (old["run_table_sha256"] != checksum
                    or old["excluded_lanes"] != sorted(args.exclude_lanes)
                    or set(old["runs"]) != {j["accession"] for j in jobs}):
            raise ValueError("Existing queue belongs to a different inventory")
        self.data = dict(
            status="running", started_utc=old.get("started_utc", self.now()),
            run_table_sha256=checksum, excluded_lanes=sorted(args.exclude_lanes),
            workers=args.workers, free_space_floor_gib=args.min_free_gib,
            scope="Full SRA with technical reads; no FASTQ conversion or native analysis",
            prefetch_version=subprocess.check_output(["prefetch", "--version"], text=True).strip(),
            runs={j["accession"]: {**j, "status": "pending"} for j in jobs},
        )
        for accession, entry in self.data["runs"].items():
            source = self.root / "sra" / accession / f"{accession}.sra"
            previous = old.get("runs", {}).get(accession, {})
            if completed_file_matches(previous, source):
                entry.update(previous)
        self.save()

    @staticmethod
    def now():
        return datetime.now(timezone.utc).isoformat()

    def save(self):
        with self.mutex:
            entries = list(self.data["runs"].values())
            self.data["updated_utc"] = self.now()
            self.data["free_bytes"] = shutil.disk_usage(self.root).free
            self.data["counts"] = {s: sum(e["status"] == s for e in entries)
                                   for s in {e["status"] for e in entries}}
            for entry in entries:
                acc = entry["accession"]
                paths = [self.root / "sra" / acc / (acc + suffix)
                         for suffix in (".sra", ".sra.tmp")]
                sizes = []
                for path in paths:
                    try:
                        sizes.append(path.stat().st_size)
                    except FileNotFoundError:  # prefetch can rename a partial here
                        pass
                entry["downloaded_bytes"] = max(sizes, default=0)
            tmp = self.path.with_suffix(".json.tmp")
            tmp.write_text(json.dumps(self.data, indent=2) + "\n")
            tmp.replace(self.path)

    def update(self, accession, **values):
        with self.mutex:
            self.data["runs"][accession].update(values)
            self.save()

    def fetch(self, job):
        acc = job["accession"]
        source = self.root / "sra" / acc / f"{acc}.sra"
        if self.data["runs"][acc]["status"] == "complete":
            return
        command = ["prefetch", "--max-size", "u", "--resume", "yes",
                   "--verify", "yes", "-O", str(self.root / "sra"), acc]
        log = self.root / "logs" / f"prefetch_{acc}.log"
        try:
            for attempt in range(1, self.args.attempts + 1):
                # Keep a working reserve for lane-1 conversion/validation. The
                # SRA size from RunInfo is an estimate, not an exact size contract.
                needed = (self.args.min_free_gib * (1 << 30)
                          + 2 * job["reported_size_mb"] * (1 << 20))
                self.update(acc, status="waiting_for_space", command=command, log=str(log))
                while shutil.disk_usage(self.root).free < needed:
                    time.sleep(30)
                self.update(acc, status="downloading", attempt=attempt,
                            attempt_started_utc=self.now())
                with log.open("a") as handle:
                    handle.write(f"\n{self.now()} attempt {attempt}: {command!r}\n")
                    handle.flush()
                    result = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT)
                if result.returncode == 0 and source.is_file() and source.stat().st_size:
                    self.update(acc, status="complete", completed_utc=self.now(),
                                file=edge_checksums(source), verification="prefetch --verify yes; exit 0")
                    print(f"{self.now()} complete {acc} lane {job['lane']} {job['library']}", flush=True)
                    return
                if attempt < self.args.attempts:
                    self.update(acc, status="retry_wait", last_exit_code=result.returncode)
                    time.sleep(self.args.retry_delay)
            raise RuntimeError(f"prefetch did not complete after {self.args.attempts} attempts")
        except Exception as exc:
            self.update(acc, status="failed", error=repr(exc))
            print(f"{self.now()} failed {acc}: {exc!r}", flush=True)

    def run(self, jobs):
        with ThreadPoolExecutor(max_workers=self.args.workers) as pool:
            pending = {pool.submit(self.fetch, job) for job in jobs}
            while pending:
                done, pending = wait(pending, timeout=15)
                for future in done:
                    future.result()
                self.save()
        self.data["status"] = ("complete" if all(e["status"] == "complete"
                               for e in self.data["runs"].values()) else "complete_with_errors")
        self.save()
        return 0 if self.data["status"] == "complete" else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-table", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--exclude-lanes", type=int, nargs="*", default=[])
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--min-free-gib", type=int, default=1024)
    parser.add_argument("--attempts", type=int, default=3)
    parser.add_argument("--retry-delay", type=float, default=60)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    if args.workers < 1 or args.min_free_gib < 1 or args.attempts < 1 or args.retry_delay < 0:
        parser.error("Invalid workers, space reserve, attempts, or retry delay")
    jobs = inventory(args.run_table, args.exclude_lanes)
    if args.dry_run:
        print(json.dumps({"runs": jobs, "workers": args.workers,
                          "excluded_lanes": args.exclude_lanes}, indent=2))
        return 0
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with (args.output_dir / ".bulk_prefetch.lock").open("a") as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        (args.output_dir / "logs").mkdir(exist_ok=True)
        return Queue(args, jobs).run(jobs)


if __name__ == "__main__":
    raise SystemExit(main())
