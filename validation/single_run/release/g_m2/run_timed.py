#!/usr/bin/env python3
"""Run one benchmark command and record whether the host was otherwise idle.

Timing numbers are reported as headline claims, so every timed run records the
host state around it:

* host_before.json -- load average, other STAR processes and the busiest
  processes just before launch;
* HOST_LOAD.tsv -- every INTERVAL seconds: 1-minute load, host CPU busy
  jiffies, the CPU jiffies, RSS and block I/O of the command's own process
  tree (cumulative over every process ever seen in it), block I/O of the md0
  array, I/O pressure, and the number of STAR processes outside that tree;
* HOST_LOAD.json -- the summary, including the shares of host CPU and of md0
  block I/O used by processes outside the command's tree and a
  clean/contaminated verdict.

With --time-output the command runs under GNU ``/usr/bin/time -v`` so wall time
and maximum RSS come from the same record as the recipes' own timings. The
command is never retried; a nonzero exit is propagated.

Usage: run_timed.py --record-dir DIR [--time-output DIR/time.txt] -- CMD ...
"""
from __future__ import annotations

import argparse
import json
import os
import statistics
import subprocess
import sys
import threading
import time
from datetime import datetime, timezone
from pathlib import Path

CLK_TCK = os.sysconf("SC_CLK_TCK")
NCPU = os.cpu_count() or 1


def utc() -> str:
    return datetime.now(timezone.utc).isoformat()


def loadavg() -> list[float]:
    return [float(x) for x in Path("/proc/loadavg").read_text().split()[:3]]


def host_cpu() -> tuple[int, int]:
    fields = [int(x) for x in Path("/proc/stat").read_text().splitlines()[0].split()[1:]]
    total = sum(fields[:8])
    idle = fields[3] + fields[4]
    return total - idle, total


def descendants(root: int) -> set[int]:
    found, pending = set(), [root]
    while pending:
        pid = pending.pop()
        if pid in found:
            continue
        found.add(pid)
        try:
            for task in (Path("/proc") / str(pid) / "task").iterdir():
                pending.extend(int(x) for x in (task / "children").read_text().split())
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            pass
    return found


def tree_usage(pids: set[int]) -> tuple[int, int]:
    """Return (utime+stime jiffies, RSS bytes) summed over live processes."""
    jiffies = rss = 0
    for pid in pids:
        try:
            stat = (Path("/proc") / str(pid) / "stat").read_text()
            fields = stat[stat.rindex(")") + 2:].split()
            jiffies += int(fields[11]) + int(fields[12])
            rss += int(fields[21]) * os.sysconf("SC_PAGE_SIZE")
        except (FileNotFoundError, ProcessLookupError, ValueError, IndexError):
            pass
    return jiffies, rss


def pid_usage(pids: set[int]) -> dict[int, tuple[int, int]]:
    """Per process: (utime + stime jiffies, block bytes read + written - cancelled)."""
    out = {}
    for pid in pids:
        try:
            stat = (Path("/proc") / str(pid) / "stat").read_text()
            fields = stat[stat.rindex(")") + 2:].split()
            jiffies = int(fields[11]) + int(fields[12])
            io = {}
            for line in (Path("/proc") / str(pid) / "io").read_text().splitlines():
                key, value = line.split(":")
                io[key] = int(value)
            out[pid] = (jiffies, io.get("read_bytes", 0) + io.get("write_bytes", 0)
                        - io.get("cancelled_write_bytes", 0))
        except (FileNotFoundError, ProcessLookupError, PermissionError, ValueError, IndexError):
            pass
    return out


def md0_bytes() -> int:
    for line in Path("/proc/diskstats").read_text().splitlines():
        f = line.split()
        if f[2] == "md0":
            return (int(f[5]) + int(f[9])) * 512
    return 0


def io_pressure() -> float:
    try:
        return float(Path("/proc/pressure/io").read_text().split()[1].split("=")[1])
    except (FileNotFoundError, IndexError, ValueError):
        return float("nan")


def star_pids() -> set[int]:
    out = subprocess.run(["pgrep", "-x", "STAR|STAR[.]real|multiomics"], capture_output=True, text=True).stdout
    return {int(x) for x in out.split()}


def outside_star_pids(root: int, before: set[int]) -> set[int]:
    # Observe aligners first, then refresh ownership. A child launched between
    # the earlier CPU-accounting snapshot and pgrep belongs to this benchmark.
    # Pre-existing aligners always contaminate the timing.
    observed = star_pids()
    return (observed - descendants(root)) | (before & observed)


def busiest(n: int = 8) -> list[str]:
    out = subprocess.run(["ps", "-eo", "pid,pcpu,etimes,comm", "--sort=-pcpu"],
                         capture_output=True, text=True).stdout.splitlines()
    return out[: n + 1]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--record-dir", required=True, type=Path)
    ap.add_argument("--time-output", type=Path, help="write GNU time -v output here")
    ap.add_argument("--interval", type=float, default=5.0)
    ap.add_argument("--allow-other-star", action="store_true",
                    help="start even if another STAR process is running (the run is then marked contaminated)")
    ap.add_argument("--clean-max-start-load", type=float, default=4.0)
    ap.add_argument("--clean-max-other-cpu", type=float, default=0.05,
                    help="largest mean share of host CPU used outside the command for a clean verdict")
    ap.add_argument("--clean-max-other-io", type=float, default=0.05,
                    help="largest share of md0 block I/O not issued by the command for a clean verdict")
    ap.add_argument("cmd", nargs=argparse.REMAINDER)
    a = ap.parse_args()
    cmd = a.cmd[1:] if a.cmd and a.cmd[0] == "--" else a.cmd
    if not cmd:
        ap.error("no command given")
    a.record_dir.mkdir(parents=True, exist_ok=True)

    others = star_pids()
    before = {
        "time_utc": utc(),
        "loadavg": loadavg(),
        "uptime": subprocess.run(["uptime"], capture_output=True, text=True).stdout.strip(),
        "other_star_pids": sorted(others),
        "other_star_cmdlines": subprocess.run(["pgrep", "-af", "STAR|STAR[.]real|multiomics"], capture_output=True, text=True).stdout.splitlines(),
        "busiest_processes": busiest(),
        "cpus": NCPU,
        "command": cmd,
    }
    (a.record_dir / "host_before.json").write_text(json.dumps(before, indent=2) + "\n")
    if others and not a.allow_other_star:
        print(f"ERROR: STAR already running (pids {sorted(others)}); refusing a timed run", file=sys.stderr)
        return 3

    argv = list(cmd)
    if a.time_output:
        argv = ["/usr/bin/time", "-v", "-o", str(a.time_output)] + argv
    busy0, total0 = host_cpu()
    t0 = time.monotonic()
    proc = subprocess.Popen(argv)
    rows: list[dict] = []
    stop = threading.Event()
    # Cumulative CPU and I/O of every process ever seen in the tree, so that
    # children that exit (decompressors, helpers) keep their contribution.
    seen: dict[int, tuple[int, int]] = {}

    def take() -> None:
        pids = descendants(proc.pid)
        _, rss = tree_usage(pids)
        for pid, (cpu, io) in pid_usage(pids).items():
            old = seen.get(pid, (0, 0))
            seen[pid] = (max(old[0], cpu), max(old[1], io))
        jiffies = sum(v[0] for v in seen.values())
        io = sum(v[1] for v in seen.values())
        busy, total = host_cpu()
        rows.append({
            "t": round(time.monotonic() - t0, 1),
            "load1": loadavg()[0],
            "host_busy_jiffies": busy,
            "host_total_jiffies": total,
            "tree_cpu_jiffies": jiffies,
            "tree_rss_bytes": rss,
            "tree_io_bytes": io,
            "md0_io_bytes": md0_bytes(),
            "io_pressure_some_avg10": io_pressure(),
            "other_star": len(outside_star_pids(proc.pid, others)),
        })

    def loop() -> None:
        take()
        while not stop.wait(a.interval):
            take()

    thread = threading.Thread(target=loop, daemon=True)
    thread.start()
    rc = proc.wait()
    stop.set()
    thread.join()
    wall = time.monotonic() - t0
    busy1, total1 = host_cpu()

    with (a.record_dir / "HOST_LOAD.tsv").open("w") as out:
        keys = list(rows[0].keys()) if rows else []
        out.write("\t".join(keys) + "\n")
        for row in rows:
            out.write("\t".join(str(row[k]) for k in keys) + "\n")

    # Per-interval share of host capacity used outside the command's tree.
    other_share = []
    for prev, cur in zip(rows, rows[1:]):
        d_total = cur["host_total_jiffies"] - prev["host_total_jiffies"]
        d_tree = cur["tree_cpu_jiffies"] - prev["tree_cpu_jiffies"]
        d_busy = cur["host_busy_jiffies"] - prev["host_busy_jiffies"]
        if d_total <= 0 or d_tree < 0:
            continue
        # /proc/stat counts jiffies across all CPUs; process times are per-process.
        other_share.append(max(0.0, (d_busy - d_tree) / d_total))
    loads = [r["load1"] for r in rows]
    # Block I/O on the md0 array not issued by the command's tree (md0 counts
    # array-level bytes; the tree's read/write_bytes are what it submitted).
    md0_total = rows[-1]["md0_io_bytes"] - rows[0]["md0_io_bytes"] if len(rows) > 1 else 0
    tree_total = rows[-1]["tree_io_bytes"] if rows else 0
    other_io = max(0, md0_total - tree_total)
    summary = {
        "started_utc": before["time_utc"],
        "finished_utc": utc(),
        "wall_seconds_sampler": round(wall, 2),
        "exit_code": rc,
        "cpus": NCPU,
        "loadavg_before": before["loadavg"],
        "other_star_before": before["other_star_pids"],
        "samples": len(rows),
        "load1_median": statistics.median(loads) if loads else None,
        "load1_max": max(loads) if loads else None,
        "host_cpu_busy_fraction": round((busy1 - busy0) / max(1, total1 - total0), 4),
        "other_cpu_fraction_mean": round(statistics.mean(other_share), 4) if other_share else None,
        "other_cpu_fraction_p95": round(sorted(other_share)[int(0.95 * (len(other_share) - 1))], 4) if other_share else None,
        "other_star_seen": max((r["other_star"] for r in rows), default=0),
        "tree_rss_peak_bytes": max((r["tree_rss_bytes"] for r in rows), default=0),
        "md0_io_bytes": md0_total,
        "tree_io_bytes": tree_total,
        "other_io_bytes_estimate": other_io,
        "other_io_fraction": round(other_io / md0_total, 4) if md0_total else 0.0,
        "io_pressure_some_avg10_median": statistics.median([r["io_pressure_some_avg10"] for r in rows]) if rows else None,
        "io_pressure_some_avg10_max": max((r["io_pressure_some_avg10"] for r in rows), default=None),
        "time_output": str(a.time_output) if a.time_output else None,
    }
    clean = (
        not before["other_star_pids"]
        and summary["other_star_seen"] == 0
        and before["loadavg"][0] <= a.clean_max_start_load
        and (summary["other_cpu_fraction_mean"] or 0.0) <= a.clean_max_other_cpu
        and summary["other_io_fraction"] <= a.clean_max_other_io
    )
    summary["verdict"] = "clean" if clean else "contaminated"
    summary["criteria"] = {
        "max_start_load1": a.clean_max_start_load,
        "max_other_cpu_fraction_mean": a.clean_max_other_cpu,
        "max_other_io_fraction": a.clean_max_other_io,
        "no_other_star": True,
    }
    (a.record_dir / "HOST_LOAD.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"run_timed: exit {rc}; wall {wall:.1f}s; host load verdict {summary['verdict']} "
          f"(start load {before['loadavg'][0]}, other CPU mean {summary['other_cpu_fraction_mean']}, "
          f"other md0 I/O {summary['other_io_fraction']})",
          file=sys.stderr)
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
