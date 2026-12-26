#!/usr/bin/env python3
"""Run one benchmark command and record whether the host was otherwise idle.

Timing numbers are reported as headline claims, so every timed run records the
host state around it:

* host_before.json -- load average, other aligner processes (STAR, STAR.real,
  multiomics) and the busiest processes just before launch;
* HOST_LOAD.tsv -- every INTERVAL seconds: 1-minute load, host CPU busy
  jiffies, CPU jiffies, RSS and block I/O of the command's process tree,
  block I/O of the data array (md0), I/O pressure, and the number of aligner
  processes outside the tree; one last row is taken after the command exits;
* HOST_LOAD.json -- the summary, the clean/contaminated verdict and the
  criteria that failed.

With --time-output the command runs under GNU ``/usr/bin/time -v`` so wall time
and maximum RSS come from the same record as the recipes' own timings. The
command is never retried; a nonzero exit is propagated.

I/O accounting (version 2, 2026-09-29)
--------------------------------------
Version 1 (the copy in multiomics-suite-nm-refresh, sha256 d3e35257...) compared
md0 bytes between its first and last periodic sample with the tree's summed
per-process read/write bytes. That marked short runs "contaminated" while the
host was idle, and could hide real outside load in multi-process commands:

1. Filesystem journal commits and metadata writeback for the command's own
   files are issued by kernel threads (jbd2, flusher), so no process is
   charged for them. In a short run with little data they are most of md0's
   bytes (for example 315 KB of 434 KB in a 15 s run), so they read as other
   processes' I/O.
2. Writes dirtied before the run (the previous run or step of the same
   benchmark) are written back up to 30 s later, inside the next run's window,
   and count as other processes' I/O.
3. Linux adds a reaped child's I/O counters to its parent's. Version 1 summed
   the largest value it saw for every process, so a child counted once while
   alive and again inside its parent after it exited. The inflated tree total
   could hide outside I/O.

Version 2:

* flushes dirty data (``sync``) before the timed window, outside the wall
  time, so earlier writes do not land inside it (disable with --no-presync);
* after the command exits, takes a final sample, reaps any orphaned
  descendants (this process is their subreaper), and flushes again, so the
  command's own delayed writes and journal land inside the md0 window they
  belong to; this happens after the wall time is recorded;
* charges the tree with its exact block I/O: the change in this process's own
  /proc/self/io across the command, which Linux accumulates from every reaped
  descendant (read + write - cancelled bytes); per-interval rows sum live tree
  processes only, which is also free of double counting;
* allows unattributed md0 I/O up to the larger of --clean-max-other-io (a
  fraction of md0 bytes, as before) and --clean-other-io-floor-mbps times the
  window length. The floor absorbs journal and metadata writes of short runs;
  its default (10 MB/s) is the idle threshold used by the benchmark idle gate.

The version 1 verdict is still computed from the same samples and recorded
under "legacy_v1" so the two can be compared. CPU, load and aligner criteria
are unchanged.

Usage: run_timed.py --record-dir DIR [--time-output DIR/time.txt] -- CMD ...
"""
from __future__ import annotations

import argparse
import ctypes
import json
import os
import statistics
import subprocess
import sys
import threading
import time
from datetime import datetime, timezone
from pathlib import Path

VERSION = 2
CLK_TCK = os.sysconf("SC_CLK_TCK")
PAGE_SIZE = os.sysconf("SC_PAGE_SIZE")
NCPU = os.cpu_count() or 1
ALIGNER_NAMES = frozenset({"STAR", "STAR.real", "multiomics"})
PR_SET_CHILD_SUBREAPER = 36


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


def read_io(pid: int | str) -> dict[str, int] | None:
    try:
        text = (Path("/proc") / str(pid) / "io").read_text()
    except (FileNotFoundError, ProcessLookupError, PermissionError):
        return None
    out = {}
    for line in text.splitlines():
        key, value = line.split(":")
        out[key] = int(value)
    return out


def block_bytes(io: dict[str, int] | None) -> int:
    """Bytes a process caused to be read from or written to storage."""
    if not io:
        return 0
    return io.get("read_bytes", 0) + io.get("write_bytes", 0) - io.get("cancelled_write_bytes", 0)


def proc_stat(pid: int) -> tuple[int, int] | None:
    """(utime + stime jiffies, RSS bytes) of one process."""
    try:
        stat = (Path("/proc") / str(pid) / "stat").read_text()
        fields = stat[stat.rindex(")") + 2:].split()
        return int(fields[11]) + int(fields[12]), int(fields[21]) * PAGE_SIZE
    except (FileNotFoundError, ProcessLookupError, ValueError, IndexError):
        return None


def device_bytes(device: str) -> int | None:
    for line in Path("/proc/diskstats").read_text().splitlines():
        f = line.split()
        if f[2] == device:
            return (int(f[5]) + int(f[9])) * 512
    return None


def io_pressure() -> float:
    try:
        return float(Path("/proc/pressure/io").read_text().split()[1].split("=")[1])
    except (FileNotFoundError, IndexError, ValueError):
        return float("nan")


def aligner_pids() -> set[int]:
    """Processes named STAR, STAR.real or multiomics (a /proc scan; no child processes)."""
    found = set()
    for entry in Path("/proc").iterdir():
        if not entry.name.isdigit():
            continue
        try:
            if (entry / "comm").read_text().strip() in ALIGNER_NAMES:
                found.add(int(entry.name))
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            pass
    return found


def aligner_cmdlines(pids: set[int]) -> list[str]:
    lines = []
    for pid in sorted(pids):
        try:
            argv = (Path("/proc") / str(pid) / "cmdline").read_bytes().split(b"\0")
            lines.append(f"{pid} " + " ".join(a.decode(errors="replace") for a in argv if a))
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            pass
    return lines


def outside_aligner_pids(root: int, before: set[int]) -> set[int]:
    # Observe aligners first, then refresh ownership: a child launched between
    # the two reads belongs to this benchmark. Pre-existing aligners always count.
    observed = aligner_pids()
    return (observed - descendants(root) - {root}) | (before & observed)


def busiest(n: int = 8) -> list[str]:
    out = subprocess.run(["ps", "-eo", "pid,pcpu,etimes,comm", "--sort=-pcpu"],
                         capture_output=True, text=True).stdout.splitlines()
    return out[: n + 1]


def become_subreaper() -> bool:
    try:
        libc = ctypes.CDLL(None, use_errno=True)
        return libc.prctl(PR_SET_CHILD_SUBREAPER, 1, 0, 0, 0) == 0
    except (OSError, AttributeError):
        return False


def reap_orphans() -> tuple[int, list[int]]:
    """Reap exited orphans adopted by this subreaper; return (reaped, still running)."""
    reaped = 0
    while True:
        try:
            pid, _ = os.waitpid(-1, os.WNOHANG)
        except ChildProcessError:
            break
        if pid == 0:
            break
        reaped += 1
    return reaped, sorted(descendants(os.getpid()) - {os.getpid()})


def timed_sync(timeout: float) -> tuple[float, bool]:
    """sync(2) in a helper thread; returns (seconds, finished within timeout)."""
    done = threading.Event()

    def run() -> None:
        os.sync()
        done.set()

    start = time.monotonic()
    threading.Thread(target=run, daemon=True).start()
    finished = done.wait(timeout)
    return round(time.monotonic() - start, 3), finished


def legacy_v1(rows: list[dict]) -> dict:
    """The version 1 I/O figures, from the same samples, for comparison."""
    if len(rows) < 2:
        return {"md0_io_bytes": 0, "tree_io_bytes": rows[-1]["tree_io_bytes_v1"] if rows else 0,
                "other_io_bytes_estimate": 0, "other_io_fraction": 0.0}
    periodic = [r for r in rows if not r.get("after_exit")]
    md0 = (periodic[-1]["md0_io_bytes"] or 0) - (periodic[0]["md0_io_bytes"] or 0)
    tree = periodic[-1]["tree_io_bytes_v1"]
    other = max(0, md0 - tree)
    return {"md0_io_bytes": md0, "tree_io_bytes": tree, "other_io_bytes_estimate": other,
            "other_io_fraction": round(other / md0, 4) if md0 else 0.0}


def io_verdict(md0_total: int | None, tree_total: int, window_seconds: float,
               max_fraction: float, floor_mbps: float) -> dict:
    """Version 2 I/O criterion; pure function of the measured totals."""
    if md0_total is None:
        return {"device_present": False, "other_io_bytes_estimate": 0, "other_io_fraction": 0.0,
                "other_io_allowance_bytes": 0, "io_clean": True}
    other = max(0, md0_total - tree_total)
    allowance = max(max_fraction * md0_total, floor_mbps * 1e6 * window_seconds)
    return {"device_present": True, "other_io_bytes_estimate": other,
            "other_io_fraction": round(other / md0_total, 4) if md0_total else 0.0,
            "other_io_allowance_bytes": int(allowance), "io_clean": other <= allowance}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--record-dir", required=True, type=Path)
    ap.add_argument("--time-output", type=Path, help="write GNU time -v output here")
    ap.add_argument("--interval", type=float, default=5.0)
    ap.add_argument("--allow-other-star", action="store_true",
                    help="start even if another aligner process is running (the run is then marked contaminated)")
    ap.add_argument("--clean-max-start-load", type=float, default=4.0)
    ap.add_argument("--clean-max-other-cpu", type=float, default=0.05,
                    help="largest mean share of host CPU used outside the command for a clean verdict")
    ap.add_argument("--clean-max-other-io", type=float, default=0.05,
                    help="largest share of md0 block I/O not issued by the command for a clean verdict")
    ap.add_argument("--clean-other-io-floor-mbps", type=float, default=10.0,
                    help="unattributed md0 I/O always allowed, in MB/s over the window (journal, metadata)")
    ap.add_argument("--io-device", default="md0", help="block device whose I/O is checked (default md0)")
    ap.add_argument("--no-presync", dest="presync", action="store_false",
                    help="do not flush dirty data before the timed window")
    ap.add_argument("--no-settle-sync", dest="settle_sync", action="store_false",
                    help="do not flush the command's delayed writes into the I/O window after it exits")
    ap.add_argument("--sync-timeout", type=float, default=600.0)
    ap.add_argument("cmd", nargs=argparse.REMAINDER)
    a = ap.parse_args(argv)
    cmd = a.cmd[1:] if a.cmd and a.cmd[0] == "--" else a.cmd
    if not cmd:
        ap.error("no command given")
    a.record_dir.mkdir(parents=True, exist_ok=True)

    others = aligner_pids()
    before = {
        "time_utc": utc(),
        "run_timed_version": VERSION,
        "loadavg": loadavg(),
        "uptime": subprocess.run(["uptime"], capture_output=True, text=True).stdout.strip(),
        "other_star_pids": sorted(others),
        "other_star_cmdlines": aligner_cmdlines(others),
        "busiest_processes": busiest(),
        "cpus": NCPU,
        "command": cmd,
    }
    (a.record_dir / "host_before.json").write_text(json.dumps(before, indent=2) + "\n")
    if others and not a.allow_other_star:
        print(f"ERROR: aligner already running (pids {sorted(others)}); refusing a timed run", file=sys.stderr)
        return 3

    presync = timed_sync(a.sync_timeout) if a.presync else (0.0, None)
    subreaper = become_subreaper()
    argv = list(cmd)
    if a.time_output:
        argv = ["/usr/bin/time", "-v", "-o", str(a.time_output)] + argv

    self_io0 = read_io("self")
    children0 = os.times()
    dev0 = device_bytes(a.io_device)
    busy0, total0 = host_cpu()
    t0 = time.monotonic()
    proc = subprocess.Popen(argv)
    rows: list[dict] = []
    stop = threading.Event()
    lock = threading.Lock()
    # Version 1 accounting, kept for the legacy comparison only.
    seen_v1: dict[int, tuple[int, int]] = {}
    cpu_seen: dict[int, int] = {}

    me = os.getpid()

    def tree_pids() -> set[int]:
        # The command and everything under it, including orphans adopted by
        # this process as subreaper; never this process itself.
        return descendants(me) - {me}

    def take(after_exit: bool = False) -> None:
        pids = tree_pids() if not after_exit else set()
        rss = 0
        live_io = 0
        for pid in pids:
            stat = proc_stat(pid)
            io = read_io(pid)
            if stat:
                cpu_seen[pid] = max(cpu_seen.get(pid, 0), stat[0])
                rss += stat[1]
            live_io += block_bytes(io)
            if stat and io is not None:
                old = seen_v1.get(pid, (0, 0))
                seen_v1[pid] = (max(old[0], stat[0]), max(old[1], block_bytes(io)))
        busy, total = host_cpu()
        dev = device_bytes(a.io_device)
        row = {
            "t": round(time.monotonic() - t0, 1),
            "after_exit": after_exit,
            "load1": loadavg()[0],
            "host_busy_jiffies": busy,
            "host_total_jiffies": total,
            "tree_cpu_jiffies": sum(cpu_seen.values()),
            "tree_rss_bytes": rss,
            "tree_io_bytes": live_io,
            "tree_io_bytes_v1": sum(v[1] for v in seen_v1.values()),
            "md0_io_bytes": dev,
            "io_pressure_some_avg10": io_pressure(),
            "other_star": len(outside_aligner_pids(me, others)),
        }
        with lock:
            rows.append(row)

    def loop() -> None:
        take()
        while not stop.wait(a.interval):
            take()

    thread = threading.Thread(target=loop, daemon=True)
    thread.start()
    rc = proc.wait()
    wall = time.monotonic() - t0
    stop.set()
    thread.join()
    take(after_exit=True)
    reaped, still_running = reap_orphans()
    self_io1 = read_io("self")
    children1 = os.times()
    busy1, total1 = host_cpu()
    dev_exit = device_bytes(a.io_device)
    settle = timed_sync(a.sync_timeout) if a.settle_sync else (0.0, None)
    dev_settled = device_bytes(a.io_device)
    window = time.monotonic() - t0

    with (a.record_dir / "HOST_LOAD.tsv").open("w") as out:
        keys = list(rows[0].keys()) if rows else []
        out.write("\t".join(keys) + "\n")
        for row in rows:
            out.write("\t".join(str(row[k]) for k in keys) + "\n")

    # Per-interval share of host capacity used outside the command's tree (unchanged).
    periodic = [r for r in rows if not r["after_exit"]]
    other_share = []
    for prev, cur in zip(periodic, periodic[1:]):
        d_total = cur["host_total_jiffies"] - prev["host_total_jiffies"]
        d_tree = cur["tree_cpu_jiffies"] - prev["tree_cpu_jiffies"]
        d_busy = cur["host_busy_jiffies"] - prev["host_busy_jiffies"]
        if d_total <= 0 or d_tree < 0:
            continue
        other_share.append(max(0.0, (d_busy - d_tree) / d_total))
    tree_cpu_seconds = ((children1.children_user - children0.children_user)
                        + (children1.children_system - children0.children_system))
    host_busy_seconds = (busy1 - busy0) / CLK_TCK
    loads = [r["load1"] for r in periodic] or [before["loadavg"][0]]

    tree_io = {key: (self_io1 or {}).get(key, 0) - (self_io0 or {}).get(key, 0)
               for key in ("read_bytes", "write_bytes", "cancelled_write_bytes")}
    tree_total = tree_io["read_bytes"] + tree_io["write_bytes"] - tree_io["cancelled_write_bytes"]
    md0_total = None if dev0 is None or dev_settled is None else dev_settled - dev0
    io = io_verdict(md0_total, tree_total, window, a.clean_max_other_io, a.clean_other_io_floor_mbps)
    legacy = legacy_v1(rows)
    other_seen = max((r["other_star"] for r in rows), default=0)
    summary = {
        "run_timed_version": VERSION,
        "started_utc": before["time_utc"],
        "finished_utc": utc(),
        "wall_seconds_sampler": round(wall, 2),
        "exit_code": rc,
        "cpus": NCPU,
        "loadavg_before": before["loadavg"],
        "other_star_before": before["other_star_pids"],
        "samples": len(rows),
        "load1_median": statistics.median(loads),
        "load1_max": max(loads),
        "host_cpu_busy_fraction": round((busy1 - busy0) / max(1, total1 - total0), 4),
        "other_cpu_fraction_mean": round(statistics.mean(other_share), 4) if other_share else None,
        "other_cpu_fraction_p95": round(sorted(other_share)[int(0.95 * (len(other_share) - 1))], 4) if other_share else None,
        "other_cpu_fraction_overall": round(max(0.0, host_busy_seconds - tree_cpu_seconds)
                                            / max(1e-9, (total1 - total0) / CLK_TCK), 4),
        "tree_cpu_seconds": round(tree_cpu_seconds, 2),
        "other_star_seen": other_seen,
        "tree_rss_peak_bytes": max((r["tree_rss_bytes"] for r in rows), default=0),
        "io_device": a.io_device,
        "md0_io_bytes": md0_total,
        "md0_io_bytes_at_exit": None if dev0 is None or dev_exit is None else dev_exit - dev0,
        "tree_io_bytes": tree_total,
        "tree_io_detail": tree_io,
        "other_io_bytes_estimate": io["other_io_bytes_estimate"],
        "other_io_fraction": io["other_io_fraction"],
        "other_io_allowance_bytes": io["other_io_allowance_bytes"],
        "io_window_seconds": round(window, 2),
        "presync_seconds": presync[0],
        "presync_finished": presync[1],
        "settle_sync_seconds": settle[0],
        "settle_sync_finished": settle[1],
        "subreaper": subreaper,
        "orphans_reaped": reaped,
        "orphans_still_running": still_running,
        "io_pressure_some_avg10_median": statistics.median([r["io_pressure_some_avg10"] for r in rows]) if rows else None,
        "io_pressure_some_avg10_max": max((r["io_pressure_some_avg10"] for r in rows), default=None),
        "time_output": str(a.time_output) if a.time_output else None,
    }
    checks = {
        "no_other_aligner_before": not before["other_star_pids"],
        "no_other_aligner_during": other_seen == 0,
        "start_load": before["loadavg"][0] <= a.clean_max_start_load,
        "other_cpu": (summary["other_cpu_fraction_mean"] or 0.0) <= a.clean_max_other_cpu,
        "other_io": io["io_clean"],
        "flushes_finished": presync[1] is not False and settle[1] is not False,
    }
    summary["failed_criteria"] = [name for name, ok in checks.items() if not ok]
    summary["verdict"] = "clean" if all(checks.values()) else "contaminated"
    legacy_clean = (checks["no_other_aligner_before"] and checks["no_other_aligner_during"]
                    and checks["start_load"] and checks["other_cpu"]
                    and legacy["other_io_fraction"] <= a.clean_max_other_io)
    summary["legacy_v1"] = dict(legacy, verdict="clean" if legacy_clean else "contaminated")
    summary["criteria"] = {
        "max_start_load1": a.clean_max_start_load,
        "max_other_cpu_fraction_mean": a.clean_max_other_cpu,
        "max_other_io_fraction": a.clean_max_other_io,
        "other_io_floor_mbps": a.clean_other_io_floor_mbps,
        "no_other_star": True,
        "presync": a.presync,
        "settle_sync": a.settle_sync,
    }
    (a.record_dir / "HOST_LOAD.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"run_timed v{VERSION}: exit {rc}; wall {wall:.1f}s; host load verdict {summary['verdict']} "
          f"(start load {before['loadavg'][0]}, other CPU mean {summary['other_cpu_fraction_mean']}, "
          f"other {a.io_device} I/O {io['other_io_bytes_estimate']} B of {md0_total} B, "
          f"allowance {io['other_io_allowance_bytes']} B; failed {summary['failed_criteria']})",
          file=sys.stderr)
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
