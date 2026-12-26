#!/usr/bin/env python3
"""Gates for `multiomics count` on a screen file (several captures; M6 of the 1.1.0 runbook).

Two commands, each writing OUT/results.json and its logs and comparison reports under OUT.

unchanged  Single-capture behaviour is unchanged: for each fixture experiment, `count` is run once
           with the base build and once with the new build, and the two run directories are
           compared with the single-run gates' comparison (validation/single_run/gs4.py
           compare_final: processing/ by scripts/compare_composition_outputs.py with the committed
           lists of tests/reference, the fragments file byte for byte, the packaged .h5mu by
           compare_h5mu_semantic.py, analysis/ by compare_analysis_outputs.py). The rendered
           commands and the run record are compared apart from the executable, times and
           measurements. A fixture that fails in both builds must fail at the same stage with the
           same stages complete, and those are compared.

rung       One rung of the ladder on a screen file, with one build:
           one        the single command at the highest thread count;
           separate   each capture alone (--capture), then the pooled command (--captures-from):
                      G-C2 (each capture inside the single command equals that capture run alone)
                      and G-C1 (the pooled results of the two paths are equal);
           threads    the single command at the other thread counts: every capture and the pooled
                      results equal those at the highest;
           stops      --stop-after processing, --resume --stop-after package, --resume: equal to
                      the uninterrupted run;
           resume     one run interrupted with SIGTERM during every stage in turn and resumed each
                      time (so every resume starts at a stage boundary): equal to the
                      uninterrupted run;
           pooled-threads  the pooled command at each thread count over the same capture runs
                      (for rungs too large to reprocess at one thread).
           The pooled analysis's wall time and peak RSS are copied from the run record into the
           results, as provisional numbers for projection; nothing here is a timing measurement.

Every run is pinned with taskset (--cpus). Run with a Python that has h5py and numpy.

  python3 validation/count_captures/gates.py unchanged --base DIR --new DIR --out OUT EXPERIMENT=FIXTURE ...
  python3 validation/count_captures/gates.py rung --bin DIR --out OUT --screen FILE --lists FIXTURE [--steps ...]
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "validation/single_run"))
import gs3  # noqa: E402  (installs the mapped normalizer on compare_analysis_outputs)
import gs4  # noqa: E402
sys.path.insert(0, str(HERE))
import guide_sets  # noqa: E402

CAPTURE_STAGES = ("processing", "fragments", "package")
# Differences of a pooled stage's run record that follow from an input shown equal elsewhere:
# the recorded size of a packaged object or of the previous stage's analysis.h5mu (they embed
# their own paths), and the size and checksum of the samplesheet (it lists the run's paths).
EXPLAINED = re.compile(r"(^|/)inputs/(mudata|input_h5mu|h5mu:[^/]+|samples)/(bytes|md5)$")


def log(message: str) -> None:
    print(time.strftime("%H:%M:%S ") + message, flush=True)


def kernel_errors() -> int:
    """Hardware errors in the kernel log since boot (the runs stop if this number grows)."""
    out = subprocess.run(["journalctl", "-k", "-b", "--no-pager"], capture_output=True, text=True).stdout
    return len(re.findall(r"(?i)machine check|hardware error|\bmce\b.*error|edac.*(ce|ue) ", out))


class Runner:
    def __init__(self, binary: Path, out: Path, cpus: str):
        self.binary, self.out, self.cpus = binary, out, cpus
        self.logs = out / "logs"
        self.logs.mkdir(parents=True, exist_ok=True)
        self.kernel_errors = kernel_errors()

    def check_host(self) -> None:
        now = kernel_errors()
        if now != self.kernel_errors:
            raise SystemExit(f"STOP: hardware errors in the kernel log ({self.kernel_errors} -> {now})")

    def argv(self, experiment: Path, run: Path, extra: list[str]) -> list[str]:
        return ["taskset", "-c", self.cpus, str(self.binary), "count", "--experiment", str(experiment), "--out-dir",
                str(run), *extra]

    def count(self, name: str, experiment: Path, run: Path, *extra: str) -> int:
        self.check_host()
        argv = self.argv(experiment, run, list(extra))
        log(f"RUN {name}: {' '.join(argv[3:])}")
        with (self.logs / f"{name}.log").open("a") as out:
            out.write("$ " + " ".join(argv) + "\n")
            out.flush()
            started = time.time()
            code = subprocess.run(argv, stdout=out, stderr=subprocess.STDOUT).returncode
        log(f"DONE {name}: exit {code} in {time.time() - started:.0f} s")
        self.check_host()
        return code

    def count_interrupted(self, name: str, experiment: Path, run: Path, stage: tuple[str, str], *extra: str) -> dict:
        """Starts count and sends it SIGTERM as soon as `stage` (a capture and stage name, or
        ("", pooled stage)) is running according to the run records."""
        self.check_host()
        argv = self.argv(experiment, run, list(extra))
        log(f"RUN {name}: SIGTERM during {stage[0] or 'pooled'} {stage[1]}")
        record = (run / "captures" / stage[0] if stage[0] else run) / "multiomics_run.json"
        with (self.logs / f"{name}.log").open("a") as out:
            out.write("$ " + " ".join(argv) + f"   (SIGTERM during {stage})\n")
            out.flush()
            proc = subprocess.Popen(argv, stdout=out, stderr=subprocess.STDOUT)
            sent = False
            while proc.poll() is None and not sent:
                try:
                    stages = {s["name"]: s["status"] for s in json.loads(record.read_text())["stages"]
                              if isinstance(s, dict)}
                except (OSError, ValueError, KeyError):
                    stages = {}
                if stages.get(stage[1]) == "running":
                    # taskset execs the executable, so the process is count itself.
                    os.kill(proc.pid, signal.SIGTERM)
                    sent = True
                else:
                    time.sleep(0.002)
            code = proc.wait()
        log(f"DONE {name}: exit {code}, SIGTERM sent: {sent}")
        return {"exit": code, "sigterm_sent": sent}


def load(run: Path) -> dict:
    return json.loads((run / "multiomics_run.json").read_text())


def stage_statuses(stages: list) -> dict:
    return {s["name"]: s["status"] for s in stages}


def capture_ids(run: Path) -> list[str]:
    return [c["id"] for c in load(run)["captures"]]


def record_shape(record: dict, run: Path, exe: str) -> dict:
    """A run record without what legitimately differs between two runs of the same thing: the
    executable, the count command line, times, measurements, checksums of the stages' own
    records, the outs manifest and the kept earlier attempts. The run directory and the
    executable path are mapped to one name each."""
    volatile = {"created", "updated", "executable", "started", "ended", "wall_seconds", "max_rss_kib", "attempts",
                "outs", "log_tail"}

    def clean(value, key=""):
        if isinstance(value, dict):
            if key == "record":  # a stage's own record: its path is compared, its checksum is not
                return {"path": clean(value.get("path", ""))}
            return {k: clean(v, k) for k, v in value.items() if k not in volatile}
        if isinstance(value, list):
            return [clean(v) for v in value]
        if isinstance(value, str):
            return value.replace(str(run), "<RUN>").replace(exe, "<EXE>")
        return value

    return clean({k: v for k, v in record.items() if k not in ("argv", "cwd")})


def rendered_equal(a: Path, b: Path, exe_a: str, exe_b: str) -> dict:
    """rendered/ of two run directories, apart from the executable path and the run directory."""
    def texts(run: Path, exe: str) -> dict:
        return {str(p.relative_to(run / "rendered")): p.read_text().replace(str(run), "<RUN>").replace(exe, "<EXE>")
                for p in sorted((run / "rendered").rglob("*")) if p.is_file()}
    ta, tb = texts(a, exe_a), texts(b, exe_b)
    different = sorted(k for k in set(ta) | set(tb) if ta.get(k) != tb.get(k))
    return {"files": len(ta), "different": different, "equal": not different}


THREAD_OPTIONS = {"--runThreadN", "--chromapAtacThreads", "--multiomeAtacPeakThreads", "--threads"}


def runtime_records_equal_apart_from_threads(a: Path, b: Path) -> bool:
    """processing/multiomics_runtime.json records the processing argv, which carries the thread
    counts; two runs at different thread counts must agree on everything else in it."""
    def masked(run: Path) -> dict:
        record = json.loads((run / "processing/multiomics_runtime.json").read_text())
        argv, out = record.get("argv", []), []
        for i, token in enumerate(argv):
            out.append("<N>" if i > 0 and argv[i - 1] in THREAD_OPTIONS else token.replace(str(run), "<RUN>"))
        record["argv"] = out
        record.pop("binary", None)
        return record
    return masked(a) == masked(b)


# Build-identity keys named on the command line as expected to differ between the two builds
# (--allow-build-key), beyond the source revision: for example a dependency whose pin moved.
EXPECTED_BUILD_KEYS: set = set()


def compare_capture_dirs(lists: str, a: Path, b: Path, report_dir: Path, two_builds: bool = False,
                         thread_counts_differ: bool = False) -> dict:
    """Two single-capture run directories (a capture alone and the same capture inside a screen,
    or the same run by two builds or at two thread counts)."""
    row = gs4.compare_final(lists, a, b, report_dir)
    if thread_counts_differ and set(row["processing"]["failing"]) == {"multiomics_runtime.json"}:
        row["processing"]["runtime_record_equal_apart_from_threads"] = runtime_records_equal_apart_from_threads(a, b)
        if row["processing"]["runtime_record_equal_apart_from_threads"]:
            row["processing"]["exit"] = 0
            row["pass"] = (row["atac"]["equal"] and row["package"]["h5mu"] == "PASS" and row["package"]["record_equal"]
                           and row["package"]["files_equal"] and row["outs_equal"] and row["summary_equal"]
                           and row.get("analysis", {"exit": 0})["exit"] == 0)
    if two_builds and "analysis" in row:
        # Two builds of different commits record different source revisions and input digests in
        # every analysis record. Those two identity keys are the only build difference allowed
        # here; every other condition of the comparison stays.
        for stage, result in row["analysis"]["stages"].items():
            data = json.loads((report_dir / f"analysis_{stage}.json").read_text())
            identity = data["build_identity"]
            extra = set(identity["differing_keys"]) - set(identity["allowed_keys"])
            result["build_keys_beyond_allowed"] = sorted(extra)
            result["build_keys_named_as_expected"] = sorted(EXPECTED_BUILD_KEYS)
            if (extra <= {"source_revision"} | EXPECTED_BUILD_KEYS and identity["records_compared"] > 0
                    and not result["unexplained"]
                    and not data["only_standalone"] and not data["only_in_binary"]):
                result["exit"] = 0
        row["analysis"]["exit"] = 0 if row["analysis"]["same_stages"] and all(
            r["exit"] == 0 for r in row["analysis"]["stages"].values()) else 1
        row["pass"] = (row["processing"]["exit"] == 0 and row["atac"]["equal"] and row["package"]["h5mu"] == "PASS"
                       and row["package"]["record_equal"] and row["package"]["files_equal"] and row["outs_equal"]
                       and row["summary_equal"] and row["analysis"]["exit"] == 0)
    # Cells and assignments, byte for byte (the files a capture's calls are read from).
    calls = {}
    for name in ("cells.tsv", "simple_cells.tsv", "conditions.tsv", "guide_targets.tsv"):
        pa, pb = a / "package" / name, b / "package" / name
        if pa.exists() or pb.exists():
            calls[name] = pa.exists() and pb.exists() and pa.read_bytes() == pb.read_bytes()
    row["cells_and_assignments"] = calls
    row["pass"] = bool(row["pass"] and all(calls.values()))
    return row


def compare_pooled(a: Path, b: Path, report_dir: Path, objects_equal: dict[str, bool]) -> dict:
    """The pooled stages of two screen run directories: every file of analysis/<stage>, with each
    run directory mapped to one name. `objects_equal` says which captures' packaged objects were
    shown equal (their recorded sizes may then differ)."""
    report_dir.mkdir(parents=True, exist_ok=True)
    names = {str(a): "<RUN>", str(b): "<RUN>", str(a.resolve()): "<RUN>", str(b.resolve()): "<RUN>"}
    # A packaged object records the directory it was packaged in. A capture the pooled command
    # took from another directory prints as the place it has in the screen.
    for run in (a, b):
        for capture in load(run)["captures"]:
            if capture.get("adopted_from"):
                names[capture["adopted_from"]] = "<RUN>/captures/" + capture["id"]
    row = {"stages": {}}
    stages = [s for s in gs3.STAGES if (a / "analysis" / s).is_dir()]
    sheets = [(run / "rendered/samples.tsv").read_text().replace(str(run), "<RUN>") for run in (a, b)]
    row["samplesheets_equal"] = sheets[0] == sheets[1]
    mudata_equal = True
    for stage in stages:
        pa, pb = (a / "analysis" / stage).resolve(), (b / "analysis" / stage).resolve()
        report = report_dir / f"pooled_{stage}.json"
        result = gs3._compare_roots(pa, pb, report, names)
        data = json.loads(report.read_text())
        na = gs3.MappedNormalizer(pb, pb / "no-data-dir")
        nb = gs3.MappedNormalizer(pa)
        explained, unexplained = {}, {}
        for rel, entry in data["files"].items():
            if entry["verdict"] != "different":
                continue
            diffs = entry.get("differences", [])
            if len(diffs) >= 20:
                diffs = gs3.full_differences(pb / rel, pa / rel, na, nb)
            for d in diffs:
                m = EXPLAINED.search(d)
                known = False
                if m and not entry.get("build_locations"):
                    what = m.group(2)
                    if what == "samples":
                        known = row["samplesheets_equal"]
                    elif what == "mudata":
                        known = mudata_equal
                    elif what.startswith("h5mu:"):
                        known = objects_equal.get(what[5:], False)
                (explained if known else unexplained).setdefault(rel, []).append(d)
        ok = (not data["only_standalone"] and not data["only_in_binary"] and not unexplained
              and data["build_identity"]["only_allowed_keys_differ"] and data["build_identity"]["records_compared"] > 0)
        result.update({"exit": 0 if ok else 1, "explained_input_fields": explained, "unexplained": unexplained})
        row["stages"][stage] = result
        mudata_equal = "analysis.h5mu" not in unexplained
    row["same_stages"] = stages == [s for s in gs3.STAGES if (b / "analysis" / s).is_dir()]
    summaries = [(run / "outs/summary.json").read_text().replace(str(run), "<RUN>") for run in (a, b)]
    # The pooled command's summary says its captures were adopted; nothing else may differ.
    row["summary_equal"] = summaries[0].replace('"adopted": true', '"adopted": false') == \
        summaries[1].replace('"adopted": true', '"adopted": false')
    row["pass"] = bool(stages and row["same_stages"] and row["samplesheets_equal"] and row["summary_equal"]
                       and all(r["exit"] == 0 for r in row["stages"].values()))
    return row


def numeric_summary(a: Path, b: Path) -> dict:
    """What is and is not identical in analysis/run/analysis.h5mu of two screen runs, dataset by
    dataset: for two thread counts, where the pooled results are not expected to agree bit for
    bit (BLAS and the parallel layout optimisation depend on the thread count)."""
    import h5py
    import numpy as np
    skip = ("timing", "host", "seconds", "rss", "threads", "command_line", "/inputs/", "cli_overrides", "resolved_options",
            "fragments_path", "/h5mu")
    out = {"identical": 0, "float_differences": {}, "other_differences": [], "missing": []}
    with h5py.File(a / "analysis/run/analysis.h5mu", "r") as fa, h5py.File(b / "analysis/run/analysis.h5mu", "r") as fb:
        names = []
        fa.visititems(lambda name, obj: names.append(name) if isinstance(obj, h5py.Dataset) else None)
        for name in names:
            if any(token in name for token in skip):
                continue
            if name not in fb:
                out["missing"].append(name)
                continue
            x, y = np.asarray(fa[name][()]), np.asarray(fb[name][()])
            if x.shape != y.shape:
                out["other_differences"].append(name + " (shape)")
            elif x.dtype.kind in "fc":
                if np.array_equal(x, y, equal_nan=True):
                    out["identical"] += 1
                else:
                    out["float_differences"][name] = [float(np.nanmax(np.abs(x - y))), float(np.nanmax(np.abs(x)))]
            elif np.array_equal(x, y):
                out["identical"] += 1
            else:
                out["other_differences"].append(name)
    out["cells_counts_labels_identical"] = not out["other_differences"] and not out["missing"]
    out["largest_float_difference_outside_layouts"] = max(
        [v[0] for k, v in out["float_differences"].items() if "umap" not in k.lower()], default=0.0)
    return out


def screen_complete(run: Path, expect_adopted: bool = False) -> dict:
    """The record and summary of a finished screen run: every capture's stages and every pooled
    stage complete, the record's files present."""
    record = load(run)
    problems = []
    if record.get("schema") != "multiomics-screen-run/1":
        problems.append("schema " + str(record.get("schema")))
    if record.get("status") != "complete":
        problems.append("status " + str(record.get("status")))
    for capture in record["captures"]:
        statuses = stage_statuses(capture["stages"])
        if capture["status"] != "complete" or any(statuses.get(s) != "complete" for s in ("processing", "package")):
            problems.append(f"capture {capture['id']}: {capture['status']} {statuses}")
        if bool(capture["adopted"]) != expect_adopted:
            problems.append(f"capture {capture['id']}: adopted is {capture['adopted']}")
        own = json.loads(Path(capture["run_record"]["path"]).read_text())
        if own.get("schema") != "multiomics-run/1" or stage_statuses(own["stages"]) != statuses:
            problems.append(f"capture {capture['id']}: its own record differs from the screen's copy")
    pooled = stage_statuses(record["stages"])
    if not pooled or any(v != "complete" for v in pooled.values()):
        problems.append(f"pooled stages {pooled}")
    summary = json.loads((run / "outs/summary.json").read_text())
    if summary.get("schema") != "multiomics-screen-summary/1" or summary.get("stages") != pooled:
        problems.append("outs/summary.json does not match the record")
    if len(summary.get("captures", [])) != len(record["captures"]) or any(c.get("summary") is None for c in summary["captures"]):
        problems.append("outs/summary.json lacks a capture's summary")
    cells = summary.get("pooled", {})
    by_capture = cells.get("captures", {})
    if not by_capture or sum(c["cells_input"] for c in by_capture.values()) != cells.get("cells_input"):
        problems.append("pooled cell counts do not add up to the captures'")
    if sum(c["cells_final"] for c in by_capture.values()) != cells.get("cells_final"):
        problems.append("final cell counts do not add up to the captures'")
    for entry in record["outs"]:
        if not (run / entry["path"]).exists():
            problems.append("missing " + entry["path"])
    return {"ok": not problems, "problems": problems, "captures": [c["id"] for c in record["captures"]],
            "pooled_stages": pooled, "cells": cells}


def pooled_measurements(run: Path) -> dict:
    """Wall seconds and peak RSS of the pooled stages (provisional; not a timing measurement)."""
    out = {}
    for stage in load(run)["stages"]:
        for command in stage["commands"]:
            if "wall_seconds" in command:
                out[stage["name"]] = {"wall_seconds": round(command["wall_seconds"], 1),
                                      "max_rss_gib": round(command["max_rss_kib"] / 1048576, 2)}
    analysis = run / "analysis/run/run_record.json"
    if analysis.exists():
        record = json.loads(analysis.read_text())
        results = record["results"]
        out["analysis_run_detail"] = {
            "cells_input": results.get("n_cells_input"), "fragments": results.get("fragments", {}).get("n_fragments"),
            "peaks": results.get("peaks", {}).get("n_peaks"), "threads": record.get("threads"),
            "peak_rss_mib": record.get("peak_rss_mib"),
            "stages": {s["name"]: [round(s["wall_seconds"], 1), s.get("peak_rss_mib")] for s in record.get("stage_timings", [])}
            if isinstance(record.get("stage_timings"), list) else record.get("stage_timings")}
    return out


def capture_measurements(run: Path) -> dict:
    out = {}
    for capture in load(run)["captures"]:
        out[capture["id"]] = {s["name"]: {c["name"]: [round(c.get("wall_seconds", 0), 1), round(c.get("max_rss_kib", 0) / 1048576, 2)]
                                          for c in s["commands"]} for s in capture["stages"]}
    return out


# ------------------------------------------------------------------ unchanged single-capture behaviour

def unchanged(args) -> int:
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    results = json.loads((out / "results.json").read_text()) if (out / "results.json").exists() else {}
    builds = {"base": args.base.resolve() / "multiomics", "new": args.new.resolve() / "multiomics"}
    runners = {k: Runner(v, out, args.cpus) for k, v in builds.items()}
    for item in args.experiments:
        experiment, fixture = item.split("=")
        experiment = Path(experiment).resolve()
        base = out / fixture
        if fixture in results and results[fixture].get("pass") and not args.redo:
            continue
        base.mkdir(parents=True, exist_ok=True)
        row = {"experiment": str(experiment), "exit": {}, "status": {}, "stages": {}}
        for build, runner in runners.items():
            run = base / build
            if not (run / "multiomics_run.json").exists():
                shutil.rmtree(run, ignore_errors=True)
                row["exit"][build] = runner.count(f"{fixture}.{build}", experiment, run, *args.count_args)
            else:
                row["exit"][build] = json.loads((base / f"{build}.exit.json").read_text())
            (base / f"{build}.exit.json").write_text(json.dumps(row["exit"][build]))
            record = load(run)
            row["status"][build] = record["status"]
            row["stages"][build] = stage_statuses(record["stages"])
        a, b = base / "base", base / "new"
        row["same_outcome"] = (row["exit"]["base"] == row["exit"]["new"] and row["status"]["base"] == row["status"]["new"]
                               and row["stages"]["base"] == row["stages"]["new"])
        row["rendered"] = rendered_equal(a, b, str(builds["base"]), str(builds["new"]))
        row["record_equal"] = record_shape(load(a), a, str(builds["base"])) == record_shape(load(b), b, str(builds["new"]))
        if row["stages"]["base"].get("package") == "complete":
            row["compare"] = compare_capture_dirs(args.lists.get(fixture, fixture), a, b, base / "reports", two_builds=True)
            row["pass"] = bool(row["same_outcome"] and row["rendered"]["equal"] and row["record_equal"] and row["compare"]["pass"])
        else:
            # Both builds stop before packaging (for example no CellTag calls in a shallow fixture):
            # what exists is compared.
            processing = gs4.gs1.compare_dirs(a / "processing", b / "processing", args.lists.get(fixture, fixture),
                                              base / "reports_processing.json", harness=False, pairs=[(a, b)])
            atac = sorted(p.name for p in (a / "atac").iterdir()) if (a / "atac").is_dir() else []
            atac_equal = (not (b / "atac").is_dir() and not atac) or (
                atac == sorted(p.name for p in (b / "atac").iterdir())
                and all((a / "atac" / n).read_bytes() == (b / "atac" / n).read_bytes() for n in atac))
            row["compare"] = {"processing": processing, "atac_equal": atac_equal}
            row["pass"] = bool(row["same_outcome"] and row["rendered"]["equal"] and row["record_equal"]
                               and processing["exit"] == 0 and atac_equal)
        results[fixture] = row
        (out / "results.json").write_text(json.dumps(results, indent=2) + "\n")
        log(f"{fixture}: {'PASS' if row['pass'] else 'FAIL'}")
    ok = all(r.get("pass") for r in results.values())
    log("unchanged single-capture behaviour: " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


# ------------------------------------------------------------------ one rung

def rung(args) -> int:
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    screen = args.screen.resolve()
    runner = Runner(args.bin.resolve() / "multiomics", out, args.cpus)
    results_path = out / "results.json"
    results = json.loads(results_path.read_text()) if results_path.exists() else {}
    threads = [int(t) for t in args.thread_counts.split(",")]
    top = max(threads)
    one = out / f"one{top}"
    steps = args.steps.split(",")

    def save() -> None:
        results_path.write_text(json.dumps(results, indent=2) + "\n")

    def done(step: str) -> bool:
        return step in results and results[step].get("pass") and not args.redo

    if "one" in steps and not done("one"):
        if not (one / "multiomics_run.json").exists():
            shutil.rmtree(one, ignore_errors=True)
            code = runner.count(f"one{top}", screen, one, "--threads", str(top))
        else:
            code = 0 if load(one)["status"] == "complete" else 1
        check = screen_complete(one) if (one / "multiomics_run.json").exists() and code == 0 else {"ok": False}
        results["one"] = {"exit": code, "complete": check, "pass": code == 0 and check["ok"],
                          "pooled": pooled_measurements(one) if code == 0 else {},
                          "captures": capture_measurements(one) if code == 0 else {}}
        save()
        log("one: " + ("PASS" if results["one"]["pass"] else "FAIL"))
        if not results["one"]["pass"]:
            return 1
    ids = capture_ids(one)

    def captures_equal(a_of, b_of, report: Path) -> dict:
        return {i: compare_capture_dirs(args.lists, a_of(i), b_of(i), report / i) for i in ids}

    if "separate" in steps and not done("separate"):
        row = {"exit": {}}
        caps = out / f"caps{top}"
        for i in ids:
            if not (caps / i / "multiomics_run.json").exists():
                shutil.rmtree(caps / i, ignore_errors=True)
                row["exit"][i] = runner.count(f"caps{top}.{i}", screen, caps / i, "--capture", i, "--threads", str(top))
        pooled = out / f"pooled{top}"
        if not (pooled / "multiomics_run.json").exists():
            shutil.rmtree(pooled, ignore_errors=True)
            row["exit"]["pooled"] = runner.count(f"pooled{top}", screen, pooled, "--captures-from", str(caps), "--threads", str(top))
        row["complete"] = screen_complete(pooled, expect_adopted=True)
        # G-C2: each capture inside the single command equals that capture run alone.
        row["g_c2"] = captures_equal(lambda i: caps / i, lambda i: one / "captures" / i, out / "reports/g_c2")
        # G-C2 on every cell's guides, compared whole (the full guide list, the count, the label,
        # the status and the guide counts): the capture alone against the capture in the screen,
        # and each capture's packaged object against the pooled object of both paths.
        row["g_c2_guides"] = {
            "capture_alone_vs_in_screen": {i: guide_sets.packaged_equal(caps / i / "package" / f"{i}.h5mu",
                                                                         one / "captures" / i / "package" / f"{i}.h5mu") for i in ids},
            "pooled_single_command": guide_sets.pooled_equal(one),
            "pooled_separate_path": guide_sets.pooled_equal(pooled)}
        guides_ok = (all(v["pass"] for v in row["g_c2_guides"]["capture_alone_vs_in_screen"].values())
                     and row["g_c2_guides"]["pooled_single_command"]["pass"] and row["g_c2_guides"]["pooled_separate_path"]["pass"])
        # G-C1: the pooled results of the single command and of the separate path are equal.
        row["g_c1"] = compare_pooled(one, pooled, out / "reports/g_c1", {i: r["package"]["h5mu"] == "PASS" for i, r in row["g_c2"].items()})
        row["adopted_untouched"] = all(not json.loads((caps / i / "multiomics_run.json").read_text())["attempts"] for i in ids)
        row["pooled"] = pooled_measurements(pooled)
        row["pass"] = bool(row["complete"]["ok"] and all(r["pass"] for r in row["g_c2"].values()) and guides_ok
                           and row["g_c1"]["pass"] and row["adopted_untouched"])
        results["separate"] = row
        save()
        log(f"separate: G-C2 {'PASS' if all(r['pass'] for r in row['g_c2'].values()) and guides_ok else 'FAIL'}, "
            f"G-C1 {'PASS' if row['g_c1']['pass'] else 'FAIL'}")

    if "threads" in steps and not done("threads"):
        row = {"runs": {}}
        for t in threads:
            if t == top:
                continue
            run = out / f"one{t}"
            if not (run / "multiomics_run.json").exists():
                shutil.rmtree(run, ignore_errors=True)
                code = runner.count(f"one{t}", screen, run, "--threads", str(t))
            else:
                code = 0 if load(run)["status"] == "complete" else 1
            entry = {"exit": code}
            if code == 0:
                entry["captures"] = {i: compare_capture_dirs(args.lists, one / "captures" / i, run / "captures" / i,
                                                             out / f"reports/threads{t}" / i, thread_counts_differ=True)
                                     for i in ids}
                entry["numeric"] = numeric_summary(one, run)
                entry["pooled"] = compare_pooled(one, run, out / f"reports/threads{t}",
                                                 {i: r["package"]["h5mu"] == "PASS" for i, r in entry["captures"].items()})
                entry["measurements"] = pooled_measurements(run)
            entry["pass"] = bool(code == 0 and all(r["pass"] for r in entry["captures"].values()) and entry["pooled"]["pass"])
            row["runs"][str(t)] = entry
            results["threads"] = row
            save()
        row["pass"] = all(e["pass"] for e in row["runs"].values())
        results["threads"] = row
        save()
        log("threads: " + ("PASS" if row["pass"] else "FAIL"))

    if "pooled-threads" in steps and not done("pooled-threads"):
        # The pooled command at each thread count over the same finished captures.
        row = {"runs": {}}
        for t in threads:
            if t == top:
                continue
            run = out / f"pooled_t{t}"
            if not (run / "multiomics_run.json").exists():
                shutil.rmtree(run, ignore_errors=True)
                code = runner.count(f"pooled_t{t}", screen, run, "--captures-from", str(one / "captures"), "--threads", str(t))
            else:
                code = 0 if load(run)["status"] == "complete" else 1
            entry = {"exit": code}
            if code == 0:
                entry["pooled"] = compare_pooled(one, run, out / f"reports/pooled_t{t}", {i: True for i in ids})
                entry["numeric"] = numeric_summary(one, run)
                entry["measurements"] = pooled_measurements(run)
            entry["pass"] = bool(code == 0 and entry["pooled"]["pass"])
            row["runs"][str(t)] = entry
            results["pooled-threads"] = row
            save()
        row["pass"] = all(e["pass"] for e in row["runs"].values())
        results["pooled-threads"] = row
        save()
        log("pooled-threads: " + ("PASS" if row["pass"] else "FAIL"))

    def compare_with_one(run: Path, report: Path) -> dict:
        captures = captures_equal(lambda i: one / "captures" / i, lambda i: run / "captures" / i, report)
        pooled = compare_pooled(one, run, report, {i: r["package"]["h5mu"] == "PASS" for i, r in captures.items()})
        return {"captures": captures, "pooled": pooled,
                "pass": bool(all(r["pass"] for r in captures.values()) and pooled["pass"])}

    if "stops" in steps and not done("stops"):
        run = out / "stops"
        shutil.rmtree(run, ignore_errors=True)
        row = {"exit": [], "status": []}
        for extra in (["--stop-after", "processing"], ["--resume", "--stop-after", "package"], ["--resume"]):
            row["exit"].append(runner.count("stops", screen, run, "--threads", str(top), *extra))
            record = load(run)
            row["status"].append({"screen": record["status"], "captures": {c["id"]: stage_statuses(c["stages"]) for c in record["captures"]},
                                  "pooled": stage_statuses(record["stages"])})
        expected = [
            # after the processing group: every capture processed, none packaged, nothing pooled
            all(s["processing"] == "complete" and s["package"] == "pending" for s in row["status"][0]["captures"].values())
            and row["status"][0]["screen"] == "stopped",
            # after packaging: every capture packaged, the pooled stages pending
            all(s["package"] == "complete" for s in row["status"][1]["captures"].values())
            and row["status"][1]["screen"] == "stopped" and all(v == "pending" for v in row["status"][1]["pooled"].values()),
            row["status"][2]["screen"] == "complete"]
        row["boundaries_as_expected"] = expected
        row["complete"] = screen_complete(run) if row["exit"] == [0, 0, 0] else {"ok": False}
        row["compare"] = compare_with_one(run, out / "reports/stops") if row["complete"]["ok"] else {"pass": False}
        row["pass"] = bool(row["exit"] == [0, 0, 0] and all(expected) and row["complete"]["ok"] and row["compare"]["pass"])
        results["stops"] = row
        save()
        log("stops: " + ("PASS" if row["pass"] else "FAIL"))

    if "resume" in steps and not done("resume"):
        # Every stage in order: each capture's stages, then the pooled stages. The run is
        # interrupted during the next stage not yet interrupted, and resumed (and interrupted
        # again) until it completes; each resume therefore starts at a stage boundary.
        record = load(one)
        order = [(c["id"], s["name"]) for c in record["captures"] for s in c["stages"]] + [("", s["name"]) for s in record["stages"]]
        run = out / "resume"
        shutil.rmtree(run, ignore_errors=True)
        row = {"stages": [f"{c or 'pooled'}:{s}" for c, s in order], "interruptions": []}
        first = True
        for target in order:
            extra = ["--threads", str(top)] + ([] if first else ["--resume"])
            outcome = runner.count_interrupted("resume", screen, run, target, *extra)
            first = False
            state = load(run) if (run / "multiomics_run.json").exists() else {"status": "none", "captures": [], "stages": []}
            interrupted = [f"{c['id']}:{s['name']}" for c in state["captures"] for s in c["stages"]
                           if isinstance(s, dict) and s["status"] == "interrupted"]
            interrupted += [f"pooled:{s['name']}" for s in state["stages"] if isinstance(s, dict) and s["status"] == "interrupted"]
            row["interruptions"].append({"target": f"{target[0] or 'pooled'}:{target[1]}", **outcome,
                                         "screen_status": state["status"], "interrupted_stage": interrupted})
            if state["status"] == "complete":
                break
        final_code = 0
        if load(run)["status"] != "complete":
            final_code = runner.count("resume", screen, run, "--threads", str(top), "--resume")
        row["final_exit"] = final_code
        hit = sorted({s for i in row["interruptions"] for s in i["interrupted_stage"]})
        row["stages_interrupted"] = hit
        row["every_stage_interrupted"] = set(hit) == set(row["stages"])
        row["complete"] = screen_complete(run) if final_code == 0 else {"ok": False}
        row["compare"] = compare_with_one(run, out / "reports/resume") if row["complete"]["ok"] else {"pass": False}
        row["pass"] = bool(final_code == 0 and row["complete"]["ok"] and row["compare"]["pass"] and row["every_stage_interrupted"])
        results["resume"] = row
        save()
        log(f"resume: {'PASS' if row['pass'] else 'FAIL'} (interrupted {len(hit)} of {len(row['stages'])} stages)")

    ok = all(results.get(s, {}).get("pass") for s in steps)
    log(f"rung {out.name}: " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    u = sub.add_parser("unchanged")
    u.add_argument("--base", type=Path, required=True, help="directory with the base build's multiomics")
    u.add_argument("--new", type=Path, required=True)
    u.add_argument("--out", type=Path, required=True)
    u.add_argument("--cpus", default="16-31")
    u.add_argument("--redo", action="store_true")
    u.add_argument("--count-arg", dest="count_args", action="append", default=[])
    u.add_argument("--list", dest="list_items", action="append", default=[], help="FIXTURE=NAME of the tests/reference lists")
    u.add_argument("--allow-build-key", dest="allow_build_keys", action="append", default=[],
                   help="a build-identity key expected to differ between the builds, beyond the source revision "
                        "(for example dependencies/rapidglm when its pin moved); every other condition stays")
    u.add_argument("experiments", nargs="+", help="EXPERIMENT.csv=FIXTURE")
    r = sub.add_parser("rung")
    r.add_argument("--bin", type=Path, required=True)
    r.add_argument("--out", type=Path, required=True)
    r.add_argument("--screen", type=Path, required=True)
    r.add_argument("--lists", required=True, help="fixture name of the tests/reference lists for a capture's processing/")
    r.add_argument("--steps", default="one,separate,threads,stops,resume")
    r.add_argument("--thread-counts", default="1,4,16")
    r.add_argument("--cpus", default="16-31")
    r.add_argument("--redo", action="store_true")
    args = parser.parse_args()
    if args.command == "unchanged":
        args.lists = dict(item.split("=") for item in args.list_items)
        EXPECTED_BUILD_KEYS.update(args.allow_build_keys)
        return unchanged(args)
    return rung(args)


if __name__ == "__main__":
    raise SystemExit(main())
