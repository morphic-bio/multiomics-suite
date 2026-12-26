"""scripts/run_timed.py version 2: no false "contaminated" verdicts, still catches outside load.

Unit tests replay the I/O figures of real records. The integration tests run
the frozen version 1 wrapper (tests/fixtures/run_timed_v1_nm_refresh.py, the
nm-refresh copy, sha256 d3e35257...) and version 2 on the same workloads on the
md0 array. They write gigabytes and need an otherwise idle host, so they run
only with RUN_TIMED_INTEGRATION=1, ideally under the shared timing lock:

    flock /data/e2e_bench_20260926/timed.lock \\
      env RUN_TIMED_INTEGRATION=1 python3 -m pytest -q tests/test_run_timed.py
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import textwrap
import time
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
V2 = REPO_ROOT / "scripts" / "run_timed.py"
V1 = REPO_ROOT / "tests" / "fixtures" / "run_timed_v1_nm_refresh.py"
V1_SHA256 = "d3e352570395eeac4ea08d8aabbab595ee930ccdeec6c1e9f963d5dcf474dd27"
SCRATCH = Path(os.environ.get("RUN_TIMED_SCRATCH", "/data/perf_lane_throughput_20260929/run_timed_tests"))
# HOST_LOAD.json of every integration run is kept here as evidence.
EVIDENCE = Path(os.environ.get("RUN_TIMED_EVIDENCE", str(SCRATCH.parent / "run_timed_test_records")))
sys.path.insert(0, str(REPO_ROOT / "scripts"))

import run_timed  # noqa: E402


def test_v1_fixture_is_the_frozen_nm_refresh_copy():
    assert hashlib.sha256(V1.read_bytes()).hexdigest() == V1_SHA256


# ------------------------------------------------------------------ unit tests

def test_short_run_journal_bytes_are_not_outside_io():
    """star_suite_v1100_gates_20260928/gs3_remaining/flex100k/110/rep3: 15.3 s,
    tree 118,784 B, md0 434,176 B. Version 1 called it contaminated (72.6%
    "other" I/O); the 315 KB are journal and metadata writes."""
    legacy = run_timed.legacy_v1([
        {"md0_io_bytes": 1000, "tree_io_bytes_v1": 0},
        {"md0_io_bytes": 1000 + 434176, "tree_io_bytes_v1": 118784},
    ])
    assert legacy["other_io_fraction"] == pytest.approx(0.7264, abs=1e-4)
    verdict = run_timed.io_verdict(434176, 118784, 15.3, 0.05, 10.0)
    assert verdict["io_clean"] and verdict["other_io_bytes_estimate"] == 315392


def test_sustained_outside_io_is_still_contaminated():
    # 30 s run, 4.6 GB own reads, 1.2 GB of someone else's writes on md0.
    verdict = run_timed.io_verdict(5_800_000_000, 4_600_000_000, 30.0, 0.05, 10.0)
    assert not verdict["io_clean"]
    # 6 GB of outside writes in 60 s: caught beside a 20 GB run; beside a
    # 200 GB run it is under 5% of md0 bytes, the unchanged relative rule.
    verdict = run_timed.io_verdict(20_000_000_000 + 6_000_000_000, 20_000_000_000, 60.0, 0.05, 10.0)
    assert not verdict["io_clean"]
    verdict = run_timed.io_verdict(200_000_000_000 + 6_000_000_000, 200_000_000_000, 60.0, 0.05, 10.0)
    assert verdict["io_clean"]


def test_missing_device_is_not_an_io_failure():
    assert run_timed.io_verdict(None, 123, 10.0, 0.05, 10.0)["io_clean"]


# ---------------------------------------------------------- integration tests

def _on_md0(path: Path) -> bool:
    try:
        return os.major(path.stat().st_dev) == 9 and run_timed.device_bytes("md0") is not None
    except FileNotFoundError:
        return False


integration = pytest.mark.skipif(
    os.environ.get("RUN_TIMED_INTEGRATION") != "1" or not _on_md0(SCRATCH.parent),
    reason="set RUN_TIMED_INTEGRATION=1 on an idle host with md0 (writes gigabytes)")


@pytest.fixture()
def scratch(tmp_path_factory):
    SCRATCH.mkdir(parents=True, exist_ok=True)
    base = SCRATCH / f"t{os.getpid()}_{time.time_ns()}"
    base.mkdir()
    yield base
    subprocess.run(["rm", "-rf", str(base)], check=False)
    os.sync()


def _python(code: str) -> list[str]:
    return [sys.executable, "-c", textwrap.dedent(code)]


def _run(wrapper: Path, record: Path, command: list[str], *extra: str) -> dict:
    result = subprocess.run([sys.executable, str(wrapper), "--record-dir", str(record),
                             "--interval", "0.5", *extra, "--", *command],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    summary = json.loads((record / "HOST_LOAD.json").read_text())
    test = os.environ.get("PYTEST_CURRENT_TEST", "unknown").split(" ")[0].split("::")[-1]
    keep = EVIDENCE / time.strftime("%Y%m%dT%H%M%S") / test / ("v1" if wrapper == V1 else "v2")
    keep.mkdir(parents=True, exist_ok=True)
    for name in ("HOST_LOAD.json", "HOST_LOAD.tsv", "host_before.json"):
        if (record / name).is_file():
            (keep / name).write_bytes((record / name).read_bytes())
    return summary


def _wait_quiet(seconds: float = 3.0) -> None:
    os.sync()
    time.sleep(seconds)


@integration
def test_metadata_only_workload_false_positive(scratch):
    """Creating many empty files writes only journal and metadata (kernel threads)."""
    command = _python(f"""
        import os, time
        base = {str(scratch)!r}
        for i in range(300):
            d = os.path.join(base, f"d{{i}}")
            os.mkdir(d)
            for j in range(10):
                open(os.path.join(d, f"f{{j}}"), "w").close()
        time.sleep(12)
    """)
    _wait_quiet()
    v1 = _run(V1, scratch / "rec_v1", command)
    subprocess.run(["rm", "-rf", *map(str, scratch.glob("d*"))], check=True)
    _wait_quiet()
    v2 = _run(V2, scratch / "rec_v2", command)
    # The workload writes no file data (a few KB of interpreter reads at most).
    assert v1["tree_io_bytes"] < (1 << 20) and v1["md0_io_bytes"] > 0
    assert v1["other_io_fraction"] > 0.05 and v1["verdict"] == "contaminated"
    assert v2["verdict"] == "clean", v2
    assert v2["legacy_v1"]["verdict"] == "contaminated"  # the same samples, judged the old way


@integration
def test_previous_step_delayed_writes_false_positive(scratch):
    """Dirty data from the step before the timed command lands inside version 1's window."""
    def previous_step() -> None:
        with open(scratch / "previous_step.bin", "wb") as handle:
            for _ in range(400):
                handle.write(os.urandom(1 << 20))

    command = _python("import time; time.sleep(40)")
    _wait_quiet()
    previous_step()
    v1 = _run(V1, scratch / "rec_v1", command)
    (scratch / "previous_step.bin").unlink()
    _wait_quiet()
    previous_step()
    v2 = _run(V2, scratch / "rec_v2", command)
    assert v1["md0_io_bytes"] >= 300 << 20 and v1["verdict"] == "contaminated"
    assert v2["verdict"] == "clean", v2
    assert v2["presync_seconds"] >= 0 and v2["md0_io_bytes"] < 100 << 20


@integration
def test_own_delayed_writes_are_charged_to_the_command(scratch):
    """The command's writes land after it exits; version 2 flushes them into its window."""
    command = _python(f"""
        import os
        with open({str(scratch / 'own.bin')!r}, "wb") as handle:
            for _ in range(400):
                handle.write(os.urandom(1 << 20))
    """)
    _wait_quiet()
    v2 = _run(V2, scratch / "rec_v2", command)
    assert v2["verdict"] == "clean", v2
    assert v2["tree_io_detail"]["write_bytes"] >= 400 << 20
    assert v2["md0_io_bytes"] >= 400 << 20  # the settle flush put them in the window
    assert v2["md0_io_bytes_at_exit"] < v2["md0_io_bytes"]


def _outside_writer(path: Path, megabytes: int, delay: float) -> subprocess.Popen:
    code = f"""
        import os, time
        time.sleep({delay})
        with open({str(path)!r}, "wb") as handle:
            for i in range({megabytes}):
                handle.write(os.urandom(1 << 20))
                if i % 64 == 63:
                    handle.flush(); os.fsync(handle.fileno())
            handle.flush(); os.fsync(handle.fileno())
    """
    # A new session: not a descendant of the wrapper, so it is outside load.
    return subprocess.Popen(_python(code), start_new_session=True)


@integration
def test_outside_writes_are_caught(scratch):
    _wait_quiet()
    outside = _outside_writer(scratch / "outside.bin", 1500, delay=1.0)
    v2 = _run(V2, scratch / "rec_v2", _python("import time; time.sleep(12)"))
    assert outside.wait() == 0
    assert v2["verdict"] == "contaminated" and "other_io" in v2["failed_criteria"], v2
    assert v2["other_io_bytes_estimate"] >= 1000 << 20


@integration
def test_outside_writes_hidden_by_v1_double_counting_are_caught(scratch):
    """A child writes 1 GiB and exits; its parent then includes those bytes too.
    Version 1 counts them twice, which hides 800 MB of outside writes."""
    command = ["sh", "-c",
               f"dd if=/dev/zero of={scratch / 'own.bin'} bs=1M count=1024 conv=fsync status=none; sleep 10"]
    outside_path = scratch / "outside.bin"
    _wait_quiet()
    outside = _outside_writer(outside_path, 800, delay=2.0)
    v1 = _run(V1, scratch / "rec_v1", command)
    assert outside.wait() == 0
    outside_path.unlink()
    (scratch / "own.bin").unlink()
    _wait_quiet()
    outside = _outside_writer(outside_path, 800, delay=2.0)
    v2 = _run(V2, scratch / "rec_v2", command)
    assert outside.wait() == 0
    assert v1["tree_io_bytes"] > 1.5 * (1 << 30)  # counted twice
    assert v1["verdict"] == "clean"  # outside writes missed
    assert v2["tree_io_bytes"] < 1.2 * (1 << 30)
    assert v2["verdict"] == "contaminated" and "other_io" in v2["failed_criteria"], v2
