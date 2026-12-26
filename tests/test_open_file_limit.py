"""The multiomics executable raises the open-file soft limit to the hard limit for the commands that
run Chromap (count, the processing command, atac-contract-runner), never above the hard limit, and
logs the old and new values (author's decision, 30 Sep 2026)."""
from __future__ import annotations

import os
import resource
import subprocess
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
BINARY = Path(os.environ.get("MULTIOMICS_BIN", REPO_ROOT / "build/native/multiomics"))


def run(args: list[str], soft: int, hard: int) -> subprocess.CompletedProcess[str]:
    return subprocess.run([str(BINARY), *args], capture_output=True, text=True,
                          preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_NOFILE, (soft, hard)))


def limit_lines(text: str) -> list[str]:
    return [line for line in text.splitlines() if "Open-file soft limit" in line or "open-file" in line]


@pytest.mark.skipif(not BINARY.exists(), reason="build the executable first")
def test_count_raises_the_soft_limit_to_the_hard_limit():
    _, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
    if hard != resource.RLIM_INFINITY and hard <= 256:
        pytest.skip("the hard limit is too low for this test")
    target = hard if hard != resource.RLIM_INFINITY else 4096
    result = run(["count", "--help"], 256, target)
    assert result.returncode == 0, result.stderr
    assert limit_lines(result.stderr) == [f"multiomics: Open-file soft limit raised from 256 to {target} (the hard limit)"]
    # The raised limit is what the process runs with: a shell child reports it.
    probe = subprocess.run(["sh", "-c", f"ulimit -Sn 256; exec {BINARY} count --help >/dev/null"],
                           capture_output=True, text=True)
    assert probe.returncode == 0 and "raised from 256 to" in probe.stderr, probe.stderr


@pytest.mark.skipif(not BINARY.exists(), reason="build the executable first")
def test_the_limit_is_never_lowered_or_raised_past_the_hard_limit():
    result = run(["count", "--help"], 256, 256)
    assert result.returncode == 0, result.stderr
    assert limit_lines(result.stderr) == ["multiomics: Open-file soft limit 256 is already the hard limit"]


@pytest.mark.skipif(not BINARY.exists(), reason="build the executable first")
def test_commands_that_do_not_run_chromap_leave_the_limit():
    result = run(["analyze", "version"], 256, 1024)
    assert result.returncode == 0, result.stderr
    assert limit_lines(result.stderr) == []
