"""Exercise acquisition ownership and recovery without network downloads."""
import csv
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import prefetch_dogmaplex_dataset as bulk


@pytest.fixture
def table(tmp_path):
    path = tmp_path / "runinfo.csv"
    with path.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=["Run", "LibraryName", "Consent", "size_MB"])
        writer.writeheader()
        for lane in range(1, 29):
            for i, lib in enumerate(("GEX", "ATAC", "ADT", "HTO", "CT")):
                writer.writerow(dict(Run=f"SRR{lane * 10 + i}",
                                     LibraryName=f"DOGMA-plex {lib} library {lane}",
                                     Consent="public", size_MB=1))
    return path


def test_inventory_excludes_lane_one_and_rejects_shared_accession(table):
    jobs = bulk.inventory(table, [1])
    assert len(jobs) == 135
    assert {job["lane"] for job in jobs} == set(range(2, 29))
    assert len({job["accession"] for job in jobs}) == 135
    table.write_text(table.read_text().replace("SRR20,", "SRR10,"))
    with pytest.raises(ValueError, match="Repeated accession"):
        bulk.inventory(table, [1])


def test_retry_then_resume_and_detect_changed_completed_file(table, tmp_path, monkeypatch):
    root = tmp_path / "acquisition"
    (root / "logs").mkdir(parents=True)
    args = SimpleNamespace(output_dir=root, run_table=table, exclude_lanes=[1],
                           workers=1, min_free_gib=1, attempts=2, retry_delay=0)
    monkeypatch.setattr(bulk.subprocess, "check_output", lambda *a, **k: "prefetch test")
    monkeypatch.setattr(bulk.shutil, "disk_usage", lambda p: SimpleNamespace(free=10**15))
    jobs = bulk.inventory(table, [1])[:2]
    calls = []

    def prefetch(cmd, **kwargs):
        acc = cmd[-1]
        calls.append(acc)
        assert "--verify" in cmd and "--resume" in cmd and "--force" not in cmd
        if len(calls) == 1:
            return SimpleNamespace(returncode=1)
        source = root / "sra" / acc / f"{acc}.sra"
        source.parent.mkdir(parents=True, exist_ok=True)
        source.write_bytes(b"verified data")
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(bulk.subprocess, "run", prefetch)
    assert bulk.Queue(args, jobs).run(jobs) == 0
    assert calls == [jobs[0]["accession"], jobs[0]["accession"], jobs[1]["accession"]]
    calls.clear()
    assert bulk.Queue(args, jobs).run(jobs) == 0
    assert calls == []
    acc = jobs[0]["accession"]
    (root / "sra" / acc / f"{acc}.sra").write_bytes(b"corrupt")
    assert bulk.Queue(args, jobs).data["runs"][acc]["status"] == "pending"


def test_one_failure_does_not_abandon_remaining_downloads(table, tmp_path, monkeypatch):
    root = tmp_path / "acquisition"
    (root / "logs").mkdir(parents=True)
    args = SimpleNamespace(output_dir=root, run_table=table, exclude_lanes=[1],
                           workers=2, min_free_gib=1, attempts=1, retry_delay=0)
    monkeypatch.setattr(bulk.subprocess, "check_output", lambda *a, **k: "prefetch test")
    monkeypatch.setattr(bulk.shutil, "disk_usage", lambda p: SimpleNamespace(free=10**15))
    jobs = bulk.inventory(table, [1])[:3]

    def prefetch(cmd, **kwargs):
        acc = cmd[-1]
        if acc == jobs[0]["accession"]:
            return SimpleNamespace(returncode=1)
        source = root / "sra" / acc / f"{acc}.sra"
        source.parent.mkdir(parents=True, exist_ok=True)
        source.write_bytes(b"data")
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(bulk.subprocess, "run", prefetch)
    assert bulk.Queue(args, jobs).run(jobs) == 1
    record = json.loads((root / "bulk_prefetch.json").read_text())
    assert record["status"] == "complete_with_errors"
    assert record["counts"] == {"complete": 2, "failed": 1}
