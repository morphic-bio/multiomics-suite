"""Check real-read acquisition contracts without fetching network data."""
import gzip
import json
from pathlib import Path
import subprocess
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import fetch_dogmaplex_downsample as down
from fetch_sra_10x_fastqs import LAYOUTS


@pytest.fixture
def acquisition(tmp_path, monkeypatch):
    table = tmp_path / "runs.csv"
    table.write_text("source inventory\n")
    root = tmp_path / "downsample"
    rows = {lib: {"Run": f"SRR{i}"} for i, lib in enumerate(LAYOUTS, 1)}
    libraries = {r["Run"]: lib for lib, r in rows.items()}
    commands = []
    monkeypatch.setattr(down, "select_runs", lambda *a: rows)
    monkeypatch.setattr(sys, "argv", ["fetch", "--run-table", str(table), "--output-dir", str(root),
                                     "--gex-spots", "2", "--atac-spots", "2", "--feature-spots", "2"])

    def metadata(cmd, **kwargs):
        commands.append(cmd)
        lengths, _ = LAYOUTS[libraries[cmd[1]]]
        return json.dumps([{"READ_LEN": lengths, "READ_TYPE": [0] * len(lengths)}])

    def execute(cmd, **kwargs):
        commands.append(cmd)
        if cmd[0] == "fastq-dump":
            acc = cmd[-1]
            dest = Path(cmd[cmd.index("-O") + 1])
            for i, length in enumerate(LAYOUTS[libraries[acc]][0], 1):
                (dest / f"{acc}_{i}.fastq").write_text(
                    "".join(f"@{acc}.{j}\n{'A' * length}\n+\n{'I' * length}\n" for j in [1, 2]))
        else:
            assert cmd[0] == "pigz"
            kwargs["stdout"].write(gzip.compress(Path(cmd[-1]).read_bytes()))
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(down.subprocess, "check_output", metadata)
    monkeypatch.setattr(down.subprocess, "run", execute)
    return root, commands, execute


def test_all_barcode_and_index_reads_retained(acquisition):
    root, commands, _ = acquisition
    down.main()
    receipt = json.loads((root / "fetch_record.json").read_text())
    assert receipt["status"] == "complete"
    for entry in receipt["runs"]:
        lengths, roles = LAYOUTS[entry["library"]]
        assert [(f["role"], f["read_length"]) for f in entry["files"]] == list(zip(roles, lengths))
        assert all(f["records"] == 2 and len(f["sha256"]) == 64 for f in entry["files"])
        for f in entry["files"]:
            with gzip.open(f["path"], "rt") as handle:
                assert len(handle.readlines()) == 8
    assert not list((root / "dump").glob("*/*.fastq"))
    assert all("--skip-technical" not in c and "--split-3" not in c and c[0] != "prefetch" for c in commands)


def test_compression_failure_retains_source_and_failed_receipt(acquisition, monkeypatch):
    root, _, execute = acquisition

    def fail_compression(cmd, **kwargs):
        if cmd[0] == "pigz":
            raise subprocess.CalledProcessError(1, cmd)
        return execute(cmd, **kwargs)

    monkeypatch.setattr(down.subprocess, "run", fail_compression)
    with pytest.raises(subprocess.CalledProcessError):
        down.main()
    receipt = json.loads((root / "fetch_record.json").read_text())
    assert receipt["status"] == "failed"
    assert len(list((root / "dump").glob("*/*.fastq"))) == 4
