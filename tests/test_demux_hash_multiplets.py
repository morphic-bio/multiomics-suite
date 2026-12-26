from __future__ import annotations

import gzip
import json
import subprocess
import sys
from pathlib import Path

import pytest


REPO_ROOT = Path(__file__).resolve().parents[1]
DEMUX = REPO_ROOT / "scripts" / "demux_hash_multiplets.py"


def write_mex(base: Path, features: list[list[str]], barcodes: list[str], entries: list[tuple[int, int, int]]) -> None:
    base.mkdir(parents=True)
    (base / "features.tsv").write_text(
        "".join("\t".join(row) + "\n" for row in features),
        encoding="utf-8",
    )
    (base / "barcodes.tsv").write_text(
        "".join(barcode + "\n" for barcode in barcodes),
        encoding="utf-8",
    )
    lines = [
        "%%MatrixMarket matrix coordinate integer general\n",
        "%\n",
        f"{len(features)} {len(barcodes)} {len(entries)}\n",
    ]
    lines.extend(f"{row} {col} {value}\n" for row, col, value in entries)
    (base / "matrix.mtx").write_text("".join(lines), encoding="utf-8")


def make_synthetic_mex(tmp_path: Path) -> Path:
    features = [
        ["CD4", "CD4", "Antibody Capture"],
        ["CD8", "CD8", "Antibody Capture"],
        ["hashtag1", "hashtag1", "Antibody Capture"],
        ["hashtag2", "hashtag2", "Antibody Capture"],
        ["ENSG1", "GENE1", "Gene Expression"],
    ]
    barcodes = ["BC_S1-1", "BC_S2-1", "BC_DBL-1", "BC_NEG-1"]
    entries = [
        (1, 1, 50),
        (2, 2, 40),
        (3, 1, 20),
        (3, 2, 1),
        (4, 2, 15),
        (4, 3, 8),
        (3, 3, 10),
        (3, 4, 1),
        (5, 1, 100),
    ]
    mex_dir = tmp_path / "combined_mex"
    write_mex(mex_dir, features, barcodes, entries)
    return mex_dir


def run_demux(tmp_path: Path, mex_dir: Path, *extra_args: str) -> Path:
    out_dir = tmp_path / "demux"
    cmd = [
        sys.executable,
        str(DEMUX),
        "--input-mex-dir",
        str(mex_dir),
        "--out-dir",
        str(out_dir),
        *extra_args,
    ]
    subprocess.run(cmd, check=True, cwd=REPO_ROOT)
    return out_dir


def read_feature_types(path: Path) -> list[str]:
    opener = gzip.open if path.suffix == ".gz" else path.open
    with opener(path, "rt", encoding="utf-8") as handle:
        return [line.split("\t")[2].strip() for line in handle if line.strip()]


def test_demux_hash_multiplets_splits_and_classifies(tmp_path: Path) -> None:
    mex_dir = make_synthetic_mex(tmp_path)
    out_dir = run_demux(tmp_path, mex_dir)

    protein_features = read_feature_types(out_dir / "protein" / "features.tsv.gz")
    hash_features = read_feature_types(out_dir / "hash" / "features.tsv.gz")
    assert protein_features == ["Antibody Capture", "Antibody Capture"]
    assert hash_features == ["Multiplexing Capture", "Multiplexing Capture"]

    summary = json.loads((out_dir / "summary.json").read_text(encoding="utf-8"))
    assert summary["n_protein_features"] == 2
    assert summary["n_hash_features"] == 2
    assert summary["hash_features"] == ["hashtag1", "hashtag2"]
    assert summary["n_singlet"] == 2
    assert summary["n_doublet"] == 1
    assert summary["n_negative"] == 1

    singlets = (out_dir / "singlet_barcodes.tsv").read_text(encoding="utf-8").splitlines()
    doublets = (out_dir / "doublet_barcodes.tsv").read_text(encoding="utf-8").splitlines()
    negatives = (out_dir / "negative_barcodes.tsv").read_text(encoding="utf-8").splitlines()
    assert singlets == ["BC_S1-1", "BC_S2-1"]
    assert doublets == ["BC_DBL-1"]
    assert negatives == ["BC_NEG-1"]

    assignments = (out_dir / "demux_assignments.tsv").read_text(encoding="utf-8").splitlines()
    header, row_s1, row_s2, row_dbl, row_neg = assignments
    assert header.startswith("barcode\thash_assignment\thash_classification")
    assert row_s1.split("\t")[0:3] == ["BC_S1-1", "hashtag1", "singlet"]
    assert row_s2.split("\t")[0:3] == ["BC_S2-1", "hashtag2", "singlet"]
    assert row_dbl.split("\t")[0:3] == ["BC_DBL-1", "Doublet", "doublet"]
    assert row_neg.split("\t")[0:3] == ["BC_NEG-1", "Negative", "negative"]


def test_demux_hash_multiplets_requires_hash_rows(tmp_path: Path) -> None:
    mex_dir = tmp_path / "no_hash"
    write_mex(
        mex_dir,
        [["CD4", "CD4", "Antibody Capture"]],
        ["BC1-1"],
        [(1, 1, 5)],
    )
    with pytest.raises(subprocess.CalledProcessError):
        run_demux(tmp_path, mex_dir)
