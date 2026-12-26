from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest


REPO_ROOT = Path(__file__).resolve().parents[1]
VALIDATOR = REPO_ROOT / "scripts" / "validate_eccite_protein_guide_signal.py"
ECCITE_ROOT = Path(os.environ.get("ECCITE_FIXTURE_ROOT", "/tmp/eccite_gse126310"))
ECCITE_PROTEIN = ECCITE_ROOT / "mex/K_ADT"
ECCITE_GUIDE = ECCITE_ROOT / "mex/K_GDO"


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


def test_validate_eccite_protein_guide_signal_synthetic(tmp_path: Path) -> None:
    barcodes = ["CELL1", "CELL2", "CELL3", "CELL4"]
    write_mex(
        tmp_path / "protein",
        [
            ["CD29-A", "CD29", "Antibody Capture"],
            ["CD46-A", "CD46", "Antibody Capture"],
        ],
        barcodes,
        [(1, 1, 20), (2, 1, 100), (1, 2, 100), (2, 2, 20), (1, 3, 90), (2, 3, 25), (1, 4, 95), (2, 4, 30)],
    )
    write_mex(
        tmp_path / "guide",
        [
            ["G_CD29", "CD291", "CRISPR Guide Capture"],
            ["G_CD46", "CD461", "CRISPR Guide Capture"],
            ["G_NT", "NT4", "CRISPR Guide Capture"],
        ],
        barcodes,
        [(1, 1, 10), (2, 2, 10), (3, 3, 10), (1, 4, 1), (2, 4, 1), (3, 4, 1)],
    )
    output_json = tmp_path / "result.json"
    subprocess.run(
        [
            sys.executable,
            str(VALIDATOR),
            "--protein-mex-dir",
            str(tmp_path / "protein"),
            "--guide-mex-dir",
            str(tmp_path / "guide"),
            "--output-json",
            str(output_json),
        ],
        check=True,
        cwd=REPO_ROOT,
    )
    result = json.loads(output_json.read_text(encoding="utf-8"))
    assert result["passed"] is True
    cd29 = next(item for item in result["comparisons"] if item["protein"] == "CD29")
    cd46 = next(item for item in result["comparisons"] if item["protein"] == "CD46")
    assert cd29["matching_mean_adt"] < cd29["nonmatching_mean_adt"]
    assert cd46["matching_mean_adt"] < cd46["nonmatching_mean_adt"]
    assert cd29["matching_lower_than_negative"] is True
    assert cd46["matching_lower_than_negative"] is True


def test_validate_eccite_read_mex_mixed_compression(tmp_path: Path) -> None:
    import gzip
    import importlib.util

    base = tmp_path / "mixed"
    base.mkdir()
    with gzip.open(base / "features.tsv.gz", "wt") as handle:
        handle.write("CD29-A\tCD29\tAntibody Capture\n")
    (base / "barcodes.tsv").write_text("CELL1\n", encoding="utf-8")
    (base / "matrix.mtx").write_text(
        "\n".join(
            [
                "%%MatrixMarket matrix coordinate integer general",
                "%",
                "1 1 1",
                "1 1 5",
                "",
            ]
        ),
        encoding="utf-8",
    )

    spec = importlib.util.spec_from_file_location("validate_eccite_protein_guide_signal", VALIDATOR)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    barcodes, feature_names, matrix = module.read_mex(base)
    assert barcodes == ["CELL1"]
    assert feature_names == ["CD29"]
    assert matrix.shape == (1, 1)
    assert int(matrix.sum()) == 5


@pytest.mark.skipif(
    not ECCITE_PROTEIN.exists() or not ECCITE_GUIDE.exists(),
    reason="ECCITE fixture unavailable; set ECCITE_FIXTURE_ROOT to its retained location",
)
def test_validate_eccite_protein_guide_signal_local_fixture(tmp_path: Path) -> None:
    output_json = tmp_path / "eccite_result.json"
    subprocess.run(
        [
            sys.executable,
            str(VALIDATOR),
            "--protein-mex-dir",
            str(ECCITE_PROTEIN),
            "--guide-mex-dir",
            str(ECCITE_GUIDE),
            "--output-json",
            str(output_json),
        ],
        check=True,
        cwd=REPO_ROOT,
    )
    result = json.loads(output_json.read_text(encoding="utf-8"))
    assert result["passed"] is True
    assert result["n_cells"] == 6695
    assert result["n_shared_barcodes"] == 6695
    for item in result["comparisons"]:
        if item["n_negative"] > 0:
            assert item["matching_lower_than_negative"] is True
