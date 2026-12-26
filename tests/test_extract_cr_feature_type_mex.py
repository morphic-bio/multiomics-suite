from __future__ import annotations

import gzip
import subprocess
import sys
from pathlib import Path

from scipy.io import mmread


REPO_ROOT = Path(__file__).resolve().parents[1]
EXTRACTOR = REPO_ROOT / "scripts" / "extract_cr_feature_type_mex.py"


def write_mex(base: Path) -> None:
    base.mkdir(parents=True)
    (base / "features.tsv").write_text(
        "\n".join(
            [
                "ENSG1\tGENE1\tGene Expression",
                "AB_CD4\tCD4\tAntibody Capture",
                "HIV_DNA\tHIV_DNA\tCustom",
                "AB_CD8\tCD8\tAntibody Capture",
                "",
            ]
        ),
        encoding="utf-8",
    )
    (base / "barcodes.tsv").write_text("AAAC-1\nGGGT-1\n", encoding="utf-8")
    (base / "matrix.mtx").write_text(
        "\n".join(
            [
                "%%MatrixMarket matrix coordinate integer general",
                "%",
                "4 2 5",
                "1 1 7",
                "2 1 3",
                "3 1 1",
                "4 1 5",
                "4 2 9",
                "",
            ]
        ),
        encoding="utf-8",
    )


def read_gz_lines(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return [line.rstrip("\n") for line in handle]


def test_extract_feature_type_rewrites_feature_axis(tmp_path: Path) -> None:
    source = tmp_path / "combined"
    output = tmp_path / "protein"
    write_mex(source)

    result = subprocess.run(
        [
            sys.executable,
            str(EXTRACTOR),
            "--input-mex-dir",
            str(source),
            "--feature-type",
            "Antibody Capture",
            "--out-dir",
            str(output),
        ],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )

    assert "selected_features=2" in result.stdout
    assert read_gz_lines(output / "features.tsv.gz") == [
        "AB_CD4\tCD4\tAntibody Capture",
        "AB_CD8\tCD8\tAntibody Capture",
    ]
    assert read_gz_lines(output / "barcodes.tsv.gz") == ["AAAC-1", "GGGT-1"]
    matrix = mmread(output / "matrix.mtx.gz").tocsr()
    assert matrix.shape == (2, 2)
    assert matrix[0, 0] == 3
    assert matrix[1, 0] == 5
    assert matrix[1, 1] == 9
