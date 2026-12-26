from __future__ import annotations

import gzip
import subprocess
import sys
from pathlib import Path

import pandas as pd
from scipy.io import mmread


REPO_ROOT = Path(__file__).resolve().parents[1]
CONVERTER = REPO_ROOT / "scripts" / "convert_wide_feature_counts_to_mex.py"


def test_convert_wide_feature_counts_to_mex(tmp_path: Path) -> None:
    input_csv = tmp_path / "wide.csv"
    input_csv.write_text(
        "\n".join(
            [
                ",CELL1,CELL2",
                "CD29-AATAGCGGAGCC,3,0",
                "CD46-GCCAATTGCACT,0,5",
                "bad_struct,9,9",
                "total_reads,12,14",
                "",
            ]
        ),
        encoding="utf-8",
    )
    out = tmp_path / "mex"
    feature_ref = tmp_path / "feature_ref.csv"
    subprocess.run(
        [
            sys.executable,
            str(CONVERTER),
            "--input-csv",
            str(input_csv),
            "--out-dir",
            str(out),
            "--feature-type",
            "Antibody Capture",
            "--drop-feature",
            "bad_struct",
            "--drop-feature",
            "total_reads",
            "--write-feature-ref",
            str(feature_ref),
        ],
        check=True,
        cwd=REPO_ROOT,
    )

    matrix = mmread(out / "matrix.mtx.gz").tocsr()
    assert matrix.shape == (2, 2)
    assert int(matrix.sum()) == 8
    with gzip.open(out / "features.tsv.gz", "rt") as handle:
        features = [line.rstrip("\n").split("\t") for line in handle]
    assert features == [
        ["CD29-AATAGCGGAGCC", "CD29", "Antibody Capture"],
        ["CD46-GCCAATTGCACT", "CD46", "Antibody Capture"],
    ]
    with gzip.open(out / "barcodes.tsv.gz", "rt") as handle:
        assert [line.strip() for line in handle] == ["CELL1", "CELL2"]

    ref = pd.read_csv(feature_ref)
    assert ref.loc[0, "sequence"] == "AATAGCGGAGCC"
    assert ref.loc[1, "name"] == "CD46"
