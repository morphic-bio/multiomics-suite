"""Tests for HIV DOGMA GSE239916 smoke input preparation."""
from __future__ import annotations

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

from scripts.prepare_hiv_dogma_gse239916_smoke_inputs import (
    build_state_mex,
    parse_hiv_barcode_table,
    subset_matrix,
)


def test_parse_hiv_barcode_table_filters_participant(tmp_path: Path) -> None:
    text = "cell\tHIV_DNA\tcopies\nYW8_AAAC-1\tpositive\t5\nYW9_AAAC-1\tpositive\t3\n"
    path = tmp_path / "bc_ATAC_HIV.txt"
    path.write_text(text, encoding="utf-8")
    counts = parse_hiv_barcode_table(path, "YW8")
    assert counts == {"AAAC-1": 5}


def test_build_state_mex_sparse_features() -> None:
    barcodes = ["AAAC-1", "AAAG-1", "AAAT-1"]
    dna = {"AAAC-1": 4, "AAAT-1": 2}
    rna = {"AAAG-1": 7}
    matrix, rows = build_state_mex(barcodes, dna, rna)
    assert matrix.shape == (2, 3)
    assert [row[0] for row in rows] == ["HIV_DNA", "HIV_RNA"]
    assert matrix[0, 0] == 4
    assert matrix[1, 1] == 7
    assert matrix[0, 2] == 2


def test_subset_matrix_by_feature_type() -> None:
    import scipy.sparse as sp

    matrix = sp.csr_matrix([[1, 0], [0, 2], [3, 4]])
    rows = [["g1", "G1", "Gene Expression"], ["p1", "P1", "Antibody Capture"], ["pk1", "PK1", "Peaks"]]
    types = [row[2] for row in rows]
    sub, sub_rows = subset_matrix(matrix, rows, types, "Antibody Capture")
    assert sub.shape == (1, 2)
    assert sub_rows == [["p1", "P1", "Antibody Capture"]]
