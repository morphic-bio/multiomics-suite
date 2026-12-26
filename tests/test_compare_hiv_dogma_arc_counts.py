from __future__ import annotations

import importlib.util
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = REPO_ROOT / "scripts" / "compare_hiv_dogma_arc_counts.py"


def load_module():
    spec = importlib.util.spec_from_file_location("compare_hiv_dogma_arc_counts", SCRIPT)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def write_mex(base: Path) -> None:
    base.mkdir(parents=True)
    (base / "features.tsv").write_text(
        "\n".join(
            [
                "ENSG1\tGENE1\tGene Expression",
                "ENSG2\tGENE2\tGene Expression",
                "",
            ]
        ),
        encoding="utf-8",
    )
    (base / "barcodes.tsv").write_text("CELL_A-1\nCELL_B-1\nCELL_C-1\n", encoding="utf-8")
    (base / "matrix.mtx").write_text(
        "\n".join(
            [
                "%%MatrixMarket matrix coordinate integer general",
                "%",
                "2 3 4",
                "1 1 7",
                "2 1 3",
                "1 2 5",
                "2 3 11",
                "",
            ]
        ),
        encoding="utf-8",
    )


def test_subset_mex_barcodes_uses_external_filter_order(tmp_path: Path) -> None:
    module = load_module()
    mex_dir = tmp_path / "gene_raw"
    write_mex(mex_dir)
    barcode_filter = tmp_path / "genefull_filtered_barcodes.tsv"
    barcode_filter.write_text("CELL_C-1\nCELL_A-1\nMISSING-1\nCELL_C-1\n", encoding="utf-8")

    mex = module.read_mex(mex_dir, feature_type="Gene Expression")
    subset = module.subset_mex_barcodes(mex, barcode_filter)

    assert subset.barcodes == ["CELL_C", "CELL_A"]
    assert subset.matrix.shape == (2, 2)
    assert subset.matrix[0, 0] == 0
    assert subset.matrix[1, 0] == 11
    assert subset.matrix[0, 1] == 7
    assert subset.matrix[1, 1] == 3


def test_barcode_set_overlap_reports_jaccard() -> None:
    module = load_module()
    overlap = module.barcode_set_overlap(
        ["CELL_A", "CELL_B", "CELL_C", "CELL_C"],
        ["CELL_B", "CELL_C", "CELL_D"],
    )

    assert overlap["a_barcodes"] == 3
    assert overlap["b_barcodes"] == 3
    assert overlap["shared_barcodes"] == 2
    assert overlap["a_only_barcodes"] == 1
    assert overlap["b_only_barcodes"] == 1
    assert overlap["a_shared_fraction"] == 2 / 3
    assert overlap["b_shared_fraction"] == 2 / 3
    assert overlap["jaccard"] == 0.5
