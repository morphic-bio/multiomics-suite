from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
import scipy.sparse as sp


REPO_ROOT = Path(__file__).resolve().parents[1]
GENERATOR = REPO_ROOT / "scripts" / "generate_four_factor_qc.py"


def make_four_factor_fixture(tmp_path: Path) -> Path:
    cells = ["CELL1", "CELL2", "CELL3"]
    rna = ad.AnnData(
        X=sp.csr_matrix(
            [
                [6, 0, 1],
                [1, 5, 0],
                [0, 1, 4],
            ],
            dtype=np.float32,
        ),
        obs=pd.DataFrame(index=cells),
        var=pd.DataFrame(index=["ITGB1", "CD46", "MS4A1"]),
    )
    rna.obsm["X_umap"] = np.asarray([[0.0, 0.0], [1.0, 0.2], [0.3, 1.0]], dtype=np.float32)

    atac = ad.AnnData(
        X=sp.csr_matrix([[5, 1], [3, 2], [4, 0]], dtype=np.float32),
        obs=pd.DataFrame({"atac_frip": [0.6, 0.4, 0.5]}, index=cells),
        var=pd.DataFrame(index=["chr1:1-100", "chr2:1-100"]),
    )

    protein = ad.AnnData(
        X=sp.csr_matrix([[10, 1], [0, 12], [0, 0]], dtype=np.float32),
        obs=pd.DataFrame(
            {
                "protein_barcode_present": [True, True, False],
                "protein_module_call": [True, True, False],
                "protein_top_feature_fraction": [10 / 11, 1.0, 0.0],
            },
            index=cells,
        ),
        var=pd.DataFrame(
            {
                "feature_ids": ["AB_CD29", "AB_CD46"],
                "feature_names": ["CD29", "CD46"],
                "feature_types": ["Antibody Capture", "Antibody Capture"],
            },
            index=["AB_CD29", "AB_CD46"],
        ),
    )
    protein.layers["counts"] = protein.X.copy()

    guide = ad.AnnData(
        X=sp.csr_matrix([[5, 0], [0, 7], [0, 0]], dtype=np.float32),
        obs=pd.DataFrame({"guide_barcode_present": [True, True, False]}, index=cells),
        var=pd.DataFrame(
            {
                "feature_ids": ["G_CD29", "G_CD46"],
                "feature_names": ["CD29-1", "CD46-1"],
                "feature_types": ["CRISPR Guide Capture", "CRISPR Guide Capture"],
            },
            index=["G_CD29", "G_CD46"],
        ),
    )
    guide.layers["counts"] = guide.X.copy()

    mdata = md.MuData({"rna": rna, "atac": atac, "protein": protein, "guide": guide})
    mdata.uns["multiome"] = {
        "n_joined_cells": 3,
        "n_four_factor_overlap": 2,
        "protein_n_vars": 2,
        "guide_n_vars": 2,
    }
    path = tmp_path / "four_factor.h5mu"
    mdata.write(path)
    return path


def test_generate_four_factor_qc_summary(tmp_path: Path) -> None:
    mudata_path = make_four_factor_fixture(tmp_path)
    out = tmp_path / "qc" / "four_factor"
    subprocess.run(
        [
            sys.executable,
            str(GENERATOR),
            "--mudata",
            str(mudata_path),
            "--output-prefix",
            str(out),
            "--identity-mod",
            "guide",
            "--protein-marker",
            "CD29",
            "--rna-marker",
            "ITGB1",
            "--no-png",
        ],
        check=True,
        cwd=REPO_ROOT,
    )

    assert (tmp_path / "qc" / "four_factor.html").exists()
    assert (tmp_path / "qc" / "four_factor.json").exists()
    summary = json.loads((tmp_path / "qc" / "four_factor.summary.json").read_text(encoding="utf-8"))
    assert summary["n_rna_cells"] == 3
    assert summary["n_atac_cells"] == 3
    assert summary["n_protein_barcodes_present"] == 2
    assert summary["n_identity_barcodes_present"] == 2
    assert summary["n_identity_assigned"] == 2
    assert summary["n_four_factor_overlap"] == 2
    assert summary["n_four_factor_assigned"] == 2
    assert summary["identity_modalities"] == ["guide"]
    assert summary["protein_marker"] == "CD29"
    assert summary["rna_marker"] == "ITGB1"


def test_generate_four_factor_qc_reads_csv_gz_atac_metrics(tmp_path: Path) -> None:
    import gzip

    cells = ["CELL1", "CELL2"]
    rna = ad.AnnData(
        X=sp.csr_matrix([[4, 1], [2, 3]], dtype=np.float32),
        obs=pd.DataFrame(index=cells),
        var=pd.DataFrame(index=["ITGB1", "MS4A1"]),
    )
    atac = ad.AnnData(
        X=sp.csr_matrix([[5, 1], [3, 2]], dtype=np.float32),
        obs=pd.DataFrame(index=cells),
        var=pd.DataFrame(index=["chr1:1-100", "chr2:1-100"]),
    )
    protein = ad.AnnData(
        X=sp.csr_matrix([[10, 1], [0, 12]], dtype=np.float32),
        obs=pd.DataFrame(
            {
                "protein_barcode_present": [True, True],
                "protein_module_call": [True, True],
            },
            index=cells,
        ),
        var=pd.DataFrame(
            {"feature_names": ["CD29", "CD46"]},
            index=["AB_CD29", "AB_CD46"],
        ),
    )
    protein.layers["counts"] = protein.X.copy()
    mdata = md.MuData({"rna": rna, "atac": atac, "protein": protein})
    mudata_path = tmp_path / "trimodal.h5mu"
    mdata.write(mudata_path)

    metrics_path = tmp_path / "atac_metrics.csv.gz"
    with gzip.open(metrics_path, "wt", encoding="utf-8") as handle:
        handle.write(
            "barcode,gex_barcode,atac_peak_fraction\n"
            "CELL1,CELL1,0.62\n"
            "CELL2,CELL2,0.41\n"
        )

    out = tmp_path / "qc" / "trimodal"
    subprocess.run(
        [
            sys.executable,
            str(GENERATOR),
            "--mudata",
            str(mudata_path),
            "--output-prefix",
            str(out),
            "--protein-marker",
            "CD29",
            "--rna-marker",
            "ITGB1",
            "--atac-metrics",
            str(metrics_path),
            "--atac-metrics-barcode-column",
            "gex_barcode",
            "--no-png",
        ],
        check=True,
        cwd=REPO_ROOT,
    )

    summary = json.loads((tmp_path / "qc" / "trimodal.summary.json").read_text(encoding="utf-8"))
    assert summary["frip_column"] == "atac_frip"
    assert summary["n_atac_cells"] == 2
