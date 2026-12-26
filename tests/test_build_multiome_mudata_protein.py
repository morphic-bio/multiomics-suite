from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import mudata as md


REPO_ROOT = Path(__file__).resolve().parents[1]
BUILDER = REPO_ROOT / "scripts" / "build_multiome_mudata.py"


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


def make_fixture(tmp_path: Path) -> Path:
    write_mex(
        tmp_path / "rna",
        [["ENSG1", "GENE1", "Gene Expression"], ["ENSG2", "GENE2", "Gene Expression"]],
        ["AAAC-1", "GGGT-1", "TTTC-1"],
        [(1, 1, 10), (2, 1, 3), (1, 2, 5), (2, 3, 1)],
    )
    write_mex(
        tmp_path / "atac",
        [["chr1:1-100", "chr1:1-100", "Peaks"], ["chr2:50-150", "chr2:50-150", "Peaks"]],
        ["AAAC-1", "GGGT-1"],
        [(1, 1, 4), (2, 1, 1), (2, 2, 7)],
    )
    write_mex(
        tmp_path / "protein",
        [["AB_CD29", "CD29", "Antibody Capture"], ["AB_CD46", "CD46", "Antibody Capture"]],
        ["AAAC-1", "NNNN-1"],
        [(1, 1, 8), (2, 1, 2), (2, 2, 9)],
    )
    (tmp_path / "protein_feature_ref.csv").write_text(
        "\n".join(
            [
                "id,name,sequence,feature_type,target_gene,clone,vendor,isotype_control",
                "AB_CD29,CD29,ACGTACGT,Antibody Capture,ITGB1,TS2/16,BioLegend,false",
                "AB_CD46,CD46,TGCATGCA,Antibody Capture,CD46,E4.3,BioLegend,false",
                "",
            ]
        ),
        encoding="utf-8",
    )
    (tmp_path / "cells.tsv").write_text("AAAC-1\nGGGT-1\n", encoding="utf-8")
    return tmp_path


def run_builder(tmp_path: Path, *extra_args: str) -> Path:
    output = tmp_path / "out.h5mu"
    cmd = [
        sys.executable,
        str(BUILDER),
        "--rna-mex-dir",
        str(tmp_path / "rna"),
        "--atac-mex-dir",
        str(tmp_path / "atac"),
        "--filtered-barcodes",
        str(tmp_path / "cells.tsv"),
        "--strip-barcode-suffix",
        "--output-h5mu",
        str(output),
        *extra_args,
    ]
    subprocess.run(cmd, check=True, cwd=REPO_ROOT)
    return output


def test_build_multiome_mudata_with_protein_mex(tmp_path: Path) -> None:
    make_fixture(tmp_path)
    output = run_builder(
        tmp_path,
        "--protein-mex-dir",
        str(tmp_path / "protein"),
        "--protein-feature-ref",
        str(tmp_path / "protein_feature_ref.csv"),
        "--protein-source",
        "synthetic_protein_mex",
        "--protein-normalization",
        "clr",
    )

    mdata = md.read(output)
    assert set(mdata.mod.keys()) == {"rna", "atac", "protein"}
    assert mdata.mod["protein"].n_obs == mdata.mod["rna"].n_obs == 2
    assert "counts" in mdata.mod["protein"].layers
    assert "clr" in mdata.mod["protein"].layers
    assert "protein_umis" in mdata.mod["protein"].obs
    assert "sequence" in mdata.mod["protein"].var
    assert "tag_sequence" in mdata.mod["protein"].var
    assert mdata.mod["protein"].obs["protein_barcode_present"].tolist() == [True, False]
    assert int(mdata.mod["protein"].obs["protein_umis"].sum()) == 10
    assert mdata.uns["protein_qc"]["n_barcodes_present_on_joined_cells"] == 1
    assert mdata.uns["multiome"]["protein_n_vars"] == 2
    assert mdata.mod["protein"].var.loc["AB_CD29", "target_gene"] == "ITGB1"
    assert mdata.mod["protein"].var.loc["AB_CD29", "tag_sequence"] == "ACGTACGT"


def test_build_multiome_mudata_without_protein_is_unchanged(tmp_path: Path) -> None:
    make_fixture(tmp_path)
    output = run_builder(tmp_path)

    mdata = md.read(output)
    assert set(mdata.mod.keys()) == {"rna", "atac"}
    assert mdata.uns["multiome"]["protein_n_vars"] == 0
    assert "protein_qc" not in mdata.uns


def test_build_multiome_mudata_reads_csv_gz_per_barcode_metrics(tmp_path: Path) -> None:
    import gzip

    make_fixture(tmp_path)
    metrics_path = tmp_path / "metrics.csv.gz"
    with gzip.open(metrics_path, "wt", encoding="utf-8") as handle:
        handle.write(
            "barcode,gex_barcode,atac_fragments,atac_peak_region_fragments\n"
            "AAAC-1,AAAC-1,100,60\n"
            "GGGT-1,GGGT-1,50,25\n"
        )

    output = run_builder(
        tmp_path,
        "--per-barcode-metrics",
        str(metrics_path),
        "--metrics-barcode-column",
        "gex_barcode",
    )

    mdata = md.read(output)
    assert float(mdata.mod["atac"].obs.loc["AAAC", "atac_peak_fraction"]) == 0.6
    assert float(mdata.mod["atac"].obs.loc["GGGT", "atac_peak_fraction"]) == 0.5
    assert int(mdata.mod["atac"].obs.loc["AAAC", "atac_fragments"]) == 100
