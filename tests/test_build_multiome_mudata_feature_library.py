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
        tmp_path / "guide",
        [
            ["G_CD29", "CD291", "CRISPR Guide Capture"],
            ["G_CD46", "CD461", "CRISPR Guide Capture"],
            ["G_NT", "NT4", "CRISPR Guide Capture"],
        ],
        ["AAAC-1", "GGGT-1", "MISS-1"],
        [(1, 1, 6), (2, 2, 4), (3, 3, 2)],
    )
    write_mex(
        tmp_path / "hash",
        [["H1", "Hashtag1", "Multiplexing Capture"], ["H2", "Hashtag2", "Multiplexing Capture"]],
        ["AAAC-1", "GGGT-1"],
        [(1, 1, 3), (2, 2, 5)],
    )
    write_mex(
        tmp_path / "state",
        [["V1", "HIV_DNA", "Custom"], ["V2", "HIV_RNA", "Custom"]],
        ["AAAC-1", "TTTC-1"],
        [(1, 1, 2), (2, 2, 7)],
    )
    (tmp_path / "guide_feature_ref.csv").write_text(
        "\n".join(
            [
                "id,name,sequence,feature_type,target_gene",
                "G_CD29,CD291,ACGTACGT,CRISPR Guide Capture,CD29",
                "G_CD46,CD461,TGCATGCA,CRISPR Guide Capture,CD46",
                "G_NT,NT4,GGGGGGGG,CRISPR Guide Capture,non_targeting",
                "",
            ]
        ),
        encoding="utf-8",
    )
    (tmp_path / "hash_feature_ref.csv").write_text(
        "\n".join(
            [
                "id,name,sequence,feature_type",
                "H1,Hashtag1,AAAA,Multiplexing Capture",
                "H2,Hashtag2,TTTT,Multiplexing Capture",
                "",
            ]
        ),
        encoding="utf-8",
    )
    (tmp_path / "state_feature_ref.csv").write_text(
        "\n".join(
            [
                "id,name,sequence,feature_type",
                "V1,HIV_DNA,AAAA,Custom",
                "V2,HIV_RNA,TTTT,Custom",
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


def test_build_multiome_mudata_with_guide_hash_state_mex(tmp_path: Path) -> None:
    make_fixture(tmp_path)
    output = run_builder(
        tmp_path,
        "--guide-mex-dir",
        str(tmp_path / "guide"),
        "--guide-feature-ref",
        str(tmp_path / "guide_feature_ref.csv"),
        "--guide-source",
        "synthetic_guide_mex",
        "--hash-mex-dir",
        str(tmp_path / "hash"),
        "--hash-feature-ref",
        str(tmp_path / "hash_feature_ref.csv"),
        "--hash-source",
        "synthetic_hash_mex",
        "--state-mex-dir",
        str(tmp_path / "state"),
        "--state-feature-ref",
        str(tmp_path / "state_feature_ref.csv"),
        "--state-source",
        "synthetic_state_mex",
    )

    mdata = md.read(output)
    assert set(mdata.mod.keys()) == {"rna", "atac", "guide", "hash", "state"}
    assert mdata.mod["guide"].n_obs == mdata.mod["rna"].n_obs == 2
    assert "guide_umis" in mdata.mod["guide"].obs
    assert "hash_umis" in mdata.mod["hash"].obs
    assert "state_umis" in mdata.mod["state"].obs
    assert mdata.mod["guide"].obs["guide_barcode_present"].tolist() == [True, True]
    assert mdata.mod["hash"].obs["hash_barcode_present"].tolist() == [True, True]
    assert mdata.mod["state"].obs["state_barcode_present"].tolist() == [True, False]
    assert mdata.mod["guide"].var.loc["G_CD29", "target_gene"] == "CD29"
    assert mdata.uns["guide_qc"]["n_barcodes_present_on_joined_cells"] == 2
    assert mdata.uns["hash_qc"]["n_source_features"] == 2
    assert mdata.uns["state_qc"]["barcode_overlap_fraction"] == 0.5
    assert mdata.uns["multiome"]["guide_n_vars"] == 3
    assert mdata.uns["multiome"]["n_guide_or_state_cells"] == 2
    assert mdata.uns["multiome"]["n_feature_library_overlap"] == 1
    assert mdata.uns["multiome"]["n_four_factor_overlap"] == 0


def test_build_multiome_mudata_hash_demux_assignments_in_obs(tmp_path: Path) -> None:
    make_fixture(tmp_path)
    assignments = tmp_path / "hash_demux.tsv"
    assignments.write_text(
        "\n".join(
            [
                "barcode\thash_assignment\thash_classification\thash_total_umis",
                "AAAC\thashtag1\tsinglet\t20",
                "GGGT\thashtag2\tsinglet\t15",
                "",
            ]
        ),
        encoding="utf-8",
    )
    output = run_builder(
        tmp_path,
        "--hash-mex-dir",
        str(tmp_path / "hash"),
        "--hash-demux-assignments",
        str(assignments),
    )
    mdata = md.read(output)
    assert "hash_assignment" in mdata.obs.columns
    assert "hash_classification" in mdata.obs.columns
    assert mdata.obs.loc["AAAC", "hash_assignment"] == "hashtag1"
    assert mdata.obs.loc["GGGT", "hash_classification"] == "singlet"


def test_build_multiome_mudata_subset_to_filtered_barcodes(tmp_path: Path) -> None:
    make_fixture(tmp_path)
    output = run_builder(
        tmp_path,
        "--filtered-barcodes",
        str(tmp_path / "cells.tsv"),
        "--subset-to-filtered-barcodes",
    )
    mdata = md.read(output)
    assert mdata.n_obs == 2
    assert list(mdata.obs_names) == ["AAAC", "GGGT"]
    assert mdata.mod["rna"].n_obs == 2
    assert mdata.mod["atac"].n_obs == 2
