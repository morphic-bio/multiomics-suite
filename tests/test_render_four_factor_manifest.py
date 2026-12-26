from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import mudata as md
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
RENDERER = REPO_ROOT / "scripts" / "render_four_factor_manifest.py"
EXAMPLES = REPO_ROOT / "manifests" / "examples"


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


def write_feature_ref(path: Path, rows: list[str]) -> None:
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")


def make_minimal_fixture(tmp_path: Path) -> dict[str, str]:
    write_mex(
        tmp_path / "rna",
        [["ENSG1", "GENE1", "Gene Expression"], ["ENSG2", "GENE2", "Gene Expression"]],
        ["AAAC-1", "GGGT-1"],
        [(1, 1, 10), (2, 1, 3), (1, 2, 5)],
    )
    write_mex(
        tmp_path / "atac",
        [["chr1:1-100", "chr1:1-100", "Peaks"]],
        ["AAAC-1", "GGGT-1"],
        [(1, 1, 4), (1, 2, 7)],
    )
    write_mex(
        tmp_path / "protein",
        [["AB_CD29", "CD29", "Antibody Capture"]],
        ["AAAC-1", "GGGT-1"],
        [(1, 1, 8), (1, 2, 2)],
    )
    write_mex(
        tmp_path / "guide",
        [["G_CD29", "CD29-1", "CRISPR Guide Capture"]],
        ["AAAC-1", "GGGT-1"],
        [(1, 1, 5), (1, 2, 1)],
    )
    write_feature_ref(
        tmp_path / "protein_feature_ref.csv",
        [
            "id,name,sequence,feature_type",
            "AB_CD29,CD29,ACGT,Antibody Capture",
        ],
    )
    write_feature_ref(
        tmp_path / "guide_feature_ref.csv",
        [
            "id,name,sequence,feature_type",
            "G_CD29,CD29-1,TTTT,CRISPR Guide Capture",
        ],
    )
    (tmp_path / "cells.tsv").write_text("AAAC-1\nGGGT-1\n", encoding="utf-8")
    return {
        "rna_mex": str(tmp_path / "rna"),
        "atac_mex": str(tmp_path / "atac"),
        "protein_mex": str(tmp_path / "protein"),
        "guide_mex": str(tmp_path / "guide"),
        "protein_feature_ref": str(tmp_path / "protein_feature_ref.csv"),
        "guide_feature_ref": str(tmp_path / "guide_feature_ref.csv"),
        "filtered_barcodes": str(tmp_path / "cells.tsv"),
        "output_h5mu": str(tmp_path / "out" / "sample.h5mu"),
        "output_prefix": str(tmp_path / "out" / "sample_qc"),
    }


def write_manifest(path: Path, fixture: dict[str, str], identity_modality: str = "guide") -> None:
    manifest = {
        "manifest_version": "1",
        "sample_id": "synthetic_smoke",
        "assay_profile": "synthetic_four_factor",
        "cell_basis": "finalized_gex_cells",
        "output_h5mu": fixture["output_h5mu"],
        "output_prefix": fixture["output_prefix"],
        "filtered_barcodes": fixture["filtered_barcodes"],
        "rna": {"mex_dir": fixture["rna_mex"], "source": "synthetic_rna"},
        "atac": {"mex_dir": fixture["atac_mex"], "source": "synthetic_atac"},
        "protein": {
            "mex_dir": fixture["protein_mex"],
            "feature_ref": fixture["protein_feature_ref"],
            "source": "synthetic_protein",
            "normalization": "clr",
        },
        "identity": {
            "modality": identity_modality,
            "mex_dir": fixture["guide_mex"],
            "feature_ref": fixture["guide_feature_ref"],
            "source": "synthetic_guide",
            "min_umis": 1,
        },
        "qc": {
            "identity_mod": identity_modality,
            "protein_marker": "CD29",
            "rna_marker": "ITGB1",
            "no_png": True,
        },
    }
    path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def run_renderer(
    manifest_path: Path,
    output_dir: Path,
    *extra_args: str,
    check: bool = True,
) -> subprocess.CompletedProcess[str]:
    cmd = [
        sys.executable,
        str(RENDERER),
        "--manifest",
        str(manifest_path),
        "--output-dir",
        str(output_dir),
        *extra_args,
    ]
    return subprocess.run(cmd, check=check, cwd=REPO_ROOT, capture_output=True, text=True)


def test_minimal_protein_guide_manifest_renders_expected_flags(tmp_path: Path) -> None:
    fixture = make_minimal_fixture(tmp_path)
    manifest_path = tmp_path / "manifest.json"
    write_manifest(manifest_path, fixture, identity_modality="guide")
    output_dir = tmp_path / "rendered"
    run_renderer(manifest_path, output_dir)

    script = (output_dir / "rendered_commands.sh").read_text(encoding="utf-8")
    assert "--protein-mex-dir" in script
    assert str(fixture["protein_mex"]) in script
    assert "--guide-mex-dir" in script
    assert str(fixture["guide_mex"]) in script
    assert "--protein-feature-ref" in script
    assert str(fixture["protein_feature_ref"]) in script
    assert "--guide-feature-ref" in script
    assert str(fixture["guide_feature_ref"]) in script
    assert "--identity-mod guide" in script

    compatibility = json.loads((output_dir / "compatibility_manifest.json").read_text(encoding="utf-8"))
    assert compatibility["modality_contract"]["identity_mod"] == "guide"
    assert compatibility["sample_id"] == "synthetic_smoke"
    assert "manifest_sha256" in compatibility


def test_hiv_style_state_manifest_renders_state_flags(tmp_path: Path) -> None:
    fixture = make_minimal_fixture(tmp_path)
    state_mex = tmp_path / "state"
    write_mex(
        state_mex,
        [["HIV_DNA", "HIV_DNA", "Custom"], ["HIV_RNA", "HIV_RNA", "Custom"]],
        ["AAAC-1", "GGGT-1"],
        [(1, 1, 2), (2, 2, 3)],
    )
    state_ref = tmp_path / "state_feature_ref.csv"
    write_feature_ref(
        state_ref,
        [
            "id,name,feature_type",
            "HIV_DNA,HIV_DNA,Custom",
            "HIV_RNA,HIV_RNA,Custom",
        ],
    )
    manifest = {
        "manifest_version": "1",
        "sample_id": "hiv_style_smoke",
        "assay_profile": "dogma_relaxed_four_factor",
        "cell_basis": "finalized_gex_cells",
        "output_h5mu": fixture["output_h5mu"],
        "filtered_barcodes": fixture["filtered_barcodes"],
        "rna": {"mex_dir": fixture["rna_mex"], "source": "synthetic_rna"},
        "atac": {"mex_dir": fixture["atac_mex"], "source": "synthetic_atac"},
        "protein": {
            "mex_dir": fixture["protein_mex"],
            "feature_ref": fixture["protein_feature_ref"],
            "source": "synthetic_protein",
            "normalization": "clr",
        },
        "identity": {
            "modality": "state",
            "mex_dir": str(state_mex),
            "feature_ref": str(state_ref),
            "source": "synthetic_state",
            "min_umis": 1,
        },
        "qc": {
            "identity_mod": "state",
            "protein_marker": "CD4",
            "rna_marker": "ENSG00000010610",
            "no_png": True,
        },
    }
    manifest_path = tmp_path / "state_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    output_dir = tmp_path / "rendered_state"
    run_renderer(manifest_path, output_dir)

    script = (output_dir / "rendered_commands.sh").read_text(encoding="utf-8")
    assert "--state-mex-dir" in script
    assert str(state_mex) in script
    assert "--identity-mod state" in script


def test_atac_metrics_are_rendered_for_build_and_qc(tmp_path: Path) -> None:
    fixture = make_minimal_fixture(tmp_path)
    metrics = tmp_path / "atac_metrics.csv"
    metrics.write_text(
        "barcode,gex_barcode,atac_peak_fraction\nAAAC-1,AAAC-1,0.7\nGGGT-1,GGGT-1,0.6\n",
        encoding="utf-8",
    )
    manifest_path = tmp_path / "manifest.json"
    write_manifest(manifest_path, fixture)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["atac"]["metrics"] = str(metrics)
    manifest["atac"]["metrics_barcode_column"] = "gex_barcode"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    output_dir = tmp_path / "rendered_metrics"
    run_renderer(manifest_path, output_dir)

    script = (output_dir / "rendered_commands.sh").read_text(encoding="utf-8")
    assert "--per-barcode-metrics" in script
    assert str(metrics) in script
    assert "--atac-metrics" in script
    assert "--atac-metrics-barcode-column gex_barcode" in script
    assert "--frip-column atac_peak_fraction" in script


def test_custom_identity_is_stored_as_state_modality(tmp_path: Path) -> None:
    fixture = make_minimal_fixture(tmp_path)
    manifest = {
        "manifest_version": "1",
        "sample_id": "custom_identity_smoke",
        "assay_profile": "custom_four_factor",
        "cell_basis": "finalized_gex_cells",
        "output_h5mu": fixture["output_h5mu"],
        "filtered_barcodes": fixture["filtered_barcodes"],
        "rna": {"mex_dir": fixture["rna_mex"], "source": "synthetic_rna"},
        "atac": {"mex_dir": fixture["atac_mex"], "source": "synthetic_atac"},
        "protein": {
            "mex_dir": fixture["protein_mex"],
            "feature_ref": fixture["protein_feature_ref"],
            "source": "synthetic_protein",
            "normalization": "clr",
        },
        "identity": {
            "modality": "custom",
            "custom_mod": "lineage",
            "mex_dir": fixture["guide_mex"],
            "feature_ref": fixture["guide_feature_ref"],
            "source": "synthetic_lineage",
            "min_umis": 1,
        },
        "qc": {
            "protein_marker": "CD29",
            "rna_marker": "ITGB1",
            "no_png": True,
        },
    }
    manifest_path = tmp_path / "custom_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    output_dir = tmp_path / "rendered_custom"
    run_renderer(manifest_path, output_dir)

    script = (output_dir / "rendered_commands.sh").read_text(encoding="utf-8")
    assert "--state-mex-dir" in script
    assert "--lineage-mex-dir" not in script
    assert "--identity-mod state" in script

    compatibility = json.loads((output_dir / "compatibility_manifest.json").read_text(encoding="utf-8"))
    assert compatibility["modality_contract"]["identity_mod"] == "state"
    assert compatibility["modality_contract"]["identity_declared_modality"] == "custom"
    assert compatibility["modality_contract"]["identity_label"] == "lineage"


def test_missing_required_fields_produce_useful_errors(tmp_path: Path) -> None:
    manifest_path = tmp_path / "bad_manifest.json"
    manifest_path.write_text(
        json.dumps({"sample_id": "x", "assay_profile": "y", "cell_basis": "z"}) + "\n",
        encoding="utf-8",
    )
    result = run_renderer(manifest_path, tmp_path / "out", check=False)
    assert result.returncode == 1
    assert "Missing required" in result.stderr


def test_allow_missing_paths_permits_committed_examples(tmp_path: Path) -> None:
    for example in (
        EXAMPLES / "eccite_k562_protein_guide_manifest.json",
        EXAMPLES / "hiv_dogma_yw8_relaxed_four_factor_manifest.json",
    ):
        output_dir = tmp_path / example.stem
        result = run_renderer(example, output_dir, "--allow-missing-paths", check=False)
        assert result.returncode == 0, result.stderr
        assert (output_dir / "rendered_commands.sh").exists()
        assert (output_dir / "compatibility_manifest.json").exists()


def test_path_validation_fails_without_allow_missing_paths(tmp_path: Path) -> None:
    fixture = make_minimal_fixture(tmp_path)
    manifest_path = tmp_path / "manifest.json"
    write_manifest(manifest_path, fixture)
    broken = json.loads(manifest_path.read_text(encoding="utf-8"))
    broken["protein"]["mex_dir"] = str(tmp_path / "does_not_exist" / "protein")
    manifest_path.write_text(json.dumps(broken, indent=2) + "\n", encoding="utf-8")
    result = run_renderer(manifest_path, tmp_path / "out", check=False)
    assert result.returncode == 1
    assert "Missing input path(s)" in result.stderr


def test_dry_run_is_default_and_does_not_create_h5mu(tmp_path: Path) -> None:
    fixture = make_minimal_fixture(tmp_path)
    manifest_path = tmp_path / "manifest.json"
    write_manifest(manifest_path, fixture)
    output_dir = tmp_path / "rendered"
    run_renderer(manifest_path, output_dir)
    assert not Path(fixture["output_h5mu"]).exists()


def test_manifest_execute_smoke_builds_h5mu_and_qc(tmp_path: Path) -> None:
    fixture = make_minimal_fixture(tmp_path)
    manifest_path = tmp_path / "manifest.json"
    write_manifest(manifest_path, fixture, identity_modality="guide")
    output_dir = tmp_path / "rendered"
    run_renderer(manifest_path, output_dir, "--execute")

    assert (output_dir / "rendered_commands.sh").exists()
    assert (output_dir / "compatibility_manifest.json").exists()

    h5mu_path = Path(fixture["output_h5mu"])
    qc_prefix = Path(fixture["output_prefix"])
    assert h5mu_path.exists()
    assert qc_prefix.with_suffix(".summary.json").exists()
    assert qc_prefix.with_suffix(".html").exists()
    assert qc_prefix.with_suffix(".json").exists()

    mdata = md.read(h5mu_path)
    try:
        assert {"rna", "atac", "protein", "guide"}.issubset(set(mdata.mod.keys()))
    finally:
        mdata.file.close()

    summary = json.loads(qc_prefix.with_suffix(".summary.json").read_text(encoding="utf-8"))
    assert summary["n_rna_cells"] > 0
    assert summary["n_atac_cells"] > 0
    assert summary["n_protein_barcodes_present"] > 0
    assert summary["n_identity_barcodes_present"] > 0
    assert summary["n_four_factor_overlap"] > 0

    compatibility = json.loads((output_dir / "compatibility_manifest.json").read_text(encoding="utf-8"))
    assert compatibility["sample_id"] == "synthetic_smoke"
    assert compatibility["assay_profile"] == "synthetic_four_factor"
    manifest_bytes = manifest_path.read_bytes()
    assert compatibility["manifest_sha256"] == hashlib.sha256(manifest_bytes).hexdigest()
    assert "build_multiome_mudata.py" in compatibility["rendered_commands"]["build"]
    assert "generate_four_factor_qc.py" in compatibility["rendered_commands"]["qc"]
    assert compatibility["modality_contract"]["identity_mod"] == "guide"

    provenance = compatibility["renderer_provenance"]
    assert provenance["python_executable"] == sys.executable
    assert provenance["python_version"]
    assert provenance["renderer_script"] == str(RENDERER.resolve())
    assert provenance["multiomics_suite_git_rev"]
