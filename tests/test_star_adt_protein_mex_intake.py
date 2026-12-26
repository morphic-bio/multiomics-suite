from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import mudata as md
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
VALIDATOR = REPO_ROOT / "scripts" / "validate_star_adt_protein_mex.py"
RENDERER = REPO_ROOT / "scripts" / "render_four_factor_manifest.py"
COMPONENT_MANIFEST = REPO_ROOT / "compatibility_manifest.json"
STAR_ADT_FIXTURE = REPO_ROOT / "tests" / "fixtures" / "star_adt_protein_mex" / "sample1"
EXAMPLE_MANIFEST = REPO_ROOT / "manifests" / "examples" / "star_adt_protein_mex_four_factor_manifest.json"

sys.path.insert(0, str(REPO_ROOT / "scripts"))
from validate_star_adt_protein_mex import (  # noqa: E402
    ProteinMexValidationError,
    barcode_overlap_report,
    validate_manifest_protein_intake,
    validate_star_adt_protein_mex_dir,
)


def test_component_manifest_pins_star_adt_mex_capability() -> None:
    manifest = json.loads(COMPONENT_MANIFEST.read_text(encoding="utf-8"))
    star_suite = manifest["components"]["star_suite"]
    assert star_suite["commit"] == "c510d9745404ee24a4694a0ec3b99eebc5071316"
    capability = star_suite["capabilities"]["process_features_assignBarcodes_adt_mex"]
    assert capability["output_mode"] == "adt_mex"
    contract = capability["output_contract"]
    assert "barcodes.tsv.gz" in contract["mex_dir_files"]
    assert contract["features_feature_type"] == "Antibody Capture"
    assert "protein_quant_summary.json" in contract["provenance_files"]


def test_star_adt_fixture_has_required_gz_mex_and_provenance() -> None:
    result = validate_star_adt_protein_mex_dir(
        STAR_ADT_FIXTURE,
        feature_ref=STAR_ADT_FIXTURE / "feature_reference.csv",
    )
    assert result["n_features"] == 2
    assert result["n_barcodes"] == 3
    assert result["star_adt_mex"] is True
    assert result["star_adt_summary"]["mode"] == "adt_mex"
    assert (STAR_ADT_FIXTURE / "feature_reference.csv").exists()
    assert (STAR_ADT_FIXTURE / "protein_quant_summary.json").exists()


def test_star_adt_fixture_rejects_non_antibody_capture_features(tmp_path: Path) -> None:
    bad = tmp_path / "bad_protein"
    bad.mkdir()
    (bad / "features.tsv").write_text("AB1\tCD1\tGene Expression\n", encoding="utf-8")
    (bad / "barcodes.tsv").write_text("AAAC-1\n", encoding="utf-8")
    (bad / "matrix.mtx").write_text(
        "%%MatrixMarket matrix coordinate integer general\n%\n1 1 1\n1 1 1\n",
        encoding="utf-8",
    )
    with pytest.raises(ProteinMexValidationError, match="Antibody Capture"):
        validate_star_adt_protein_mex_dir(bad)


def test_barcode_overlap_reports_four_factor_intersection() -> None:
    overlap = barcode_overlap_report(
        protein_barcodes=["AAAC-1", "GGGT-1", "TTTC-1"],
        rna_barcodes=["AAAC-1", "GGGT-1", "TTTC-1"],
        atac_barcodes=["AAAC-1", "GGGT-1"],
        identity_barcodes=["AAAC-1", "GGGT-1"],
        filtered_barcodes=["AAAC-1", "GGGT-1"],
    )
    assert overlap["n_protein_rna_overlap"] == 3
    assert overlap["n_protein_atac_overlap"] == 2
    assert overlap["n_protein_identity_overlap"] == 2
    assert overlap["n_four_factor_overlap"] == 2


def test_validate_manifest_protein_intake_uses_committed_fixture() -> None:
    manifest = json.loads(EXAMPLE_MANIFEST.read_text(encoding="utf-8"))
    for key in ("rna", "atac", "protein", "identity"):
        block = manifest[key]
        if "mex_dir" in block:
            block["mex_dir"] = str((REPO_ROOT / block["mex_dir"]).resolve())
        if block.get("feature_ref"):
            block["feature_ref"] = str((REPO_ROOT / block["feature_ref"]).resolve())
    manifest["filtered_barcodes"] = str(
        (REPO_ROOT / manifest["filtered_barcodes"]).resolve()
    )

    intake = validate_manifest_protein_intake(manifest, allow_missing_paths=False)
    assert intake["protein_mex_validation"]["star_adt_mex"] is True
    assert intake["barcode_overlap"]["n_four_factor_overlap"] == 2


def test_renderer_includes_protein_mex_dir_and_star_adt_provenance(tmp_path: Path) -> None:
    manifest = json.loads(EXAMPLE_MANIFEST.read_text(encoding="utf-8"))
    manifest["output_h5mu"] = str(tmp_path / "out" / "sample.h5mu")
    manifest["output_prefix"] = str(tmp_path / "out" / "sample_qc")
    for key in ("rna", "atac", "protein", "identity"):
        block = manifest[key]
        if "mex_dir" in block:
            block["mex_dir"] = str((REPO_ROOT / block["mex_dir"]).resolve())
        if block.get("feature_ref"):
            block["feature_ref"] = str((REPO_ROOT / block["feature_ref"]).resolve())
    manifest["filtered_barcodes"] = str(
        (REPO_ROOT / manifest["filtered_barcodes"]).resolve()
    )
    manifest_path = tmp_path / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    output_dir = tmp_path / "rendered"
    cmd = [
        sys.executable,
        str(RENDERER),
        "--manifest",
        str(manifest_path),
        "--output-dir",
        str(output_dir),
    ]
    result = subprocess.run(cmd, check=True, cwd=REPO_ROOT, capture_output=True, text=True)

    assert result.returncode == 0
    script = (output_dir / "rendered_commands.sh").read_text(encoding="utf-8")
    assert "--protein-mex-dir" in script
    assert str(manifest["protein"]["mex_dir"]) in script

    compatibility = json.loads((output_dir / "compatibility_manifest.json").read_text(encoding="utf-8"))
    protein_intake = compatibility["protein_intake"]
    assert protein_intake["mex_dir"] == manifest["protein"]["mex_dir"]
    assert protein_intake["star_adt_provenance"]["output_mode"] == "adt_mex"
    expected_star = json.loads(COMPONENT_MANIFEST.read_text(encoding="utf-8"))["components"]["star_suite"]
    assert protein_intake["star_adt_provenance"]["star_suite_revision"] == expected_star["commit"]
    assert protein_intake["barcode_overlap"]["n_four_factor_overlap"] == 2
    assert "process_features_assignBarcodes_adt_mex" in (
        compatibility["components"]["star_suite"]["capabilities"]
    )


def test_star_adt_four_factor_execute_smoke_builds_h5mu_with_protein(tmp_path: Path) -> None:
    manifest = json.loads(EXAMPLE_MANIFEST.read_text(encoding="utf-8"))
    manifest["output_h5mu"] = str(tmp_path / "out" / "sample.h5mu")
    manifest["output_prefix"] = str(tmp_path / "out" / "sample_qc")
    for key in ("rna", "atac", "protein", "identity"):
        block = manifest[key]
        if "mex_dir" in block:
            block["mex_dir"] = str((REPO_ROOT / block["mex_dir"]).resolve())
        if block.get("feature_ref"):
            block["feature_ref"] = str((REPO_ROOT / block["feature_ref"]).resolve())
    manifest["filtered_barcodes"] = str(
        (REPO_ROOT / manifest["filtered_barcodes"]).resolve()
    )
    manifest_path = tmp_path / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    output_dir = tmp_path / "rendered"

    subprocess.run(
        [
            sys.executable,
            str(RENDERER),
            "--manifest",
            str(manifest_path),
            "--output-dir",
            str(output_dir),
            "--execute",
        ],
        check=True,
        cwd=REPO_ROOT,
    )

    h5mu_path = Path(manifest["output_h5mu"])
    assert h5mu_path.exists()
    mdata = md.read(h5mu_path)
    try:
        assert {"rna", "atac", "protein", "guide"}.issubset(set(mdata.mod.keys()))
        assert mdata.mod["protein"].n_vars == 2
        assert "clr" in mdata.mod["protein"].layers
    finally:
        mdata.file.close()

    summary = json.loads(
        Path(manifest["output_prefix"]).with_suffix(".summary.json").read_text(encoding="utf-8")
    )
    assert summary["n_protein_barcodes_present"] > 0
    assert summary["n_four_factor_overlap"] > 0
