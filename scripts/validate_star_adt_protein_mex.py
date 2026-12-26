#!/usr/bin/env python3
"""Validate STAR-suite ADT/protein MEX output for four-factor intake."""
from __future__ import annotations

import gzip
import json
from pathlib import Path
from typing import Any

ANTIBODY_CAPTURE = "Antibody Capture"
REQUIRED_MEX_STEMS = ("barcodes.tsv", "features.tsv", "matrix.mtx")
STAR_ADT_PROVENANCE_FILES = (
    "feature_reference.csv",
    "protein_quant_summary.json",
    "protein_quant_command.txt",
)


class ProteinMexValidationError(ValueError):
    """Raised when a protein MEX directory fails validation."""


def resolve_mex_file(base: Path, stem: str) -> Path:
    plain = base / stem
    gz = base / f"{stem}.gz"
    if plain.exists():
        return plain
    if gz.exists():
        return gz
    raise ProteinMexValidationError(f"Missing required MEX file: {plain}(.gz)")


def open_text(path: Path):
    if path.name.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, encoding="utf-8")


def read_barcodes(path: Path) -> list[str]:
    with open_text(path) as handle:
        return [line.strip() for line in handle if line.strip()]


def read_features(path: Path) -> list[list[str]]:
    with open_text(path) as handle:
        return [line.rstrip("\n").split("\t") for line in handle if line.strip()]


def validate_antibody_capture_features(features: list[list[str]], features_path: Path) -> None:
    if not features:
        raise ProteinMexValidationError(f"No features found in {features_path}")
    bad_rows: list[str] = []
    for row in features:
        feature_type = row[2] if len(row) > 2 else ""
        if feature_type != ANTIBODY_CAPTURE:
            label = row[0] if row else "<empty>"
            bad_rows.append(label)
    if bad_rows:
        joined = ", ".join(bad_rows[:5])
        suffix = "..." if len(bad_rows) > 5 else ""
        raise ProteinMexValidationError(
            f"{features_path} must emit feature_type={ANTIBODY_CAPTURE!r}; "
            f"found mismatches for: {joined}{suffix}"
        )


def validate_feature_ref_path(feature_ref: Path | None, mex_dir: Path) -> None:
    if feature_ref is None:
        return
    if not feature_ref.exists():
        raise ProteinMexValidationError(f"Declared protein feature ref does not exist: {feature_ref}")
    snapshot = mex_dir / "feature_reference.csv"
    if snapshot.exists() and feature_ref.resolve() != snapshot.resolve():
        # Manifest may point at the snapshot inside the MEX directory.
        return


def is_star_adt_mex_dir(mex_dir: Path) -> bool:
    return (mex_dir / "protein_quant_summary.json").exists()


def load_star_adt_summary(mex_dir: Path) -> dict[str, Any] | None:
    summary_path = mex_dir / "protein_quant_summary.json"
    if not summary_path.exists():
        return None
    try:
        data = json.loads(summary_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise ProteinMexValidationError(
            f"Invalid JSON in {summary_path}: {exc}"
        ) from exc
    if not isinstance(data, dict):
        raise ProteinMexValidationError(f"Expected JSON object in {summary_path}")
    mode = data.get("mode")
    if mode not in {"adt_mex", None}:
        raise ProteinMexValidationError(
            f"{summary_path} has unexpected mode={mode!r}; expected 'adt_mex'"
        )
    return data


def validate_star_adt_protein_mex_dir(
    mex_dir: Path,
    *,
    feature_ref: Path | None = None,
    require_star_provenance: bool = False,
) -> dict[str, Any]:
    mex_dir = mex_dir.resolve()
    if not mex_dir.is_dir():
        raise ProteinMexValidationError(f"protein.mex_dir is not a directory: {mex_dir}")

    resolved: dict[str, str] = {}
    for stem in REQUIRED_MEX_STEMS:
        path = resolve_mex_file(mex_dir, stem)
        resolved[stem] = str(path)

    features_path = Path(resolved["features.tsv"])
    features = read_features(features_path)
    validate_antibody_capture_features(features, features_path)

    barcodes_path = Path(resolved["barcodes.tsv"])
    barcodes = read_barcodes(barcodes_path)

    validate_feature_ref_path(feature_ref, mex_dir)

    star_summary = load_star_adt_summary(mex_dir)
    star_adt = star_summary is not None or require_star_provenance
    if require_star_provenance and star_summary is None:
        raise ProteinMexValidationError(
            f"STAR ADT provenance missing: expected {mex_dir / 'protein_quant_summary.json'}"
        )

    provenance_files = {
        name: str(mex_dir / name)
        for name in STAR_ADT_PROVENANCE_FILES
        if (mex_dir / name).exists()
    }

    return {
        "mex_dir": str(mex_dir),
        "n_features": len(features),
        "n_barcodes": len(barcodes),
        "barcodes": barcodes,
        "feature_ids": [row[0] for row in features],
        "mex_files": resolved,
        "star_adt_mex": star_adt,
        "star_adt_summary": star_summary,
        "provenance_files": provenance_files,
        "feature_ref": str(feature_ref.resolve()) if feature_ref and feature_ref.exists() else None,
    }


def barcode_overlap_report(
    *,
    protein_barcodes: list[str],
    rna_barcodes: list[str] | None = None,
    atac_barcodes: list[str] | None = None,
    identity_barcodes: list[str] | None = None,
    filtered_barcodes: list[str] | None = None,
) -> dict[str, Any]:
    protein_set = set(protein_barcodes)
    report: dict[str, Any] = {
        "n_protein_barcodes": len(protein_set),
        "n_protein_rna_overlap": None,
        "n_protein_atac_overlap": None,
        "n_protein_identity_overlap": None,
        "n_four_factor_overlap": None,
    }
    overlap_sets = [protein_set]
    if rna_barcodes is not None:
        rna_set = set(rna_barcodes)
        report["n_rna_barcodes"] = len(rna_set)
        report["n_protein_rna_overlap"] = len(protein_set & rna_set)
        overlap_sets.append(rna_set)
    if atac_barcodes is not None:
        atac_set = set(atac_barcodes)
        report["n_atac_barcodes"] = len(atac_set)
        report["n_protein_atac_overlap"] = len(protein_set & atac_set)
        overlap_sets.append(atac_set)
    if identity_barcodes is not None:
        identity_set = set(identity_barcodes)
        report["n_identity_barcodes"] = len(identity_set)
        report["n_protein_identity_overlap"] = len(protein_set & identity_set)
        overlap_sets.append(identity_set)
    if filtered_barcodes is not None:
        filtered_set = set(filtered_barcodes)
        report["n_filtered_barcodes"] = len(filtered_set)
        report["n_protein_filtered_overlap"] = len(protein_set & filtered_set)
        overlap_sets.append(filtered_set)
    if len(overlap_sets) > 1:
        common = overlap_sets[0]
        for other in overlap_sets[1:]:
            common &= other
        report["n_four_factor_overlap"] = len(common)
    return report


def read_modality_barcodes(mex_dir: str | Path | None) -> list[str] | None:
    if not mex_dir:
        return None
    path = Path(mex_dir)
    if not path.exists():
        return None
    barcodes_path = resolve_mex_file(path, "barcodes.tsv")
    return read_barcodes(barcodes_path)


def read_filtered_barcodes(path: str | Path | None) -> list[str] | None:
    if not path:
        return None
    file_path = Path(path)
    if not file_path.exists():
        return None
    if file_path.suffix == ".gz":
        with gzip.open(file_path, "rt", encoding="utf-8") as handle:
            return [line.strip() for line in handle if line.strip()]
    return [line.strip() for line in file_path.read_text(encoding="utf-8").splitlines() if line.strip()]


def read_identity_barcodes(identity):
    blocks = identity if isinstance(identity, list) else [identity or {}]
    sets = [read_modality_barcodes(block.get("mex_dir")) for block in blocks]
    present = [set(values) for values in sets if values is not None]
    return sorted(set.intersection(*present)) if present else None


def validate_manifest_protein_intake(
    manifest: dict[str, Any],
    *,
    allow_missing_paths: bool,
) -> dict[str, Any]:
    protein = manifest.get("protein") or {}
    mex_dir = protein.get("mex_dir")
    if not mex_dir:
        raise ProteinMexValidationError("protein.mex_dir is required")

    mex_path = Path(str(mex_dir))
    if not mex_path.exists():
        if allow_missing_paths:
            return {"skipped": True, "reason": "protein.mex_dir missing"}
        raise ProteinMexValidationError(f"protein.mex_dir does not exist: {mex_path}")

    feature_ref_value = protein.get("feature_ref")
    feature_ref = Path(str(feature_ref_value)) if feature_ref_value else None
    source = str(protein.get("source") or "")
    require_star = source.startswith("star_suite") or "adt_mex" in source.lower()

    validation = validate_star_adt_protein_mex_dir(
        mex_path,
        feature_ref=feature_ref,
        require_star_provenance=require_star,
    )
    if feature_ref_value and not Path(str(feature_ref_value)).exists():
        raise ProteinMexValidationError(
            f"Declared protein.feature_ref does not exist: {feature_ref_value}"
        )

    overlap = barcode_overlap_report(
        protein_barcodes=validation["barcodes"],
        rna_barcodes=read_modality_barcodes((manifest.get("rna") or {}).get("mex_dir")),
        atac_barcodes=read_modality_barcodes((manifest.get("atac") or {}).get("mex_dir")),
        identity_barcodes=read_identity_barcodes(manifest.get("identity")),
        filtered_barcodes=read_filtered_barcodes(manifest.get("filtered_barcodes")),
    )
    validation.pop("barcodes", None)
    return {
        "protein_mex_validation": validation,
        "barcode_overlap": overlap,
    }
