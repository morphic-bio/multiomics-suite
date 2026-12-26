#!/usr/bin/env python3
"""Render and validate four-factor intake manifests into build/QC commands."""
from __future__ import annotations

import argparse
import hashlib
import json
import shlex
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[1]
BUILDER = REPO_ROOT / "scripts" / "build_multiome_mudata.py"
QC_GENERATOR = REPO_ROOT / "scripts" / "generate_four_factor_qc.py"
COMPONENT_MANIFEST = REPO_ROOT / "compatibility_manifest.json"

if str(REPO_ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "scripts"))

from validate_star_adt_protein_mex import (  # noqa: E402
    ProteinMexValidationError,
    validate_manifest_protein_intake,
)

IDENTITY_MODALITIES = frozenset({"guide", "hash", "state", "custom", "celltag"})
PROTEIN_NORMALIZATIONS = frozenset({"none", "clr"})

REQUIRED_TOP_LEVEL = ("sample_id", "assay_profile", "cell_basis")
REQUIRED_RNA = ("source",)
REQUIRED_ATAC = ("mex_dir", "source")
REQUIRED_PROTEIN = ("mex_dir", "feature_ref", "source", "normalization")
REQUIRED_IDENTITY = ("modality", "mex_dir", "feature_ref", "source")


class ManifestError(ValueError):
    """Raised when a manifest fails validation."""


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Validate a four-factor intake manifest and render build/QC commands. "
            "Dry-run (render only) is the default."
        )
    )
    parser.add_argument("--manifest", required=True, help="Path to intake manifest JSON")
    parser.add_argument(
        "--output-dir",
        required=True,
        help="Directory for rendered_commands.sh and compatibility_manifest.json",
    )
    parser.add_argument(
        "--allow-missing-paths",
        action="store_true",
        help="Skip filesystem checks for input paths (for committed example manifests)",
    )
    parser.add_argument(
        "--execute",
        action="store_true",
        help="Run rendered build and QC commands after writing outputs",
    )
    return parser.parse_args()


def load_manifest(path: Path) -> dict[str, Any]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise ManifestError(f"Invalid JSON in manifest {path}: {exc}") from exc
    if not isinstance(data, dict):
        raise ManifestError(f"Manifest root must be a JSON object: {path}")
    return data


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def require_mapping(data: dict[str, Any], key: str, context: str) -> dict[str, Any]:
    value = data.get(key)
    if value is None:
        raise ManifestError(f"Missing required field: {context}.{key}" if context else f"Missing required field: {key}")
    if not isinstance(value, dict):
        raise ManifestError(f"Expected object at {context}.{key}")
    return value


def require_fields(section: dict[str, Any], fields: tuple[str, ...], context: str) -> None:
    missing = [field for field in fields if not section.get(field)]
    if missing:
        joined = ", ".join(missing)
        raise ManifestError(f"Missing required {context} field(s): {joined}")


def resolve_output_h5mu(manifest: dict[str, Any]) -> str:
    output_h5mu = manifest.get("output_h5mu")
    output_prefix = manifest.get("output_prefix")
    if output_h5mu:
        return str(output_h5mu)
    if output_prefix:
        prefix = str(output_prefix).rstrip("/")
        if prefix.endswith(".h5mu"):
            return prefix
        return f"{prefix}.h5mu"
    raise ManifestError("Missing required field: output_h5mu or output_prefix")


def resolve_qc_output_prefix(manifest: dict[str, Any], output_h5mu: str) -> str:
    qc = manifest.get("qc") or {}
    if qc.get("output_prefix"):
        return str(qc["output_prefix"])
    if manifest.get("output_prefix") and not str(manifest["output_prefix"]).endswith(".h5mu"):
        return str(manifest["output_prefix"]).rstrip("/")
    stem = Path(output_h5mu).with_suffix("")
    return f"{stem}_four_factor_qc"


def identity_blocks(manifest: dict[str, Any]) -> list[dict[str, Any]]:
    value = manifest.get("identity")
    blocks = value if isinstance(value, list) else [value]
    if not blocks or any(not isinstance(block, dict) for block in blocks):
        raise ManifestError("identity must be an object or a nonempty list of objects")
    return blocks


def primary_identity(manifest: dict[str, Any]) -> dict[str, Any]:
    blocks = identity_blocks(manifest)
    return next((block for block in blocks if block.get("modality") == "celltag"), blocks[0])


def collect_paths(manifest: dict[str, Any]) -> list[tuple[str, str]]:
    paths: list[tuple[str, str]] = []
    rna = manifest.get("rna") or {}
    if rna.get("mex_dir"):
        paths.append(("rna.mex_dir", str(rna["mex_dir"])))
    if rna.get("h5ad"):
        paths.append(("rna.h5ad", str(rna["h5ad"])))
    atac = manifest.get("atac") or {}
    if atac.get("mex_dir"):
        paths.append(("atac.mex_dir", str(atac["mex_dir"])))
    if atac.get("metrics"):
        paths.append(("atac.metrics", str(atac["metrics"])))
    protein = manifest.get("protein") or {}
    if protein.get("mex_dir"):
        paths.append(("protein.mex_dir", str(protein["mex_dir"])))
    if protein.get("feature_ref"):
        paths.append(("protein.feature_ref", str(protein["feature_ref"])))
    for i, identity in enumerate(identity_blocks(manifest)):
        for key in ("mex_dir", "feature_ref", "ambient_fdr_dir"):
            if identity.get(key):
                paths.append((f"identity[{i}].{key}", str(identity[key])))
    for key in ("condition_table", "hash_pair_table", "celltag_map", "hash_demux_assignments"):
        if manifest.get(key):
            paths.append((key, str(manifest[key])))
    if manifest.get("filtered_barcodes"):
        paths.append(("filtered_barcodes", str(manifest["filtered_barcodes"])))
    return paths


def validate_paths(manifest: dict[str, Any], allow_missing_paths: bool) -> None:
    if allow_missing_paths:
        return
    missing: list[str] = []
    for label, path_str in collect_paths(manifest):
        if not Path(path_str).exists():
            missing.append(f"{label}: {path_str}")
    if missing:
        joined = "\n  ".join(missing)
        raise ManifestError(f"Missing input path(s):\n  {joined}")


def load_component_manifest() -> dict[str, Any]:
    if not COMPONENT_MANIFEST.exists():
        return {}
    try:
        data = json.loads(COMPONENT_MANIFEST.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return {}
    return data if isinstance(data, dict) else {}


def validate_protein_intake(manifest: dict[str, Any], allow_missing_paths: bool) -> dict[str, Any]:
    try:
        return validate_manifest_protein_intake(manifest, allow_missing_paths=allow_missing_paths)
    except ProteinMexValidationError as exc:
        raise ManifestError(str(exc)) from exc


def validate_manifest(manifest: dict[str, Any], allow_missing_paths: bool) -> dict[str, Any]:
    missing_top = [field for field in REQUIRED_TOP_LEVEL if not manifest.get(field)]
    if missing_top:
        raise ManifestError(f"Missing required top-level field(s): {', '.join(missing_top)}")

    rna = require_mapping(manifest, "rna", "root")
    require_fields(rna, REQUIRED_RNA, "rna")
    if not rna.get("mex_dir") and not rna.get("h5ad"):
        raise ManifestError("rna must provide mex_dir or h5ad")

    atac = require_mapping(manifest, "atac", "root")
    require_fields(atac, REQUIRED_ATAC, "atac")

    protein = require_mapping(manifest, "protein", "root")
    require_fields(protein, REQUIRED_PROTEIN, "protein")
    if protein["normalization"] not in PROTEIN_NORMALIZATIONS:
        raise ManifestError(
            f"protein.normalization must be one of {sorted(PROTEIN_NORMALIZATIONS)}; "
            f"got {protein['normalization']!r}"
        )

    seen = set()
    for identity in identity_blocks(manifest):
        require_fields(identity, REQUIRED_IDENTITY, "identity")
        modality = identity["modality"]
        if modality not in IDENTITY_MODALITIES:
            raise ManifestError(
                f"identity.modality must be one of {sorted(IDENTITY_MODALITIES)}; got {modality!r}"
            )
        if modality == "custom" and not identity.get("custom_mod"):
            raise ManifestError("identity.custom_mod is required when identity.modality is custom")

        storage = identity_storage_modality(identity["modality"], identity.get("custom_mod"))
        if storage in seen:
            raise ManifestError(f"Repeated identity storage modality: {storage}")
        seen.add(storage)
    resolve_output_h5mu(manifest)
    resolve_qc_identity_mod(primary_identity(manifest), manifest.get("qc") or {})
    validate_paths(manifest, allow_missing_paths)
    return validate_protein_intake(manifest, allow_missing_paths)


def identity_storage_modality(modality: str, custom_mod: str | None = None) -> str:
    if modality == "custom":
        if not custom_mod:
            raise ManifestError("identity.custom_mod is required for custom modality")
        return "state"
    return modality


def identity_label(modality: str, custom_mod: str | None = None) -> str:
    if modality == "custom":
        if not custom_mod:
            raise ManifestError("identity.custom_mod is required for custom modality")
        return str(custom_mod)
    return modality


def resolve_qc_identity_mod(identity: dict[str, Any], qc: dict[str, Any]) -> str:
    storage_mod = identity_storage_modality(identity["modality"], identity.get("custom_mod"))
    requested = qc.get("identity_mod")
    if requested:
        requested = str(requested)
        if identity["modality"] == "custom" and requested != storage_mod:
            raise ManifestError(
                "qc.identity_mod must be 'state' or omitted when identity.modality is custom; "
                "custom identities are stored in the builder's state modality"
            )
        return requested
    return storage_mod


def append_flag(cmd: list[str], flag: str, value: str | None) -> None:
    if value is None or value == "":
        return
    cmd.extend([flag, value])


def render_build_command(manifest: dict[str, Any], output_h5mu: str) -> list[str]:
    cmd = [sys.executable, str(BUILDER)]
    rna = manifest["rna"]
    if rna.get("h5ad"):
        append_flag(cmd, "--rna-h5ad", str(rna["h5ad"]))
    else:
        append_flag(cmd, "--rna-mex-dir", str(rna["mex_dir"]))
    append_flag(cmd, "--rna-source", str(rna.get("source", "")))

    atac = manifest["atac"]
    append_flag(cmd, "--atac-mex-dir", str(atac["mex_dir"]))
    append_flag(cmd, "--atac-source", str(atac.get("source", "")))
    append_flag(cmd, "--per-barcode-metrics", str(atac["metrics"]) if atac.get("metrics") else None)
    append_flag(
        cmd,
        "--metrics-barcode-column",
        str(atac["metrics_barcode_column"]) if atac.get("metrics_barcode_column") else None,
    )

    protein = manifest["protein"]
    append_flag(cmd, "--protein-mex-dir", str(protein["mex_dir"]))
    append_flag(cmd, "--protein-feature-ref", str(protein["feature_ref"]))
    append_flag(cmd, "--protein-source", str(protein["source"]))
    append_flag(cmd, "--protein-normalization", str(protein["normalization"]))

    for identity in identity_blocks(manifest):
        mod = identity_storage_modality(identity["modality"], identity.get("custom_mod"))
        append_flag(cmd, f"--{mod}-mex-dir", str(identity["mex_dir"]))
        append_flag(cmd, f"--{mod}-feature-ref", str(identity["feature_ref"]))
        append_flag(cmd, f"--{mod}-source", str(identity["source"]))
        if identity.get("ambient_fdr_dir"):
            if mod != "celltag":
                raise ManifestError("ambient_fdr_dir is currently supported for CellTag")
            append_flag(cmd, "--celltag-ambient-fdr-dir", str(identity["ambient_fdr_dir"]))
    append_flag(cmd, "--obs-table", manifest.get("condition_table"))
    append_flag(cmd, "--hash-demux-assignments", manifest.get("hash_demux_assignments"))

    build_opts = manifest.get("build_options") or {}
    if build_opts.get("cell_join"):
        if build_opts["cell_join"] not in {"intersection", "filtered"}:
            raise ManifestError("build_options.cell_join must be intersection or filtered")
        append_flag(cmd, "--cell-join", build_opts["cell_join"])
    append_flag(cmd, "--filtered-barcodes", str(manifest["filtered_barcodes"]) if manifest.get("filtered_barcodes") else None)
    append_flag(cmd, "--cell-call-source", str(build_opts["cell_call_source"]) if build_opts.get("cell_call_source") else None)
    if build_opts.get("subset_to_filtered_barcodes"):
        cmd.append("--subset-to-filtered-barcodes")
    if build_opts.get("strip_barcode_suffix"):
        cmd.append("--strip-barcode-suffix")
    if build_opts.get("all_barcodes_are_cells"):
        cmd.append("--all-barcodes-are-cells")
    if build_opts.get("allow_empty_barcode_intersection"):
        cmd.append("--allow-empty-barcode-intersection")

    append_flag(cmd, "--output-h5mu", output_h5mu)
    return cmd


def render_qc_command(manifest: dict[str, Any], output_h5mu: str, qc_output_prefix: str) -> list[str]:
    cmd = [sys.executable, str(QC_GENERATOR), "--mudata", output_h5mu, "--output-prefix", qc_output_prefix]
    qc = manifest.get("qc") or {}
    identity = primary_identity(manifest)
    identity_mod = resolve_qc_identity_mod(identity, qc)
    append_flag(cmd, "--identity-mod", str(identity_mod))
    atac = manifest["atac"]
    if atac.get("metrics"):
        append_flag(cmd, "--frip-column", str(qc.get("frip_column") or "atac_peak_fraction"))
        append_flag(cmd, "--atac-metrics", str(atac["metrics"]))
        append_flag(
            cmd,
            "--atac-metrics-barcode-column",
            str(atac.get("metrics_barcode_column") or "barcode"),
        )
        append_flag(
            cmd,
            "--atac-metrics-frip-column",
            str(atac.get("metrics_frip_column") or qc.get("atac_metrics_frip_column") or "atac_peak_fraction"),
        )
    elif qc.get("frip_column"):
        append_flag(cmd, "--frip-column", str(qc["frip_column"]))
    build_opts = manifest.get("build_options") or {}
    if build_opts.get("strip_barcode_suffix"):
        cmd.append("--strip-barcode-suffix")
    min_umis = identity.get("min_umis", qc.get("min_identity_umis"))
    if min_umis is not None:
        cmd.extend(["--min-identity-umis", str(min_umis)])
    append_flag(cmd, "--protein-marker", str(qc["protein_marker"]) if qc.get("protein_marker") else None)
    append_flag(cmd, "--rna-marker", str(qc["rna_marker"]) if qc.get("rna_marker") else None)
    for key in ("condition_obs_column", "dose_obs_column"):
        append_flag(cmd, "--" + key.replace("_", "-"), qc.get(key))
    if qc.get("no_png", True):
        cmd.append("--no-png")
    return cmd


def command_to_shell(cmd: list[str]) -> str:
    return " ".join(shlex.quote(part) for part in cmd)


def collect_renderer_provenance() -> dict[str, Any]:
    provenance: dict[str, Any] = {
        "python_executable": sys.executable,
        "python_version": sys.version.split()[0],
        "renderer_script": str(Path(__file__).resolve()),
    }
    try:
        rev = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=True,
        )
        provenance["multiomics_suite_git_rev"] = rev.stdout.strip()
        status = subprocess.run(
            ["git", "status", "--porcelain"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=True,
        )
        provenance["multiomics_suite_git_dirty"] = bool(status.stdout.strip())
    except (FileNotFoundError, subprocess.CalledProcessError):
        provenance["multiomics_suite_git_rev"] = None
        provenance["multiomics_suite_git_dirty"] = None
        archive_revision = REPO_ROOT / ".archive-revision"
        if archive_revision.is_file():
            revision = archive_revision.read_text(encoding="ascii").strip()
            if len(revision) == 40 and all(c in "0123456789abcdef" for c in revision):
                provenance["multiomics_suite_git_rev"] = revision
                provenance["multiomics_suite_revision_source"] = "git-archive"
    return provenance


def merge_component_pins(
    pinned: dict[str, Any],
    manifest_components: dict[str, Any],
) -> dict[str, Any]:
    merged = dict(pinned)
    for key, value in manifest_components.items():
        if isinstance(value, dict) and isinstance(merged.get(key), dict):
            merged[key] = {**merged[key], **value}
        else:
            merged[key] = value
    return merged


def build_star_adt_provenance(
    protein_intake: dict[str, Any],
    component_manifest: dict[str, Any],
) -> dict[str, Any] | None:
    validation = protein_intake.get("protein_mex_validation") or {}
    if not validation.get("star_adt_mex"):
        return None
    star_suite = (component_manifest.get("components") or {}).get("star_suite") or {}
    capability = (star_suite.get("capabilities") or {}).get(
        "process_features_assignBarcodes_adt_mex"
    ) or {}
    return {
        "source": "star_suite_process_features",
        "star_suite_revision": star_suite.get("commit", star_suite.get("revision")),
        "output_mode": capability.get("output_mode", "adt_mex"),
        "protein_quant_summary": validation.get("star_adt_summary"),
        "provenance_files": validation.get("provenance_files") or {},
        "mex_dir": validation.get("mex_dir"),
    }


def build_compatibility_manifest(
    manifest_path: Path,
    manifest: dict[str, Any],
    build_cmd: list[str],
    qc_cmd: list[str],
    protein_intake: dict[str, Any] | None = None,
) -> dict[str, Any]:
    identity = primary_identity(manifest)
    identity_mod = identity_storage_modality(identity["modality"], identity.get("custom_mod"))
    modality_contract = {
        "rna": True,
        "atac": True,
        "protein": True,
        "identity_mod": identity_mod,
        "identity_declared_modality": identity["modality"],
    }
    if identity["modality"] == "custom":
        modality_contract["identity_label"] = identity_label(
            identity["modality"],
            identity.get("custom_mod"),
        )
    modality_contract["identity_modalities"] = [identity_storage_modality(b["modality"], b.get("custom_mod")) for b in identity_blocks(manifest)]
    components = manifest.get("components") or {}
    component_manifest = load_component_manifest()
    pinned_components = component_manifest.get("components") or {}
    merged_components = merge_component_pins(pinned_components, components)
    protein = manifest.get("protein") or {}
    intake = protein_intake or {}
    star_adt = build_star_adt_provenance(intake, component_manifest)
    return {
        "manifest_path": str(manifest_path.resolve()),
        "manifest_sha256": sha256_file(manifest_path),
        "sample_id": manifest["sample_id"],
        "assay_profile": manifest["assay_profile"],
        "cell_basis": manifest["cell_basis"],
        "rendered_at": datetime.now(timezone.utc).isoformat(),
        "rendered_commands": {
            "build": command_to_shell(build_cmd),
            "qc": command_to_shell(qc_cmd),
        },
        "components": merged_components,
        "modality_contract": modality_contract,
        "protein_intake": {
            "mex_dir": protein.get("mex_dir"),
            "feature_ref": protein.get("feature_ref"),
            "source": protein.get("source"),
            "normalization": protein.get("normalization"),
            "star_adt_provenance": star_adt,
            "validation": intake.get("protein_mex_validation"),
            "barcode_overlap": intake.get("barcode_overlap"),
        },
        "expected_biology": manifest.get("expected_biology") or {},
        "renderer_provenance": collect_renderer_provenance(),
        "component_manifest_path": str(COMPONENT_MANIFEST.resolve())
        if COMPONENT_MANIFEST.exists()
        else None,
    }


def write_outputs(
    output_dir: Path,
    build_cmd: list[str],
    qc_cmd: list[str],
    compatibility: dict[str, Any],
) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    script_lines = [
        "#!/usr/bin/env bash",
        "set -euo pipefail",
        "",
        "# Rendered by scripts/render_four_factor_manifest.py",
        command_to_shell(build_cmd),
        command_to_shell(qc_cmd),
        "",
    ]
    (output_dir / "rendered_commands.sh").write_text("\n".join(script_lines), encoding="utf-8")
    (output_dir / "compatibility_manifest.json").write_text(
        json.dumps(compatibility, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def execute_commands(build_cmd: list[str], qc_cmd: list[str]) -> None:
    subprocess.run(build_cmd, check=True, cwd=REPO_ROOT)
    subprocess.run(qc_cmd, check=True, cwd=REPO_ROOT)


def main() -> int:
    args = parse_args()
    manifest_path = Path(args.manifest).resolve()
    output_dir = Path(args.output_dir).resolve()

    try:
        manifest = load_manifest(manifest_path)
        protein_intake = validate_manifest(manifest, args.allow_missing_paths)
        output_h5mu = resolve_output_h5mu(manifest)
        qc_output_prefix = resolve_qc_output_prefix(manifest, output_h5mu)
        build_cmd = render_build_command(manifest, output_h5mu)
        qc_cmd = render_qc_command(manifest, output_h5mu, qc_output_prefix)
        compatibility = build_compatibility_manifest(
            manifest_path,
            manifest,
            build_cmd,
            qc_cmd,
            protein_intake,
        )
        write_outputs(output_dir, build_cmd, qc_cmd, compatibility)
        if args.execute:
            execute_commands(build_cmd, qc_cmd)
    except ManifestError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1

    print(f"Wrote {output_dir / 'rendered_commands.sh'}")
    print(f"Wrote {output_dir / 'compatibility_manifest.json'}")
    if not args.execute:
        print("Dry-run only; pass --execute to run rendered commands.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
