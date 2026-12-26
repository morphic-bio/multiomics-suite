#!/usr/bin/env python3
from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
from scipy.io import mmread


TARGET_PROTEINS = ("CD29", "CD46")
NEGATIVE_GUIDE_PREFIXES = ("NT",)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Validate ECCITE K562 target-protein loss: guide-assigned cells should "
            "show lower matching ADT signal than nonmatching or negative controls."
        )
    )
    parser.add_argument("--protein-mex-dir", help="Protein/ADT MEX directory")
    parser.add_argument("--guide-mex-dir", help="Guide/GDO MEX directory")
    parser.add_argument("--h5mu", help="Optional packaged MuData with protein and guide modalities")
    parser.add_argument(
        "--output-json",
        help="Optional JSON summary path for the validation result",
    )
    parser.add_argument(
        "--min-guide-umis",
        type=int,
        default=1,
        help="Minimum top-guide UMI count required for assignment (default: 1)",
    )
    return parser.parse_args()


def import_mudata():
    try:
        import mudata as md
    except ImportError as exc:
        raise SystemExit(f"Missing mudata dependency: {exc}") from exc
    return md


def open_text(path: Path, mode: str = "r"):
    if path.suffix == ".gz":
        return gzip.open(path, mode + "t")
    return open(path, mode, encoding="utf-8")


def resolve_mex_file(base: Path, stem: str) -> Path:
    plain = base / stem
    gz = base / f"{stem}.gz"
    if plain.exists():
        return plain
    if gz.exists():
        return gz
    raise FileNotFoundError(f"Missing required file: {plain}(.gz)")


def read_mex(base: Path) -> tuple[list[str], list[str], Any]:
    features_path = resolve_mex_file(base, "features.tsv")
    barcodes_path = resolve_mex_file(base, "barcodes.tsv")
    matrix_path = resolve_mex_file(base, "matrix.mtx")

    with open_text(features_path) as handle:
        features = [line.rstrip("\n").split("\t") for line in handle if line.strip()]
    with open_text(barcodes_path) as handle:
        barcodes = [line.strip() for line in handle if line.strip()]
    matrix = mmread(matrix_path).tocsr().T
    feature_names = [row[1] if len(row) > 1 else row[0] for row in features]
    return barcodes, feature_names, matrix


def guide_target(feature_name: str) -> str | None:
    for target in TARGET_PROTEINS:
        if feature_name.startswith(target):
            return target
    for prefix in NEGATIVE_GUIDE_PREFIXES:
        if feature_name.startswith(prefix):
            return "negative"
    return None


def top_guide_assignments(guide_names: list[str], guide_counts: Any, min_guide_umis: int) -> tuple[np.ndarray, np.ndarray]:
    dense = guide_counts.toarray() if hasattr(guide_counts, "toarray") else np.asarray(guide_counts)
    top_idx = dense.argmax(axis=1)
    top_umis = dense[np.arange(dense.shape[0]), top_idx]
    assigned = top_umis >= min_guide_umis
    return top_idx, assigned


def mean_signal(counts: Any, mask: np.ndarray, feature_index: int) -> float:
    if not mask.any():
        return float("nan")
    column = counts[mask, feature_index]
    if hasattr(column, "toarray"):
        column = column.toarray().ravel()
    return float(np.mean(column))


def compare_target(
    protein_name: str,
    protein_index: int,
    guide_names: list[str],
    top_idx: np.ndarray,
    assigned: np.ndarray,
    protein_counts: Any,
) -> dict[str, Any]:
    matching_mask = np.zeros(len(top_idx), dtype=bool)
    nonmatching_mask = np.zeros(len(top_idx), dtype=bool)
    negative_mask = np.zeros(len(top_idx), dtype=bool)
    for cell_idx, guide_idx in enumerate(top_idx):
        if not assigned[cell_idx]:
            continue
        target = guide_target(guide_names[guide_idx])
        if target == protein_name:
            matching_mask[cell_idx] = True
        elif target in TARGET_PROTEINS and target != protein_name:
            nonmatching_mask[cell_idx] = True
        elif target == "negative":
            negative_mask[cell_idx] = True

    matching_mean = mean_signal(protein_counts, matching_mask, protein_index)
    nonmatching_mean = mean_signal(protein_counts, nonmatching_mask, protein_index)
    negative_mean = mean_signal(protein_counts, negative_mask, protein_index)
    return {
        "protein": protein_name,
        "n_matching": int(matching_mask.sum()),
        "n_nonmatching": int(nonmatching_mask.sum()),
        "n_negative": int(negative_mask.sum()),
        "matching_mean_adt": matching_mean,
        "nonmatching_mean_adt": nonmatching_mean,
        "negative_mean_adt": negative_mean,
        "matching_lower_than_nonmatching": bool(
            np.isfinite(matching_mean)
            and np.isfinite(nonmatching_mean)
            and matching_mean < nonmatching_mean
        ),
        "matching_lower_than_negative": bool(
            np.isfinite(matching_mean)
            and np.isfinite(negative_mean)
            and matching_mean < negative_mean
        ),
    }


def comparison_passed(item: dict[str, Any]) -> bool:
    checks: list[bool] = []
    if item["n_nonmatching"] > 0:
        checks.append(bool(item["matching_lower_than_nonmatching"]))
    if item["n_negative"] > 0:
        checks.append(bool(item["matching_lower_than_negative"]))
    return bool(checks) and all(checks)


def comparisons_passed(comparisons: list[dict[str, Any]]) -> bool:
    return all(comparison_passed(item) for item in comparisons)


def load_from_h5mu(path: Path, min_guide_umis: int) -> dict[str, Any]:
    md = import_mudata()
    mdata = md.read(path)
    if "protein" not in mdata.mod or "guide" not in mdata.mod:
        raise ValueError("MuData must contain both protein and guide modalities")
    protein = mdata.mod["protein"]
    guide = mdata.mod["guide"]
    protein_names = (
        protein.var["feature_names"].astype(str).tolist()
        if "feature_names" in protein.var
        else protein.var_names.astype(str).tolist()
    )
    guide_names = (
        guide.var["feature_names"].astype(str).tolist()
        if "feature_names" in guide.var
        else guide.var_names.astype(str).tolist()
    )
    guide_counts = guide.layers["counts"] if "counts" in guide.layers else guide.X
    top_idx, assigned = top_guide_assignments(guide_names, guide_counts, min_guide_umis)
    protein_counts = protein.layers["counts"] if "counts" in protein.layers else protein.X
    comparisons = []
    for protein_name in TARGET_PROTEINS:
        if protein_name not in protein_names:
            raise ValueError(f"Missing protein feature {protein_name!r}")
        comparisons.append(
            compare_target(
                protein_name,
                protein_names.index(protein_name),
                guide_names,
                top_idx,
                assigned,
                protein_counts,
            )
        )
    return {
        "source": str(path),
        "n_cells": int(protein.n_obs),
        "comparisons": comparisons,
        "passed": comparisons_passed(comparisons),
    }


def align_mex_counts(
    protein_barcodes: list[str],
    protein_counts: Any,
    guide_barcodes: list[str],
    guide_counts: Any,
) -> tuple[list[str], Any, Any]:
    protein_index = {barcode: idx for idx, barcode in enumerate(protein_barcodes)}
    guide_index = {barcode: idx for idx, barcode in enumerate(guide_barcodes)}
    common = [barcode for barcode in protein_barcodes if barcode in guide_index]
    if not common:
        raise ValueError("Protein and guide MEX share no barcodes")
    protein_rows = [protein_index[barcode] for barcode in common]
    guide_rows = [guide_index[barcode] for barcode in common]
    protein_aligned = protein_counts[protein_rows, :]
    guide_aligned = guide_counts[guide_rows, :]
    return common, protein_aligned, guide_aligned


def load_from_mex(protein_mex: Path, guide_mex: Path, min_guide_umis: int) -> dict[str, Any]:
    protein_barcodes, protein_names, protein_counts = read_mex(protein_mex)
    guide_barcodes, guide_names, guide_counts = read_mex(guide_mex)
    barcodes, protein_counts, guide_counts = align_mex_counts(
        protein_barcodes,
        protein_counts,
        guide_barcodes,
        guide_counts,
    )
    top_idx, assigned = top_guide_assignments(guide_names, guide_counts, min_guide_umis)
    comparisons = []
    for protein_name in TARGET_PROTEINS:
        if protein_name not in protein_names:
            raise ValueError(f"Missing protein feature {protein_name!r}")
        comparisons.append(
            compare_target(
                protein_name,
                protein_names.index(protein_name),
                guide_names,
                top_idx,
                assigned,
                protein_counts,
            )
        )
    return {
        "source": f"{protein_mex} + {guide_mex}",
        "n_cells": len(barcodes),
        "n_shared_barcodes": len(barcodes),
        "comparisons": comparisons,
        "passed": comparisons_passed(comparisons),
    }


def main() -> None:
    args = parse_args()
    if args.h5mu:
        result = load_from_h5mu(Path(args.h5mu).resolve(), args.min_guide_umis)
    elif args.protein_mex_dir and args.guide_mex_dir:
        result = load_from_mex(
            Path(args.protein_mex_dir).resolve(),
            Path(args.guide_mex_dir).resolve(),
            args.min_guide_umis,
        )
    else:
        raise SystemExit("Provide --h5mu or both --protein-mex-dir and --guide-mex-dir")

    print(json.dumps(result, indent=2, sort_keys=True))
    if args.output_json:
        out = Path(args.output_json).resolve()
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(f"Wrote {out}", file=sys.stderr)

    if not result["passed"]:
        raise SystemExit("ECCITE protein-guide validation failed")


if __name__ == "__main__":
    main()
