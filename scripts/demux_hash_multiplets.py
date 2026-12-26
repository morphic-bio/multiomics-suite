#!/usr/bin/env python3
"""Split Antibody Capture hashtag rows from protein/ADT and classify hash multiplets."""
from __future__ import annotations

import argparse
import gzip
import json
import re
import sys
from pathlib import Path
from typing import TextIO


def open_text(path: Path, mode: str) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, mode + "t", encoding="utf-8")
    return path.open(mode, encoding="utf-8")


def resolve_required(base: Path, stem: str) -> Path:
    plain = base / stem
    gz = base / f"{stem}.gz"
    if plain.exists():
        return plain
    if gz.exists():
        return gz
    raise FileNotFoundError(f"Missing required file: {plain}(.gz)")


def count_nonempty_lines(path: Path) -> int:
    count = 0
    with open_text(path, "r") as handle:
        for line in handle:
            if line.strip():
                count += 1
    return count


def copy_lines_gz(src_path: Path, dst_path: Path) -> None:
    with open_text(src_path, "r") as src, gzip.open(dst_path, "wt", encoding="utf-8") as dst:
        for line in src:
            dst.write(line)


def parse_matrix_header(matrix_path: Path) -> tuple[int, int, int]:
    with open_text(matrix_path, "r") as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith("%"):
                continue
            row_s, col_s, nnz_s = line.split()[:3]
            return int(row_s), int(col_s), int(nnz_s)
    raise ValueError(f"Malformed Matrix Market file: {matrix_path}")


def read_matrix_entries(matrix_path: Path) -> list[tuple[int, int, float]]:
    dims_seen = False
    entries: list[tuple[int, int, float]] = []
    with open_text(matrix_path, "r") as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith("%"):
                continue
            if not dims_seen:
                dims_seen = True
                continue
            row_s, col_s, value_s = line.split()[:3]
            value = float(value_s)
            if value != 0:
                entries.append((int(row_s), int(col_s), value))
    if not dims_seen:
        raise ValueError(f"Malformed Matrix Market file: {matrix_path}")
    return entries


def write_matrix_gz(
    out_path: Path,
    n_rows: int,
    n_cols: int,
    entries: list[tuple[int, int, float]],
) -> None:
    with gzip.open(out_path, "wt", encoding="utf-8") as dst:
        dst.write("%%MatrixMarket matrix coordinate integer general\n")
        dst.write("%\n")
        dst.write(f"{n_rows} {n_cols} {len(entries)}\n")
        for row, col, value in entries:
            dst.write(f"{row} {col} {int(value) if value == int(value) else value}\n")


def is_hash_feature(
    feature_id: str,
    feature_name: str,
    prefix: str,
    regex: re.Pattern[str] | None,
) -> bool:
    if regex is not None:
        return bool(regex.search(feature_id) or regex.search(feature_name))
    lowered_prefix = prefix.lower()
    return feature_id.lower().startswith(lowered_prefix) or feature_name.lower().startswith(lowered_prefix)


def split_feature_rows(
    features_path: Path,
    library_feature_type: str,
    hash_prefix: str,
    hash_regex: re.Pattern[str] | None,
    protein_features_path: Path,
    hash_features_path: Path,
) -> tuple[dict[int, int], dict[int, int], list[str], list[str]]:
    protein_map: dict[int, int] = {}
    hash_map: dict[int, int] = {}
    protein_ids: list[str] = []
    hash_ids: list[str] = []
    protein_count = 0
    hash_count = 0

    with open_text(features_path, "r") as src, \
            gzip.open(protein_features_path, "wt", encoding="utf-8") as protein_dst, \
            gzip.open(hash_features_path, "wt", encoding="utf-8") as hash_dst:
        for old_index, raw in enumerate(src, start=1):
            line = raw.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 3 or parts[2] != library_feature_type:
                continue
            feature_id = parts[0]
            feature_name = parts[1] if len(parts) > 1 else feature_id
            if is_hash_feature(feature_id, feature_name, hash_prefix, hash_regex):
                hash_count += 1
                hash_map[old_index] = hash_count
                hash_ids.append(feature_id)
                hash_parts = parts[:]
                hash_parts[2] = "Multiplexing Capture"
                hash_dst.write("\t".join(hash_parts) + "\n")
            else:
                protein_count += 1
                protein_map[old_index] = protein_count
                protein_ids.append(feature_id)
                protein_dst.write(line + "\n")

    if not hash_map:
        raise ValueError(
            f"No hash features matched in {features_path} "
            f"(library_feature_type={library_feature_type!r})"
        )
    return protein_map, hash_map, protein_ids, hash_ids


def filter_matrix_entries(
    entries: list[tuple[int, int, float]],
    row_map: dict[int, int],
) -> list[tuple[int, int, float]]:
    return [
        (row_map[row], col, value)
        for row, col, value in entries
        if row in row_map
    ]


def build_hash_count_table(
    entries: list[tuple[int, int, float]],
    hash_map: dict[int, int],
    hash_ids: list[str],
    n_barcodes: int,
) -> list[list[float]]:
    reverse_map = {new_row: hash_ids[new_row - 1] for new_row in range(1, len(hash_ids) + 1)}
    old_to_new = hash_map
    table = [[0.0 for _ in range(n_barcodes)] for _ in range(len(hash_ids))]
    for old_row, col, value in entries:
        new_row = old_to_new.get(old_row)
        if new_row is None:
            continue
        table[new_row - 1][col - 1] += value
    return table


def classify_barcode(
    counts: list[float],
    hash_ids: list[str],
    min_total: float,
    min_top: float,
    min_ratio: float,
) -> dict[str, object]:
    total = sum(counts)
    indexed = sorted(enumerate(counts), key=lambda item: (-item[1], item[0]))
    top_index, top_count = indexed[0]
    second_index, second_count = indexed[1] if len(indexed) > 1 else (top_index, 0.0)

    if total < min_total or top_count < min_top:
        classification = "negative"
        assignment = "Negative"
        ratio = 0.0 if second_count > 0 else float("inf") if top_count > 0 else 0.0
    elif second_count == 0:
        classification = "singlet"
        assignment = hash_ids[top_index]
        ratio = float("inf")
    elif top_count / second_count >= min_ratio:
        classification = "singlet"
        assignment = hash_ids[top_index]
        ratio = top_count / second_count
    else:
        classification = "doublet"
        assignment = "Doublet"
        ratio = top_count / second_count

    return {
        "hash_total_umis": total,
        "hash_top_feature": hash_ids[top_index] if top_count > 0 else "",
        "hash_top_count": top_count,
        "hash_second_feature": hash_ids[second_index] if second_count > 0 else "",
        "hash_second_count": second_count,
        "hash_top_ratio": ratio,
        "hash_classification": classification,
        "hash_assignment": assignment,
    }


def write_barcode_list(path: Path, barcodes: list[str]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        for barcode in barcodes:
            handle.write(f"{barcode}\n")


def write_assignments(path: Path, barcodes: list[str], assignments: list[dict[str, object]]) -> None:
    columns = [
        "barcode",
        "hash_assignment",
        "hash_classification",
        "hash_total_umis",
        "hash_top_feature",
        "hash_top_count",
        "hash_second_feature",
        "hash_second_count",
        "hash_top_ratio",
    ]
    with path.open("w", encoding="utf-8") as handle:
        handle.write("\t".join(columns) + "\n")
        for barcode, row in zip(barcodes, assignments):
            ratio = row["hash_top_ratio"]
            ratio_text = "inf" if ratio == float("inf") else f"{ratio:.6g}"
            values = [
                barcode,
                str(row["hash_assignment"]),
                str(row["hash_classification"]),
                str(int(row["hash_total_umis"]) if row["hash_total_umis"] == int(row["hash_total_umis"]) else row["hash_total_umis"]),
                str(row["hash_top_feature"]),
                str(int(row["hash_top_count"]) if row["hash_top_count"] == int(row["hash_top_count"]) else row["hash_top_count"]),
                str(row["hash_second_feature"]),
                str(int(row["hash_second_count"]) if row["hash_second_count"] == int(row["hash_second_count"]) else row["hash_second_count"]),
                ratio_text,
            ]
            handle.write("\t".join(values) + "\n")


def demux_hash_multiplets(
    input_mex_dir: Path,
    out_dir: Path,
    library_feature_type: str,
    hash_prefix: str,
    hash_regex: re.Pattern[str] | None,
    min_total: float,
    min_top: float,
    min_ratio: float,
) -> dict[str, object]:
    input_mex_dir = input_mex_dir.resolve()
    out_dir = out_dir.resolve()
    protein_dir = out_dir / "protein"
    hash_dir = out_dir / "hash"
    protein_dir.mkdir(parents=True, exist_ok=True)
    hash_dir.mkdir(parents=True, exist_ok=True)

    features_path = resolve_required(input_mex_dir, "features.tsv")
    barcodes_path = resolve_required(input_mex_dir, "barcodes.tsv")
    matrix_path = resolve_required(input_mex_dir, "matrix.mtx")

    protein_features = protein_dir / "features.tsv.gz"
    hash_features = hash_dir / "features.tsv.gz"
    protein_map, hash_map, protein_ids, hash_ids = split_feature_rows(
        features_path,
        library_feature_type,
        hash_prefix,
        hash_regex,
        protein_features,
        hash_features,
    )

    _, n_cols, _ = parse_matrix_header(matrix_path)
    barcode_count = count_nonempty_lines(barcodes_path)
    if barcode_count != n_cols:
        raise ValueError(f"Barcode count mismatch: barcodes={barcode_count} matrix_cols={n_cols}")

    barcodes: list[str] = []
    with open_text(barcodes_path, "r") as handle:
        for raw in handle:
            line = raw.strip()
            if line:
                barcodes.append(line.split("\t")[0])

    entries = read_matrix_entries(matrix_path)
    protein_entries = filter_matrix_entries(entries, protein_map)
    hash_entries = filter_matrix_entries(entries, hash_map)

    write_matrix_gz(protein_dir / "matrix.mtx.gz", len(protein_map), n_cols, protein_entries)
    write_matrix_gz(hash_dir / "matrix.mtx.gz", len(hash_map), n_cols, hash_entries)
    copy_lines_gz(barcodes_path, protein_dir / "barcodes.tsv.gz")
    copy_lines_gz(barcodes_path, hash_dir / "barcodes.tsv.gz")

    hash_table = build_hash_count_table(entries, hash_map, hash_ids, n_cols)
    assignments = [
        classify_barcode(row_counts, hash_ids, min_total, min_top, min_ratio)
        for row_counts in zip(*hash_table)
    ]

    singlet_barcodes = [barcode for barcode, row in zip(barcodes, assignments) if row["hash_classification"] == "singlet"]
    doublet_barcodes = [barcode for barcode, row in zip(barcodes, assignments) if row["hash_classification"] == "doublet"]
    negative_barcodes = [barcode for barcode, row in zip(barcodes, assignments) if row["hash_classification"] == "negative"]

    write_assignments(out_dir / "demux_assignments.tsv", barcodes, assignments)
    write_barcode_list(out_dir / "singlet_barcodes.tsv", singlet_barcodes)
    write_barcode_list(out_dir / "doublet_barcodes.tsv", doublet_barcodes)
    write_barcode_list(out_dir / "negative_barcodes.tsv", negative_barcodes)

    summary = {
        "input_mex_dir": str(input_mex_dir),
        "out_dir": str(out_dir),
        "library_feature_type": library_feature_type,
        "hash_feature_prefix": hash_prefix,
        "hash_feature_regex": hash_regex.pattern if hash_regex is not None else "",
        "min_total": min_total,
        "min_top": min_top,
        "min_ratio": min_ratio,
        "n_barcodes": len(barcodes),
        "n_protein_features": len(protein_ids),
        "n_hash_features": len(hash_ids),
        "hash_features": hash_ids,
        "protein_features": protein_ids,
        "n_singlet": len(singlet_barcodes),
        "n_doublet": len(doublet_barcodes),
        "n_negative": len(negative_barcodes),
        "protein_nnz": len(protein_entries),
        "hash_nnz": len(hash_entries),
        "note": (
            "Suite post-MEX hash demultiplexing from library feature counts; "
            "not an exact Seurat MULTIseqDemux reproduction."
        ),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-mex-dir", required=True, help="Combined 10x/CR-style MEX directory")
    parser.add_argument(
        "--library-feature-type",
        default="Antibody Capture",
        help="Feature type containing both protein/ADT and hash rows (default: Antibody Capture)",
    )
    parser.add_argument(
        "--hash-feature-prefix",
        default="hashtag",
        help="Prefix used to identify hash rows by id or name (default: hashtag)",
    )
    parser.add_argument(
        "--hash-feature-regex",
        default="",
        help="Optional regex overriding --hash-feature-prefix for hash row selection",
    )
    parser.add_argument("--out-dir", required=True, help="Output directory")
    parser.add_argument("--min-total", type=float, default=3.0, help="Minimum total hash UMIs per barcode")
    parser.add_argument("--min-top", type=float, default=3.0, help="Minimum top hash count per barcode")
    parser.add_argument("--min-ratio", type=float, default=2.0, help="Minimum top/second ratio for singlets")
    parser.add_argument("--force", action="store_true", help="Overwrite existing output directory contents")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    input_mex_dir = Path(args.input_mex_dir)
    out_dir = Path(args.out_dir)

    if out_dir.exists() and any(out_dir.iterdir()) and not args.force:
        raise SystemExit(f"Output directory already exists and is non-empty: {out_dir} (use --force)")

    hash_regex = re.compile(args.hash_feature_regex) if args.hash_feature_regex else None
    summary = demux_hash_multiplets(
        input_mex_dir,
        out_dir,
        args.library_feature_type,
        args.hash_feature_prefix,
        hash_regex,
        args.min_total,
        args.min_top,
        args.min_ratio,
    )

    print(f"input_mex_dir={summary['input_mex_dir']}")
    print(f"out_dir={summary['out_dir']}")
    print(f"n_protein_features={summary['n_protein_features']}")
    print(f"n_hash_features={summary['n_hash_features']}")
    print(f"n_singlet={summary['n_singlet']}")
    print(f"n_doublet={summary['n_doublet']}")
    print(f"n_negative={summary['n_negative']}")
    for feature in summary["hash_features"]:
        print(f"hash_feature={feature}")


if __name__ == "__main__":
    main()
