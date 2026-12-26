#!/usr/bin/env python3
"""Prepare HIV DOGMA GSE239916 per-sample MEX inputs for relaxed four-factor smoke tests."""
from __future__ import annotations

import argparse
import csv
import gzip
from pathlib import Path

import scipy.sparse as sp
from scipy.io import mmread, mmwrite


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Split GEO filtered_feature_bc_matrix supplements into RNA, ATAC peak, "
            "protein/ADT, and viral-state MEX directories for HIV DOGMA smoke tests."
        )
    )
    parser.add_argument("--rna-mtx", required=True, help="scRNA matrix.mtx.gz (GEX + ADT)")
    parser.add_argument("--rna-barcodes", required=True, help="scRNA barcodes.tsv.gz")
    parser.add_argument("--rna-features", required=True, help="scRNA features.tsv.gz")
    parser.add_argument("--atac-mtx", required=True, help="scATAC matrix.mtx.gz (GEX + Peaks)")
    parser.add_argument("--atac-barcodes", required=True, help="scATAC barcodes.tsv.gz")
    parser.add_argument("--atac-features", required=True, help="scATAC features.tsv.gz")
    parser.add_argument(
        "--protein-mtx",
        help="Optional separate ADT matrix.mtx.gz; defaults to --rna-mtx",
    )
    parser.add_argument(
        "--protein-barcodes",
        help="Optional separate ADT barcodes.tsv.gz; defaults to --rna-barcodes",
    )
    parser.add_argument(
        "--protein-features",
        help="Optional separate ADT features.tsv.gz; defaults to --rna-features",
    )
    parser.add_argument(
        "--adt-bc-sequences",
        required=True,
        help="GSE239903_ADT_HTO_bc_sequences.txt.gz feature reference",
    )
    parser.add_argument(
        "--hiv-dna-barcodes",
        required=True,
        help="bc_ATAC_HIV.txt from Wei-et-al-2023 GitHub (HIV DNA+ cells)",
    )
    parser.add_argument(
        "--hiv-rna-barcodes",
        required=True,
        help="bc_RNA_HIV.txt from Wei-et-al-2023 GitHub (HIV RNA+ cells)",
    )
    parser.add_argument(
        "--participant",
        required=True,
        help="Participant prefix in GitHub HIV barcode lists, e.g. YW8",
    )
    parser.add_argument(
        "--per-barcode-metrics",
        help="Optional ARC per_barcode_metrics.csv.gz used to derive finalized cells",
    )
    parser.add_argument(
        "--metrics-barcode-column",
        default="gex_barcode",
        help="Barcode column in per-barcode metrics (default: gex_barcode)",
    )
    parser.add_argument("--output-dir", required=True, help="Root output directory")
    parser.add_argument("--prefix", required=True, help="Output sample prefix, e.g. YW8_viremic")
    return parser.parse_args()


def write_mex(
    out_dir: Path,
    matrix: sp.csr_matrix | sp.csc_matrix,
    feature_rows: list[list[str]],
    barcodes: list[str],
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    with gzip.open(out_dir / "barcodes.tsv.gz", "wt", encoding="utf-8") as handle:
        for barcode in barcodes:
            handle.write(f"{barcode}\n")
    with gzip.open(out_dir / "features.tsv.gz", "wt", encoding="utf-8") as handle:
        for row in feature_rows:
            handle.write("\t".join(row) + "\n")
    with gzip.open(out_dir / "matrix.mtx.gz", "wb") as handle:
        mmwrite(handle, matrix, field="integer")


def read_lines_gz(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return [line.strip() for line in handle if line.strip()]


def load_features(path: Path) -> tuple[list[list[str]], list[str]]:
    rows: list[list[str]] = []
    types: list[str] = []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            parts = line.split("\t")
            rows.append(parts)
            types.append(parts[2] if len(parts) > 2 else "")
    return rows, types


def load_mex_bundle(
    mtx_path: Path,
    barcodes_path: Path,
    features_path: Path,
) -> tuple[sp.csr_matrix, list[list[str]], list[str], list[str]]:
    barcodes = read_lines_gz(barcodes_path)
    feature_rows, feature_types = load_features(features_path)
    matrix = mmread(mtx_path).tocsr()
    expected = (len(feature_rows), len(barcodes))
    if matrix.shape != expected:
        if matrix.shape == (len(barcodes), len(feature_rows)):
            matrix = matrix.T.tocsr()
        else:
            raise ValueError(
                f"{mtx_path} shape {matrix.shape} does not match "
                f"{len(feature_rows)} features and {len(barcodes)} barcodes"
            )
    return matrix, feature_rows, feature_types, barcodes


def subset_matrix(
    matrix: sp.csr_matrix,
    feature_rows: list[list[str]],
    feature_types: list[str],
    wanted_type: str,
) -> tuple[sp.csr_matrix, list[list[str]]]:
    indexes = [index for index, feature_type in enumerate(feature_types) if feature_type == wanted_type]
    if not indexes:
        raise ValueError(f"No features with type {wanted_type!r}")
    rows = [feature_rows[index] for index in indexes]
    return matrix[indexes, :], rows


def read_adt_reference(path: Path) -> dict[str, dict[str, str]]:
    opener = gzip.open if path.suffix == ".gz" else open
    refs: dict[str, dict[str, str]] = {}
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            protein_id = row.get("Protein ID", "").strip()
            if not protein_id:
                continue
            refs[protein_id] = {
                "sequence": row.get("barcode sequence", "").strip(),
                "feature_type": row.get("feature_type", "ADT").strip(),
            }
    return refs


def write_protein_feature_ref(path: Path, proteins: list[str], refs: dict[str, dict[str, str]]) -> None:
    lines = ["id,name,sequence,feature_type,target_gene"]
    for protein in proteins:
        meta = refs.get(protein, {})
        sequence = meta.get("sequence", "")
        feature_type = "Antibody Capture" if meta.get("feature_type", "ADT") == "ADT" else meta.get("feature_type", "Antibody Capture")
        target = protein.split("-")[0].split("_")[0]
        lines.append(f"{protein},{protein},{sequence},{feature_type},{target}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_hiv_barcode_table(path: Path, participant: str) -> dict[str, int]:
    counts: dict[str, int] = {}
    with open(path, encoding="utf-8") as handle:
        header = handle.readline()
        if not header:
            return counts
        for raw in handle:
            parts = raw.strip().split("\t")
            if len(parts) < 3:
                continue
            cell = parts[0]
            if not cell.startswith(f"{participant}_"):
                continue
            barcode = cell.split("_", 1)[1]
            counts[barcode] = int(parts[2])
    return counts


def build_state_mex(
    barcodes: list[str],
    dna_counts: dict[str, int],
    rna_counts: dict[str, int],
) -> tuple[sp.csr_matrix, list[list[str]]]:
    rows = len(barcodes)
    cols = 2
    data: list[int] = []
    row_idx: list[int] = []
    col_idx: list[int] = []
    feature_rows = [
        ["HIV_DNA", "HIV_DNA", "Custom"],
        ["HIV_RNA", "HIV_RNA", "Custom"],
    ]
    for row, barcode in enumerate(barcodes):
        dna = dna_counts.get(barcode, 0)
        rna = rna_counts.get(barcode, 0)
        if dna > 0:
            data.append(dna)
            row_idx.append(0)
            col_idx.append(row)
        if rna > 0:
            data.append(rna)
            row_idx.append(1)
            col_idx.append(row)
    matrix = sp.coo_matrix((data, (row_idx, col_idx)), shape=(cols, rows)).tocsr()
    return matrix, feature_rows


def write_state_feature_ref(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "id,name,sequence,feature_type,target_gene\n"
        "HIV_DNA,HIV_DNA,,Custom,HIV_DNA\n"
        "HIV_RNA,HIV_RNA,,Custom,HIV_RNA\n",
        encoding="utf-8",
    )


def finalized_cells(
    rna_barcodes: list[str],
    atac_barcodes: list[str],
    metrics_path: Path | None,
    metrics_barcode_column: str,
) -> list[str]:
    overlap = sorted(set(rna_barcodes) & set(atac_barcodes))
    if not metrics_path:
        return overlap
    import pandas as pd

    metrics = pd.read_csv(metrics_path)
    if metrics_barcode_column not in metrics.columns:
        raise ValueError(f"Missing {metrics_barcode_column!r} in {metrics_path}")
    if "is_cell" in metrics.columns:
        metrics = metrics[metrics["is_cell"].astype(int) == 1]
    allowed = set(metrics[metrics_barcode_column].astype(str))
    return [barcode for barcode in overlap if barcode in allowed]


def main() -> None:
    args = parse_args()
    output_dir = Path(args.output_dir).resolve()
    prefix = args.prefix

    rna_matrix, rna_rows, rna_types, rna_barcodes = load_mex_bundle(
        Path(args.rna_mtx).resolve(),
        Path(args.rna_barcodes).resolve(),
        Path(args.rna_features).resolve(),
    )
    atac_matrix, atac_rows, atac_types, atac_barcodes = load_mex_bundle(
        Path(args.atac_mtx).resolve(),
        Path(args.atac_barcodes).resolve(),
        Path(args.atac_features).resolve(),
    )

    protein_mtx = Path(args.protein_mtx or args.rna_mtx).resolve()
    protein_barcodes = Path(args.protein_barcodes or args.rna_barcodes).resolve()
    protein_features = Path(args.protein_features or args.rna_features).resolve()
    protein_matrix, protein_rows, protein_types, protein_barcodes_list = load_mex_bundle(
        protein_mtx,
        protein_barcodes,
        protein_features,
    )

    rna_sub, rna_feature_rows = subset_matrix(rna_matrix, rna_rows, rna_types, "Gene Expression")
    atac_sub, atac_feature_rows = subset_matrix(atac_matrix, atac_rows, atac_types, "Peaks")
    protein_sub, protein_feature_rows = subset_matrix(
        protein_matrix,
        protein_rows,
        protein_types,
        "Antibody Capture",
    )

    metrics_path = Path(args.per_barcode_metrics).resolve() if args.per_barcode_metrics else None
    cells = finalized_cells(
        rna_barcodes,
        atac_barcodes,
        metrics_path,
        args.metrics_barcode_column,
    )

    dna_counts = parse_hiv_barcode_table(Path(args.hiv_dna_barcodes).resolve(), args.participant)
    rna_counts = parse_hiv_barcode_table(Path(args.hiv_rna_barcodes).resolve(), args.participant)
    state_matrix, state_feature_rows = build_state_mex(cells, dna_counts, rna_counts)

    rna_mex = output_dir / "mex" / f"{prefix}_rna"
    atac_mex = output_dir / "mex" / f"{prefix}_atac"
    protein_mex = output_dir / "mex" / f"{prefix}_protein"
    state_mex = output_dir / "mex" / f"{prefix}_state"
    protein_ref = output_dir / "refs" / f"{prefix}_protein_feature_ref.csv"
    state_ref = output_dir / "refs" / f"{prefix}_state_feature_ref.csv"
    cells_path = output_dir / "smoke" / "cells.tsv"

    write_mex(rna_mex, rna_sub, rna_feature_rows, rna_barcodes)
    write_mex(atac_mex, atac_sub, atac_feature_rows, atac_barcodes)
    write_mex(protein_mex, protein_sub, protein_feature_rows, protein_barcodes_list)
    write_mex(state_mex, state_matrix, state_feature_rows, cells)

    adt_refs = read_adt_reference(Path(args.adt_bc_sequences).resolve())
    proteins = [row[0] for row in protein_feature_rows]
    write_protein_feature_ref(protein_ref, proteins, adt_refs)
    write_state_feature_ref(state_ref)

    cells_path.parent.mkdir(parents=True, exist_ok=True)
    cells_path.write_text("\n".join(cells) + "\n", encoding="utf-8")

    dna_in_cells = sum(1 for barcode in cells if dna_counts.get(barcode, 0) > 0)
    rna_in_cells = sum(1 for barcode in cells if rna_counts.get(barcode, 0) > 0)

    print(f"cells={len(cells)}")
    print(
        "rna_features={} atac_features={} protein_features={} state_features={}".format(
            rna_sub.shape[0],
            atac_sub.shape[0],
            protein_sub.shape[0],
            state_matrix.shape[0],
        )
    )
    print(f"hiv_dna_positive_in_cells={dna_in_cells}")
    print(f"hiv_rna_positive_in_cells={rna_in_cells}")
    print(f"wrote {rna_mex}")
    print(f"wrote {atac_mex}")
    print(f"wrote {protein_mex}")
    print(f"wrote {state_mex}")
    print(f"wrote {protein_ref}")
    print(f"wrote {state_ref}")
    print(f"wrote {cells_path}")


if __name__ == "__main__":
    main()
