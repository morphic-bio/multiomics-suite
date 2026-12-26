#!/usr/bin/env python3
"""Prepare DOGMA GSE166188 LLL-control trimodal MEX inputs for MuData smoke tests."""
from __future__ import annotations

import argparse
import gzip
from pathlib import Path

import h5py
import scipy.sparse as sp
from scipy.io import mmread, mmwrite


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Extract RNA and ATAC peak 10x-style MEX directories from a DOGMA "
            "feature_bc_matrix.h5, normalize GEO ADT MEX supplements, and write "
            "a protein feature reference plus finalized cell barcode list."
        )
    )
    parser.add_argument(
        "--h5",
        required=True,
        help="10x-style feature_bc_matrix.h5 with Gene Expression and Peaks features",
    )
    parser.add_argument("--adt-mtx", required=True, help="GEO ADT matrix.mtx.gz")
    parser.add_argument("--adt-barcodes", required=True, help="GEO ADT barcodes.txt.gz")
    parser.add_argument("--adt-proteins", required=True, help="GEO ADT proteins.txt.gz")
    parser.add_argument(
        "--antibody-fa",
        required=True,
        help="Antibody tag FASTA such as PBMC_FeaturesMismatch.fa from asap_reproducibility",
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        help="Root output directory; writes mex/, refs/, and smoke/ subdirectories",
    )
    parser.add_argument(
        "--prefix",
        default="LLL_CTRL",
        help="Output sample prefix (default: LLL_CTRL)",
    )
    parser.add_argument(
        "--adt-barcode-suffix",
        default="-1",
        help="Suffix appended to GEO ADT barcodes before joining to GEX (default: -1)",
    )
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


def read_fasta(path: Path) -> dict[str, str]:
    entries: dict[str, str] = {}
    name: str | None = None
    with open(path, encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:]
                entries[name] = ""
            elif name is not None:
                entries[name] += line
    return entries


def lookup_antibody_sequence(protein_name: str, fasta: dict[str, str]) -> str:
    if protein_name in fasta:
        return fasta[protein_name]
    stem = protein_name.split("-")[0].split("(")[0]
    if stem in fasta:
        return fasta[stem]
    for key, sequence in fasta.items():
        if key == protein_name or key.startswith(f"{stem}-"):
            return sequence
    return ""


def extract_h5_modalities(
    h5_path: Path,
) -> tuple[list[str], sp.csc_matrix, list[list[str]], sp.csc_matrix, list[list[str]]]:
    with h5py.File(h5_path, "r") as handle:
        barcodes = [value.decode() for value in handle["matrix/barcodes"][:]]
        data = handle["matrix/data"][:]
        indices = handle["matrix/indices"][:]
        indptr = handle["matrix/indptr"][:]
        shape = tuple(int(value) for value in handle["matrix/shape"][:])
        matrix = sp.csc_matrix((data, indices, indptr), shape=shape)
        ids = [value.decode() for value in handle["matrix/features/id"][:]]
        names = [value.decode() for value in handle["matrix/features/name"][:]]
        types = [value.decode() for value in handle["matrix/features/feature_type"][:]]
        intervals = [value.decode() for value in handle["matrix/features/interval"][:]]

    rna_idx = [index for index, feature_type in enumerate(types) if feature_type == "Gene Expression"]
    atac_idx = [index for index, feature_type in enumerate(types) if feature_type == "Peaks"]
    if not rna_idx or not atac_idx:
        raise ValueError(f"{h5_path} must contain Gene Expression and Peaks feature types")

    def subset_features(indexes: list[int]) -> tuple[sp.csc_matrix, list[list[str]]]:
        rows: list[list[str]] = []
        for index in indexes:
            interval = intervals[index]
            if types[index] == "Peaks" and ":" in interval and "-" in interval:
                chrom, rest = interval.split(":", 1)
                start, end = rest.split("-", 1)
                rows.append([ids[index], names[index], types[index], chrom, start, end])
            else:
                rows.append([ids[index], names[index], types[index]])
        return matrix[indexes, :], rows

    rna_matrix, rna_rows = subset_features(rna_idx)
    atac_matrix, atac_rows = subset_features(atac_idx)
    return barcodes, rna_matrix, rna_rows, atac_matrix, atac_rows


def load_adt_mex(
    mtx_path: Path,
    barcodes_path: Path,
    proteins_path: Path,
    barcode_suffix: str,
) -> tuple[sp.csr_matrix, list[list[str]], list[str]]:
    with gzip.open(proteins_path, "rt", encoding="utf-8") as handle:
        proteins = [line.strip() for line in handle if line.strip()]
    with gzip.open(barcodes_path, "rt", encoding="utf-8") as handle:
        barcodes = [line.strip() + barcode_suffix for line in handle if line.strip()]

    matrix = mmread(mtx_path).tocsr()
    if matrix.shape == (len(proteins), len(barcodes)):
        pass
    elif matrix.shape == (len(barcodes), len(proteins)):
        matrix = matrix.T.tocsr()
    else:
        raise ValueError(
            f"ADT matrix shape {matrix.shape} does not match "
            f"{len(proteins)} proteins and {len(barcodes)} barcodes"
        )

    feature_rows = [[protein, protein, "Antibody Capture"] for protein in proteins]
    return matrix, feature_rows, barcodes


def write_protein_feature_ref(path: Path, proteins: list[str], fasta: dict[str, str]) -> None:
    lines = ["id,name,sequence,feature_type,target_gene"]
    for protein in proteins:
        target = protein.split("-")[0].split("(")[0]
        sequence = lookup_antibody_sequence(protein, fasta)
        lines.append(f"{protein},{protein},{sequence},Antibody Capture,{target}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    args = parse_args()
    output_dir = Path(args.output_dir).resolve()
    prefix = args.prefix

    barcodes, rna_matrix, rna_rows, atac_matrix, atac_rows = extract_h5_modalities(
        Path(args.h5).resolve()
    )

    rna_mex = output_dir / "mex" / f"{prefix}_rna"
    atac_mex = output_dir / "mex" / f"{prefix}_atac"
    protein_mex = output_dir / "mex" / f"{prefix}_protein"
    feature_ref = output_dir / "refs" / f"{prefix}_protein_feature_ref.csv"
    cells = output_dir / "smoke" / "cells.tsv"

    write_mex(rna_mex, rna_matrix, rna_rows, barcodes)
    write_mex(atac_mex, atac_matrix, atac_rows, barcodes)

    adt_matrix, adt_rows, _adt_barcodes = load_adt_mex(
        Path(args.adt_mtx).resolve(),
        Path(args.adt_barcodes).resolve(),
        Path(args.adt_proteins).resolve(),
        args.adt_barcode_suffix,
    )
    write_mex(protein_mex, adt_matrix, adt_rows, _adt_barcodes)

    proteins = [row[0] for row in adt_rows]
    write_protein_feature_ref(feature_ref, proteins, read_fasta(Path(args.antibody_fa).resolve()))

    cells.parent.mkdir(parents=True, exist_ok=True)
    cells.write_text("\n".join(barcodes) + "\n", encoding="utf-8")

    print(f"cells={len(barcodes)}")
    print(
        "rna_features={} atac_features={} protein_features={}".format(
            rna_matrix.shape[0],
            atac_matrix.shape[0],
            adt_matrix.shape[0],
        )
    )
    print(f"wrote {rna_mex}")
    print(f"wrote {atac_mex}")
    print(f"wrote {protein_mex}")
    print(f"wrote {feature_ref}")
    print(f"wrote {cells}")


if __name__ == "__main__":
    main()
