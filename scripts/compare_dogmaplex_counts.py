#!/usr/bin/env python3
"""Count comparators for DOGMA-plex ARC H5, protein AnnData and kite CellTag.

Kite requires an explicitly verified row-name file. This script never assumes
the GEO reference order establishes the missing kite row identities.
"""
from __future__ import annotations
import argparse
import gzip
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from compare_hiv_dogma_arc_counts import (
    Mex,
    compare_matrices,
    read_mex,
    normalize_barcode,
    corr_pair,
)
from compare_dogmaplex_assignments import author_key


def checked(mex):
    if mex.matrix.shape != (len(mex.features), len(mex.barcodes)):
        raise ValueError("Matrix dimensions differ from axes")
    if len(set(mex.feature_ids)) != len(mex.features) or len(set(mex.barcodes)) != len(
        mex.barcodes
    ):
        raise ValueError("Duplicate matrix axes")
    if not np.isfinite(mex.matrix.data).all() or (mex.matrix.data < 0).any():
        raise ValueError("Invalid matrix counts")
    return mex


def read_arc_h5(path, feature_type):
    import h5py

    with h5py.File(path) as h:
        g = h["matrix"]
        decode = lambda a: [v.decode() if isinstance(v, bytes) else str(v) for v in a]
        features = list(
            zip(
                decode(g["features/id"][:]),
                decode(g["features/name"][:]),
                decode(g["features/feature_type"][:]),
            )
        )
        matrix = sparse.csc_matrix(
            (g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g["shape"][:])
        )
        barcodes = [normalize_barcode(v) for v in decode(g["barcodes"][:])]
    mask = np.array([r[2] == feature_type for r in features])
    if not mask.any():
        raise ValueError(f"No {feature_type} rows in {path}")
    return checked(
        Mex(
            path,
            matrix[mask].tocsr(),
            [r for r, keep in zip(features, mask) if keep],
            barcodes,
        )
    )


def read_kite(matrix_path, barcodes_path, verified_features):
    def lines(path):
        with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as handle:
            return [line.strip().split("\t")[0] for line in handle if line.strip()]

    ids = lines(verified_features)
    return checked(
        Mex(
            matrix_path,
            mmread(matrix_path).tocsr(),
            [[f, f, "CellTag"] for f in ids],
            [normalize_barcode(b) for b in lines(barcodes_path)],
        )
    )


def read_protein(path, lane, key, feature_names=None):
    import anndata as ad

    a = ad.read_h5ad(path, backed="r")
    try:
        if key not in a.obsm:
            raise ValueError(f"Missing protein obsm[{key!r}]")
        keys = [author_key(b) for b in a.obs_names]
        keep = np.array([k[0] == lane for k in keys])
        protein = a.obsm[key]
        if isinstance(protein, pd.DataFrame):
            ids = protein.columns.astype(str).tolist()
            values = protein.iloc[np.flatnonzero(keep)].to_numpy()
        else:
            if feature_names is None:
                raise ValueError(
                    "Unnamed protein obsm requires verified --protein-features"
                )
            ids = [
                line.strip().split("\t")[0]
                for line in feature_names.read_text().splitlines()
                if line.strip()
            ]
            values = protein[keep]
        return checked(
            Mex(
                path,
                sparse.csr_matrix(values).T.tocsr(),
                [[f, f, "Antibody Capture"] for f in ids],
                [k[1] for k, yes in zip(keys, keep) if yes],
            )
        )
    finally:
        a.file.close()


def fragment_totals(path, translation=None, count_support=False):
    from collections import Counter

    totals = Counter()
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.split()
            if (
                len(fields) < 5
                or int(fields[1]) < 0
                or int(fields[2]) <= int(fields[1])
                or int(fields[4]) < 1
            ):
                raise ValueError("Malformed fragment record")
            bc = normalize_barcode(fields[3])
            if translation is not None:
                if bc not in translation:
                    raise ValueError(f"Missing barcode translation: {bc}")
                bc = translation[bc]
            totals[bc] += int(fields[4]) if count_support else 1
    return totals


def compare_fragments(suite, reference, translation=None):
    """Report unique fragment rows and read support separately, on shared cells."""
    report = {}
    for mode in ("unique_fragments", "read_support"):
        a = fragment_totals(suite, translation, mode == "read_support")
        b = fragment_totals(reference, None, mode == "read_support")
        shared = sorted(a.keys() & b.keys())
        if not shared:
            raise ValueError("Fragment comparison has no shared barcodes")
        report[mode] = {
            "suite_barcodes": len(a),
            "reference_barcodes": len(b),
            "shared_barcodes": len(shared),
            "suite_total": sum(a.values()),
            "reference_total": sum(b.values()),
            "per_cell": corr_pair(
                np.array([a[k] for k in shared]), np.array([b[k] for k in shared])
            ),
        }
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite-mex", type=Path, required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--arc-h5", type=Path)
    source.add_argument("--kite-matrix", type=Path)
    source.add_argument("--authors-h5ad", type=Path)
    parser.add_argument("--feature-type", default="Gene Expression")
    parser.add_argument("--kite-barcodes", type=Path)
    parser.add_argument("--verified-kite-features", type=Path)
    parser.add_argument(
        "--kite-row-order-evidence",
        type=Path,
        help="Required note/checksums documenting independent row-order verification",
    )
    parser.add_argument("--protein-key", default="adt")
    parser.add_argument("--protein-features", type=Path)
    parser.add_argument("--lane", type=int)
    parser.add_argument("--suite-fragments", type=Path)
    parser.add_argument("--reference-fragments", type=Path)
    parser.add_argument(
        "--suite-atac2gex",
        type=Path,
        help="Optional two-column suite fragment barcode translation",
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    ours = checked(read_mex(args.suite_mex, feature_type=args.feature_type))
    if args.arc_h5:
        reference = read_arc_h5(args.arc_h5, args.feature_type)
    elif args.kite_matrix:
        if (
            not args.kite_barcodes
            or not args.verified_kite_features
            or not args.kite_row_order_evidence
            or not args.kite_row_order_evidence.read_text().strip()
        ):
            parser.error(
                "Kite comparison requires barcodes, verified row names and nonempty row-order evidence"
            )
        reference = read_kite(
            args.kite_matrix, args.kite_barcodes, args.verified_kite_features
        )
    else:
        if args.lane is None or not 1 <= args.lane <= 28:
            parser.error("Protein comparison requires --lane 1..28")
        reference = read_protein(
            args.authors_h5ad, args.lane, args.protein_key, args.protein_features
        )
    report = compare_matrices(ours, reference)
    if bool(args.suite_fragments) != bool(args.reference_fragments):
        parser.error("Supply both --suite-fragments and --reference-fragments")
    if args.suite_fragments:
        translation = None
        if args.suite_atac2gex:
            translation = {}
            for line in args.suite_atac2gex.read_text().splitlines():
                if not line.strip():
                    continue
                source, target = line.split()
                source, target = normalize_barcode(source), normalize_barcode(target)
                if source in translation:
                    raise ValueError(f"Duplicate ATAC translation: {source}")
                translation[source] = target
        report["fragments"] = compare_fragments(
            args.suite_fragments, args.reference_fragments, translation
        )
    if report["shared_features"] == 0 or report["shared_barcodes"] == 0:
        raise ValueError("No shared features/cells; comparison would be meaningless")
    if args.authors_h5ad:
        shared_cells = sorted(set(ours.barcodes) & set(reference.barcodes))
        ours_index = {b: i for i, b in enumerate(ours.barcodes)}
        reference_index = {b: i for i, b in enumerate(reference.barcodes)}
        ai = [ours_index[b] for b in shared_cells]
        bi = [reference_index[b] for b in shared_cells]
        reference_rows = {f: i for i, f in enumerate(reference.feature_ids)}
        report["per_marker"] = {
            f: corr_pair(
                ours.matrix[i, ai].toarray().ravel(),
                reference.matrix[reference_rows[f], bi].toarray().ravel(),
            )
            for i, f in enumerate(ours.feature_ids)
            if f in reference_rows
        }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
