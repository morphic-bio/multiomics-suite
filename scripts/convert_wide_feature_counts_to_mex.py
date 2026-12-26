#!/usr/bin/env python3
from __future__ import annotations

import argparse
import gzip
import re
from pathlib import Path


DNA_RE = re.compile(r"^[ACGTN]+$", re.IGNORECASE)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Convert a wide feature-count CSV into a 10x-style MEX directory. "
            "Rows are features, columns are cell barcodes, and the first column "
            "contains feature labels."
        )
    )
    parser.add_argument("--input-csv", required=True, help="Input .csv or .csv.gz")
    parser.add_argument("--out-dir", required=True, help="Output MEX directory")
    parser.add_argument("--feature-type", required=True, help="Feature type written to features.tsv")
    parser.add_argument(
        "--drop-feature",
        action="append",
        default=[],
        help="Feature row label to exclude; may be repeated",
    )
    parser.add_argument(
        "--write-feature-ref",
        help="Optional CSV feature reference with id,name,sequence,feature_type columns",
    )
    return parser.parse_args()


def import_deps():
    try:
        import pandas as pd
        import scipy.sparse as sp
        from scipy.io import mmwrite
    except ImportError as exc:
        raise SystemExit(
            "Missing Python dependency. Install pandas and scipy in the execution environment. "
            f"Original error: {exc}"
        ) from exc
    return pd, sp, mmwrite


def split_label(label: str) -> tuple[str, str]:
    if "-" not in label:
        return label, ""
    name, suffix = label.rsplit("-", 1)
    if suffix and DNA_RE.match(suffix):
        return name, suffix.upper()
    return label, ""


def write_gzip_lines(path: Path, lines) -> None:
    with gzip.open(path, "wt") as handle:
        for line in lines:
            handle.write(line)


def main() -> None:
    args = parse_args()
    pd, sp, mmwrite = import_deps()

    frame = pd.read_csv(args.input_csv, index_col=0)
    frame.index = frame.index.astype(str)
    frame.columns = frame.columns.astype(str)
    if args.drop_feature:
        frame = frame.loc[~frame.index.isin(set(args.drop_feature))]
    if frame.empty:
        raise ValueError("No features remain after filtering")

    out = Path(args.out_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)

    matrix = sp.coo_matrix(frame.to_numpy(dtype="int64", copy=False))
    with gzip.open(out / "matrix.mtx.gz", "wb") as handle:
        mmwrite(handle, matrix)

    feature_rows: list[tuple[str, str, str, str]] = []
    for label in frame.index:
        name, sequence = split_label(label)
        feature_rows.append((label, name, sequence, args.feature_type))
    write_gzip_lines(
        out / "features.tsv.gz",
        (f"{feature_id}\t{name}\t{feature_type}\n" for feature_id, name, _, feature_type in feature_rows),
    )
    write_gzip_lines(out / "barcodes.tsv.gz", (f"{barcode}\n" for barcode in frame.columns))

    if args.write_feature_ref:
        feature_ref = Path(args.write_feature_ref).resolve()
        feature_ref.parent.mkdir(parents=True, exist_ok=True)
        with open(feature_ref, "w", encoding="utf-8") as handle:
            handle.write("id,name,sequence,feature_type\n")
            for feature_id, name, sequence, feature_type in feature_rows:
                handle.write(f"{feature_id},{name},{sequence},{feature_type}\n")

    print(f"Wrote {out}")
    print(f"features={frame.shape[0]}")
    print(f"barcodes={frame.shape[1]}")
    print(f"nonzero={matrix.nnz}")


if __name__ == "__main__":
    main()
