#!/usr/bin/env python3
"""Extract one feature_type from a 10x/Cell Ranger-style MEX directory."""
from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path
from typing import TextIO

sys.path.insert(0, str(Path(__file__).resolve().parent))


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


def build_feature_row_map(
    features_path: Path,
    feature_type: str,
    out_features_path: Path,
) -> dict[int, int]:
    row_map: dict[int, int] = {}
    selected = 0
    with open_text(features_path, "r") as src, gzip.open(out_features_path, "wt", encoding="utf-8") as dst:
        for old_index, raw in enumerate(src, start=1):
            line = raw.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 3 or parts[2] != feature_type:
                continue
            selected += 1
            row_map[old_index] = selected
            dst.write(line + "\n")
    if not row_map:
        raise ValueError(f"No features matched feature_type={feature_type!r} in {features_path}")
    return row_map


def parse_matrix_header(matrix_path: Path) -> tuple[int, int, int]:
    with open_text(matrix_path, "r") as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith("%"):
                continue
            row_s, col_s, nnz_s = line.split()[:3]
            return int(row_s), int(col_s), int(nnz_s)
    raise ValueError(f"Malformed Matrix Market file: {matrix_path}")


def count_selected_nnz(matrix_path: Path, row_map: dict[int, int]) -> int:
    dims_seen = False
    nnz = 0
    with open_text(matrix_path, "r") as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith("%"):
                continue
            if not dims_seen:
                dims_seen = True
                continue
            fields = line.split()
            if int(fields[0]) in row_map and float(fields[2]) != 0:
                nnz += 1
    if not dims_seen:
        raise ValueError(f"Malformed Matrix Market file: {matrix_path}")
    return nnz


def write_filtered_matrix(
    matrix_path: Path,
    row_map: dict[int, int],
    n_rows: int,
    n_cols: int,
    nnz: int,
    out_matrix_path: Path,
) -> None:
    dims_seen = False
    with gzip.open(out_matrix_path, "wt", encoding="utf-8") as dst, open_text(matrix_path, "r") as src:
        dst.write("%%MatrixMarket matrix coordinate integer general\n")
        dst.write("%\n")
        dst.write(f"{n_rows} {n_cols} {nnz}\n")
        for raw in src:
            line = raw.strip()
            if not line or line.startswith("%"):
                continue
            if not dims_seen:
                dims_seen = True
                continue
            row_s, col_s, value_s = line.split()[:3]
            new_row = row_map.get(int(row_s))
            if new_row is None or float(value_s) == 0:
                continue
            dst.write(f"{new_row} {col_s} {value_s}\n")


def extract_feature_type(input_mex_dir: Path, feature_type: str, out_dir: Path) -> dict[str, int]:
    input_mex_dir = input_mex_dir.resolve()
    out_dir = out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    features_path = resolve_required(input_mex_dir, "features.tsv")
    barcodes_path = resolve_required(input_mex_dir, "barcodes.tsv")
    matrix_path = resolve_required(input_mex_dir, "matrix.mtx")

    out_features = out_dir / "features.tsv.gz"
    out_barcodes = out_dir / "barcodes.tsv.gz"
    out_matrix = out_dir / "matrix.mtx.gz"

    row_map = build_feature_row_map(features_path, feature_type, out_features)
    _, n_cols, _ = parse_matrix_header(matrix_path)
    nnz = count_selected_nnz(matrix_path, row_map)
    write_filtered_matrix(matrix_path, row_map, len(row_map), n_cols, nnz, out_matrix)
    copy_lines_gz(barcodes_path, out_barcodes)

    barcode_count = count_nonempty_lines(barcodes_path)
    if barcode_count != n_cols:
        raise ValueError(f"Barcode count mismatch: barcodes={barcode_count} matrix_cols={n_cols}")

    return {
        "selected_features": len(row_map),
        "barcodes": barcode_count,
        "selected_nnz": nnz,
    }


MTX_HEADER = "%%MatrixMarket matrix coordinate integer general"


def _decode_lines(data: bytes) -> list[str]:
    """Lines exactly as ``open_text(path, "r")`` yields them (UTF-8, universal newlines)."""
    import io

    return list(io.TextIOWrapper(io.BytesIO(data), encoding="utf-8"))


def extract_feature_types_fast(
    input_mex_dir: Path,
    targets: list[tuple[str, Path]],
    threads: int | None = None,
    keep_in_memory: bool = False,
) -> dict[str, dict]:
    """Split one combined MEX into several feature types in a single pass.

    Produces, for every (feature_type, out_dir), the same decompressed
    features.tsv.gz, barcodes.tsv.gz and matrix.mtx.gz content as
    ``extract_feature_type``: the matrix is parsed once (scipy's C++ Matrix
    Market reader), the rows of each feature type are selected and renumbered
    in file order, zero values are dropped, and the result is written with
    scipy's Matrix Market writer, which reproduces the legacy text exactly for
    an integer coordinate matrix. Files are compressed in parallel
    (``mex_fastio.write_gzip_parallel``, level 9 like ``gzip.open``).

    Only the integer coordinate layout that Cell Ranger-compatible writers use
    is accepted; anything else raises ValueError so the caller can fall back to
    ``extract_feature_type``.

    With ``keep_in_memory`` each result also carries ``features_lines``,
    ``barcodes_lines`` and ``matrix`` (the written matrix text parsed back with
    scipy's reader), for callers that build objects from the same data.
    """
    import io

    import numpy as np
    import scipy.io as sio
    import scipy.sparse as sp

    from mex_fastio import read_gzip_bytes, write_gzip_parallel

    input_mex_dir = input_mex_dir.resolve()
    features_path = resolve_required(input_mex_dir, "features.tsv")
    barcodes_path = resolve_required(input_mex_dir, "barcodes.tsv")
    matrix_path = resolve_required(input_mex_dir, "matrix.mtx")

    matrix_bytes = read_gzip_bytes(matrix_path)
    first_line = matrix_bytes[: matrix_bytes.find(b"\n")].decode("utf-8").strip()
    if first_line != MTX_HEADER:
        raise ValueError(f"fast extraction needs '{MTX_HEADER}', found '{first_line}'")
    coo = sio.mmread(io.BytesIO(matrix_bytes))
    del matrix_bytes
    if not sp.isspmatrix_coo(coo) or coo.data.dtype != np.int64:
        raise ValueError("fast extraction needs an integer coordinate matrix")
    n_cols = coo.shape[1]

    feature_lines = _decode_lines(read_gzip_bytes(features_path))
    barcode_lines = _decode_lines(read_gzip_bytes(barcodes_path))
    barcode_count = sum(1 for line in barcode_lines if line.strip())
    if barcode_count != n_cols:
        raise ValueError(f"Barcode count mismatch: barcodes={barcode_count} matrix_cols={n_cols}")
    barcode_blob = "".join(barcode_lines).encode("utf-8")

    nonzero = coo.data != 0
    results: dict[str, dict] = {}
    for feature_type, out_dir in targets:
        out_dir = out_dir.resolve()
        out_dir.mkdir(parents=True, exist_ok=True)
        # Same selection rule as build_feature_row_map (1-based line numbers,
        # empty lines counted but never selected).
        remap = np.zeros(len(feature_lines) + 1, dtype=np.int64)
        selected_lines: list[str] = []
        for old_index, raw in enumerate(feature_lines, start=1):
            line = raw.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 3 or parts[2] != feature_type:
                continue
            selected_lines.append(line + "\n")
            remap[old_index] = len(selected_lines)
        if not selected_lines:
            raise ValueError(f"No features matched feature_type={feature_type!r} in {features_path}")
        rows1 = coo.row.astype(np.int64) + 1
        in_range = rows1 < len(remap)
        keep = nonzero & in_range
        keep[in_range] &= remap[rows1[in_range]] > 0
        new_rows = (remap[rows1[keep]] - 1).astype(coo.row.dtype)
        selected = sp.coo_matrix(
            (coo.data[keep], (new_rows, coo.col[keep])),
            shape=(len(selected_lines), n_cols),
        )
        text = io.BytesIO()
        if selected.nnz:
            sio.mmwrite(text, selected, field="integer", symmetry="general")
            if not text.getbuffer()[: len(MTX_HEADER) + 3].tobytes() == (MTX_HEADER + "\n%\n").encode():
                raise ValueError("unexpected Matrix Market header from scipy's writer")
        else:  # scipy writes an empty matrix as "real"; the legacy text says "integer"
            text.write(f"{MTX_HEADER}\n%\n{selected.shape[0]} {selected.shape[1]} 0\n".encode())
        write_gzip_parallel(out_dir / "matrix.mtx.gz", text.getbuffer(), level=9, threads=threads)
        write_gzip_parallel(out_dir / "features.tsv.gz", "".join(selected_lines).encode("utf-8"),
                            level=9, threads=threads)
        write_gzip_parallel(out_dir / "barcodes.tsv.gz", barcode_blob, level=9, threads=threads)
        result = {
            "selected_features": len(selected_lines),
            "barcodes": barcode_count,
            "selected_nnz": int(selected.nnz),
        }
        if keep_in_memory:
            # Read the written text back with the same parser a reader of the
            # file uses, so callers get exactly what reading the file would give.
            text.seek(0)
            result.update(features_lines=selected_lines, barcodes_lines=barcode_lines,
                          matrix=sio.mmread(text))
        results[feature_type] = result
    return results


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-mex-dir", required=True, help="Input combined MEX directory")
    parser.add_argument("--feature-type", required=True, help="Feature type to retain")
    parser.add_argument("--out-dir", required=True, help="Output MEX directory")
    parser.add_argument(
        "--engine",
        choices=["fast", "legacy"],
        default="fast",
        help="fast: one parse and parallel compression (same decompressed output); "
        "legacy: the original line-by-line implementation",
    )
    parser.add_argument("--threads", type=int, help="Compression threads (default: available CPUs)")
    args = parser.parse_args()

    input_mex_dir = Path(args.input_mex_dir)
    out_dir = Path(args.out_dir)
    if args.engine == "fast":
        summary = extract_feature_types_fast(
            input_mex_dir, [(args.feature_type, out_dir)], threads=args.threads
        )[args.feature_type]
    else:
        summary = extract_feature_type(input_mex_dir, args.feature_type, out_dir)

    print(f"input_mex_dir={input_mex_dir.resolve()}")
    print(f"feature_type={args.feature_type}")
    for key, value in summary.items():
        print(f"{key}={value}")
    print(f"out_dir={out_dir.resolve()}")


if __name__ == "__main__":
    main()
