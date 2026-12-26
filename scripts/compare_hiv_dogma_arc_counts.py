#!/usr/bin/env python3
"""Compare DOGMA-HIV ARC rerun counts against deposited and STAR-suite outputs."""

from __future__ import annotations

import argparse
import gzip
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from scipy.stats import spearmanr


DEFAULT_ARC_MEX = Path(
    "/data/hiv_dogma_gse239916/arc201_benchmark/"
    "arc201_yw8_20260615T0712Z/arc201_yw8_full/outs/filtered_feature_bc_matrix"
)
DEFAULT_ARC_METRICS = Path(
    "/data/hiv_dogma_gse239916/arc201_benchmark/"
    "arc201_yw8_20260615T0712Z/arc201_yw8_full/outs/per_barcode_metrics.csv"
)
DEFAULT_PUBLISHED_RNA = Path("/tmp/hiv_dogma_gse239916/mex/YW8_viremic_rna")
DEFAULT_PUBLISHED_ATAC = Path("/tmp/hiv_dogma_gse239916/mex/YW8_viremic_atac")
DEFAULT_PUBLISHED_METRICS = Path(
    "/tmp/hiv_dogma_gse239916/raw/GSM7677378_YW8_per_barcode_metrics.csv.gz"
)
DEFAULT_PUBLISHED_ARC_MATRIX = Path("/tmp/hiv_dogma_gse239916/raw/GSM7677378_YW8_matrix.mtx.gz")
DEFAULT_PUBLISHED_ARC_FEATURES = Path("/tmp/hiv_dogma_gse239916/raw/GSM7677378_YW8_features.tsv.gz")
DEFAULT_PUBLISHED_ARC_BARCODES = Path("/tmp/hiv_dogma_gse239916/raw/GSM7677378_YW8_barcodes.tsv.gz")
DEFAULT_STAR_MEX = Path(
    "/data/hiv_dogma_gse239916/star_four_arm_full/"
    "star_run_20260615_001327/outs/filtered_feature_bc_matrix"
)
DEFAULT_STAR_ATAC_MEX = Path(
    "/data/hiv_dogma_gse239916/star_four_arm_full/"
    "star_run_20260615_001327/atac/peak_mex"
)
DEFAULT_STAR_CHROMAP_SUMMARY = Path(
    "/data/hiv_dogma_gse239916/star_four_arm_full/"
    "star_run_20260615_001327/chromap_summary.csv"
)
DEFAULT_STAR_ATAC_METRICS = Path(
    "/data/hiv_dogma_gse239916/star_four_arm_full/"
    "star_run_20260615_001327/atac/atac_metrics.tsv"
)
DEFAULT_ATAC2GEX = Path(
    "/data/atac-seq/benchmarks/pbmc_unsorted_3k_100k/chromap_index/atac2gex.tsv"
)
DEFAULT_OUTPUT_JSON = Path("/tmp/hiv_dogma_gse239916/arc201_correlation_report_20260615.json")
DEFAULT_OUTPUT_MD = Path("/tmp/hiv_dogma_gse239916/arc201_correlation_report_20260615.md")


@dataclass
class Mex:
    path: Path
    matrix: sparse.csr_matrix
    features: list[list[str]]
    barcodes: list[str]

    @property
    def feature_ids(self) -> list[str]:
        return [row[0] for row in self.features]

    @property
    def intervals(self) -> list[tuple[str, int, int] | None]:
        parsed: list[tuple[str, int, int] | None] = []
        for row in self.features:
            if len(row) >= 6 and row[3] and row[4].isdigit() and row[5].isdigit():
                parsed.append((row[3], int(row[4]), int(row[5])))
                continue
            parsed.append(parse_peak_id(row[0]))
        return parsed


def opener(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return open(path, "rt", encoding="utf-8")


def find_file(mex_dir: Path, stem: str) -> Path:
    for name in (f"{stem}.gz", stem):
        p = mex_dir / name
        if p.exists():
            return p
    raise FileNotFoundError(f"missing {stem}[.gz] under {mex_dir}")


def normalize_barcode(barcode: str) -> str:
    bc = str(barcode).strip()
    if "-" in bc:
        root, suffix = bc.rsplit("-", 1)
        if suffix.isdigit():
            return root
    return bc


def parse_feature_rows(path: Path) -> list[list[str]]:
    rows: list[list[str]] = []
    with opener(path) as handle:
        for line in handle:
            rows.append(line.rstrip("\n").split("\t"))
    return rows


def read_barcodes(path: Path) -> list[str]:
    with opener(path) as handle:
        return [normalize_barcode(line) for line in handle.read().splitlines() if line]


def read_mex(mex_dir: Path, feature_type: str | None = None, barcode_map: dict[str, str] | None = None) -> Mex:
    features = parse_feature_rows(find_file(mex_dir, "features.tsv"))
    barcodes = read_barcodes(find_file(mex_dir, "barcodes.tsv"))
    if barcode_map:
        barcodes = [barcode_map.get(bc, bc) for bc in barcodes]
    matrix = mmread(str(find_file(mex_dir, "matrix.mtx"))).tocsr()
    if feature_type is not None:
        keep = [i for i, row in enumerate(features) if len(row) >= 3 and row[2] == feature_type]
        matrix = matrix[keep, :]
        features = [features[i] for i in keep]
    return Mex(path=mex_dir, matrix=matrix, features=features, barcodes=barcodes)


def subset_mex_barcodes(mex: Mex, barcode_filter_path: Path | None) -> Mex:
    if barcode_filter_path is None:
        return mex
    keep_barcodes = read_barcodes(barcode_filter_path)
    col_index = {barcode: i for i, barcode in enumerate(mex.barcodes)}
    keep_cols: list[int] = []
    out_barcodes: list[str] = []
    seen: set[str] = set()
    for barcode in keep_barcodes:
        if barcode in seen:
            continue
        seen.add(barcode)
        col = col_index.get(barcode)
        if col is None:
            continue
        keep_cols.append(col)
        out_barcodes.append(barcode)
    if not keep_cols:
        raise ValueError(f"no barcodes from {barcode_filter_path} were present in {mex.path}")
    return Mex(
        path=Path(f"{mex.path} filtered_by {barcode_filter_path}"),
        matrix=mex.matrix[:, keep_cols].tocsr(),
        features=mex.features,
        barcodes=out_barcodes,
    )


def read_mex_files(
    label: str,
    matrix_path: Path,
    features_path: Path,
    barcodes_path: Path,
    feature_type: str | None = None,
    barcode_map: dict[str, str] | None = None,
) -> Mex:
    features = parse_feature_rows(features_path)
    barcodes = read_barcodes(barcodes_path)
    if barcode_map:
        barcodes = [barcode_map.get(bc, bc) for bc in barcodes]
    matrix = mmread(str(matrix_path)).tocsr()
    if feature_type is not None:
        keep = [i for i, row in enumerate(features) if len(row) >= 3 and row[2] == feature_type]
        matrix = matrix[keep, :]
        features = [features[i] for i in keep]
    return Mex(path=Path(label), matrix=matrix, features=features, barcodes=barcodes)


def parse_peak_id(value: str) -> tuple[str, int, int] | None:
    if ":" not in value or "-" not in value:
        return None
    chrom, rest = value.split(":", 1)
    start, end = rest.split("-", 1)
    try:
        return chrom, int(start), int(end)
    except ValueError:
        return None


def load_atac2gex(path: Path) -> dict[str, str]:
    mapping: dict[str, str] = {}
    with open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip():
                continue
            atac, gex = line.rstrip("\n").split("\t")[:2]
            mapping[normalize_barcode(atac)] = normalize_barcode(gex)
    return mapping


def pearson(x: np.ndarray, y: np.ndarray) -> float | None:
    if x.size < 2 or y.size < 2:
        return None
    if np.all(x == x[0]) or np.all(y == y[0]):
        return None
    return float(np.corrcoef(x, y)[0, 1])


def spearman(x: np.ndarray, y: np.ndarray) -> float | None:
    if x.size < 2 or y.size < 2:
        return None
    if np.all(x == x[0]) or np.all(y == y[0]):
        return None
    value = spearmanr(x, y).statistic
    if isinstance(value, float) and math.isnan(value):
        return None
    return float(value)


def corr_pair(x: np.ndarray, y: np.ndarray) -> dict[str, float | int | None]:
    x = np.asarray(x).reshape(-1).astype(float)
    y = np.asarray(y).reshape(-1).astype(float)
    return {
        "n": int(x.size),
        "pearson": pearson(x, y),
        "spearman": spearman(x, y),
        "log1p_pearson": pearson(np.log1p(x), np.log1p(y)),
    }


def axis_indices(a_values: list[str], b_values: list[str]) -> tuple[list[int], list[int], list[str]]:
    b_index = {value: i for i, value in enumerate(b_values)}
    a_idx: list[int] = []
    b_idx: list[int] = []
    shared: list[str] = []
    seen: set[str] = set()
    for i, value in enumerate(a_values):
        if value in seen:
            continue
        j = b_index.get(value)
        if j is None:
            continue
        a_idx.append(i)
        b_idx.append(j)
        shared.append(value)
        seen.add(value)
    return a_idx, b_idx, shared


def barcode_set_overlap(a_values: list[str], b_values: list[str]) -> dict[str, int | float]:
    a_set = set(a_values)
    b_set = set(b_values)
    shared = a_set & b_set
    union = a_set | b_set
    return {
        "a_barcodes": int(len(a_set)),
        "b_barcodes": int(len(b_set)),
        "shared_barcodes": int(len(shared)),
        "a_only_barcodes": int(len(a_set - b_set)),
        "b_only_barcodes": int(len(b_set - a_set)),
        "a_shared_fraction": float(len(shared) / len(a_set)) if a_set else 1.0,
        "b_shared_fraction": float(len(shared) / len(b_set)) if b_set else 1.0,
        "jaccard": float(len(shared) / len(union)) if union else 1.0,
    }


def sparse_exact_equal(a: sparse.csr_matrix, b: sparse.csr_matrix) -> bool:
    if a.shape != b.shape:
        return False
    return (a != b).nnz == 0


def compare_matrices(
    a: Mex,
    b: Mex,
    common_features: bool = True,
    include_cell_assignment_overlap: bool = True,
) -> dict[str, object]:
    a_row, b_row, features = axis_indices(a.feature_ids, b.feature_ids)
    a_col, b_col, barcodes = axis_indices(a.barcodes, b.barcodes)
    if common_features:
        a_sub = a.matrix[a_row, :][:, a_col].tocsr()
        b_sub = b.matrix[b_row, :][:, b_col].tocsr()
    else:
        a_sub = a.matrix[:, a_col].tocsr()
        b_sub = b.matrix[:, b_col].tocsr()
    a_cell = np.asarray(a_sub.sum(axis=0)).reshape(-1)
    b_cell = np.asarray(b_sub.sum(axis=0)).reshape(-1)
    if common_features:
        a_feature = np.asarray(a_sub.sum(axis=1)).reshape(-1)
        b_feature = np.asarray(b_sub.sum(axis=1)).reshape(-1)
        feature_pseudobulk = corr_pair(a_feature, b_feature)
        exact_shared = bool(sparse_exact_equal(a_sub, b_sub))
    else:
        feature_pseudobulk = None
        exact_shared = None
    axes_identical = (
        common_features
        and len(features) == len(a.feature_ids) == len(b.feature_ids)
        and len(barcodes) == len(a.barcodes) == len(b.barcodes)
        and a.feature_ids == b.feature_ids
        and a.barcodes == b.barcodes
    )
    return {
        "a_path": str(a.path),
        "b_path": str(b.path),
        "a_shape": [int(a.matrix.shape[0]), int(a.matrix.shape[1])],
        "b_shape": [int(b.matrix.shape[0]), int(b.matrix.shape[1])],
        "shared_features": int(len(features)),
        "shared_barcodes": int(len(barcodes)),
        "cell_assignment_overlap": (
            barcode_set_overlap(a.barcodes, b.barcodes) if include_cell_assignment_overlap else None
        ),
        "per_cell_total": corr_pair(a_cell, b_cell),
        "feature_pseudobulk": feature_pseudobulk,
        "axes_identical": bool(axes_identical),
        "exact_matrix_equal_on_shared_axes": exact_shared,
        "a_total_counts_shared_axes": int(a_sub.sum()),
        "b_total_counts_shared_axes": int(b_sub.sum()),
    }


def load_metrics(path: Path, key_columns: Iterable[str] = ()) -> pd.DataFrame:
    df = pd.read_csv(path)
    for col in key_columns:
        if col in df.columns:
            df[f"__{col}_norm"] = df[col].map(normalize_barcode)
    return df


def compare_metric_columns(
    a: pd.DataFrame,
    b: pd.DataFrame,
    a_key: str,
    b_key: str,
    column_pairs: dict[str, tuple[str, str]],
    cells_only: bool = False,
) -> dict[str, object]:
    left = a.copy()
    right = b.copy()
    if cells_only and "is_cell" in left.columns:
        left = left[left["is_cell"].astype(int) == 1]
    if cells_only and "is_cell" in right.columns:
        right = right[right["is_cell"].astype(int) == 1]
    left["__key"] = left[a_key].map(normalize_barcode)
    right["__key"] = right[b_key].map(normalize_barcode)
    joined = left.merge(right, on="__key", suffixes=("_a", "_b"))
    out: dict[str, object] = {"shared_barcodes": int(joined.shape[0]), "columns": {}}
    col_out: dict[str, object] = {}
    for label, (a_col, b_col) in column_pairs.items():
        merged_a = f"{a_col}_a" if f"{a_col}_a" in joined.columns else a_col
        merged_b = f"{b_col}_b" if f"{b_col}_b" in joined.columns else b_col
        if merged_a not in joined.columns or merged_b not in joined.columns:
            continue
        x = joined[merged_a].to_numpy(dtype=float)
        y = joined[merged_b].to_numpy(dtype=float)
        stats = corr_pair(x, y)
        stats["a_sum"] = float(np.nansum(x))
        stats["b_sum"] = float(np.nansum(y))
        col_out[label] = stats
    out["columns"] = col_out
    return out


def compare_published_arc_metrics(published: Path, arc: Path) -> dict[str, object]:
    a = load_metrics(published, ["barcode", "gex_barcode", "atac_barcode"])
    b = load_metrics(arc, ["barcode", "gex_barcode", "atac_barcode"])
    cols = [
        "gex_raw_reads",
        "gex_mapped_reads",
        "gex_exonic_umis",
        "gex_intronic_umis",
        "gex_umis_count",
        "gex_genes_count",
        "atac_raw_reads",
        "atac_unmapped_reads",
        "atac_lowmapq",
        "atac_dup_reads",
        "atac_fragments",
        "atac_TSS_fragments",
        "atac_peak_region_fragments",
        "atac_peak_region_cutsites",
    ]
    pairs = {col: (col, col) for col in cols}
    return {
        "all_barcodes": compare_metric_columns(a, b, "barcode", "barcode", pairs, cells_only=False),
        "cells_only": compare_metric_columns(a, b, "barcode", "barcode", pairs, cells_only=True),
    }


def compare_star_arc_mapping_metrics(chromap_summary: Path, atac_metrics: Path, arc_metrics: Path) -> dict[str, object]:
    chromap = load_metrics(chromap_summary, ["barcode"])
    star_atac = pd.read_csv(atac_metrics, sep="\t")
    arc = load_metrics(arc_metrics, ["atac_barcode"])
    chromap_pairs = {
        "atac_raw_reads": ("total", "atac_raw_reads"),
        "atac_dup_reads": ("duplicate", "atac_dup_reads"),
        "atac_unmapped_reads": ("unmapped", "atac_unmapped_reads"),
        "atac_lowmapq": ("lowmapq", "atac_lowmapq"),
    }
    fragment_pairs = {
        "atac_fragments": ("atac_fragments", "atac_fragments"),
        "atac_peak_region_fragments": ("atac_peak_region_fragments", "atac_peak_region_fragments"),
        "atac_peak_region_cutsites": ("atac_peak_region_cutsites", "atac_peak_region_cutsites"),
    }
    return {
        "chromap_read_metrics_all": compare_metric_columns(
            chromap, arc, "barcode", "atac_barcode", chromap_pairs, cells_only=False
        ),
        "chromap_read_metrics_cells": compare_metric_columns(
            chromap, arc, "barcode", "atac_barcode", chromap_pairs, cells_only=True
        ),
        "star_fragment_metrics_all": compare_metric_columns(
            star_atac, arc, "barcode", "barcode", fragment_pairs, cells_only=False
        ),
        "star_fragment_metrics_cells": compare_metric_columns(
            star_atac, arc, "barcode", "barcode", fragment_pairs, cells_only=True
        ),
    }


def peak_overlap_correlations(a: Mex, b: Mex, thresholds: Iterable[float]) -> dict[str, object]:
    a_intervals = a.intervals
    b_intervals = b.intervals
    a_sums = np.asarray(a.matrix.sum(axis=1)).reshape(-1)
    b_sums = np.asarray(b.matrix.sum(axis=1)).reshape(-1)

    b_by_chrom: dict[str, list[tuple[int, int, int]]] = {}
    for j, interval in enumerate(b_intervals):
        if interval is None:
            continue
        chrom, start, end = interval
        b_by_chrom.setdefault(chrom, []).append((start, end, j))
    for chrom in b_by_chrom:
        b_by_chrom[chrom].sort()

    exact_pairs: list[tuple[int, int]] = []
    exact_lookup = {interval: j for j, interval in enumerate(b_intervals) if interval is not None}
    overlap_rows: list[tuple[float, int, int, float]] = []

    for i, interval in enumerate(a_intervals):
        if interval is None:
            continue
        if interval in exact_lookup:
            exact_pairs.append((i, exact_lookup[interval]))
        chrom, start, end = interval
        candidates = b_by_chrom.get(chrom, [])
        a_len = max(end - start, 1)
        for b_start, b_end, j in candidates:
            if b_start >= end:
                break
            if b_end <= start:
                continue
            overlap = min(end, b_end) - max(start, b_start)
            if overlap <= 0:
                continue
            b_len = max(b_end - b_start, 1)
            reciprocal = min(overlap / a_len, overlap / b_len)
            overlap_rows.append((reciprocal, i, j, overlap))

    out: dict[str, object] = {
        "exact_coordinate_pairs": len(exact_pairs),
        "thresholds": {},
    }
    if exact_pairs:
        x = np.asarray([a_sums[i] for i, _ in exact_pairs])
        y = np.asarray([b_sums[j] for _, j in exact_pairs])
        out["exact_coordinate_correlation"] = corr_pair(x, y)
    else:
        out["exact_coordinate_correlation"] = None

    threshold_out: dict[str, object] = {}
    for threshold in thresholds:
        pairs = [(i, j, recip) for recip, i, j, _ in overlap_rows if recip >= threshold]
        if not pairs:
            threshold_out[f"{threshold:.2f}"] = {"peak_pairs": 0}
            continue
        x = np.asarray([a_sums[i] for i, _, _ in pairs])
        y = np.asarray([b_sums[j] for _, j, _ in pairs])
        recips = np.asarray([recip for _, _, recip in pairs])
        stats = corr_pair(x, y)
        stats["peak_pairs"] = int(len(pairs))
        stats["median_reciprocal_overlap"] = float(np.median(recips))
        threshold_out[f"{threshold:.2f}"] = stats
    out["thresholds"] = threshold_out
    return out


def render_markdown(report: dict[str, object]) -> str:
    lines: list[str] = []
    lines.append("# DOGMA-HIV ARC 2.0.1 Correlation Report")
    lines.append("")
    lines.append("Generated by `scripts/compare_hiv_dogma_arc_counts.py`.")
    lines.append("")

    def matrix_row(label: str, stats: dict[str, object]) -> str:
        pc = stats["per_cell_total"]
        fb = stats["feature_pseudobulk"]
        fb_pearson = fb["pearson"] if fb else None
        fb_spearman = fb["spearman"] if fb else None
        overlap = stats["cell_assignment_overlap"]
        jaccard = overlap["jaccard"] if overlap else None
        return (
            f"| {label} | {stats['shared_barcodes']} | {fmt(jaccard)} | "
            f"{stats['shared_features']} | "
            f"{fmt(pc['pearson'])} | {fmt(pc['spearman'])} | "
            f"{fmt(fb_pearson)} | {fmt(fb_spearman)} | "
            f"{stats['exact_matrix_equal_on_shared_axes']} |"
        )

    lines.append("## Matrix comparisons")
    lines.append("")
    lines.append("| comparison | shared barcodes | cell Jaccard | shared features | per-cell Pearson | per-cell Spearman | pseudobulk Pearson | pseudobulk Spearman | exact shared matrix |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---|")
    lines.append(matrix_row("deposited ARC GEX vs ARC rerun", report["published_vs_arc"]["arc_gex"]))
    lines.append(matrix_row("Cell Ranger v5 RNA/ADT GEX vs ARC GEX", report["published_vs_arc"]["rna"]))
    lines.append(matrix_row("published ATAC vs ARC peaks", report["published_vs_arc"]["atac"]))
    lines.append(matrix_row("STAR RNA vs ARC GEX", report["star_vs_arc"]["rna"]))
    lines.append(matrix_row("STAR ATAC vs ARC peaks", report["star_vs_arc"]["atac"]))
    lines.append("")

    lines.append("## Published metrics vs ARC rerun")
    lines.append("")
    lines.append("| scope | metric | n | Pearson | Spearman | log1p Pearson | published sum | ARC sum |")
    lines.append("|---|---|---:|---:|---:|---:|---:|---:|")
    for scope in ("all_barcodes", "cells_only"):
        for metric, stats in report["published_vs_arc"]["per_barcode_metrics"][scope]["columns"].items():
            lines.append(
                f"| {scope} | {metric} | {stats['n']} | {fmt(stats['pearson'])} | "
                f"{fmt(stats['spearman'])} | {fmt(stats['log1p_pearson'])} | "
                f"{fmt(stats['a_sum'])} | {fmt(stats['b_sum'])} |"
            )
    lines.append("")

    lines.append("## STAR/Chromap metrics vs ARC rerun")
    lines.append("")
    lines.append("| scope | metric | n | Pearson | Spearman | log1p Pearson | STAR sum | ARC sum |")
    lines.append("|---|---|---:|---:|---:|---:|---:|---:|")
    for scope in (
        "chromap_read_metrics_all",
        "chromap_read_metrics_cells",
        "star_fragment_metrics_all",
        "star_fragment_metrics_cells",
    ):
        for metric, stats in report["star_vs_arc"]["mapping_metrics"][scope]["columns"].items():
            lines.append(
                f"| {scope} | {metric} | {stats['n']} | {fmt(stats['pearson'])} | "
                f"{fmt(stats['spearman'])} | {fmt(stats['log1p_pearson'])} | "
                f"{fmt(stats['a_sum'])} | {fmt(stats['b_sum'])} |"
            )
    lines.append("")

    lines.append("## STAR ATAC peak overlap")
    lines.append("")
    overlap = report["star_vs_arc"]["atac_peak_overlap"]
    lines.append(f"Exact coordinate pairs: `{overlap['exact_coordinate_pairs']}`")
    lines.append("")
    lines.append("| reciprocal overlap threshold | peak pairs | Pearson | Spearman | log1p Pearson | median reciprocal overlap |")
    lines.append("|---:|---:|---:|---:|---:|---:|")
    for threshold, stats in overlap["thresholds"].items():
        lines.append(
            f"| {threshold} | {stats.get('peak_pairs', 0)} | {fmt(stats.get('pearson'))} | "
            f"{fmt(stats.get('spearman'))} | {fmt(stats.get('log1p_pearson'))} | "
            f"{fmt(stats.get('median_reciprocal_overlap'))} |"
        )
    lines.append("")
    return "\n".join(lines)


def fmt(value: object) -> str:
    if value is None:
        return "n/a"
    if isinstance(value, bool):
        return str(value)
    try:
        f = float(value)
    except (TypeError, ValueError):
        return str(value)
    if math.isnan(f):
        return "n/a"
    if abs(f) >= 1000 and f.is_integer():
        return str(int(f))
    return f"{f:.6f}"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--arc-mex", type=Path, default=DEFAULT_ARC_MEX)
    p.add_argument("--arc-metrics", type=Path, default=DEFAULT_ARC_METRICS)
    p.add_argument("--published-arc-matrix", type=Path, default=DEFAULT_PUBLISHED_ARC_MATRIX)
    p.add_argument("--published-arc-features", type=Path, default=DEFAULT_PUBLISHED_ARC_FEATURES)
    p.add_argument("--published-arc-barcodes", type=Path, default=DEFAULT_PUBLISHED_ARC_BARCODES)
    p.add_argument("--published-rna-mex", type=Path, default=DEFAULT_PUBLISHED_RNA)
    p.add_argument("--published-atac-mex", type=Path, default=DEFAULT_PUBLISHED_ATAC)
    p.add_argument("--published-metrics", type=Path, default=DEFAULT_PUBLISHED_METRICS)
    p.add_argument("--star-mex", type=Path, default=DEFAULT_STAR_MEX)
    p.add_argument(
        "--star-rna-barcode-filter",
        type=Path,
        default=None,
        help=(
            "Optional barcode list used to subset --star-mex before RNA comparisons. "
            "For the DOGMA-HIV Gene rerun, pass Solo.out/GeneFull/filtered/barcodes.tsv "
            "while --star-mex points at Solo.out/Gene/raw."
        ),
    )
    p.add_argument("--star-atac-mex", type=Path, default=DEFAULT_STAR_ATAC_MEX)
    p.add_argument("--star-chromap-summary", type=Path, default=DEFAULT_STAR_CHROMAP_SUMMARY)
    p.add_argument("--star-atac-metrics", type=Path, default=DEFAULT_STAR_ATAC_METRICS)
    p.add_argument("--atac2gex", type=Path, default=DEFAULT_ATAC2GEX)
    p.add_argument("--output-json", type=Path, default=DEFAULT_OUTPUT_JSON)
    p.add_argument("--output-md", type=Path, default=DEFAULT_OUTPUT_MD)
    return p.parse_args()


def main() -> None:
    args = parse_args()
    barcode_map = load_atac2gex(args.atac2gex)

    arc_gex = read_mex(args.arc_mex, feature_type="Gene Expression")
    arc_atac = read_mex(args.arc_mex, feature_type="Peaks")
    published_arc_gex = read_mex_files(
        "GSM7677378_YW8_deposited_ARC_GEX",
        args.published_arc_matrix,
        args.published_arc_features,
        args.published_arc_barcodes,
        feature_type="Gene Expression",
    )
    published_rna = read_mex(args.published_rna_mex, feature_type="Gene Expression")
    published_atac = read_mex(args.published_atac_mex, feature_type="Peaks")
    star_rna = subset_mex_barcodes(
        read_mex(args.star_mex, feature_type="Gene Expression"),
        args.star_rna_barcode_filter,
    )
    star_atac = read_mex(args.star_atac_mex, feature_type="Peaks", barcode_map=barcode_map)

    report: dict[str, object] = {
        "inputs": {
            "arc_mex": str(args.arc_mex),
            "arc_metrics": str(args.arc_metrics),
            "published_arc_matrix": str(args.published_arc_matrix),
            "published_arc_features": str(args.published_arc_features),
            "published_arc_barcodes": str(args.published_arc_barcodes),
            "published_rna_mex": str(args.published_rna_mex),
            "published_atac_mex": str(args.published_atac_mex),
            "published_metrics": str(args.published_metrics),
            "star_mex": str(args.star_mex),
            "star_rna_barcode_filter": str(args.star_rna_barcode_filter) if args.star_rna_barcode_filter else None,
            "star_atac_mex": str(args.star_atac_mex),
            "star_chromap_summary": str(args.star_chromap_summary),
            "star_atac_metrics": str(args.star_atac_metrics),
            "atac2gex": str(args.atac2gex),
        },
        "published_vs_arc": {
            "arc_gex": compare_matrices(published_arc_gex, arc_gex),
            "rna": compare_matrices(published_rna, arc_gex),
            "atac": compare_matrices(published_atac, arc_atac),
            "per_barcode_metrics": compare_published_arc_metrics(args.published_metrics, args.arc_metrics),
        },
        "star_vs_arc": {
            "rna": compare_matrices(star_rna, arc_gex),
            "atac": compare_matrices(
                star_atac,
                arc_atac,
                common_features=False,
                include_cell_assignment_overlap=False,
            ),
            "mapping_metrics": compare_star_arc_mapping_metrics(
                args.star_chromap_summary, args.star_atac_metrics, args.arc_metrics
            ),
        },
    }
    report["star_vs_arc"]["atac_peak_overlap"] = peak_overlap_correlations(
        star_atac, arc_atac, thresholds=(0.10, 0.25, 0.50, 0.75)
    )

    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    args.output_md.parent.mkdir(parents=True, exist_ok=True)
    args.output_md.write_text(render_markdown(report), encoding="utf-8")
    print(f"Wrote {args.output_json}")
    print(f"Wrote {args.output_md}")


if __name__ == "__main__":
    main()
