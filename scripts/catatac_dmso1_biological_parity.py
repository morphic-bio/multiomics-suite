#!/usr/bin/env python3
"""CAT-ATAC DMSO1 paper-baseline vs suite biological parity.

This script consumes completed artifacts only. It compares the CAT-ATAC paper
side (CR-ARC filtered GEX plus Signac/MACS2 recalled peaks and released guide
calls) with the suite trimodal MuData endpoint on the finalized 12,220-cell
knee universe. The 18K candidate MEX is intentionally not used as the analysis
universe.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import re
import warnings
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import mudata as md
import numpy as np
import pandas as pd
import pyreadr
import scanpy as sc
from scipy import sparse
from scipy.io import mmread
from scipy.stats import pearsonr, rankdata, spearmanr

try:
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
except ImportError:  # pragma: no cover - plotting is a diagnostic sidecar.
    go = None
    make_subplots = None

try:
    import pyranges as pr
except ImportError:  # pragma: no cover - local fallback is slower.
    pr = None


DEFAULT_OUTPUT_DIR = Path("/data/catatac_gse288996/biological_parity/dmso1_20260616")
DEFAULT_SUITE_H5MU = Path("/data/catatac_gse288996/qc_endpoint/catatac_dmso1_trimodal_fdr.h5mu")
DEFAULT_PAPER_ARC_H5 = Path(
    "/data/catatac_gse288996/full_bench/arc201_clean_out/"
    "arc201_dmso_rep1/outs/filtered_feature_bc_matrix.h5"
)
DEFAULT_PAPER_SIGNAC_MEX = DEFAULT_OUTPUT_DIR / "paper_signac_peak_mex"
DEFAULT_PAPER_GUIDE_CALLS = Path(
    "/data/catatac_gse288996/guide_ref/guide_caller_calls/DMSO1/DMSO1_calls.rds"
)
DEFAULT_GUIDE_REF = Path("/data/catatac_gse288996/guide_ref/ps_ref_crispri.tsv")
DEFAULT_GTF = Path("/data/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/genes/genes.gtf.gz")


@dataclass
class Mex:
    matrix: sparse.csr_matrix
    features: pd.DataFrame
    barcodes: list[str]


def open_text(path: Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


def canon_barcode(value: str) -> str:
    return re.sub(r"-1$", "", str(value))


def norm_guide(value: str) -> str:
    return str(value).replace("-", "_")


def read_first_col(path: Path) -> list[str]:
    with open_text(path) as handle:
        return [line.rstrip("\n").split("\t")[0] for line in handle if line.strip()]


def read_mex(path: Path) -> Mex:
    matrix_path = path / "matrix.mtx.gz"
    features_path = path / "features.tsv.gz"
    barcodes_path = path / "barcodes.tsv.gz"
    if not matrix_path.exists():
        matrix_path = path / "matrix.mtx"
    if not features_path.exists():
        features_path = path / "features.tsv"
    if not barcodes_path.exists():
        barcodes_path = path / "barcodes.tsv"
    missing = [str(p) for p in (matrix_path, features_path, barcodes_path) if not p.exists()]
    if missing:
        raise FileNotFoundError(
            "Missing paper Signac peak MEX files. Run scripts/build_catatac_signac_peak_matrix.R first. "
            f"Missing: {', '.join(missing)}"
        )

    matrix = mmread(str(matrix_path)).tocsr()
    features = pd.read_csv(features_path, sep="\t", header=None)
    barcodes = read_first_col(barcodes_path)
    return Mex(matrix=matrix, features=features, barcodes=barcodes)


def index_map(values: Iterable[str]) -> dict[str, int]:
    return {value: i for i, value in enumerate(values)}


def duplicate_index_map(values: Iterable[str]) -> dict[str, list[int]]:
    out: dict[str, list[int]] = defaultdict(list)
    for i, value in enumerate(values):
        out[str(value)].append(i)
    return dict(out)


def corr_pair(x: np.ndarray, y: np.ndarray) -> tuple[float | None, float | None]:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    keep = np.isfinite(x) & np.isfinite(y)
    x = x[keep]
    y = y[keep]
    if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
        return None, None
    return float(pearsonr(x, y).statistic), float(spearmanr(x, y).statistic)


def fmt_num(value: float | int | None) -> str:
    if value is None:
        return "NA"
    try:
        if not math.isfinite(float(value)):
            return "NA"
    except TypeError:
        return "NA"
    if abs(float(value) - round(float(value))) < 1e-12 and abs(float(value)) >= 10:
        return str(int(round(float(value))))
    return f"{float(value):.6f}"


def parse_peak_names(names: Iterable[str]) -> pd.DataFrame:
    rows = []
    for i, name in enumerate(names):
        match = re.match(r"^(.+):(\d+)-(\d+)$", str(name))
        if match is None:
            raise ValueError(f"Cannot parse peak name: {name}")
        rows.append(
            {
                "idx": i,
                "Chromosome": match.group(1),
                "Start": int(match.group(2)),
                "End": int(match.group(3)),
            }
        )
    return pd.DataFrame(rows)


def peaks_from_mex_features(features: pd.DataFrame) -> pd.DataFrame:
    if features.shape[1] >= 6:
        return pd.DataFrame(
            {
                "idx": np.arange(features.shape[0]),
                "Chromosome": features.iloc[:, 3].astype(str).to_numpy(),
                "Start": features.iloc[:, 4].astype(int).to_numpy(),
                "End": features.iloc[:, 5].astype(int).to_numpy(),
            }
        )
    return parse_peak_names(features.iloc[:, 0].astype(str))


def peak_overlap_summary(paper_peaks: pd.DataFrame, suite_peaks: pd.DataFrame) -> pd.DataFrame:
    thresholds = [0.0, 0.10, 0.25, 0.50, 0.75]
    if pr is None:
        return pd.DataFrame(
            {
                "reciprocal_overlap_threshold": thresholds,
                "peak_pairs": [np.nan] * len(thresholds),
                "paper_peaks_with_overlap": [np.nan] * len(thresholds),
                "suite_peaks_with_overlap": [np.nan] * len(thresholds),
                "note": ["pyranges not installed"] * len(thresholds),
            }
        )

    left = paper_peaks.rename(columns={"idx": "paper_idx"})[
        ["Chromosome", "Start", "End", "paper_idx"]
    ]
    right = suite_peaks.rename(columns={"idx": "suite_idx"})[
        ["Chromosome", "Start", "End", "suite_idx"]
    ]
    joined = pr.PyRanges(left).join(pr.PyRanges(right)).df
    if joined.empty:
        return pd.DataFrame(
            {
                "reciprocal_overlap_threshold": thresholds,
                "peak_pairs": [0] * len(thresholds),
                "paper_peaks_with_overlap": [0] * len(thresholds),
                "suite_peaks_with_overlap": [0] * len(thresholds),
            }
        )

    inter = np.minimum(joined["End"].to_numpy(), joined["End_b"].to_numpy()) - np.maximum(
        joined["Start"].to_numpy(), joined["Start_b"].to_numpy()
    )
    paper_width = joined["End"].to_numpy() - joined["Start"].to_numpy()
    suite_width = joined["End_b"].to_numpy() - joined["Start_b"].to_numpy()
    recip = np.minimum(inter / paper_width, inter / suite_width)

    rows = []
    for threshold in thresholds:
        keep = recip >= threshold
        rows.append(
            {
                "reciprocal_overlap_threshold": threshold,
                "peak_pairs": int(np.sum(keep)),
                "paper_peaks_with_overlap": int(joined.loc[keep, "paper_idx"].nunique()),
                "suite_peaks_with_overlap": int(joined.loc[keep, "suite_idx"].nunique()),
            }
        )
    return pd.DataFrame(rows)


def read_guide_ref(path: Path) -> dict[str, str]:
    ref = pd.read_csv(path, sep="\t", header=None, names=["target", "guide", "spacer"])
    return {norm_guide(row.guide): str(row.target) for row in ref.itertuples(index=False)}


def read_paper_guide_calls(path: Path) -> dict[str, set[str]]:
    result = pyreadr.read_r(str(path))
    calls = next(iter(result.values()))
    calls = calls.copy()
    calls.columns = [norm_guide(c) for c in calls.columns]
    out: dict[str, set[str]] = {}
    for cell, row in calls.iterrows():
        guides = set(calls.columns[np.asarray(row, dtype=bool)])
        out[canon_barcode(cell)] = guides
    return out


def read_suite_guide_calls(guide_obs: pd.DataFrame) -> dict[str, set[str]]:
    out: dict[str, set[str]] = {}
    for cell, row in guide_obs.iterrows():
        status = str(row.get("call_status", "none"))
        feature_call = row.get("feature_call", "")
        if status == "none" or pd.isna(feature_call) or str(feature_call) in {"", "None", "nan"}:
            out[canon_barcode(cell)] = set()
            continue
        out[canon_barcode(cell)] = {norm_guide(x) for x in str(feature_call).split("|") if x}
    return out


def strict_target_mask(cells: list[str], calls: dict[str, set[str]], guide_to_target: dict[str, str], target: str) -> np.ndarray:
    mask = []
    for cell in cells:
        targets = {guide_to_target[g] for g in calls.get(cell, set()) if g in guide_to_target}
        non_ntc = {t for t in targets if not t.startswith("NTC")}
        mask.append(target in non_ntc and len(non_ntc) == 1)
    return np.asarray(mask, dtype=bool)


def ntc_mask(cells: list[str], calls: dict[str, set[str]], guide_to_target: dict[str, str]) -> np.ndarray:
    mask = []
    for cell in cells:
        targets = {guide_to_target[g] for g in calls.get(cell, set()) if g in guide_to_target}
        non_ntc = {t for t in targets if not t.startswith("NTC")}
        ntc = {t for t in targets if t.startswith("NTC")}
        mask.append(len(non_ntc) == 0 and len(ntc) > 0)
    return np.asarray(mask, dtype=bool)


def log_norm_counts(counts: np.ndarray, totals: np.ndarray, scale: float = 10000.0) -> np.ndarray:
    totals = np.maximum(np.asarray(totals, dtype=float), 1.0)
    return np.log1p(np.asarray(counts, dtype=float) / totals * scale)


def gene_log_expr(
    matrix: sparse.spmatrix,
    cell_idx: list[int],
    gene_indices: list[int],
    totals: np.ndarray,
) -> np.ndarray:
    if not gene_indices:
        return np.full(len(cell_idx), np.nan)
    counts = np.asarray(matrix[cell_idx, :][:, gene_indices].sum(axis=1)).ravel()
    return log_norm_counts(counts, totals)


def paper_peak_score(
    matrix: sparse.spmatrix,
    peak_idx: list[int],
    col_idx: list[int],
    totals: np.ndarray,
) -> np.ndarray:
    if not peak_idx:
        return np.full(len(col_idx), np.nan)
    counts = np.asarray(matrix[peak_idx, :][:, col_idx].sum(axis=0)).ravel()
    return log_norm_counts(counts, totals)


def suite_peak_score(
    matrix: sparse.spmatrix,
    cell_idx: list[int],
    peak_idx: list[int],
    totals: np.ndarray,
) -> np.ndarray:
    if not peak_idx:
        return np.full(len(cell_idx), np.nan)
    counts = np.asarray(matrix[cell_idx, :][:, peak_idx].sum(axis=1)).ravel()
    return log_norm_counts(counts, totals)


def read_gene_windows(path: Path, genes: set[str], window_bp: int) -> dict[str, list[tuple[str, int, int]]]:
    windows: dict[str, list[tuple[str, int, int]]] = defaultdict(list)
    with open_text(path) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            match = re.search(r'gene_name "([^"]+)"', fields[8])
            if match is None:
                continue
            gene = match.group(1)
            if gene not in genes:
                continue
            start_1 = int(fields[3])
            end_1 = int(fields[4])
            strand = fields[6]
            tss_1 = end_1 if strand == "-" else start_1
            start0 = max(0, tss_1 - 1 - window_bp)
            end0 = tss_1 + window_bp
            windows[gene].append((fields[0], start0, end0))
    return dict(windows)


def peak_indices_for_windows(peaks: pd.DataFrame, windows: list[tuple[str, int, int]]) -> list[int]:
    if not windows:
        return []
    keep = np.zeros(peaks.shape[0], dtype=bool)
    chrom_values = peaks["Chromosome"].astype(str).to_numpy()
    starts = peaks["Start"].to_numpy()
    ends = peaks["End"].to_numpy()
    for chrom, start0, end0 in windows:
        keep |= (chrom_values == chrom) & (ends > start0) & (starts < end0)
    return peaks.loc[keep, "idx"].astype(int).tolist()


def mean_delta(score: np.ndarray, positive: np.ndarray, negative: np.ndarray) -> float:
    if np.sum(positive) == 0 or np.sum(negative) == 0:
        return np.nan
    return float(np.nanmean(score[positive]) - np.nanmean(score[negative]))


def relative_change_from_log_score(score: np.ndarray, positive: np.ndarray, negative: np.ndarray) -> float:
    if np.sum(positive) == 0 or np.sum(negative) == 0:
        return np.nan
    raw = np.expm1(np.asarray(score, dtype=float))
    pos_mean = float(np.nanmean(raw[positive]))
    neg_mean = float(np.nanmean(raw[negative]))
    if not math.isfinite(pos_mean) or not math.isfinite(neg_mean) or neg_mean == 0:
        return np.nan
    return (pos_mean - neg_mean) / neg_mean


def roc_auc_from_masks(score: np.ndarray, positive: np.ndarray, negative: np.ndarray) -> float:
    score = np.asarray(score, dtype=float)
    positive = np.asarray(positive, dtype=bool)
    negative = np.asarray(negative, dtype=bool)
    keep = (positive | negative) & np.isfinite(score)
    if np.sum(positive & keep) == 0 or np.sum(negative & keep) == 0:
        return np.nan
    y = positive[keep]
    ranks = rankdata(score[keep], method="average")
    n_pos = int(np.sum(y))
    n_neg = int(np.sum(~y))
    return float((np.sum(ranks[y]) - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))


def average_precision_from_masks(score: np.ndarray, positive: np.ndarray, negative: np.ndarray) -> float:
    score = np.asarray(score, dtype=float)
    positive = np.asarray(positive, dtype=bool)
    negative = np.asarray(negative, dtype=bool)
    keep = (positive | negative) & np.isfinite(score)
    if np.sum(positive & keep) == 0 or np.sum(negative & keep) == 0:
        return np.nan
    y = positive[keep]
    order = np.argsort(-score[keep], kind="mergesort")
    y_sorted = y[order]
    tp = np.cumsum(y_sorted)
    ranks = np.arange(1, len(y_sorted) + 1)
    precision = tp / ranks
    return float(np.sum(precision[y_sorted]) / np.sum(y_sorted))


def auc_bundle(score: np.ndarray, positive: np.ndarray, negative: np.ndarray, orientation: float | None = None) -> dict[str, float]:
    auc = roc_auc_from_masks(score, positive, negative)
    signed_auc = (2.0 * auc - 1.0) if np.isfinite(auc) else np.nan
    if orientation is None:
        orientation = np.sign(signed_auc) if np.isfinite(signed_auc) and signed_auc != 0 else 1.0
    oriented_ap = average_precision_from_masks(np.asarray(score, dtype=float) * orientation, positive, negative)
    return {
        "auc": auc,
        "signed_auc": signed_auc,
        "oriented_average_precision": oriented_ap,
    }


def delta_stats(table: pd.DataFrame) -> dict[str, int]:
    if table.empty or "paper_delta" not in table or "suite_delta" not in table:
        return {"tested": 0, "agree": 0, "paper_negative": 0, "suite_negative": 0}
    paper = table["paper_delta"].to_numpy(dtype=float)
    suite = table["suite_delta"].to_numpy(dtype=float)
    tested = np.isfinite(paper) & np.isfinite(suite)
    if not np.any(tested):
        return {"tested": 0, "agree": 0, "paper_negative": 0, "suite_negative": 0}
    return {
        "tested": int(np.sum(tested)),
        "agree": int(np.sum(np.sign(paper[tested]) == np.sign(suite[tested]))),
        "paper_negative": int(np.sum(paper[tested] < 0)),
        "suite_negative": int(np.sum(suite[tested] < 0)),
    }


def gated_direction_stats(table: pd.DataFrame) -> dict[str, int]:
    needed = {"paper_effect_pass", "suite_effect_pass", "gated_direction_agree"}
    if table.empty or not needed.issubset(table.columns):
        return {"paper_effect_tested": 0, "suite_effect_pass": 0, "agree": 0}
    paper_tested = table["paper_effect_pass"].astype(bool).to_numpy()
    suite_pass = table["suite_effect_pass"].astype(bool).to_numpy()
    agree = table["gated_direction_agree"].fillna(False).astype(bool).to_numpy()
    return {
        "paper_effect_tested": int(np.sum(paper_tested)),
        "suite_effect_pass": int(np.sum(paper_tested & suite_pass)),
        "agree": int(np.sum(paper_tested & agree)),
    }


def auc_direction_stats(table: pd.DataFrame) -> dict[str, int | float | None]:
    if table.empty or "paper_signed_auc" not in table or "suite_signed_auc" not in table:
        return {"tested": 0, "agree": 0, "pearson": None, "spearman": None}
    paper = table["paper_signed_auc"].to_numpy(dtype=float)
    suite = table["suite_signed_auc"].to_numpy(dtype=float)
    tested = np.isfinite(paper) & np.isfinite(suite)
    if not np.any(tested):
        return {"tested": 0, "agree": 0, "pearson": None, "spearman": None}
    return {
        "tested": int(np.sum(tested)),
        "agree": int(np.sum(np.sign(paper[tested]) == np.sign(suite[tested]))),
        "pearson": corr_pair(paper[tested], suite[tested])[0],
        "spearman": corr_pair(paper[tested], suite[tested])[1],
    }


def add_scatter_panel(
    fig,
    table: pd.DataFrame,
    row: int,
    col: int,
    x_col: str,
    y_col: str,
    label_col: str,
    title: str,
) -> None:
    if table.empty or x_col not in table or y_col not in table:
        return
    plot = table[[label_col, x_col, y_col]].copy()
    plot[x_col] = pd.to_numeric(plot[x_col], errors="coerce")
    plot[y_col] = pd.to_numeric(plot[y_col], errors="coerce")
    plot = plot[np.isfinite(plot[x_col]) & np.isfinite(plot[y_col])]
    if plot.empty:
        return
    lo = float(min(plot[x_col].min(), plot[y_col].min()))
    hi = float(max(plot[x_col].max(), plot[y_col].max()))
    pad = max((hi - lo) * 0.08, 0.02)
    lo -= pad
    hi += pad
    fig.add_trace(
        go.Scatter(
            x=plot[x_col],
            y=plot[y_col],
            mode="markers+text",
            text=plot[label_col],
            textposition="top center",
            marker={"size": 9, "color": "#1f77b4", "line": {"width": 0.5, "color": "white"}},
            hovertemplate=f"%{{text}}<br>paper=%{{x:.4f}}<br>suite=%{{y:.4f}}<extra>{title}</extra>",
            showlegend=False,
        ),
        row=row,
        col=col,
    )
    fig.add_shape(
        type="line",
        x0=lo,
        y0=lo,
        x1=hi,
        y1=hi,
        line={"color": "#808080", "width": 1, "dash": "dash"},
        row=row,
        col=col,
    )
    fig.update_xaxes(range=[lo, hi], title_text="paper", zeroline=True, row=row, col=col)
    fig.update_yaxes(range=[lo, hi], title_text="suite", zeroline=True, row=row, col=col)


def write_biological_scatter(out: Path, expression_targets: pd.DataFrame, locus_targets: pd.DataFrame) -> None:
    if go is None or make_subplots is None:
        (out.with_suffix(".SKIPPED.txt")).write_text("plotly is not installed\n")
        return

    fig = make_subplots(
        rows=2,
        cols=2,
        subplot_titles=(
            "Expression signed AUROC",
            "Expression mean delta",
            "Target-locus signed AUROC",
            "Target-locus mean delta",
        ),
        horizontal_spacing=0.10,
        vertical_spacing=0.15,
    )
    add_scatter_panel(fig, expression_targets, 1, 1, "paper_signed_auc", "suite_signed_auc", "target", "expression signed AUROC")
    add_scatter_panel(fig, expression_targets, 1, 2, "paper_delta", "suite_delta", "target", "expression mean delta")
    add_scatter_panel(fig, locus_targets, 2, 1, "paper_signed_auc", "suite_signed_auc", "target", "target-locus signed AUROC")
    add_scatter_panel(fig, locus_targets, 2, 2, "paper_delta", "suite_delta", "target", "target-locus mean delta")
    fig.update_layout(
        template="plotly_white",
        width=1150,
        height=900,
        title="CAT-ATAC DMSO1 biological paper-vs-suite scatter",
        margin={"l": 70, "r": 30, "t": 90, "b": 60},
    )
    fig.write_html(str(out), include_plotlyjs="cdn")
    try:
        fig.write_image(str(out.with_suffix(".png")), scale=2)
    except Exception as exc:  # pragma: no cover - depends on local kaleido/chrome.
        out.with_suffix(".PNG_SKIPPED.txt").write_text(f"{exc}\n")


def write_report(
    out: Path,
    summary: pd.DataFrame,
    peak_overlap: pd.DataFrame,
    guide_metrics: pd.DataFrame,
    expression_targets: pd.DataFrame,
    locus_targets: pd.DataFrame,
) -> None:
    def metric(name: str) -> str:
        row = summary.loc[summary["metric"] == name]
        return "NA" if row.empty else str(row.iloc[0]["value"])

    recip50 = peak_overlap.loc[peak_overlap["reciprocal_overlap_threshold"] == 0.50]
    recip50_text = "NA"
    if not recip50.empty:
      row = recip50.iloc[0]
      recip50_text = (
          f"{int(row['peak_pairs'])} pairs; "
          f"{int(row['paper_peaks_with_overlap'])} paper peaks; "
          f"{int(row['suite_peaks_with_overlap'])} suite peaks"
      )

    guide_row = guide_metrics.iloc[0] if not guide_metrics.empty else {}
    expr = delta_stats(expression_targets)
    locus = delta_stats(locus_targets)
    expr_gated = gated_direction_stats(expression_targets)
    locus_gated = gated_direction_stats(locus_targets)
    expr_auc = auc_direction_stats(expression_targets)
    locus_auc = auc_direction_stats(locus_targets)

    lines = [
        "# CAT-ATAC DMSO1 biological parity",
        "",
        "This report compares the CAT-ATAC paper-side DMSO1 artifacts against the suite trimodal endpoint on the finalized 12,220-cell knee universe. The 18K candidate matrix is not used as the analysis universe.",
        "",
        "## Inputs",
        "",
        f"- Suite cells: {metric('suite_finalized_cells')}",
        f"- ARC filtered cells: {metric('paper_arc_filtered_cells')}",
        f"- Shared expression cells: {metric('shared_expression_cells')}",
        f"- Shared chromatin cells: {metric('shared_chromatin_cells')}",
        f"- Paper guide-call cells shared with suite: {metric('shared_guide_call_cells')}",
        f"- Paper Signac/MACS2 peaks: {metric('paper_signac_macs2_peaks')}",
        f"- Suite RapidMACS peaks: {metric('suite_libmacs3_peaks')}",
        "",
        "## Concordance",
        "",
        f"- log1p total RNA-count Pearson/Spearman: {metric('log1p_total_rna_count_pearson')} / {metric('log1p_total_rna_count_spearman')}",
        f"- log1p RNA pseudobulk gene-count Pearson/Spearman: {metric('log1p_rna_pseudobulk_gene_pearson')} / {metric('log1p_rna_pseudobulk_gene_spearman')}",
        f"- log1p total peak-count Pearson/Spearman: {metric('log1p_total_peak_count_pearson')} / {metric('log1p_total_peak_count_spearman')}",
        f"- reciprocal >=0.5 peak overlap: {recip50_text}",
        f"- guide cell-set Jaccard on shared released guides: {guide_row.get('cell_any_jaccard', 'NA')}",
        f"- guide cell-guide pair Jaccard on shared released guides: {guide_row.get('guide_cell_pair_jaccard', 'NA')}",
        f"- per-guide assigned-cell count Pearson/Spearman: {guide_row.get('per_guide_count_pearson', 'NA')} / {guide_row.get('per_guide_count_spearman', 'NA')}",
        "",
        "## Biological Smoke",
        "",
        f"- Target-gene expression direction agreement: {expr['agree']}/{expr['tested']}",
        f"- Target-gene expression signed-AUC direction agreement: {expr_auc['agree']}/{expr_auc['tested']}",
        f"- Target-gene expression effect-gated direction agreement: {expr_gated['agree']}/{expr_gated['paper_effect_tested']} paper-effect targets; suite effect pass {expr_gated['suite_effect_pass']}/{expr_gated['paper_effect_tested']}",
        f"- Target-gene expression negative deltas: paper {expr['paper_negative']}/{expr['tested']}; suite {expr['suite_negative']}/{expr['tested']}",
        f"- Target-locus accessibility direction agreement: {locus['agree']}/{locus['tested']}",
        f"- Target-locus accessibility signed-AUC direction agreement: {locus_auc['agree']}/{locus_auc['tested']}",
        f"- Target-locus accessibility effect-gated direction agreement: {locus_gated['agree']}/{locus_gated['paper_effect_tested']} paper-effect targets; suite effect pass {locus_gated['suite_effect_pass']}/{locus_gated['paper_effect_tested']}",
        f"- Target-locus accessibility negative deltas: paper {locus['paper_negative']}/{locus['tested']}; suite {locus['suite_negative']}/{locus['tested']}",
        "",
        "## Limitation",
        "",
        "The strongest published CAT-ATAC regulatory example uses merged samples and the DASA_HIC2 versus DASA_NT contrast. Local suite artifacts currently cover DMSO1, so this is a DMSO1 parity smoke over guide calls, RNA knockdown direction, peak-set overlap, per-cell chromatin depth, and target-locus accessibility. Reproducing the HIC2/ZFPM2 DASA biology requires suite runs for the DASA samples.",
        "",
        "## Output Tables",
        "",
        "- `summary_metrics.tsv`",
        "- `peak_overlap_summary.tsv`",
        "- `guide_concordance.tsv`",
        "- `guide_count_by_feature.tsv`",
        "- `target_gene_expression_knockdown.tsv`",
        "- `target_locus_accessibility_summary.tsv`",
        "- `biological_scatter.html`",
        "",
    ]
    out.write_text("\n".join(lines))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite-h5mu", type=Path, default=DEFAULT_SUITE_H5MU)
    parser.add_argument(
        "--suite-atac-mex",
        type=Path,
        default=None,
        help=(
            "Optional alternate suite ATAC peak MEX. RNA and guide calls still "
            "come from --suite-h5mu; this only replaces the ATAC matrix and peaks."
        ),
    )
    parser.add_argument("--paper-arc-h5", type=Path, default=DEFAULT_PAPER_ARC_H5)
    parser.add_argument("--paper-signac-mex", type=Path, default=DEFAULT_PAPER_SIGNAC_MEX)
    parser.add_argument("--paper-guide-calls", type=Path, default=DEFAULT_PAPER_GUIDE_CALLS)
    parser.add_argument("--guide-ref", type=Path, default=DEFAULT_GUIDE_REF)
    parser.add_argument("--gtf", type=Path, default=DEFAULT_GTF)
    parser.add_argument("--window-bp", type=int, default=50000)
    parser.add_argument(
        "--effect-min-rel-change",
        type=float,
        default=0.10,
        help="Minimum absolute relative change for effect-gated direction summaries [0.10]",
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)

    warnings.filterwarnings("ignore", category=FutureWarning)
    warnings.filterwarnings("ignore", message="Variable names are not unique")

    guide_to_target = read_guide_ref(args.guide_ref)
    target_genes = sorted({t for t in guide_to_target.values() if not t.startswith("NTC")})

    suite = md.read_h5mu(args.suite_h5mu)
    suite_cells = [canon_barcode(x) for x in suite.obs_names]
    suite_cell_idx = index_map(suite_cells)
    suite_rna = sparse.csr_matrix(suite.mod["rna"].X)
    suite_guides = read_suite_guide_calls(suite.mod["guide"].obs)
    suite_genes = [str(x) for x in suite.mod["rna"].var_names]
    suite_gene_idx = duplicate_index_map(suite_genes)
    if args.suite_atac_mex is None:
        suite_atac = sparse.csr_matrix(suite.mod["atac"].X)
        suite_atac_cells = suite_cells
        suite_atac_cell_idx = suite_cell_idx
        suite_peaks = parse_peak_names([str(x) for x in suite.mod["atac"].var_names])
    else:
        suite_atac_mex = read_mex(args.suite_atac_mex)
        suite_atac = suite_atac_mex.matrix.T.tocsr()
        suite_atac_cells = [canon_barcode(x) for x in suite_atac_mex.barcodes]
        suite_atac_cell_idx = index_map(suite_atac_cells)
        suite_peaks = peaks_from_mex_features(suite_atac_mex.features)

    paper_arc = sc.read_10x_h5(args.paper_arc_h5, gex_only=False)
    paper_cells = [canon_barcode(x) for x in paper_arc.obs_names]
    paper_cell_idx = index_map(paper_cells)
    paper_gex_mask = paper_arc.var["feature_types"].to_numpy() == "Gene Expression"
    paper_rna = sparse.csr_matrix(paper_arc[:, paper_gex_mask].X)
    paper_genes = [str(x) for x in paper_arc.var_names[paper_gex_mask]]
    paper_gene_idx = duplicate_index_map(paper_genes)

    paper_signac = read_mex(args.paper_signac_mex)
    paper_signac_cells = [canon_barcode(x) for x in paper_signac.barcodes]
    paper_signac_cell_idx = index_map(paper_signac_cells)
    paper_peaks = peaks_from_mex_features(paper_signac.features)

    paper_guides = read_paper_guide_calls(args.paper_guide_calls)

    expression_cells = sorted(set(suite_cells) & set(paper_cells))
    chromatin_cells = sorted(set(suite_cells) & set(paper_signac_cells) & set(suite_atac_cells))
    guide_cells = sorted(set(suite_cells) & set(paper_guides))
    (args.output_dir / "shared_expression_cells.tsv").write_text("\n".join(expression_cells) + "\n")
    (args.output_dir / "shared_chromatin_cells.tsv").write_text("\n".join(chromatin_cells) + "\n")
    (args.output_dir / "shared_guide_call_cells.tsv").write_text("\n".join(guide_cells) + "\n")

    paper_expr_idx = [paper_cell_idx[c] for c in expression_cells]
    suite_expr_idx = [suite_cell_idx[c] for c in expression_cells]
    paper_rna_totals = np.asarray(paper_rna[paper_expr_idx, :].sum(axis=1)).ravel()
    suite_rna_totals = np.asarray(suite_rna[suite_expr_idx, :].sum(axis=1)).ravel()
    total_rna_corr = corr_pair(np.log1p(paper_rna_totals), np.log1p(suite_rna_totals))

    paper_gene_sums = np.asarray(paper_rna[paper_expr_idx, :].sum(axis=0)).ravel()
    paper_pb = pd.DataFrame({"gene": paper_genes, "count": paper_gene_sums}).groupby("gene")["count"].sum()
    suite_gene_sums = np.asarray(suite_rna[suite_expr_idx, :].sum(axis=0)).ravel()
    suite_pb = pd.Series(suite_gene_sums, index=suite_genes).groupby(level=0).sum()
    common_genes = sorted(set(paper_pb.index) & set(suite_pb.index))
    pb_corr = corr_pair(
        np.log1p(paper_pb.loc[common_genes].to_numpy()),
        np.log1p(suite_pb.loc[common_genes].to_numpy()),
    )

    paper_chrom_idx = [paper_signac_cell_idx[c] for c in chromatin_cells]
    suite_chrom_idx = [suite_atac_cell_idx[c] for c in chromatin_cells]
    paper_peak_totals = np.asarray(paper_signac.matrix[:, paper_chrom_idx].sum(axis=0)).ravel()
    suite_peak_totals = np.asarray(suite_atac[suite_chrom_idx, :].sum(axis=1)).ravel()
    total_peak_corr = corr_pair(np.log1p(paper_peak_totals), np.log1p(suite_peak_totals))

    peak_overlap = peak_overlap_summary(paper_peaks, suite_peaks)
    peak_overlap.to_csv(args.output_dir / "peak_overlap_summary.tsv", sep="\t", index=False)

    shared_guides = sorted(
        set().union(*paper_guides.values())
        & set().union(*suite_guides.values())
        & set(guide_to_target)
    )
    paper_any = {c for c in guide_cells if paper_guides.get(c, set()) & set(shared_guides)}
    suite_any = {c for c in guide_cells if suite_guides.get(c, set()) & set(shared_guides)}
    cell_union = paper_any | suite_any
    cell_intersection = paper_any & suite_any
    paper_pairs = {
        (c, g)
        for c in guide_cells
        for g in paper_guides.get(c, set())
        if g in shared_guides
    }
    suite_pairs = {
        (c, g)
        for c in guide_cells
        for g in suite_guides.get(c, set())
        if g in shared_guides
    }
    exact_matches = sum(
        (paper_guides.get(c, set()) & set(shared_guides))
        == (suite_guides.get(c, set()) & set(shared_guides))
        for c in guide_cells
    )
    guide_counts_rows = []
    for guide in shared_guides:
        guide_counts_rows.append(
            {
                "guide": guide,
                "target": guide_to_target.get(guide, ""),
                "paper_called_cells": sum(guide in paper_guides.get(c, set()) for c in guide_cells),
                "suite_called_cells": sum(guide in suite_guides.get(c, set()) for c in guide_cells),
            }
        )
    guide_counts = pd.DataFrame(guide_counts_rows)
    guide_counts.to_csv(args.output_dir / "guide_count_by_feature.tsv", sep="\t", index=False)
    guide_count_corr = corr_pair(
        guide_counts["paper_called_cells"].to_numpy() if not guide_counts.empty else np.array([]),
        guide_counts["suite_called_cells"].to_numpy() if not guide_counts.empty else np.array([]),
    )
    guide_metrics = pd.DataFrame(
        [
            {
                "shared_guide_call_cells": len(guide_cells),
                "shared_guides": len(shared_guides),
                "paper_any_cells": len(paper_any),
                "suite_any_cells": len(suite_any),
                "cell_any_jaccard": len(cell_intersection) / len(cell_union) if cell_union else np.nan,
                "paper_guide_cell_pairs": len(paper_pairs),
                "suite_guide_cell_pairs": len(suite_pairs),
                "guide_cell_pair_jaccard": len(paper_pairs & suite_pairs) / len(paper_pairs | suite_pairs)
                if (paper_pairs | suite_pairs)
                else np.nan,
                "exact_cell_guide_set_match_fraction": exact_matches / len(guide_cells) if guide_cells else np.nan,
                "per_guide_count_pearson": guide_count_corr[0],
                "per_guide_count_spearman": guide_count_corr[1],
            }
        ]
    )
    guide_metrics.to_csv(args.output_dir / "guide_concordance.tsv", sep="\t", index=False)

    expr_rows = []
    paper_ntc_expr = ntc_mask(expression_cells, paper_guides, guide_to_target)
    suite_ntc_expr = ntc_mask(expression_cells, suite_guides, guide_to_target)
    for target in target_genes:
        if target not in paper_gene_idx or target not in suite_gene_idx:
            continue
        paper_score = gene_log_expr(paper_rna, paper_expr_idx, paper_gene_idx[target], paper_rna_totals)
        suite_score = gene_log_expr(suite_rna, suite_expr_idx, suite_gene_idx[target], suite_rna_totals)
        paper_target = strict_target_mask(expression_cells, paper_guides, guide_to_target, target)
        suite_target = strict_target_mask(expression_cells, suite_guides, guide_to_target, target)
        paper_delta = mean_delta(paper_score, paper_target, paper_ntc_expr)
        suite_delta = mean_delta(suite_score, suite_target, suite_ntc_expr)
        paper_rel_change = relative_change_from_log_score(paper_score, paper_target, paper_ntc_expr)
        suite_rel_change = relative_change_from_log_score(suite_score, suite_target, suite_ntc_expr)
        paper_auc = auc_bundle(paper_score, paper_target, paper_ntc_expr)
        suite_auc = auc_bundle(
            suite_score,
            suite_target,
            suite_ntc_expr,
            orientation=np.sign(paper_auc["signed_auc"]) if np.isfinite(paper_auc["signed_auc"]) else None,
        )
        paper_effect_pass = bool(np.isfinite(paper_rel_change) and abs(paper_rel_change) >= args.effect_min_rel_change)
        suite_effect_pass = bool(np.isfinite(suite_rel_change) and abs(suite_rel_change) >= args.effect_min_rel_change)
        gated_direction_agree = (
            paper_effect_pass
            and suite_effect_pass
            and np.sign(paper_rel_change) == np.sign(suite_rel_change)
        )
        direction_agree = np.sign(paper_delta) == np.sign(suite_delta) if np.isfinite(paper_delta) and np.isfinite(suite_delta) else np.nan
        expr_rows.append(
            {
                "target": target,
                "paper_target_cells": int(np.sum(paper_target)),
                "suite_target_cells": int(np.sum(suite_target)),
                "paper_ntc_cells": int(np.sum(paper_ntc_expr)),
                "suite_ntc_cells": int(np.sum(suite_ntc_expr)),
                "paper_delta": paper_delta,
                "suite_delta": suite_delta,
                "paper_rel_change": paper_rel_change,
                "suite_rel_change": suite_rel_change,
                "paper_auc": paper_auc["auc"],
                "suite_auc": suite_auc["auc"],
                "paper_signed_auc": paper_auc["signed_auc"],
                "suite_signed_auc": suite_auc["signed_auc"],
                "paper_oriented_average_precision": paper_auc["oriented_average_precision"],
                "suite_oriented_average_precision": suite_auc["oriented_average_precision"],
                "auc_direction_agree": (
                    np.sign(paper_auc["signed_auc"]) == np.sign(suite_auc["signed_auc"])
                    if np.isfinite(paper_auc["signed_auc"]) and np.isfinite(suite_auc["signed_auc"])
                    else np.nan
                ),
                "paper_effect_pass": paper_effect_pass,
                "suite_effect_pass": suite_effect_pass,
                "gated_direction_agree": gated_direction_agree,
                "direction_agree": direction_agree,
                "paper_expected_knockdown_direction": bool(paper_delta < 0) if np.isfinite(paper_delta) else np.nan,
                "suite_expected_knockdown_direction": bool(suite_delta < 0) if np.isfinite(suite_delta) else np.nan,
            }
        )
    expr_targets = pd.DataFrame(expr_rows)
    expr_targets.to_csv(args.output_dir / "target_gene_expression_knockdown.tsv", sep="\t", index=False)

    windows = read_gene_windows(args.gtf, set(target_genes), args.window_bp)
    locus_rows = []
    paper_ntc_chrom = ntc_mask(chromatin_cells, paper_guides, guide_to_target)
    suite_ntc_chrom = ntc_mask(chromatin_cells, suite_guides, guide_to_target)
    for target in target_genes:
        paper_peak_idx = peak_indices_for_windows(paper_peaks, windows.get(target, []))
        suite_peak_idx = peak_indices_for_windows(suite_peaks, windows.get(target, []))
        paper_score = paper_peak_score(paper_signac.matrix, paper_peak_idx, paper_chrom_idx, paper_peak_totals)
        suite_score = suite_peak_score(suite_atac, suite_chrom_idx, suite_peak_idx, suite_peak_totals)
        score_corr = corr_pair(paper_score, suite_score)
        paper_target = strict_target_mask(chromatin_cells, paper_guides, guide_to_target, target)
        suite_target = strict_target_mask(chromatin_cells, suite_guides, guide_to_target, target)
        paper_delta = mean_delta(paper_score, paper_target, paper_ntc_chrom)
        suite_delta = mean_delta(suite_score, suite_target, suite_ntc_chrom)
        paper_rel_change = relative_change_from_log_score(paper_score, paper_target, paper_ntc_chrom)
        suite_rel_change = relative_change_from_log_score(suite_score, suite_target, suite_ntc_chrom)
        paper_auc = auc_bundle(paper_score, paper_target, paper_ntc_chrom)
        suite_auc = auc_bundle(
            suite_score,
            suite_target,
            suite_ntc_chrom,
            orientation=np.sign(paper_auc["signed_auc"]) if np.isfinite(paper_auc["signed_auc"]) else None,
        )
        paper_effect_pass = bool(np.isfinite(paper_rel_change) and abs(paper_rel_change) >= args.effect_min_rel_change)
        suite_effect_pass = bool(np.isfinite(suite_rel_change) and abs(suite_rel_change) >= args.effect_min_rel_change)
        gated_direction_agree = (
            paper_effect_pass
            and suite_effect_pass
            and np.sign(paper_rel_change) == np.sign(suite_rel_change)
        )
        direction_agree = np.sign(paper_delta) == np.sign(suite_delta) if np.isfinite(paper_delta) and np.isfinite(suite_delta) else np.nan
        locus_rows.append(
            {
                "target": target,
                "windows": len(windows.get(target, [])),
                "paper_peaks_in_window": len(paper_peak_idx),
                "suite_peaks_in_window": len(suite_peak_idx),
                "paper_suite_score_pearson": score_corr[0],
                "paper_suite_score_spearman": score_corr[1],
                "paper_target_cells": int(np.sum(paper_target)),
                "suite_target_cells": int(np.sum(suite_target)),
                "paper_ntc_cells": int(np.sum(paper_ntc_chrom)),
                "suite_ntc_cells": int(np.sum(suite_ntc_chrom)),
                "paper_delta": paper_delta,
                "suite_delta": suite_delta,
                "paper_rel_change": paper_rel_change,
                "suite_rel_change": suite_rel_change,
                "paper_auc": paper_auc["auc"],
                "suite_auc": suite_auc["auc"],
                "paper_signed_auc": paper_auc["signed_auc"],
                "suite_signed_auc": suite_auc["signed_auc"],
                "paper_oriented_average_precision": paper_auc["oriented_average_precision"],
                "suite_oriented_average_precision": suite_auc["oriented_average_precision"],
                "auc_direction_agree": (
                    np.sign(paper_auc["signed_auc"]) == np.sign(suite_auc["signed_auc"])
                    if np.isfinite(paper_auc["signed_auc"]) and np.isfinite(suite_auc["signed_auc"])
                    else np.nan
                ),
                "paper_effect_pass": paper_effect_pass,
                "suite_effect_pass": suite_effect_pass,
                "gated_direction_agree": gated_direction_agree,
                "direction_agree": direction_agree,
            }
        )
    locus_targets = pd.DataFrame(locus_rows)
    locus_targets.to_csv(args.output_dir / "target_locus_accessibility_summary.tsv", sep="\t", index=False)

    expr_stats = delta_stats(expr_targets)
    locus_stats = delta_stats(locus_targets)
    expr_gated_stats = gated_direction_stats(expr_targets)
    locus_gated_stats = gated_direction_stats(locus_targets)
    expr_auc_stats = auc_direction_stats(expr_targets)
    locus_auc_stats = auc_direction_stats(locus_targets)
    summary_rows = [
        ("suite_finalized_cells", len(suite_cells)),
        ("paper_arc_filtered_cells", len(paper_cells)),
        ("paper_signac_matrix_cells", len(paper_signac_cells)),
        ("shared_expression_cells", len(expression_cells)),
        ("shared_chromatin_cells", len(chromatin_cells)),
        ("paper_released_guide_call_cells", len(paper_guides)),
        ("shared_guide_call_cells", len(guide_cells)),
        ("paper_signac_macs2_peaks", paper_signac.matrix.shape[0]),
        ("suite_libmacs3_peaks", suite_atac.shape[1]),
        ("common_rna_genes", len(common_genes)),
        ("log1p_total_rna_count_pearson", total_rna_corr[0]),
        ("log1p_total_rna_count_spearman", total_rna_corr[1]),
        ("log1p_rna_pseudobulk_gene_pearson", pb_corr[0]),
        ("log1p_rna_pseudobulk_gene_spearman", pb_corr[1]),
        ("log1p_total_peak_count_pearson", total_peak_corr[0]),
        ("log1p_total_peak_count_spearman", total_peak_corr[1]),
        ("target_expression_direction_agree", expr_stats["agree"]),
        ("target_expression_direction_tested", expr_stats["tested"]),
        ("target_expression_auc_direction_agree", expr_auc_stats["agree"]),
        ("target_expression_auc_direction_tested", expr_auc_stats["tested"]),
        ("target_expression_signed_auc_pearson", expr_auc_stats["pearson"]),
        ("target_expression_signed_auc_spearman", expr_auc_stats["spearman"]),
        ("target_expression_effect_min_rel_change", args.effect_min_rel_change),
        ("target_expression_effect_paper_tested", expr_gated_stats["paper_effect_tested"]),
        ("target_expression_effect_suite_pass_on_paper_effects", expr_gated_stats["suite_effect_pass"]),
        ("target_expression_effect_gated_direction_agree", expr_gated_stats["agree"]),
        ("target_expression_paper_negative", expr_stats["paper_negative"]),
        ("target_expression_suite_negative", expr_stats["suite_negative"]),
        ("target_locus_direction_agree", locus_stats["agree"]),
        ("target_locus_direction_tested", locus_stats["tested"]),
        ("target_locus_auc_direction_agree", locus_auc_stats["agree"]),
        ("target_locus_auc_direction_tested", locus_auc_stats["tested"]),
        ("target_locus_signed_auc_pearson", locus_auc_stats["pearson"]),
        ("target_locus_signed_auc_spearman", locus_auc_stats["spearman"]),
        ("target_locus_effect_min_rel_change", args.effect_min_rel_change),
        ("target_locus_effect_paper_tested", locus_gated_stats["paper_effect_tested"]),
        ("target_locus_effect_suite_pass_on_paper_effects", locus_gated_stats["suite_effect_pass"]),
        ("target_locus_effect_gated_direction_agree", locus_gated_stats["agree"]),
        ("target_locus_paper_negative", locus_stats["paper_negative"]),
        ("target_locus_suite_negative", locus_stats["suite_negative"]),
    ]
    summary = pd.DataFrame(
        [{"metric": key, "value": fmt_num(value) if isinstance(value, float) or value is None else value} for key, value in summary_rows]
    )
    summary.to_csv(args.output_dir / "summary_metrics.tsv", sep="\t", index=False)
    write_biological_scatter(args.output_dir / "biological_scatter.html", expr_targets, locus_targets)

    provenance = {
        "suite_h5mu": str(args.suite_h5mu),
        "suite_atac_mex": str(args.suite_atac_mex) if args.suite_atac_mex is not None else None,
        "paper_arc_h5": str(args.paper_arc_h5),
        "paper_signac_mex": str(args.paper_signac_mex),
        "paper_guide_calls": str(args.paper_guide_calls),
        "guide_ref": str(args.guide_ref),
        "gtf": str(args.gtf),
        "window_bp": args.window_bp,
        "effect_min_rel_change": args.effect_min_rel_change,
        "cell_universe": "suite MuData finalized 12,220 knee cells; 18K candidate MEX not used as analysis universe",
    }
    (args.output_dir / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")

    write_report(
        args.output_dir / "catatac_dmso1_biological_parity_report.md",
        summary,
        peak_overlap,
        guide_metrics,
        expr_targets,
        locus_targets,
    )
    print(f"wrote: {args.output_dir / 'catatac_dmso1_biological_parity_report.md'}")


if __name__ == "__main__":
    main()
