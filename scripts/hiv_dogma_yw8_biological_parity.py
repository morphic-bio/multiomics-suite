#!/usr/bin/env python3
"""YW8 DOGMA-HIV biological parity report for paper baseline vs STAR-suite.

This script intentionally avoids rerunning primary processing. It compares the
completed paper-style CR5/Signac/MACS3 downstream cell set against the completed
STAR four-arm output on shared hash-singlet YW8 barcodes.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np
from scipy.io import mmread
from scipy import sparse
from scipy.stats import pearsonr, spearmanr

try:
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
except ImportError:  # pragma: no cover - plotting is a diagnostic sidecar.
    go = None
    make_subplots = None


DEFAULT_PAPER_CR5_MEX = Path(
    "/data/hiv_dogma_gse239916/cr5_feature_benchmark/"
    "cr5_yw8_arcv1_full_20260615T1748Z/"
    "cr5_yw8_gex_adt_hto_arcv1_full/outs/filtered_feature_bc_matrix"
)
DEFAULT_PAPER_CELLS = Path(
    "/data/hiv_dogma_gse239916/paper_baseline_downstream/"
    "downstream_docker_20260615T1953Z/cr5_cells_after_hto_rna_atac_qc.tsv"
)
DEFAULT_STAR_RNA_MEX = Path(
    "/data/hiv_dogma_gse239916/star_four_arm_full/"
    "mudata_hash_demux_smoke/split_mex/rna"
)
DEFAULT_STAR_PROTEIN_MEX = Path(
    "/data/hiv_dogma_gse239916/star_four_arm_full/"
    "mudata_hash_demux_smoke/hash_demux/protein"
)
DEFAULT_STAR_STATE_MEX = Path(
    "/data/hiv_dogma_gse239916/star_four_arm_full/"
    "mudata_hash_demux_smoke/split_mex/state"
)
DEFAULT_STAR_SINGLET_BARCODES = Path(
    "/data/hiv_dogma_gse239916/star_four_arm_full/"
    "mudata_hash_demux_smoke/hash_demux/singlet_barcodes.tsv"
)
DEFAULT_HIV_DNA = Path("/data/hiv_dogma_gse239916/refs/bc_ATAC_HIV.txt")
DEFAULT_HIV_RNA = Path("/data/hiv_dogma_gse239916/refs/bc_RNA_HIV.txt")
DEFAULT_OUTPUT_DIR = Path(
    "/data/hiv_dogma_gse239916/biological_parity/yw8_20260616"
)


RNA_PROGRAMS: dict[str, list[str]] = {
    "IRF_IFN": [
        "IRF4",
        "IRF7",
        "STAT1",
        "STAT2",
        "ISG15",
        "IFI6",
        "IFI44L",
        "IFIT1",
        "IFIT2",
        "IFIT3",
        "MX1",
        "OAS1",
        "OAS2",
    ],
    "AP1_migration": [
        "FOS",
        "FOSB",
        "JUN",
        "JUNB",
        "JUND",
        "DUSP1",
        "DUSP2",
        "CXCR3",
        "CCR5",
    ],
    "cytotoxic_EOMES": [
        "EOMES",
        "TBX21",
        "GZMB",
        "PRF1",
        "NKG7",
        "GNLY",
        "CCL5",
        "CST7",
    ],
    "cell_death": [
        "BAX",
        "CASP3",
        "FAS",
        "TNFRSF10B",
        "BCL2L11",
        "PMAIP1",
    ],
    "memory_survival_IKZF3": [
        "IKZF3",
        "IL7R",
        "CCR7",
        "SELL",
        "KLF2",
        "TCF7",
    ],
    "Th17_RORC": [
        "RORC",
        "CCR6",
        "IL23R",
        "KLRB1",
    ],
}

RNA_MARKERS = sorted({gene for genes in RNA_PROGRAMS.values() for gene in genes})

PROTEIN_MARKERS = [
    "CD4",
    "PTPRC",
    "CD45RA",
    "CD45RO",
    "CCR7",
    "SELL",
    "IL7R",
    "CCR5",
    "CCR6",
    "CXCR3",
    "TIGIT",
    "PDCD1",
    "CD38",
    "HLA-DR",
    "HLA-DR_DP_DQ",
    "ITGA1",
    "FAS",
    "KLRB1",
    "KLRG1",
]


@dataclass
class Mex:
    matrix: sparse.csr_matrix
    features: list[list[str]]
    barcodes: list[str]


def open_text(path: Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


def read_tsv_lines(path: Path, skip_header: bool = False) -> list[str]:
    out: list[str] = []
    with open_text(path) as handle:
        for i, line in enumerate(handle):
            if skip_header and i == 0:
                continue
            line = line.strip()
            if line:
                out.append(line.split("\t")[0])
    return out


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

    with open_text(features_path) as handle:
        features = [line.rstrip("\n").split("\t") for line in handle]
    with open_text(barcodes_path) as handle:
        barcodes = [line.strip().split("\t")[0] for line in handle if line.strip()]
    matrix = mmread(str(matrix_path)).tocsr()
    return Mex(matrix=matrix, features=features, barcodes=barcodes)


def subset_feature_type(mex: Mex, feature_type: str) -> Mex:
    idx = [i for i, row in enumerate(mex.features) if len(row) > 2 and row[2] == feature_type]
    return Mex(
        matrix=mex.matrix[idx, :].tocsr(),
        features=[mex.features[i] for i in idx],
        barcodes=mex.barcodes,
    )


def remove_hash_features(mex: Mex) -> Mex:
    keep = []
    for i, row in enumerate(mex.features):
        fields = " ".join(row[:2]).lower()
        if re.search(r"\bhashtag[0-9]+", fields):
            continue
        keep.append(i)
    return Mex(
        matrix=mex.matrix[keep, :].tocsr(),
        features=[mex.features[i] for i in keep],
        barcodes=mex.barcodes,
    )


def index_map(values: Iterable[str]) -> dict[str, int]:
    return {value: i for i, value in enumerate(values)}


def feature_indices_by_column(features: list[list[str]], column: int) -> dict[str, list[int]]:
    out: dict[str, list[int]] = {}
    for i, row in enumerate(features):
        if len(row) > column:
            out.setdefault(row[column], []).append(i)
    return out


def dense_selected(
    mex: Mex,
    row_indices: list[int],
    col_indices: list[int],
) -> np.ndarray:
    if not row_indices:
        return np.zeros((0, len(col_indices)), dtype=float)
    return mex.matrix[row_indices, :][:, col_indices].toarray().astype(float)


def library_sizes(mex: Mex, col_indices: list[int]) -> np.ndarray:
    totals = np.asarray(mex.matrix[:, col_indices].sum(axis=0)).ravel().astype(float)
    totals[totals <= 0] = 1.0
    return totals


def log_norm(dense_counts: np.ndarray, lib_sizes: np.ndarray, scale: float = 10000.0) -> np.ndarray:
    if dense_counts.size == 0:
        return dense_counts
    return np.log1p((dense_counts / lib_sizes.reshape(1, -1)) * scale)


def clr_full_protein(mex: Mex, col_indices: list[int], row_indices: list[int]) -> tuple[np.ndarray, list[int]]:
    full = mex.matrix[:, col_indices].toarray().astype(float)
    logged = np.log1p(full)
    logged = logged - logged.mean(axis=0, keepdims=True)
    return logged[row_indices, :], row_indices


def corr_pair(x: np.ndarray, y: np.ndarray) -> tuple[float | None, float | None]:
    mask = np.isfinite(x) & np.isfinite(y)
    x = x[mask]
    y = y[mask]
    if len(x) < 3 or np.nanstd(x) == 0 or np.nanstd(y) == 0:
        return None, None
    return float(pearsonr(x, y).statistic), float(spearmanr(x, y).statistic)


def mean_or_nan(x: np.ndarray) -> float:
    return float(np.mean(x)) if len(x) else math.nan


def read_hiv_table(path: Path, sample_id: str, count_column: str) -> dict[str, int]:
    out: dict[str, int] = {}
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            cell = row["cell"]
            prefix = sample_id + "_"
            if not cell.startswith(prefix):
                continue
            barcode = cell[len(prefix) :]
            out[barcode] = int(row[count_column])
    return out


def state_labels(dna: np.ndarray, rna: np.ndarray) -> np.ndarray:
    labels = np.full(len(dna), "HIV_negative", dtype=object)
    labels[(dna > 0) & (rna == 0)] = "HIV_DNA_only"
    labels[(dna == 0) & (rna > 0)] = "HIV_RNA_only"
    labels[(dna > 0) & (rna > 0)] = "HIV_DNA_RNA"
    return labels


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def format_float(value: object) -> str:
    if value is None:
        return "NA"
    try:
        f = float(value)
    except (TypeError, ValueError):
        return str(value)
    if math.isnan(f):
        return "NA"
    return f"{f:.6f}"


def finite_rows(rows: list[dict[str, object]], x_key: str, y_key: str) -> list[dict[str, object]]:
    out = []
    for row in rows:
        try:
            x = float(row[x_key])
            y = float(row[y_key])
        except (TypeError, ValueError):
            continue
        if math.isfinite(x) and math.isfinite(y):
            out.append(row)
    return out


def scatter_limits(xs: list[float], ys: list[float]) -> tuple[float, float]:
    if not xs or not ys:
        return -1.0, 1.0
    lo = min(xs + ys)
    hi = max(xs + ys)
    if lo == hi:
        pad = max(abs(lo) * 0.1, 0.05)
    else:
        pad = max((hi - lo) * 0.12, 0.02)
    return lo - pad, hi + pad


def add_delta_panel(
    fig,
    rows: list[dict[str, object]],
    *,
    row: int,
    col: int,
    label_key: str,
    show_text: bool = False,
) -> None:
    rows = finite_rows(rows, "paper_hiv_any_delta", "star_hiv_any_delta")
    xs = [float(item["paper_hiv_any_delta"]) for item in rows]
    ys = [float(item["star_hiv_any_delta"]) for item in rows]
    labels = [str(item[label_key]) for item in rows]
    lo, hi = scatter_limits(xs, ys)
    mode = "markers+text" if show_text else "markers"
    fig.add_trace(
        go.Scatter(
            x=xs,
            y=ys,
            text=labels if show_text else None,
            customdata=labels,
            mode=mode,
            textposition="top center",
            marker={"size": 9, "color": "#2563EB", "line": {"width": 0.5, "color": "#1E3A8A"}},
            hovertemplate="%{customdata}<br>paper=%{x:.4f}<br>STAR=%{y:.4f}<extra></extra>",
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
        line={"color": "gray", "dash": "dash", "width": 1},
        row=row,
        col=col,
    )
    fig.add_shape(
        type="line",
        x0=lo,
        y0=0,
        x1=hi,
        y1=0,
        line={"color": "#D1D5DB", "dash": "dot", "width": 1},
        row=row,
        col=col,
    )
    fig.add_shape(
        type="line",
        x0=0,
        y0=lo,
        x1=0,
        y1=hi,
        line={"color": "#D1D5DB", "dash": "dot", "width": 1},
        row=row,
        col=col,
    )
    fig.update_xaxes(range=[lo, hi], title_text="paper HIV-any delta", zeroline=True, row=row, col=col)
    fig.update_yaxes(range=[lo, hi], title_text="STAR HIV-any delta", zeroline=True, row=row, col=col)


def write_biological_scatter(
    out: Path,
    program_rows: list[dict[str, object]],
    marker_rows: list[dict[str, object]],
    protein_rows: list[dict[str, object]],
) -> None:
    if go is None or make_subplots is None:
        out.with_suffix(".SKIPPED.txt").write_text("plotly is not installed\n")
        return

    fig = make_subplots(
        rows=1,
        cols=3,
        subplot_titles=(
            "RNA programs",
            "RNA markers",
            "ADT/protein markers",
        ),
        horizontal_spacing=0.10,
    )
    add_delta_panel(fig, program_rows, row=1, col=1, label_key="program", show_text=True)
    add_delta_panel(fig, marker_rows, row=1, col=2, label_key="marker")
    add_delta_panel(fig, protein_rows, row=1, col=3, label_key="marker")
    fig.update_layout(
        template="plotly_white",
        width=1500,
        height=520,
        showlegend=False,
        title="DOGMA-HIV YW8 biological paper-vs-suite scatter",
        margin={"l": 70, "r": 30, "t": 90, "b": 60},
    )
    fig.write_html(str(out), include_plotlyjs="cdn")
    try:
        fig.write_image(str(out.with_suffix(".png")), scale=2)
    except Exception as exc:  # pragma: no cover - depends on local kaleido/chrome.
        out.with_suffix(".PNG_SKIPPED.txt").write_text(f"{exc}\n")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paper-cr5-mex", type=Path, default=DEFAULT_PAPER_CR5_MEX)
    parser.add_argument("--paper-cells", type=Path, default=DEFAULT_PAPER_CELLS)
    parser.add_argument("--star-rna-mex", type=Path, default=DEFAULT_STAR_RNA_MEX)
    parser.add_argument("--star-protein-mex", type=Path, default=DEFAULT_STAR_PROTEIN_MEX)
    parser.add_argument("--star-state-mex", type=Path, default=DEFAULT_STAR_STATE_MEX)
    parser.add_argument("--star-singlet-barcodes", type=Path, default=DEFAULT_STAR_SINGLET_BARCODES)
    parser.add_argument("--hiv-dna-table", type=Path, default=DEFAULT_HIV_DNA)
    parser.add_argument("--hiv-rna-table", type=Path, default=DEFAULT_HIV_RNA)
    parser.add_argument("--sample-id", default="YW8")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser


def main() -> int:
    args = build_parser().parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    paper_all = read_mex(args.paper_cr5_mex)
    paper_rna = subset_feature_type(paper_all, "Gene Expression")
    paper_protein = remove_hash_features(subset_feature_type(paper_all, "Antibody Capture"))
    star_rna = read_mex(args.star_rna_mex)
    star_protein = read_mex(args.star_protein_mex)
    star_state = read_mex(args.star_state_mex)

    paper_cells = set(read_tsv_lines(args.paper_cells))
    star_singlets = set(read_tsv_lines(args.star_singlet_barcodes))
    shared_cells = sorted(
        paper_cells
        & star_singlets
        & set(paper_rna.barcodes)
        & set(star_rna.barcodes)
        & set(paper_protein.barcodes)
        & set(star_protein.barcodes)
        & set(star_state.barcodes)
    )
    if not shared_cells:
        raise SystemExit("No shared cells found for biological parity report")

    with open(args.output_dir / "shared_cells.tsv", "w") as handle:
        for barcode in shared_cells:
            handle.write(barcode + "\n")

    paper_col = [index_map(paper_rna.barcodes)[bc] for bc in shared_cells]
    star_rna_col = [index_map(star_rna.barcodes)[bc] for bc in shared_cells]
    paper_protein_col = [index_map(paper_protein.barcodes)[bc] for bc in shared_cells]
    star_protein_col = [index_map(star_protein.barcodes)[bc] for bc in shared_cells]
    star_state_col = [index_map(star_state.barcodes)[bc] for bc in shared_cells]

    dna_table = read_hiv_table(args.hiv_dna_table, args.sample_id, "copies")
    rna_table = read_hiv_table(args.hiv_rna_table, args.sample_id, "Copies")
    paper_dna = np.array([dna_table.get(bc, 0) for bc in shared_cells], dtype=float)
    paper_rna_hiv = np.array([rna_table.get(bc, 0) for bc in shared_cells], dtype=float)

    state_feature_index = feature_indices_by_column(star_state.features, 0)
    star_dna = dense_selected(star_state, state_feature_index["HIV_DNA"], star_state_col).ravel()
    star_rna_hiv = dense_selected(star_state, state_feature_index["HIV_RNA"], star_state_col).ravel()
    states = state_labels(paper_dna, paper_rna_hiv)

    state_rows = []
    for label in ["HIV_negative", "HIV_DNA_only", "HIV_RNA_only", "HIV_DNA_RNA"]:
        mask = states == label
        state_rows.append(
            {
                "state": label,
                "n_shared_cells": int(mask.sum()),
                "paper_hiv_dna_positive": int(((paper_dna > 0) & mask).sum()),
                "paper_hiv_rna_positive": int(((paper_rna_hiv > 0) & mask).sum()),
                "star_hiv_dna_positive": int(((star_dna > 0) & mask).sum()),
                "star_hiv_rna_positive": int(((star_rna_hiv > 0) & mask).sum()),
            }
        )
    write_tsv(
        args.output_dir / "hiv_state_counts.tsv",
        state_rows,
        [
            "state",
            "n_shared_cells",
            "paper_hiv_dna_positive",
            "paper_hiv_rna_positive",
            "star_hiv_dna_positive",
            "star_hiv_rna_positive",
        ],
    )

    hiv_parity = [
        {
            "feature": "HIV_DNA",
            "n_shared_cells": len(shared_cells),
            "exact_count_matches": int(np.sum(paper_dna == star_dna)),
            "different_count_entries": int(np.sum(paper_dna != star_dna)),
            "paper_positive_cells": int(np.sum(paper_dna > 0)),
            "star_positive_cells": int(np.sum(star_dna > 0)),
            "paper_total_copies": int(np.sum(paper_dna)),
            "star_total_copies": int(np.sum(star_dna)),
        },
        {
            "feature": "HIV_RNA",
            "n_shared_cells": len(shared_cells),
            "exact_count_matches": int(np.sum(paper_rna_hiv == star_rna_hiv)),
            "different_count_entries": int(np.sum(paper_rna_hiv != star_rna_hiv)),
            "paper_positive_cells": int(np.sum(paper_rna_hiv > 0)),
            "star_positive_cells": int(np.sum(star_rna_hiv > 0)),
            "paper_total_copies": int(np.sum(paper_rna_hiv)),
            "star_total_copies": int(np.sum(star_rna_hiv)),
        },
    ]
    write_tsv(
        args.output_dir / "hiv_state_parity.tsv",
        hiv_parity,
        [
            "feature",
            "n_shared_cells",
            "exact_count_matches",
            "different_count_entries",
            "paper_positive_cells",
            "star_positive_cells",
            "paper_total_copies",
            "star_total_copies",
        ],
    )

    # RNA marker and program scores.
    paper_gene = feature_indices_by_column(paper_rna.features, 1)
    star_gene = feature_indices_by_column(star_rna.features, 1)
    paper_lib = library_sizes(paper_rna, paper_col)
    star_lib = library_sizes(star_rna, star_rna_col)

    def rna_score(mex: Mex, genes: list[str], col_idx: list[int], lib: np.ndarray, gene_map: dict[str, list[int]]):
        rows = []
        used = []
        for gene in genes:
            indices = gene_map.get(gene, [])
            if indices:
                rows.extend(indices)
                used.append(gene)
        vals = log_norm(dense_selected(mex, rows, col_idx), lib)
        if vals.shape[0] == 0:
            return np.full(len(col_idx), np.nan), []
        return np.nanmean(vals, axis=0), used

    negative = states == "HIV_negative"
    hiv_any = states != "HIV_negative"
    dna_only = states == "HIV_DNA_only"
    rna_positive = (states == "HIV_RNA_only") | (states == "HIV_DNA_RNA")

    program_rows = []
    program_scores: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for name, genes in RNA_PROGRAMS.items():
        paper_score, paper_used = rna_score(paper_rna, genes, paper_col, paper_lib, paper_gene)
        star_score, star_used = rna_score(star_rna, genes, star_rna_col, star_lib, star_gene)
        pearson, spearman = corr_pair(paper_score, star_score)
        paper_any_delta = mean_or_nan(paper_score[hiv_any]) - mean_or_nan(paper_score[negative])
        star_any_delta = mean_or_nan(star_score[hiv_any]) - mean_or_nan(star_score[negative])
        paper_rna_delta = mean_or_nan(paper_score[rna_positive]) - mean_or_nan(paper_score[negative])
        star_rna_delta = mean_or_nan(star_score[rna_positive]) - mean_or_nan(star_score[negative])
        paper_dna_delta = mean_or_nan(paper_score[dna_only]) - mean_or_nan(paper_score[negative])
        star_dna_delta = mean_or_nan(star_score[dna_only]) - mean_or_nan(star_score[negative])
        program_rows.append(
            {
                "program": name,
                "paper_genes_used": ",".join(paper_used),
                "star_genes_used": ",".join(star_used),
                "n_shared_cells": len(shared_cells),
                "paper_star_pearson": pearson,
                "paper_star_spearman": spearman,
                "paper_hiv_any_delta": paper_any_delta,
                "star_hiv_any_delta": star_any_delta,
                "hiv_any_direction_agree": (
                    np.sign(paper_any_delta) == np.sign(star_any_delta)
                    if np.isfinite(paper_any_delta) and np.isfinite(star_any_delta)
                    else False
                ),
                "paper_hiv_rna_positive_delta": paper_rna_delta,
                "star_hiv_rna_positive_delta": star_rna_delta,
                "hiv_rna_positive_direction_agree": (
                    np.sign(paper_rna_delta) == np.sign(star_rna_delta)
                    if np.isfinite(paper_rna_delta) and np.isfinite(star_rna_delta)
                    else False
                ),
                "paper_hiv_dna_only_delta": paper_dna_delta,
                "star_hiv_dna_only_delta": star_dna_delta,
                "hiv_dna_only_direction_agree": (
                    np.sign(paper_dna_delta) == np.sign(star_dna_delta)
                    if np.isfinite(paper_dna_delta) and np.isfinite(star_dna_delta)
                    else False
                ),
            }
        )
        program_scores[name] = (paper_score, star_score)

    write_tsv(
        args.output_dir / "rna_program_summary.tsv",
        program_rows,
        [
            "program",
            "paper_genes_used",
            "star_genes_used",
            "n_shared_cells",
            "paper_star_pearson",
            "paper_star_spearman",
            "paper_hiv_any_delta",
            "star_hiv_any_delta",
            "hiv_any_direction_agree",
            "paper_hiv_rna_positive_delta",
            "star_hiv_rna_positive_delta",
            "hiv_rna_positive_direction_agree",
            "paper_hiv_dna_only_delta",
            "star_hiv_dna_only_delta",
            "hiv_dna_only_direction_agree",
        ],
    )

    marker_rows = []
    for gene in RNA_MARKERS:
        paper_score, _ = rna_score(paper_rna, [gene], paper_col, paper_lib, paper_gene)
        star_score, _ = rna_score(star_rna, [gene], star_rna_col, star_lib, star_gene)
        if np.all(~np.isfinite(paper_score)) or np.all(~np.isfinite(star_score)):
            continue
        pearson, spearman = corr_pair(paper_score, star_score)
        paper_delta = mean_or_nan(paper_score[hiv_any]) - mean_or_nan(paper_score[negative])
        star_delta = mean_or_nan(star_score[hiv_any]) - mean_or_nan(star_score[negative])
        marker_rows.append(
            {
                "marker": gene,
                "paper_star_pearson": pearson,
                "paper_star_spearman": spearman,
                "paper_hiv_any_delta": paper_delta,
                "star_hiv_any_delta": star_delta,
                "hiv_any_direction_agree": (
                    np.sign(paper_delta) == np.sign(star_delta)
                    if np.isfinite(paper_delta) and np.isfinite(star_delta)
                    else False
                ),
                "paper_mean_negative": mean_or_nan(paper_score[negative]),
                "paper_mean_hiv_any": mean_or_nan(paper_score[hiv_any]),
                "star_mean_negative": mean_or_nan(star_score[negative]),
                "star_mean_hiv_any": mean_or_nan(star_score[hiv_any]),
            }
        )

    write_tsv(
        args.output_dir / "rna_marker_summary.tsv",
        marker_rows,
        [
            "marker",
            "paper_star_pearson",
            "paper_star_spearman",
            "paper_hiv_any_delta",
            "star_hiv_any_delta",
            "hiv_any_direction_agree",
            "paper_mean_negative",
            "paper_mean_hiv_any",
            "star_mean_negative",
            "star_mean_hiv_any",
        ],
    )

    # Protein marker scores on common protein feature IDs, using per-cell CLR.
    paper_protein_ids = feature_indices_by_column(paper_protein.features, 0)
    star_protein_ids = feature_indices_by_column(star_protein.features, 0)
    common_protein_ids = sorted(set(paper_protein_ids) & set(star_protein_ids))
    paper_common_rows = [paper_protein_ids[x][0] for x in common_protein_ids]
    star_common_rows = [star_protein_ids[x][0] for x in common_protein_ids]
    paper_clr, _ = clr_full_protein(paper_protein, paper_protein_col, paper_common_rows)
    star_clr, _ = clr_full_protein(star_protein, star_protein_col, star_common_rows)
    id_to_common_index = {feature_id: i for i, feature_id in enumerate(common_protein_ids)}

    protein_rows = []
    for marker in PROTEIN_MARKERS:
        if marker not in id_to_common_index:
            continue
        i = id_to_common_index[marker]
        paper_score = paper_clr[i, :]
        star_score = star_clr[i, :]
        pearson, spearman = corr_pair(paper_score, star_score)
        paper_delta = mean_or_nan(paper_score[hiv_any]) - mean_or_nan(paper_score[negative])
        star_delta = mean_or_nan(star_score[hiv_any]) - mean_or_nan(star_score[negative])
        protein_rows.append(
            {
                "marker": marker,
                "paper_star_pearson": pearson,
                "paper_star_spearman": spearman,
                "paper_hiv_any_delta": paper_delta,
                "star_hiv_any_delta": star_delta,
                "hiv_any_direction_agree": (
                    np.sign(paper_delta) == np.sign(star_delta)
                    if np.isfinite(paper_delta) and np.isfinite(star_delta)
                    else False
                ),
                "paper_mean_negative": mean_or_nan(paper_score[negative]),
                "paper_mean_hiv_any": mean_or_nan(paper_score[hiv_any]),
                "star_mean_negative": mean_or_nan(star_score[negative]),
                "star_mean_hiv_any": mean_or_nan(star_score[hiv_any]),
            }
        )

    write_tsv(
        args.output_dir / "protein_marker_summary.tsv",
        protein_rows,
        [
            "marker",
            "paper_star_pearson",
            "paper_star_spearman",
            "paper_hiv_any_delta",
            "star_hiv_any_delta",
            "hiv_any_direction_agree",
            "paper_mean_negative",
            "paper_mean_hiv_any",
            "star_mean_negative",
            "star_mean_hiv_any",
        ],
    )

    inputs = {
        "paper_cr5_mex": str(args.paper_cr5_mex),
        "paper_cells": str(args.paper_cells),
        "star_rna_mex": str(args.star_rna_mex),
        "star_protein_mex": str(args.star_protein_mex),
        "star_state_mex": str(args.star_state_mex),
        "star_singlet_barcodes": str(args.star_singlet_barcodes),
        "hiv_dna_table": str(args.hiv_dna_table),
        "hiv_rna_table": str(args.hiv_rna_table),
        "sample_id": args.sample_id,
    }
    with open(args.output_dir / "inputs.json", "w") as handle:
        json.dump(inputs, handle, indent=2, sort_keys=True)

    summary_rows = [
        {"item": "paper_downstream_cells", "value": len(paper_cells)},
        {"item": "star_hash_singlets", "value": len(star_singlets)},
        {"item": "shared_biological_parity_cells", "value": len(shared_cells)},
        {"item": "shared_hiv_dna_positive", "value": int(np.sum(paper_dna > 0))},
        {"item": "shared_hiv_rna_positive", "value": int(np.sum(paper_rna_hiv > 0))},
        {"item": "shared_hiv_any_positive", "value": int(np.sum(hiv_any))},
        {"item": "hiv_state_exact_dna", "value": int(np.sum(paper_dna == star_dna)) == len(shared_cells)},
        {"item": "hiv_state_exact_rna", "value": int(np.sum(paper_rna_hiv == star_rna_hiv)) == len(shared_cells)},
        {
            "item": "rna_program_direction_agree_hiv_any",
            "value": f"{sum(bool(r['hiv_any_direction_agree']) for r in program_rows)}/{len(program_rows)}",
        },
        {
            "item": "protein_marker_direction_agree_hiv_any",
            "value": f"{sum(bool(r['hiv_any_direction_agree']) for r in protein_rows)}/{len(protein_rows)}",
        },
    ]
    write_tsv(args.output_dir / "summary.tsv", summary_rows, ["item", "value"])
    write_biological_scatter(args.output_dir / "biological_scatter.html", program_rows, marker_rows, protein_rows)

    top_programs = sorted(
        program_rows,
        key=lambda r: -abs(float(r["paper_hiv_any_delta"])) if np.isfinite(float(r["paper_hiv_any_delta"])) else 0,
    )
    report = []
    report.append("# DOGMA-HIV YW8 Biological Parity Report\n")
    report.append("Scope: shared-cell biological comparison between the paper-style CR5/Signac/MACS3 downstream cell basis and the STAR four-arm hash-singlet output.\n")
    report.append("This is a YW8 smoke-level biological parity check, not a full all-sample reproduction of the paper's WNN clustering or MACS3 motif/chromVAR analysis.\n")
    report.append("## Cell And HIV State Parity\n")
    report.append(f"- Paper downstream cells: `{len(paper_cells)}`\n")
    report.append(f"- STAR hash singlets: `{len(star_singlets)}`\n")
    report.append(f"- Shared parity cells: `{len(shared_cells)}`\n")
    report.append(f"- Shared HIV DNA+ cells: `{int(np.sum(paper_dna > 0))}`\n")
    report.append(f"- Shared HIV RNA+ cells: `{int(np.sum(paper_rna_hiv > 0))}`\n")
    report.append(f"- Shared HIV any+ cells: `{int(np.sum(hiv_any))}`\n")
    report.append(f"- STAR table-backed HIV DNA exact on shared cells: `{int(np.sum(paper_dna == star_dna)) == len(shared_cells)}`\n")
    report.append(f"- STAR table-backed HIV RNA exact on shared cells: `{int(np.sum(paper_rna_hiv == star_rna_hiv)) == len(shared_cells)}`\n")
    report.append("\n## RNA Program Summary\n")
    report.append("| program | Pearson | Spearman | paper HIV-any delta | STAR HIV-any delta | direction |\n")
    report.append("|---|---:|---:|---:|---:|---|\n")
    for row in program_rows:
        report.append(
            "| {program} | {pearson} | {spearman} | {paper_delta} | {star_delta} | {direction} |\n".format(
                program=row["program"],
                pearson=format_float(row["paper_star_pearson"]),
                spearman=format_float(row["paper_star_spearman"]),
                paper_delta=format_float(row["paper_hiv_any_delta"]),
                star_delta=format_float(row["star_hiv_any_delta"]),
                direction="agree" if row["hiv_any_direction_agree"] else "discordant",
            )
        )
    report.append("\n## Top Paper HIV-Associated RNA Programs\n")
    report.append("| program | paper HIV-any delta | STAR HIV-any delta | direction |\n")
    report.append("|---|---:|---:|---|\n")
    for row in top_programs[:5]:
        report.append(
            "| {program} | {paper_delta} | {star_delta} | {direction} |\n".format(
                program=row["program"],
                paper_delta=format_float(row["paper_hiv_any_delta"]),
                star_delta=format_float(row["star_hiv_any_delta"]),
                direction="agree" if row["hiv_any_direction_agree"] else "discordant",
            )
        )
    report.append("\n## Protein Marker Summary\n")
    report.append("| marker | Pearson | Spearman | paper HIV-any delta | STAR HIV-any delta | direction |\n")
    report.append("|---|---:|---:|---:|---:|---|\n")
    for row in protein_rows:
        report.append(
            "| {marker} | {pearson} | {spearman} | {paper_delta} | {star_delta} | {direction} |\n".format(
                marker=row["marker"],
                pearson=format_float(row["paper_star_pearson"]),
                spearman=format_float(row["paper_star_spearman"]),
                paper_delta=format_float(row["paper_hiv_any_delta"]),
                star_delta=format_float(row["star_hiv_any_delta"]),
                direction="agree" if row["hiv_any_direction_agree"] else "discordant",
            )
        )
    report.append("\n## Interpretation\n")
    report.append("- HIV DNA/RNA identity is the strongest parity target because STAR imports the same author tables through the fourth feature arm.\n")
    report.append("- RNA program scores test whether STAR GeneFull and paper CR5 Gene counts preserve the same infected-cell biology on matched barcodes.\n")
    report.append("- Protein marker scores test whether STAR ADT assignment preserves the same surface-state trends on matched barcodes.\n")
    report.append("- Scatter diagnostic: `biological_scatter.html` and `biological_scatter.png` when static export is available.\n")
    report.append("- Full ATAC biological parity still requires all-sample MACS3 peak recall plus motif/chromVAR/HOMER summaries; this YW8 smoke records the matched-cell RNA/protein/HIV layer first.\n")
    with open(args.output_dir / "biological_parity_report.md", "w") as handle:
        handle.writelines(report)

    print(f"Wrote biological parity report to {args.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
