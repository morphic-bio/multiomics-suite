#!/usr/bin/env python3
"""Measure DOGMA-plex marker/enhancer directions and supplied LFC dose trends.

Enhancer coordinates must be supplied as GRCh38 BED with a fourth-column name.
This reports donor-specific normalized pseudobulk effects, not the preprint's
MoCAVI-adjusted effect estimates. Optional --lfc-table consumes independently
estimated, linked effects (dose, feature, condition, rna_lfc, atac_lfc,
protein_lfc) and reports squared Pearson correlations by dose and feature.
Neither an exploratory direction nor an R² trend certifies G5 by itself.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from compare_hiv_dogma_arc_counts import pearson, parse_peak_id

PROGRAMS = {
    "BET": ["FOXP1", "LEF1", "TCF7"],
    "HDAC": ["IFNG", "GZMB", "PRF1", "HAVCR2"],
}
COMPOUNDS = {
    "ABBV-744": "BET",
    "CC-90010": "BET",
    "tacedinaline": "HDAC",
    "NKL 22": "HDAC",
}
DOSES = ["10nM", "100nM", "1uM", "10uM"]


def feature_index(adata, label):
    candidates = np.asarray(adata.var_names.astype(str)) == label
    for key in ("gene_symbols", "feature_names", "name"):
        if key in adata.var:
            candidates |= adata.var[key].astype(str).to_numpy() == label
    indices = np.flatnonzero(candidates)
    if len(indices) > 1:
        raise ValueError(f"Ambiguous feature label: {label}")
    return int(indices[0]) if len(indices) else None


def effect(counts, total, treated, control):
    # CPM of summed raw molecules preserves a defined pseudobulk denominator.
    t = 1e6 * counts[treated].sum() / max(float(total[treated].sum()), 1)
    c = 1e6 * counts[control].sum() / max(float(total[control].sum()), 1)
    return float(np.log2((t + 1) / (c + 1))), float(t), float(c)


def dose_trends(table):
    required = {"dose", "feature", "condition", "rna_lfc", "atac_lfc", "protein_lfc"}
    if not required <= set(table):
        raise ValueError(f"LFC table requires {sorted(required)}")
    if table.duplicated(["dose", "feature", "condition"]).any():
        raise ValueError("Duplicate linked LFC observations")
    result = []
    for (dose, feature), group in table.groupby(["dose", "feature"], observed=True):
        for x, y in (("atac_lfc", "rna_lfc"), ("rna_lfc", "protein_lfc")):
            values = group[[x, y]].apply(pd.to_numeric, errors="raise").dropna()
            r = (
                pearson(values[x].to_numpy(), values[y].to_numpy())
                if len(values) >= 3
                else None
            )
            result.append(
                {
                    "dose": dose,
                    "feature": feature,
                    "relationship": f"{x}->{y}",
                    "n_conditions": len(values),
                    "r2": r * r if r is not None else None,
                }
            )
    frame = pd.DataFrame(result)
    medians = (
        frame.groupby(["dose", "relationship"], observed=True)["r2"]
        .median()
        .reset_index()
        if len(frame)
        else pd.DataFrame()
    )
    return frame, medians


def main():
    import mudata as md

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5mu", type=Path, required=True)
    parser.add_argument(
        "--regions-bed",
        type=Path,
        required=True,
        help="GRCh38 CaRE1/CaRE4 and activation enhancer intervals, with names",
    )
    parser.add_argument(
        "--gene-peak-links",
        type=Path,
        help="TSV: gene, peak_id; curated links for program accessibility",
    )
    parser.add_argument("--lfc-table", type=Path)
    parser.add_argument("--min-cells", type=int, default=20)
    parser.add_argument("--flat-log2fc", type=float, default=0.2)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    if args.min_cells < 1 or args.flat_log2fc < 0:
        parser.error("Invalid minimum cells or flat effect tolerance")
    m = md.read_h5mu(args.h5mu)
    required = {
        "condition_status",
        "compound",
        "dose",
        "donor",
        "condition_class",
        "lane",
    }
    if not required <= set(m.obs):
        raise ValueError(f"Missing decoded obs: {required - set(m.obs)}")
    args.output_dir.mkdir(parents=True, exist_ok=False)
    obs = m.obs
    assigned = obs["condition_status"].eq("assigned").to_numpy()
    signals, totals = {}, {}
    for mod in ("rna", "protein", "atac"):
        a = m.mod[mod][obs.index]
        matrix = a.layers.get("counts", a.X)
        totals[mod] = np.asarray(matrix.sum(axis=1)).ravel()
        if mod != "atac":
            labels = (
                ["ENSG00000134460", *sum(PROGRAMS.values(), [])]
                if mod == "rna"
                else ["surface_A0085_CD25"]
            )
            for label in labels:
                idx = feature_index(a, label)
                if idx is not None:
                    signals[(mod, label)] = np.asarray(
                        matrix[:, idx].toarray()
                        if sparse.issparse(matrix)
                        else matrix[:, idx]
                    ).ravel()
    atac = m.mod["atac"][obs.index]
    matrix = atac.layers.get("counts", atac.X)
    intervals = [parse_peak_id(str(name)) for name in atac.var_names]
    regions = pd.read_csv(args.regions_bed, sep="\t", header=None, comment="#")
    if regions.shape[1] < 4 or regions[3].duplicated().any():
        raise ValueError("Regions BED requires unique fourth-column names")
    if not {"CaRE1", "CaRE4"} <= set(regions[3]):
        raise ValueError("Regions BED must include CaRE1 and CaRE4")
    region_peak_counts = {}
    for row in regions.itertuples(index=False, name=None):
        chrom, start, end, name = row[:4]
        if int(start) < 0 or int(end) <= int(start):
            raise ValueError(f"Invalid region: {row}")
        keep = [
            i
            for i, peak in enumerate(intervals)
            if peak and peak[0] == chrom and peak[1] < int(end) and peak[2] > int(start)
        ]
        region_peak_counts[str(name)] = len(keep)
        if keep:
            signals[("atac", str(name))] = np.asarray(
                matrix[:, keep].sum(axis=1)
            ).ravel()
    if args.gene_peak_links:
        links = pd.read_csv(args.gene_peak_links, sep="\t")
        if (
            not {"gene", "peak_id"} <= set(links)
            or links.duplicated(["gene", "peak_id"]).any()
        ):
            raise ValueError("Gene-peak links require unique gene/peak_id pairs")
        for gene in sum(PROGRAMS.values(), []):
            ids = links.loc[links["gene"].eq(gene), "peak_id"].tolist()
            if ids:
                idx = atac.var_names.get_indexer(ids)
                if (idx < 0).any():
                    raise ValueError(f"Linked peaks absent from screen: {gene}")
                signals[("atac", gene)] = np.asarray(matrix[:, idx].sum(axis=1)).ravel()
    rows = []
    for donor in sorted(obs["donor"].dropna().unique()):
        control = (
            assigned
            & obs["donor"].eq(donor).to_numpy()
            & obs["condition_class"].eq("vehicle_stim").to_numpy()
        )
        for compound, family in COMPOUNDS.items():
            for dose in DOSES:
                treated = (
                    assigned
                    & obs["donor"].eq(donor).to_numpy()
                    & obs["compound"].eq(compound).to_numpy()
                    & obs["dose"].eq(dose).to_numpy()
                )
                for (mod, feature), counts in signals.items():
                    row = {
                        "compound": compound,
                        "family": family,
                        "dose": dose,
                        "donor": donor,
                        "modality": mod,
                        "feature": feature,
                        "treated_cells": int(treated.sum()),
                        "control_cells": int(control.sum()),
                    }
                    if min(row["treated_cells"], row["control_cells"]) < args.min_cells:
                        row.update(
                            status="insufficient_cells",
                            log2fc=None,
                            direction="unmeasured",
                        )
                    else:
                        lfc, t, c = effect(counts, totals[mod], treated, control)
                        row.update(
                            status="measured",
                            log2fc=lfc,
                            treated_cpm=t,
                            control_cpm=c,
                            direction="up"
                            if lfc > args.flat_log2fc
                            else ("down" if lfc < -args.flat_log2fc else "flat"),
                        )
                    rows.append(row)
    pd.DataFrame(rows).to_csv(
        args.output_dir / "marker_enhancer_effects.tsv", sep="\t", index=False
    )
    if args.lfc_table:
        r2, medians = dose_trends(pd.read_csv(args.lfc_table, sep="\t"))
        r2.to_csv(args.output_dir / "linked_lfc_r2.tsv", sep="\t", index=False)
        medians.to_csv(args.output_dir / "dose_r2_medians.tsv", sep="\t", index=False)
    summary = {
        "analysis": "exploratory normalized pseudobulk directions; not MoCAVI reproduction",
        "G5": "not_certified",
        "lanes": sorted(int(x) for x in obs["lane"].dropna().unique()),
        "assigned_cells": int(assigned.sum()),
        "region_peak_counts": region_peak_counts,
        "missing_signals": [
            label
            for mod, label in (
                ("rna", "ENSG00000134460"),
                ("protein", "surface_A0085_CD25"),
            )
            if (mod, label) not in signals
        ],
        "rna_umi_median": float(np.median(totals["rna"])),
        "regions_sha256": hashlib.sha256(args.regions_bed.read_bytes()).hexdigest(),
        "atac_measure": "whole union-peak counts overlapping each region; not base-level fragment coverage",
        "flat_log2fc": args.flat_log2fc,
        "lfc_table": str(args.lfc_table or ""),
    }
    (args.output_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
