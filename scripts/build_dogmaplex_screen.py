#!/usr/bin/env python3
"""Call one screen peak set, recount lanes, then concatenate MuData safely.

The JSON lane manifest is a list of {lane, h5mu, sidecar}. A pre-recounted
manifest may instead provide {lane, h5mu, atac_mex}, with --union-peaks.
ATAC evidence remains an engine-owned AEV1 format; this adapter only merges
its sorted records without changing coordinates, multiplicities, or barcodes.
"""
from __future__ import annotations

import argparse
import hashlib
import heapq
import json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]

import struct
import subprocess

HEADER = struct.Struct("<4sIIIIIQ")
RECORD = struct.Struct("<iiiIQ")
PEAK_METRICS = {
    "atac_inpeak",
    "atac_npeaks",
    "atac_peak_region_fragments",
    "atac_peak_region_cutsites",
    "atac_peak_fraction",
    "atac_frip",
}


def sidecar_header(path):
    with path.open("rb") as stream:
        data = stream.read(HEADER.size)
    if len(data) != HEADER.size:
        raise ValueError(f"Truncated sidecar header: {path}")
    header = list(HEADER.unpack(data))
    if header[:3] != [b"AEV1", 1, 24] or not 1 <= header[3] <= 32 or header[5] != 0:
        raise ValueError(f"Unsupported AEV1 sidecar: {path}")
    size = path.stat().st_size - HEADER.size
    count, remainder = divmod(size, RECORD.size)
    if remainder or header[-1] not in (0, count):
        raise ValueError(f"Sidecar size/header mismatch: {path}")
    header[-1] = count
    return header


def sidecar_records(path):
    header = sidecar_header(path)
    previous = None
    with path.open("rb") as stream:
        stream.seek(HEADER.size)
        for _ in range(header[-1]):
            data = stream.read(RECORD.size)
            if len(data) != RECORD.size:
                raise ValueError(f"Truncated sidecar: {path}")
            record = RECORD.unpack(data)
            key = record[:2]
            if (
                record[0] < 0
                or record[0] >= header[4]
                or record[1] < 0
                or record[2] <= record[1]
                or record[3] == 0
            ):
                raise ValueError(f"Invalid AEV1 record in {path}: {record}")
            if previous is not None and key < previous:
                raise ValueError(f"Sidecar is not coordinate sorted: {path}")
            previous = key
            yield record


def merge_sidecars(paths, output):
    if not paths:
        raise ValueError("No lane sidecars")
    headers = [sidecar_header(path) for path in paths]
    chroms = [Path(str(path) + ".chroms.tsv").read_bytes() for path in paths]
    if any(h[:-1] != headers[0][:-1] for h in headers) or any(
        c != chroms[0] for c in chroms
    ):
        raise ValueError(
            "Lane sidecar schemas and chromosome dictionaries must match exactly"
        )
    header = headers[0].copy()
    header[-1] = sum(h[-1] for h in headers)
    with output.open("xb") as stream:
        stream.write(HEADER.pack(*header))
        for record in heapq.merge(
            *(sidecar_records(path) for path in paths), key=lambda r: r[:2]
        ):
            stream.write(RECORD.pack(*record))
    Path(str(output) + ".chroms.tsv").write_bytes(chroms[0])


def assemble(lanes, peaks, output):
    import anndata as ad
    import mudata as md
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
    from scipy.io import mmread
    from build_multiome_mudata import read_mex_as_anndata, reindex_anndata_obs
    from compare_atac_peak_intervals import load

    peak_ids = [f"{chrom}:{start}-{end}" for chrom, start, end in load(peaks)]
    if not peak_ids:
        raise ValueError("Screen peak set is empty")
    by_mod, observations, feature_sets, layer_sets = {}, [], {}, {}
    seen_lanes = set()
    expected_mods = None
    for lane in lanes:
        number = int(lane["lane"])
        if number in seen_lanes or not 1 <= number <= 28:
            raise ValueError(f"Duplicate or invalid lane: {number}")
        seen_lanes.add(number)
        m = md.read_h5mu(lane["h5mu"])
        required = {"rna", "atac", "protein", "hash", "celltag"}
        if not required <= set(m.mod) or "condition_status" not in m.obs:
            raise ValueError(
                f"Lane {number} lacks five-arm modalities/decoded conditions"
            )
        if expected_mods is None:
            expected_mods = set(m.mod)
        if set(m.mod) != expected_mods:
            raise ValueError("Lane modality sets differ")
        original = pd.Index(m.obs_names)
        # Lane outputs may contain -1 GEM suffixes; normalize before the fixed-peak join.
        canonical = pd.Index([str(b).removesuffix("-1") for b in original])
        if not canonical.is_unique:
            raise ValueError("Duplicate normalized lane barcodes")
        fixed = read_mex_as_anndata(
            Path(lane["atac_mex"]), "atac", True, ad, pd, sp, mmread
        )
        if set(fixed.var_names) != set(peak_ids):
            raise ValueError(
                f"Lane {number} ATAC features do not match the screen peak set"
            )
        fixed = fixed[:, peak_ids].copy()
        fixed = reindex_anndata_obs(fixed, canonical, "atac", ad, pd, sp, np)
        # Preserve ATAC obs metadata, but replace depth metrics tied to the old peak set.
        old_atac_obs = m.mod["atac"].obs.reindex(original).copy()
        for key in PEAK_METRICS:
            if key in old_atac_obs:
                del old_atac_obs[key]
        old_atac_obs.index = canonical
        present = fixed.obs["atac_barcode_present"].to_numpy()
        fixed.obs = old_atac_obs
        fixed.obs["atac_barcode_present"] = present
        fixed.layers["counts"] = fixed.X.copy()
        fixed.obs["atac_inpeak"] = np.asarray(fixed.X.sum(axis=1)).ravel()
        fixed.obs["atac_npeaks"] = np.asarray((fixed.X > 0).sum(axis=1)).ravel()
        if lane.get("atac_metrics"):
            metrics = pd.read_csv(lane["atac_metrics"], sep="\t")
            metrics.index = metrics.pop("barcode").astype(str).str.removesuffix("-1")
            if not metrics.index.is_unique:
                raise ValueError(f"Duplicate recount metrics in lane {number}")
            for key in PEAK_METRICS & set(metrics):
                fixed.obs[key] = (
                    pd.to_numeric(metrics[key], errors="raise")
                    .reindex(canonical)
                    .fillna(0)
                    .to_numpy()
                )
            if "atac_peak_fraction" in fixed.obs:
                fixed.obs["atac_frip"] = fixed.obs["atac_peak_fraction"]
        fixed.obs_names = original
        m.mod["atac"] = fixed
        names = pd.Index([f"L{number:02d}_{bc}" for bc in canonical])
        obs = m.obs.reindex(original).copy()
        # Remove old ATAC peak metrics from global obs too.
        stale = [c for c in obs if c.split(":")[-1] in PEAK_METRICS]
        obs = obs.drop(columns=stale)
        for key in PEAK_METRICS & set(fixed.obs):
            obs[key] = fixed.obs[key].to_numpy()
        obs["lane"] = number
        obs["barcode_lane"] = canonical
        obs.index = names
        observations.append(obs)
        for mod, a in m.mod.items():
            if not a.var_names.is_unique or not a.obs_names.is_unique:
                raise ValueError(f"Duplicate axes in lane {number}/{mod}")
            if set(a.obs_names) != set(original):
                raise ValueError(f"Lane {number}/{mod} is not co-registered")
            a = a[original].copy()
            ids = list(a.var_names)
            if mod in feature_sets and set(ids) != set(feature_sets[mod]):
                raise ValueError(
                    f"Lane {number}/{mod} feature set differs; reconcile before concatenation"
                )
            feature_sets.setdefault(mod, ids)
            layers = set(a.layers)
            if mod in layer_sets and layers != layer_sets[mod]:
                raise ValueError(
                    f"Lane {number}/{mod} layer set differs; reconcile callers before concatenation"
                )
            layer_sets.setdefault(mod, layers)
            a = a[:, feature_sets[mod]].copy()
            a.obs_names = names
            by_mod.setdefault(mod, []).append(a)
    result = md.MuData(
        {
            mod: ad.concat(parts, join="inner", merge="same", uns_merge="same")
            for mod, parts in by_mod.items()
        }
    )
    result.obs = pd.concat(observations).reindex(result.obs_names)
    result.uns["dogmaplex_screen"] = {
        "lanes": sorted(seen_lanes),
        "union_peaks": str(peaks),
        "union_peaks_sha256": hashlib.sha256(peaks.read_bytes()).hexdigest(),
        "source_lanes_json": json.dumps(lanes),
    }
    result.write_h5mu(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lanes", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--union-peaks",
        type=Path,
        help="Use an existing common peak set instead of calling peaks",
    )
    parser.add_argument(
        "--peak-mex-bin", type=Path, help="Pinned multiomics executable (atac-peak-mex subcommand)"
    )
    parser.add_argument("--atac2gex", type=Path)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--qvalue", type=float, default=0.01)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    lanes = json.loads(args.lanes.read_text())
    if not isinstance(lanes, list) or not lanes:
        raise ValueError("--lanes must contain a nonempty JSON list")
    numbers = [int(lane["lane"]) for lane in lanes]
    if len(set(numbers)) != len(numbers) or any(not 1 <= n <= 28 for n in numbers):
        raise ValueError("Duplicate/invalid lanes")
    if args.threads < 1 or not 0 < args.qvalue <= 1:
        raise ValueError("Invalid threads or qvalue")
    args.output_dir.mkdir(parents=True, exist_ok=False)
    peaks = (
        args.union_peaks.resolve()
        if args.union_peaks
        else args.output_dir / "screen.narrowPeak"
    )
    commands = []
    if not args.union_peaks or any("atac_mex" not in lane for lane in lanes):
        if args.peak_mex_bin is None or args.atac2gex is None:
            raise ValueError(
                "Peak calling/recounting requires --peak-mex-bin and --atac2gex"
            )
    merged = args.output_dir / "pooled_fragments.bin"
    if not args.union_peaks:
        commands.append(
            [
                str(args.peak_mex_bin),
                "atac-peak-mex",
                "--sidecar",
                str(merged),
                "--call-peaks-from-sidecar",
                "--peaks",
                str(peaks),
                "--summits-out",
                str(args.output_dir / "screen.summits.bed"),
                "--out-dir",
                str(args.output_dir / "unused_pooled_mex"),
                "--metrics-tsv",
                str(args.output_dir / "pooled_metrics.tsv"),
                "--max-barcodes",
                "1",
                "--threads",
                str(args.threads),
                "--macs3-frag-qvalue",
                str(args.qvalue),
            ]
        )
    for lane in lanes:
        if "atac_mex" in lane:
            continue
        target = args.output_dir / f"lane_{int(lane['lane']):02d}" / "atac_mex"
        commands.append(
            [
                str(args.peak_mex_bin),
                "atac-peak-mex",
                "--sidecar",
                lane["sidecar"],
                "--peaks",
                str(peaks),
                "--out-dir",
                str(target),
                "--metrics-tsv",
                str(target.parent / "atac_metrics.tsv"),
                "--barcode-translate",
                str(args.atac2gex),
                "--barcode-translate-from-first",
                "--threads",
                str(args.threads),
            ]
        )
        lane["atac_mex"] = str(target)
        lane["atac_metrics"] = str(target.parent / "atac_metrics.tsv")
    plan = {
        "input_digest": None,
        "binary_sha256": None,
        "lanes": lanes,
        "commands": commands,
        "union_peaks": str(peaks),
        "status": "planned",
    }
    receipt = args.output_dir / "screen_record.json"
    receipt.write_text(json.dumps(plan, indent=2) + "\n")
    if args.dry_run:
        return
    try:
        if commands:
            from run_multiomics import validate_binary
            import os
            manifest = json.loads(Path(os.environ.get("MULTIOMICS_MANIFEST", ROOT / "compatibility_manifest.json")).read_text())
            build = json.loads(Path(os.environ.get("MULTIOMICS_RECEIPT", ROOT / "build/receipt.json")).read_text())
            identity = validate_binary(manifest, args.peak_mex_bin.resolve(), build)
            plan.update(input_digest=identity["input_digest"], binary_sha256=identity["binary_sha256"])
        if not args.union_peaks:
            merge_sidecars([Path(lane["sidecar"]) for lane in lanes], merged)
        for i, cmd in enumerate(commands):
            with (args.output_dir / f"step_{i}.log").open("w") as log:
                subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
        assemble(lanes, peaks, args.output_dir / "dogmaplex_screen.h5mu")
        plan["status"] = "complete"
    except BaseException:
        plan["status"] = "failed"
        raise
    finally:
        receipt.write_text(json.dumps(plan, indent=2) + "\n")


if __name__ == "__main__":
    main()
