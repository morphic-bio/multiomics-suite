#!/usr/bin/env python3
"""Independent post-MEX oracle for STAR's pair hashtag method (validation only)."""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
from collections import Counter
from pathlib import Path


def load_pairs(path: Path, feature_ids: list[str]) -> dict[tuple[str, str], str]:
    pairs = {}
    samples = set()
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"sample", "hash_a", "hash_b"} <= set(reader.fieldnames or []):
            raise ValueError("Pair table requires sample, hash_a, hash_b")
        for row in reader:
            pair = tuple(sorted((row["hash_a"], row["hash_b"])))
            sample = row["sample"]
            if (
                not sample
                or sample in samples
                or pair[0] == pair[1]
                or pair in pairs
                or not set(pair) <= set(feature_ids)
            ):
                raise ValueError(f"Invalid or duplicate sample/pair: {row}")
            pairs[pair] = sample
            samples.add(sample)
    if not pairs:
        raise ValueError("Empty pair table")
    return pairs


def classify(counts, feature_ids, pairs, min_total=3, min_top=3, min_pair_ratio=2.0):
    if (
        min_total < 0
        or min_top < 1
        or not math.isfinite(min_pair_ratio)
        or min_pair_ratio < 1
    ):
        raise ValueError("Invalid pair thresholds")
    if len(counts) != len(feature_ids) or len(set(feature_ids)) != len(feature_ids):
        raise ValueError("Mismatched counts or duplicate feature IDs")
    if any(not math.isfinite(float(c)) or c < 0 or int(c) != c for c in counts):
        raise ValueError("Counts must be finite nonnegative integers")
    ranked = sorted(
        ((int(c), i, f) for i, (c, f) in enumerate(zip(counts, feature_ids)) if c > 0),
        key=lambda item: (-item[0], item[1]),
    )
    top, second, third = (ranked + [(0, -1, "")] * 3)[:3]
    total = sum(counts)
    pair = tuple(sorted((top[2], second[2]))) if second[0] else None
    ratio = second[0] / max(third[0], 1)
    sample = ""
    if total < min_total or second[0] < min_top:
        status = "negative"
    elif ratio < min_pair_ratio:
        status = "multiplet"
    elif pair not in pairs:
        status = "unknown_pair"
    else:
        status, sample = "singlet", pairs[pair]
    return {
        "hash_assignment": sample,
        "hash_classification": status,
        "hash_total_umis": int(total),
        "hash_top_feature": top[2],
        "hash_top_count": top[0],
        "hash_second_feature": second[2],
        "hash_second_count": second[0],
        "hash_top_ratio": top[0] / second[0]
        if second[0]
        else (float("inf") if top[0] else 0),
        "hash_third_feature": third[2],
        "hash_third_count": third[0],
        "hash_pair": "|".join(pair) if pair else "",
        "hash_sample": sample,
        "hash_pair_ratio": ratio,
    }


def read_mex(path: Path):
    from scipy.io import mmread

    def source(stem):
        p = path / stem
        return p if p.exists() else path / (stem + ".gz")

    def lines(stem):
        p = source(stem)
        with (gzip.open(p, "rt") if p.suffix == ".gz" else p.open()) as handle:
            return [line.rstrip("\n").split("\t") for line in handle]

    features = lines("features.tsv")
    barcodes = [r[0] for r in lines("barcodes.tsv")]
    matrix = mmread(source("matrix.mtx")).tocsc()
    if matrix.shape != (len(features), len(barcodes)) or len(set(barcodes)) != len(
        barcodes
    ):
        raise ValueError("Invalid MEX dimensions or duplicate barcodes")
    return features, barcodes, matrix


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hash-mex", type=Path, required=True)
    parser.add_argument("--hash-pair-table", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--min-total", type=int, default=3)
    parser.add_argument("--min-top", type=int, default=3)
    parser.add_argument("--min-pair-ratio", type=float, default=2.0)
    args = parser.parse_args()
    features, barcodes, matrix = read_mex(args.hash_mex)
    if any(len(r) < 3 or r[2] != "Multiplexing Capture" for r in features):
        raise ValueError("Oracle requires a hash-only MEX")
    ids = [r[0] for r in features]
    pairs = load_pairs(args.hash_pair_table, ids)
    rows = [
        {
            "barcode": bc,
            **classify(
                matrix[:, i].toarray().ravel(),
                ids,
                pairs,
                args.min_total,
                args.min_top,
                args.min_pair_ratio,
            ),
        }
        for i, bc in enumerate(barcodes)
    ]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    fields = ["barcode", *classify([0] * len(ids), ids, pairs).keys()]
    with (args.output_dir / "hash_demux_assignments.tsv").open("w") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    summary = {
        "method": "pair",
        "classification": dict(Counter(r["hash_classification"] for r in rows)),
        "per_sample": dict(Counter(r["hash_sample"] for r in rows if r["hash_sample"])),
    }
    (args.output_dir / "hash_demux_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
