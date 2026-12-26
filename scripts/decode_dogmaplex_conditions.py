#!/usr/bin/env python3
"""Join native hashtag-pair and CellTag calls to DOGMA-plex conditions."""
from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "manifests/dogmaplex"
FIELDS = [
    "barcode",
    "lane",
    "hash_classification",
    "plate",
    "plate_set",
    "dose",
    "donor",
    "celltag",
    "celltag_status",
    "compound",
    "target",
    "condition_class",
    "condition_status",
]


def read_rows(path: Path, delimiter="\t"):
    import gzip

    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def barcode_key(value: str) -> str:
    return value[:-2] if value.endswith("-1") else value


def unique_index(rows, key, label):
    result = {}
    for row in rows:
        value = key(row)
        if not value or value in result:
            raise ValueError(f"Empty/duplicate {label}: {value}")
        result[value] = row
    return result


def decode(
    hash_rows, ct_rows, plate_rows, compound_rows, reference_ids, lane, barcodes=None
):
    if not 1 <= lane <= 28:
        raise ValueError("Lane must be 1..28")
    hashes = unique_index(
        hash_rows, lambda r: barcode_key(r["barcode"]), "hash barcode"
    )
    calls = unique_index(
        ct_rows,
        lambda r: barcode_key(r.get("barcode", r.get("cell_barcode", ""))),
        "CellTag barcode",
    )
    plates = unique_index(plate_rows, lambda r: f"plate{int(r['plate']):02d}", "plate")
    pairs = unique_index(
        plate_rows, lambda r: "|".join(sorted((r["hto_a"], r["hto_b"]))), "plate pair"
    )
    compounds = unique_index(
        compound_rows, lambda r: (r["plate_set"], r["celltag"]), "plate-set CellTag"
    )
    used = {r["celltag"] for r in compound_rows}
    if not used <= set(reference_ids):
        raise ValueError("Condition map contains CellTags absent from the reference")
    result = []
    universe = (
        hashes.keys() | calls.keys()
        if barcodes is None
        else {barcode_key(b) for b in barcodes}
    )
    for bc in sorted(universe):
        h, ct = hashes.get(bc, {}), calls.get(bc, {})
        row = dict.fromkeys(FIELDS, "")
        row.update(
            barcode=bc,
            lane=lane,
            hash_classification=h.get("hash_classification", "missing"),
        )
        n = int(ct.get("num_features", 0))
        tag = ct.get("feature_call", "")
        ct_status = (
            "missing"
            if not ct
            else ("no_celltag" if n == 0 else ("singlet" if n == 1 else "multiplet"))
        )
        if n < 0 or (n == 1 and tag not in reference_ids):
            raise ValueError(f"Invalid CellTag call for {bc}: {ct}")
        if n == 1 and tag not in used:
            ct_status = "unused_celltag"
        row.update(celltag=tag if n else "", celltag_status=ct_status)
        plate = None
        if row["hash_classification"] == "singlet":
            plate = plates.get(h.get("hash_sample", ""))
            pair = "|".join(sorted(h.get("hash_pair", "").split("|")))
            if plate is None or pairs.get(pair) != plate:
                raise ValueError(f"Inconsistent pair/sample singlet for {bc}: {h}")
        if plate is None:
            status = "no_plate"
        else:
            row.update({k: plate[k] for k in ("plate", "plate_set", "dose", "donor")})
            if n == 0:
                status = "no_celltag"
            elif n > 1:
                status = "celltag_multiplet"
            elif tag not in used:
                status = "unused_celltag"
            elif (row["plate_set"], tag) not in compounds:
                status = "celltag_not_in_plate_set"
            else:
                condition = compounds[(row["plate_set"], tag)]
                if condition["donor"] != row["donor"]:
                    raise ValueError("Inconsistent donor in condition maps")
                row.update(
                    {k: condition[k] for k in ("compound", "target", "condition_class")}
                )
                status = "assigned"
        row["condition_status"] = status
        # Preserve pair QC evidence without recomputing it from UMI thresholds.
        for k in (
            "hash_pair",
            "hash_sample",
            "hash_second_count",
            "hash_third_count",
            "hash_pair_ratio",
        ):
            row[k] = h.get(k, "")
        result.append(row)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hash-assignments", type=Path, required=True)
    parser.add_argument("--celltag-calls", type=Path, required=True)
    parser.add_argument(
        "--plate-map", type=Path, default=ROOT / "hto_pair_plate_map.tsv"
    )
    parser.add_argument(
        "--celltag-map", type=Path, default=ROOT / "celltag_compound_map.tsv"
    )
    parser.add_argument(
        "--celltag-reference", type=Path, default=ROOT / "refs/celltag_feature_ref.csv"
    )
    parser.add_argument("--lane", type=int, required=True)
    parser.add_argument(
        "--barcodes",
        type=Path,
        help="Optional final-cell barcode list defining the output universe",
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = decode(
        read_rows(args.hash_assignments),
        read_rows(args.celltag_calls, ","),
        read_rows(args.plate_map),
        read_rows(args.celltag_map),
        {r["id"] for r in read_rows(args.celltag_reference, ",")},
        args.lane,
        args.barcodes.read_text().splitlines() if args.barcodes else None,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=FIELDS
            + [
                "hash_pair",
                "hash_sample",
                "hash_second_count",
                "hash_third_count",
                "hash_pair_ratio",
            ],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
    summary = {
        "lane": args.lane,
        "cells": len(rows),
        "condition_status": dict(Counter(r["condition_status"] for r in rows)),
        "cells_per_plate": dict(
            Counter(r["plate"] for r in rows if r["condition_status"] == "assigned")
        ),
    }
    args.output.with_suffix(".summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
