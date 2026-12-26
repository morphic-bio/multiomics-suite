#!/usr/bin/env python3
"""Convert the three GEO DOGMA-plex references to process_features CSVs."""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

ANCHOR = "GACGAGCTGTACAAGTAAAT(BC)"
REFERENCES = {
    "adt": (
        "GSE309834_ADT_human_feature_reference.csv.gz",
        "Antibody Capture",
        277,
        15,
    ),
    "hto": ("GSE309834_HTO_reference.csv.gz", "Multiplexing Capture", 24, 15),
    "celltag": ("GSE309834_CT_reference.csv.gz", "CellTag", 127, 17),
}


def convert_reference(
    source: Path, dest: Path, kind: str, expected_count: int | None = None
) -> list[str]:
    _, feature_type, count, length = REFERENCES[kind]
    opener = gzip.open if source.suffix == ".gz" else open
    rows = []
    names, sequences = set(), set()
    with opener(source, "rt", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"Feature Barcode name", "Feature Barcode sequence"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"{source}: missing kite reference columns")
        for row in reader:
            name = (row["Feature Barcode name"] or "").strip()
            sequence = (row["Feature Barcode sequence"] or "").strip()
            if not name and not sequence:
                continue
            if not name or any(c in name for c in "\t\r\n,"):
                raise ValueError(f"{source}: invalid feature name {name!r}")
            if len(sequence) != length or set(sequence) - set("ACGT"):
                raise ValueError(f"{source}: invalid {length}-base sequence for {name}")
            if name in names or sequence in sequences:
                raise ValueError(f"{source}: duplicate name or sequence: {name}")
            names.add(name)
            sequences.add(sequence)
            rows.append(
                [
                    name,
                    name,
                    *([ANCHOR] if kind == "celltag" else []),
                    sequence,
                    feature_type,
                ]
            )
    expected = count if expected_count is None else expected_count
    if len(rows) != expected:
        raise ValueError(f"{source}: expected {expected} rows, found {len(rows)}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with dest.open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(
            [
                "id",
                "name",
                *(["pattern"] if kind == "celltag" else []),
                "sequence",
                "feature_type",
            ]
        )
        writer.writerows(rows)
    return [row[0] for row in rows]


def write_pair_samples(pair_map: Path, output: Path, hashtags: list[str]) -> None:
    with pair_map.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    pairs, samples = set(), set()
    result = []
    for row in rows:
        pair = tuple(sorted((row["hto_a"], row["hto_b"])))
        sample = f"plate{int(row['plate']):02d}"
        if (
            pair[0] == pair[1]
            or not set(pair) <= set(hashtags)
            or pair in pairs
            or sample in samples
        ):
            raise ValueError(f"Invalid or duplicate hashtag pair/sample: {row}")
        pairs.add(pair)
        samples.add(sample)
        result.append((sample, *pair))
    with output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "hash_a", "hash_b"])
        writer.writerows(result)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--pair-map", type=Path, required=True)
    parser.add_argument("--hash-pair-table", type=Path, required=True)
    args = parser.parse_args()
    record = {}
    for kind, (filename, _, _, _) in REFERENCES.items():
        source = args.source_dir / filename
        dest = args.out_dir / f"{kind}_feature_ref.csv"
        names = convert_reference(source, dest, kind)
        record[kind] = {
            "source": filename,
            "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
            "output_sha256": hashlib.sha256(dest.read_bytes()).hexdigest(),
            "features": len(names),
        }
        if kind == "hto":
            write_pair_samples(args.pair_map, args.hash_pair_table, names)
    (args.out_dir / "conversion_record.json").write_text(
        json.dumps(record, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
