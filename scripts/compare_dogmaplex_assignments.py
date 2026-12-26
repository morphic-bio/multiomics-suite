#!/usr/bin/env python3
"""Compare decoded conditions with cached or remotely read authors' obs."""
from __future__ import annotations
import argparse
import json
import re
from pathlib import Path
import pandas as pd


def suite_key(row):
    lane = int(row["lane"])
    bc = str(row["barcode"])
    prefix = re.fullmatch(r"L(\d+)_(.+)", bc)
    if prefix:
        if int(prefix[1]) != lane:
            raise ValueError("Barcode lane prefix disagrees with lane column")
        bc = prefix[2]
    return lane, bc.removesuffix("-1")


def author_key(value):
    match = re.fullmatch(r"all#([ACGTN]+)-(\d+)", str(value))
    if not match or not 1 <= int(match[2]) <= 28:
        raise ValueError(f"Unexpected authors' barcode: {value}")
    return int(match[2]), match[1]


def compare(suite, authors):
    suite = suite.copy()
    authors = authors.copy()
    suite.index = pd.MultiIndex.from_tuples(
        [suite_key(row) for _, row in suite.iterrows()], names=["lane", "barcode"]
    )
    authors.index = pd.MultiIndex.from_tuples(
        [author_key(bc) for bc in authors.index], names=["lane", "barcode"]
    )
    if not suite.index.is_unique or not authors.index.is_unique:
        raise ValueError("Duplicate (lane, barcode) keys")
    lanes = set(suite.index.get_level_values("lane"))
    authors = authors[authors.index.get_level_values("lane").isin(lanes)]
    assigned = suite[suite["condition_status"].eq("assigned")]
    shared = assigned.index.intersection(authors.index)
    report = {
        "suite_cells": len(suite),
        "suite_assigned": len(assigned),
        "authors_cells": len(authors),
        "shared_assigned": len(shared),
        "lanes": sorted(lanes),
        "agreement": {},
        "confusion": {},
    }
    for ours, theirs in (
        ("plate", "plate"),
        ("dose", "dosage"),
        ("donor", "Donor"),
        ("compound", "ct_label"),
    ):
        a, b = assigned.loc[shared, ours], authors.loc[shared, theirs]
        if ours == "plate":
            a, b = pd.to_numeric(a, errors="raise"), pd.to_numeric(b, errors="raise")
        valid = a.notna() & b.notna()
        agree = a[valid].astype(str) == b[valid].astype(str)
        if ours == "plate":
            agree = a[valid] == b[valid]
        report["agreement"][ours] = {
            "compared": int(valid.sum()),
            "agree": int(agree.sum()),
            "fraction": float(agree.mean()) if len(agree) else None,
            "missing_labels": int((~valid).sum()),
        }
        mismatch = pd.DataFrame(
            {
                "suite": a[valid][~agree].astype(str),
                "authors": b[valid][~agree].astype(str),
            }
        )
        report["confusion"][ours] = [
            {"suite": x, "authors": y, "cells": int(n)}
            for (x, y), n in mismatch.groupby(["suite", "authors"]).size().items()
        ]
    only_suite = assigned.index.difference(authors.index)
    only_authors = authors.index.difference(assigned.index)
    report["suite_assigned_authors_absent"] = {
        "cells": len(only_suite),
        "condition_status": {"assigned": len(only_suite)},
    }
    statuses = (
        suite["condition_status"].reindex(only_authors).fillna("absent_from_suite")
    )
    report["authors_assigned_suite_unassigned_or_absent"] = {
        "cells": len(only_authors),
        "condition_status": {
            str(k): int(v) for k, v in statuses.value_counts().items()
        },
    }
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--conditions", type=Path, nargs="+", required=True)
    parser.add_argument(
        "--authors-obs",
        type=Path,
        help="Cached authors' obs TSV[.gz]; download only obs if absent",
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.authors_obs and args.authors_obs.exists():
        obs = pd.read_csv(args.authors_obs, sep="\t", index_col=0)
    else:
        from derive_dogmaplex_condition_maps import read_remote_obs, H5AD_URL

        obs = read_remote_obs(H5AD_URL)
        if args.authors_obs:
            args.authors_obs.parent.mkdir(parents=True, exist_ok=True)
            obs.to_csv(args.authors_obs, sep="\t")
    suite = pd.concat(
        [pd.read_csv(path, sep="\t") for path in args.conditions], ignore_index=True
    )
    result = compare(suite, obs)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
