#!/usr/bin/env python3
"""Compare small integration matrices by feature and barcode identity."""
import argparse
import gzip
import json
from collections import defaultdict
from pathlib import Path


def existing(root, names):
    for name in names:
        path = root / name
        if path.is_file():
            return path
    raise FileNotFoundError(f"No {names} under {root}")


def text_open(path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def load(root):
    axes = []
    for names in [("features.tsv", "features.tsv.gz", "features.txt"),
                  ("barcodes.tsv", "barcodes.tsv.gz", "barcodes.txt")]:
        with text_open(existing(root, names)) as stream:
            axis = [line.rstrip("\n").split("\t")[0] for line in stream]
        if len(set(axis)) != len(axis):
            raise ValueError(f"Duplicate axis IDs under {root}")
        axes.append(axis)
    values = defaultdict(float)
    with text_open(existing(root, ("matrix.mtx", "matrix.mtx.gz"))) as stream:
        rows = (line.split() for line in stream if line.strip() and not line.startswith("%"))
        dims = list(map(int, next(rows)))
        if dims[:2] != [len(axis) for axis in axes]:
            raise ValueError(f"MEX shape/axis mismatch: {root}")
        entries = 0
        for r, c, count in rows:
            values[(axes[0][int(r)-1], axes[1][int(c)-1])] += float(count)
            entries += 1
        if entries != dims[2]:
            raise ValueError(f"MEX entry count mismatch: {root}")
    return axes, {key: value for key, value in values.items() if value != 0}


def compare(before, after):
    old_axes, old = load(before)
    new_axes, new = load(after)
    old_keys, new_keys = set(old), set(new)
    shared = old_keys & new_keys
    old_bcs, new_bcs = set(old_axes[1]), set(new_axes[1])
    changed = sum(old[key] != new[key] for key in shared)
    return {"before": str(before), "after": str(after),
            "before_shape": [len(a) for a in old_axes], "after_shape": [len(a) for a in new_axes],
            "before_sum": sum(old.values()), "after_sum": sum(new.values()),
            "before_nnz": len(old), "after_nnz": len(new),
            "added_entries": len(new_keys-old_keys), "lost_entries": len(old_keys-new_keys),
            "changed_shared_entries": changed,
            "l1": sum(abs(old.get(k, 0)-new.get(k, 0)) for k in old_keys | new_keys),
            "barcode_jaccard": len(old_bcs & new_bcs)/len(old_bcs | new_bcs) if old_bcs | new_bcs else 1.0,
            "axes_equal": all(set(a)==set(b) for a,b in zip(old_axes,new_axes)),
            "counts_equal": old == new}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--require-equal", action="store_true")
    args = parser.parse_args()
    result = compare(args.before, args.after)
    print(json.dumps(result, indent=2))
    return 1 if args.require_equal and not (result["counts_equal"] and result["axes_equal"]) else 0


if __name__ == "__main__":
    raise SystemExit(main())
