#!/usr/bin/env python3
"""Compare two .h5mu (or any HDF5) files for identical content.

Byte identity is checked first. If the bytes differ, both files are walked and
must have:

* the same groups and datasets, in the same order (HDF5 link order as h5py
  iterates it), with the same object kind;
* the same attributes on every object, in the same order, with equal values
  and dtypes;
* datasets with equal dtype, shape and values (NaN equal to NaN; strings and
  bytes compared exactly).

``--replace OLD=NEW`` (repeatable) rewrites OLD to NEW in every string value
of the SECOND file before comparing, for runs written under different output
directories. Every replacement that is used is reported.

Exit status 0 when identical (bytes, or content under the stated
replacements), 1 when different, 2 on usage or input errors. ``--report``
writes a JSON report.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import h5py
import numpy as np


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            digest.update(block)
    return digest.hexdigest()


class Comparator:
    def __init__(self, replacements: list[tuple[str, str]], max_differences: int = 50):
        self.replacements = replacements
        self.used: dict[str, int] = {}
        self.differences: list[str] = []
        self.max_differences = max_differences
        self.objects = 0

    def fail(self, message: str) -> None:
        if len(self.differences) < self.max_differences:
            self.differences.append(message)

    def _rewrite_str(self, value: str) -> str:
        for old, new in self.replacements:
            if old in value:
                self.used[old] = self.used.get(old, 0) + value.count(old)
                value = value.replace(old, new)
        return value

    def _rewrite(self, value):
        """Return a comparable form: strings/bytes rewritten, string arrays as lists."""
        if isinstance(value, str):
            return self._rewrite_str(value) if self.replacements else value
        if isinstance(value, bytes):
            if not self.replacements:
                return value
            try:
                return self._rewrite_str(value.decode("utf-8")).encode("utf-8")
            except UnicodeDecodeError:
                return value
        if isinstance(value, np.ndarray) and value.dtype.kind in "OSU":
            return ("strings", value.shape, [self._rewrite(item) for item in value.ravel().tolist()])
        return value

    @staticmethod
    def _plain(value):
        if isinstance(value, np.ndarray) and value.dtype.kind in "OSU":
            return ("strings", value.shape, value.ravel().tolist())
        return value

    @staticmethod
    def _equal(a, b) -> bool:
        if isinstance(a, tuple) or isinstance(b, tuple):
            return a == b
        if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
            a = np.asarray(a)
            b = np.asarray(b)
            if a.dtype != b.dtype or a.shape != b.shape:
                return False
            if a.dtype.kind in "fc":
                return bool(np.array_equal(a, b, equal_nan=True))
            if a.dtype.names:
                return a.tobytes() == b.tobytes()
            return bool(np.array_equal(a, b))
        if type(a) is not type(b):
            return False
        if isinstance(a, float):
            return a == b or (np.isnan(a) and np.isnan(b))
        return a == b

    def attributes(self, name: str, a, b) -> None:
        keys_a, keys_b = list(a.attrs.keys()), list(b.attrs.keys())
        if keys_a != keys_b:
            self.fail(f"{name}: attribute names/order differ: {keys_a} vs {keys_b}")
            return
        for key in keys_a:
            va, vb = self._plain(a.attrs[key]), self._rewrite(b.attrs[key])
            if not self._equal(va, vb):
                self.fail(f"{name}: attribute {key!r} differs")

    def dataset(self, name: str, a: h5py.Dataset, b: h5py.Dataset) -> None:
        if a.dtype != b.dtype or a.shape != b.shape:
            self.fail(f"{name}: dtype/shape {a.dtype}{a.shape} vs {b.dtype}{b.shape}")
            return
        if a.shape is None or a.size == 0:
            return
        if a.ndim == 0:
            blocks = [((), ())]
        else:
            row_items = max(1, int(np.prod(a.shape[1:])))
            rows = max(1, (1 << 27) // max(1, a.dtype.itemsize) // row_items)
            blocks = [(slice(start, start + rows), start) for start in range(0, a.shape[0], rows)]
        for selection, where in blocks:
            va = np.asarray(a[selection])
            vb = np.asarray(b[selection])
            if not self._equal(self._plain(va), self._rewrite(vb)):
                self.fail(f"{name}: values differ (from row {where})")
                return

    def walk(self, name: str, a, b) -> None:
        self.objects += 1
        self.attributes(name, a, b)
        if isinstance(a, h5py.Dataset):
            self.dataset(name, a, b)
            return
        keys_a, keys_b = list(a.keys()), list(b.keys())
        if keys_a != keys_b:
            self.fail(f"{name}: members/order differ: {keys_a[:20]} vs {keys_b[:20]}")
        for key in keys_a:
            if key not in b:
                continue
            child_a, child_b = a[key], b[key]
            if isinstance(child_a, h5py.Dataset) != isinstance(child_b, h5py.Dataset):
                self.fail(f"{name}/{key}: object kind differs")
                continue
            self.walk(f"{name.rstrip('/')}/{key}", child_a, child_b)


def compare(path_a: Path, path_b: Path, replacements: list[tuple[str, str]]) -> dict:
    report = {"a": str(path_a), "b": str(path_b), "sha256_a": sha256(path_a), "sha256_b": sha256(path_b)}
    report["byte_identical"] = report["sha256_a"] == report["sha256_b"]
    if report["byte_identical"]:
        report.update(status="identical", method="bytes", differences=[])
        return report
    comparator = Comparator(replacements)
    with h5py.File(path_a, "r") as a, h5py.File(path_b, "r") as b:
        comparator.walk("/", a, b)
    report.update(
        method="content",
        objects_compared=comparator.objects,
        replacements={old: new for old, new in replacements},
        replacements_used=comparator.used,
        differences=comparator.differences,
        status="identical_content" if not comparator.differences else "different",
    )
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("a", type=Path)
    parser.add_argument("b", type=Path)
    parser.add_argument("--replace", action="append", default=[], metavar="OLD=NEW",
                        help="rewrite OLD to NEW in string values of the second file")
    parser.add_argument("--report", type=Path)
    args = parser.parse_args(argv)
    replacements = []
    for item in args.replace:
        if "=" not in item or not item.split("=", 1)[0]:
            parser.error(f"--replace needs OLD=NEW: {item!r}")
        replacements.append(tuple(item.split("=", 1)))
    for path in (args.a, args.b):
        if not path.is_file():
            print(f"ERROR: not a file: {path}", file=sys.stderr)
            return 2
    report = compare(args.a, args.b, replacements)
    if args.report:
        args.report.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: v for k, v in report.items() if k != "differences"}, indent=2))
    for line in report["differences"]:
        print("DIFF", line)
    return 0 if report["status"] in ("identical", "identical_content") else 1


if __name__ == "__main__":
    raise SystemExit(main())
