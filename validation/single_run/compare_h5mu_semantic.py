#!/usr/bin/env python3
"""G-S2: compare the native packager's .h5mu with the Python packager's, object by object.

Both files are walked with h5py. They must hold the same groups and datasets; every attribute
must decode to the same value; every dataset must have the same dtype (exact: integer widths,
float widths, the HDF5 boolean enum, variable-length UTF-8 strings), the same shape and the same
values (numbers compared bit for bit, so NaN and signed zeros count). This covers modality order
(mod-order), obs/var indices, column order and dtypes, categoricals (categories and code dtype),
X and layers (values and sparsity: data, indices, indptr), dense layers, the obsm/obsmap and
varm/varmap membership maps, and uns.

Allowed differences, reported:
* identity: the encoder and encoder-version attributes (the root and each modality) and
  /uns/multiome/builder, which name the program that wrote the file;
* paths: in string values under /uns and /mod/*/uns, each --map OLD=NEW (the two runs' output
  and input directories) is replaced before comparing.
* last place: only for a floating-point dataset named with --last-place PATH, a value may differ
  from the oracle's by one unit in the last place (the two are adjacent representable numbers,
  both finite). The number of such values and the first few are reported. Any larger difference
  in that dataset, and any difference in a dataset not named, fails as before. G-S2 names the
  protein CLR layer: the native packager takes log1p from the C library and the Python packager
  from NumPy, and the two return adjacent single-precision numbers for a few counts.
Storage layout (chunking, object times) is not compared.

usage: compare_h5mu_semantic.py ORACLE.h5mu NATIVE.h5mu [--map OLD=NEW ...] [--last-place PATH ...]
                                [--report FILE]
Exit 0 when equal under these rules, 1 otherwise.
"""
from __future__ import annotations

import argparse
import json
import sys

import h5py
import numpy as np

IDENTITY_ATTRS = {"encoder", "encoder-version"}
IDENTITY_VALUES = {"/uns/multiome/builder"}


def walk(f: h5py.File) -> dict[str, h5py.HLObject]:
    items = {"/": f}
    f.visititems(lambda name, obj: items.__setitem__("/" + name, obj))
    return items


def decode(value):
    if isinstance(value, bytes):
        return value.decode()
    if isinstance(value, np.ndarray):
        if value.dtype.kind == "O":
            return [v.decode() if isinstance(v, bytes) else v for v in value.tolist()]
        return {"dtype": str(value.dtype), "values": value.tolist()}
    if isinstance(value, np.generic):
        return {"dtype": str(value.dtype), "value": value.item()}
    return value


def is_uns(path: str) -> bool:
    return path.startswith("/uns/") or ("/uns/" in path and path.startswith("/mod/"))


def canonical_string(value: str, mapping: list[tuple[str, str]]) -> str:
    for old, new in mapping:
        value = value.replace(old, new)
    return value


def dataset_values(d: h5py.Dataset, path: str, mapping: list[tuple[str, str]]):
    dtype = d.dtype
    if h5py.check_string_dtype(dtype) is not None:
        data = d.asstr()[()]
        values = [data] if isinstance(data, str) else list(np.asarray(data, dtype=object).ravel())
        if is_uns(path):
            values = [canonical_string(v, mapping) for v in values]
        return values
    data = d[()]
    return np.ascontiguousarray(data).tobytes()


def dtype_text(d: h5py.Dataset) -> str:
    tid = d.id.get_type()
    if h5py.check_string_dtype(d.dtype) is not None:
        info = h5py.check_string_dtype(d.dtype)
        return f"string(encoding={info.encoding}, length={info.length})"
    if isinstance(tid, h5py.h5t.TypeEnumID):
        members = {tid.get_member_name(i).decode(): tid.get_member_value(i) for i in range(tid.get_nmembers())}
        return f"enum({tid.get_super().dtype}, {sorted(members.items())})"
    return str(d.dtype)


def within_last_place(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """True where y is x or the representable number next to x, both finite."""
    with np.errstate(invalid="ignore"):
        return np.isfinite(x) & np.isfinite(y) & ((x == y) | (np.nextafter(x, y) == y))


def var_column(group: h5py.Group, name: str) -> np.ndarray:
    item = group[name]
    if isinstance(item, h5py.Group):
        categories = np.asarray(item["categories"].asstr()[()], dtype=object)
        return np.array([categories[c] if c >= 0 else None for c in item["codes"][()]], dtype=object)
    if h5py.check_string_dtype(item.dtype) is not None:
        return np.asarray(item.asstr()[()], dtype=object)
    return item[()]


def declared_modality_problems(fa: h5py.File, fb: h5py.File, modality: str) -> list[str]:
    """Why fb is not fa plus `modality`, judged on the global tables (empty when it is).

    The file fb must hold the modality and fa must not. With fb's rows of that modality dropped,
    the modality order and every global var column, varm and varmap must equal fa's.
    """
    if f"mod/{modality}" not in fb or f"mod/{modality}" in fa or f"varm/{modality}" not in fb:
        return [f"{modality} must be a modality of the native file only"]
    problems = []
    keep = ~np.asarray(fb[f"varm/{modality}"][()], dtype=bool)
    order_a, order_b = (decode(f["mod"].attrs.get("mod-order", [])) for f in (fa, fb))
    if [m for m in order_b if m != modality] != list(order_a):
        problems.append("mod-order")
    for name in sorted(set(fa["var"]) | set(fb["var"])):
        if name not in fa["var"] or name not in fb["var"] or \
                not np.array_equal(var_column(fa["var"], name), var_column(fb["var"], name)[keep]):
            problems.append("var/" + name)
    for group in ("varm", "varmap"):
        for name in sorted((set(fa[group]) | set(fb[group])) - {modality}):
            if name not in fa[group] or name not in fb[group] or \
                    not np.array_equal(fa[group][name][()], fb[group][name][()][keep]):
                problems.append(f"{group}/{name}")
    return problems


def is_declared(entry: dict, modality: str) -> bool:
    """One difference that the declared modality accounts for, once the global tables have passed."""
    path, native_only = entry["path"], entry.get("what") == "only in the native file"
    for root in (f"/mod/{modality}", f"/obsm/{modality}", f"/obsmap/{modality}", f"/varm/{modality}",
                 f"/varmap/{modality}", f"/uns/{modality}_qc"):
        if native_only and (path == root or path.startswith(root + "/")):
            return True
    if path in (f"/uns/multiome/{modality}_n_vars", f"/uns/multiome/{modality}_source",
                f"/uns/multiome/n_{modality}_barcodes_present"):
        return entry.get("what") == "values" and len(entry.get("first", [])) == 1 and entry["first"][0][1] in (0, "")
    if path == "/mod":
        return entry.get("attribute") == "mod-order"
    return path.startswith(("/var/", "/varm/", "/varmap/"))


def compare(a_path: str, b_path: str, mapping: list[tuple[str, str]], last_place: frozenset[str] = frozenset(),
            declared_modality: str | None = None) -> dict:
    report = {"oracle": a_path, "native": b_path, "differences": [], "allowed": []}
    with h5py.File(a_path, "r") as fa, h5py.File(b_path, "r") as fb:
        ia, ib = walk(fa), walk(fb)
        for path in sorted(set(ia) - set(ib)):
            report["differences"].append({"path": path, "what": "only in the oracle"})
        for path in sorted(set(ib) - set(ia)):
            report["differences"].append({"path": path, "what": "only in the native file"})
        for path in sorted(set(ia) & set(ib)):
            a, b = ia[path], ib[path]
            if isinstance(a, h5py.Dataset) != isinstance(b, h5py.Dataset):
                report["differences"].append({"path": path, "what": "group vs dataset"})
                continue
            names = set(a.attrs) | set(b.attrs)
            for name in sorted(names):
                va = decode(a.attrs[name]) if name in a.attrs else "<absent>"
                vb = decode(b.attrs[name]) if name in b.attrs else "<absent>"
                if va == vb:
                    continue
                entry = {"path": path, "attribute": name, "oracle": va, "native": vb}
                (report["allowed"] if name in IDENTITY_ATTRS else report["differences"]).append(entry)
            if not isinstance(a, h5py.Dataset):
                continue
            ta, tb = dtype_text(a), dtype_text(b)
            if ta != tb or a.shape != b.shape:
                report["differences"].append({"path": path, "what": "dtype or shape", "oracle": [ta, a.shape],
                                              "native": [tb, b.shape]})
                continue
            va, vb = dataset_values(a, path, mapping), dataset_values(b, path, mapping)
            if va == vb:
                continue
            entry = {"path": path, "what": "values"}
            if isinstance(va, list):
                diffs = [(k, x, y) for k, (x, y) in enumerate(zip(va, vb)) if x != y][:5]
                entry["first"] = diffs
            else:
                x = np.frombuffer(va, dtype=a.dtype) if a.dtype.kind in "iufb" else None
                y = np.frombuffer(vb, dtype=b.dtype) if b.dtype.kind in "iufb" else None
                if x is not None and y is not None and x.shape == y.shape:
                    if a.dtype.kind == "f":
                        idx = np.nonzero(x.view(f"u{x.itemsize}") != y.view(f"u{y.itemsize}"))[0][:5]
                    else:
                        idx = np.nonzero(x != y)[0][:5]
                    entry["first"] = [(int(k), x[k].item(), y[k].item()) for k in idx]
                    entry["n_different"] = int((x.view(f"u{x.itemsize}") != y.view(f"u{y.itemsize}")).sum()) \
                        if a.dtype.kind in "iuf" else None
                    if a.dtype.kind == "f" and path in last_place and bool(within_last_place(x, y).all()):
                        entry["what"] = "values within one unit in the last place"
                        report["allowed"].append(entry)
                        continue
            (report["allowed"] if path in IDENTITY_VALUES else report["differences"]).append(entry)
        if declared_modality:
            problems = declared_modality_problems(fa, fb, declared_modality)
            report["declared_modality"] = {"modality": declared_modality, "problems": problems}
            if not problems:
                accounted = [d for d in report["differences"] if is_declared(d, declared_modality)]
                report["declared_modality"]["differences_accounted_for"] = len(accounted)
                report["differences"] = [d for d in report["differences"] if not is_declared(d, declared_modality)]
    report["verdict"] = "PASS" if not report["differences"] else "FAIL"
    return report


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("oracle")
    p.add_argument("native")
    p.add_argument("--map", action="append", default=[], help="OLD=NEW path replacement in uns strings")
    p.add_argument("--last-place", action="append", default=[], metavar="PATH",
                   help="floating-point dataset whose values may differ by one unit in the last place")
    p.add_argument("--declared-modality", metavar="NAME",
                   help="a modality the native file adds; everything else must still be equal")
    p.add_argument("--report")
    a = p.parse_args()
    mapping = []
    for item in a.map:
        old, _, new = item.partition("=")
        mapping.append((old, new))
    mapping.sort(key=lambda kv: len(kv[0]), reverse=True)
    report = compare(a.oracle, a.native, mapping, frozenset(a.last_place), a.declared_modality)
    text = json.dumps(report, indent=2, default=str)
    if a.report:
        with open(a.report, "w") as out:
            out.write(text + "\n")
    print(f"{report['verdict']}: {len(report['differences'])} differences, {len(report['allowed'])} allowed")
    for d in report["differences"][:30]:
        print("  ", json.dumps(d, default=str)[:400])
    return 0 if report["verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
