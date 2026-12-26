#!/usr/bin/env python3
"""Every cell's guides, compared whole (gate G-C2 and the pooled-input rule for high-MOI screens).

A cell's guides are its per-cell guide calls (every observation column named guide_*: the full
guide list, the guide count, the single-target label, the assignment status) and its row of the
guide count modality. Two comparisons:

* packaged_equal(a, b): two packaged objects of the same capture (the capture run alone and the
  capture inside a screen) agree on every cell's guides;
* pooled_equal(screen_run): in the pooled analysis object, every cell's guides equal those in its
  own capture's packaged object (barcodes are <capture>_<barcode>). Nothing may be dropped or
  collapsed by pooling: every guide_* column and the guide modality of the packaged objects must
  be in the pooled object.

  python3 validation/count_captures/guide_sets.py SCREEN_RUN_DIR
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import numpy as np


def _text(value) -> str:
    return value.decode() if isinstance(value, bytes) else str(value)


def _column(group, name: str) -> list:
    """An observation column as plain values: text, numbers (NaN as None) or booleans."""
    item = group[name]
    if isinstance(item, h5py.Group):
        if "categories" in item:
            categories = [_text(c) for c in item["categories"][()]]
            return [categories[c] if c >= 0 else "" for c in item["codes"][()]]
        values, mask = item["values"][()], item["mask"][()]
        return [None if m else v.item() for v, m in zip(values, mask)]
    values = item[()]
    if values.dtype.kind in "OSU":
        return [_text(v) for v in values]
    if values.dtype.kind == "f":
        return [None if np.isnan(v) else float(v) for v in values]
    return [v.item() for v in values]


def _index(group) -> list[str]:
    key = group.attrs.get("_index", "_index")
    return [_text(v) for v in group[_text(key)][()]]


def _dense(group) -> np.ndarray:
    """A CSR matrix group (or a dense dataset) as a dense array."""
    if isinstance(group, h5py.Dataset):
        return np.asarray(group[()], dtype=np.float64)
    shape = tuple(int(x) for x in group.attrs["shape"])
    out = np.zeros(shape, dtype=np.float64)
    data, indices, indptr = group["data"][()], group["indices"][()], group["indptr"][()]
    for row in range(shape[0]):
        out[row, indices[indptr[row]:indptr[row + 1]]] = data[indptr[row]:indptr[row + 1]]
    return out


def guides_of(path: Path) -> dict:
    """index, the guide_* observation columns, and the guide count matrix with its feature names."""
    with h5py.File(path, "r") as f:
        obs = f["obs"]
        order = [_text(c) for c in obs.attrs.get("column-order", [])]
        out = {"index": _index(obs), "columns": {c: _column(obs, c) for c in order if c.startswith("guide_")},
               "features": None, "counts": None}
        if "guide" in f["mod"]:
            mod = f["mod/guide"]
            out["features"] = _index(mod["var"])
            out["mod_index"] = _index(mod["obs"])
            out["counts"] = _dense(mod["layers/counts"] if "layers" in mod and "counts" in mod["layers"] else mod["X"])
    return out


def _multi(guides: dict) -> int:
    """Cells with more than one guide, from the guide list or the guide count column."""
    if "guide_count" in guides["columns"]:
        return int(sum(1 for v in guides["columns"]["guide_count"] if v is not None and v > 1))
    return 0


def packaged_equal(a: Path, b: Path) -> dict:
    ga, gb = guides_of(a), guides_of(b)
    columns_equal = ga["index"] == gb["index"] and ga["columns"] == gb["columns"]
    counts_equal = (ga["features"] == gb["features"] and (ga["counts"] is None) == (gb["counts"] is None)
                    and (ga["counts"] is None or np.array_equal(ga["counts"], gb["counts"])))
    return {"cells": len(ga["index"]), "guide_columns": sorted(ga["columns"]), "guide_modality": ga["counts"] is not None,
            "cells_with_several_guides": _multi(ga), "columns_equal": bool(columns_equal), "counts_equal": bool(counts_equal),
            "pass": bool(columns_equal and counts_equal)}


def pooled_equal(screen: Path) -> dict:
    record = json.loads((screen / "multiomics_run.json").read_text())
    pooled_path = screen / "analysis/run/analysis.h5mu"
    pooled = guides_of(pooled_path)
    position = {cell: i for i, cell in enumerate(pooled["index"])}
    out = {"captures": {}, "pooled_guide_columns": sorted(pooled["columns"]), "pooled_guide_modality": pooled["counts"] is not None}
    ok, applicable = True, False
    for capture in record["captures"]:
        name = capture["id"]
        own = guides_of(Path(capture["directory"]) / "package" / f"{name}.h5mu")
        applicable = applicable or bool(own["columns"]) or own["counts"] is not None
        rows = [(i, position[f"{name}_{cell}"]) for i, cell in enumerate(own["index"]) if f"{name}_{cell}" in position]
        entry = {"cells_packaged": len(own["index"]), "cells_in_pooled_result": len(rows),
                 "cells_with_several_guides": _multi(own), "guide_columns": sorted(own["columns"]),
                 "columns_missing_from_pooled": sorted(set(own["columns"]) - set(pooled["columns"])),
                 "guide_modality": own["counts"] is not None}
        entry["columns_equal"] = not entry["columns_missing_from_pooled"] and all(
            [pooled["columns"][c][j] for _, j in rows] == [values[i] for i, _ in rows] for c, values in own["columns"].items())
        if own["counts"] is None:
            entry["counts_equal"] = True
        elif pooled["counts"] is None or pooled["features"] != own["features"] or pooled.get("mod_index") != pooled["index"]:
            entry["counts_equal"] = False
        else:
            entry["counts_equal"] = bool(np.array_equal(pooled["counts"][[j for _, j in rows]], own["counts"][[i for i, _ in rows]]))
        entry["pass"] = bool(entry["columns_equal"] and entry["counts_equal"] and rows)
        ok = ok and entry["pass"]
        out["captures"][name] = entry
    out["applicable"] = applicable
    out["pass"] = bool(ok)
    return out


if __name__ == "__main__":
    result = pooled_equal(Path(sys.argv[1]).resolve())
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if result["pass"] else 1)
