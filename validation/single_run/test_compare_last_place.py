#!/usr/bin/env python3
"""The semantic comparator's --last-place allowance: one unit in the last place, in a named dataset only.

  python3 -m pytest validation/single_run/test_compare_last_place.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_h5mu_semantic import compare  # noqa: E402

CLR = "/mod/protein/layers/clr"


def write(path: Path, clr: np.ndarray, other: np.ndarray) -> str:
    with h5py.File(path, "w") as f:
        f.create_dataset(CLR, data=clr)
        f.create_dataset("/mod/protein/layers/other", data=other)
    return str(path)


def values() -> np.ndarray:
    return np.array([[8.5232, -1.25, 0.0], [3.0, 7.75, -2.5]], dtype=np.float32)


def test_one_unit_in_the_last_place_is_allowed_only_where_named(tmp_path):
    base = values()
    next_up = base.copy()
    next_up[0, 0] = np.nextafter(base[0, 0], np.float32(np.inf))
    next_up[1, 2] = np.nextafter(base[1, 2], np.float32(-np.inf))
    a = write(tmp_path / "a.h5mu", base, base)
    b = write(tmp_path / "b.h5mu", next_up, base)
    strict = compare(a, b, [])
    assert strict["verdict"] == "FAIL" and strict["differences"][0]["n_different"] == 2
    allowed = compare(a, b, [], frozenset({CLR}))
    assert allowed["verdict"] == "PASS"
    entry = [d for d in allowed["allowed"] if d["path"] == CLR][0]
    assert entry["what"] == "values within one unit in the last place" and entry["n_different"] == 2
    # The same difference in a dataset that is not named still fails.
    c = write(tmp_path / "c.h5mu", base, next_up)
    assert compare(a, c, [], frozenset({CLR}))["verdict"] == "FAIL"


def test_two_units_and_non_finite_values_still_fail(tmp_path):
    base = values()
    two = base.copy()
    two[0, 1] = np.nextafter(np.nextafter(base[0, 1], np.float32(np.inf)), np.float32(np.inf))
    a = write(tmp_path / "a.h5mu", base, base)
    assert compare(a, write(tmp_path / "two.h5mu", two, base), [], frozenset({CLR}))["verdict"] == "FAIL"
    nan = base.copy()
    nan[1, 0] = np.nan
    assert compare(a, write(tmp_path / "nan.h5mu", nan, base), [], frozenset({CLR}))["verdict"] == "FAIL"
    # One value a unit away and another two units away: the dataset fails as a whole.
    mixed = two.copy()
    mixed[0, 0] = np.nextafter(base[0, 0], np.float32(np.inf))
    assert compare(a, write(tmp_path / "mixed.h5mu", mixed, base), [], frozenset({CLR}))["verdict"] == "FAIL"


def test_the_two_values_of_the_dogmaplex_2m_fixture(tmp_path):
    # The Python packager's and the native packager's CLR values for counts 5,030 and 7,865
    # (docs/handoffs/COMPOSED_COUNT_OPTIONS_20261013.md): NumPy's log1p and the C library's.
    oracle = np.array([[8.3595552444458, 8.854726791381836]], dtype=np.float32)
    native = np.array([[8.359554290771484, 8.85472583770752]], dtype=np.float32)
    assert not np.array_equal(oracle, native)
    a = write(tmp_path / "oracle.h5mu", oracle, oracle)
    b = write(tmp_path / "native.h5mu", native, oracle)
    assert compare(a, b, [])["verdict"] == "FAIL"
    report = compare(a, b, [], frozenset({CLR}))
    assert report["verdict"] == "PASS" and report["allowed"][0]["n_different"] == 2
