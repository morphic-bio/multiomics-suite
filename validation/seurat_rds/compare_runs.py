#!/usr/bin/env python3
"""Compare the analysis.h5mu of two runs dataset by dataset.

    python compare_runs.py RUN_A/analysis.h5mu RUN_B/analysis.h5mu

Used to show that `run --input-rds X.rds` gives what `run --input-h5mu` gives on the same object converted with
`convert --counts-only`. Every dataset must be equal, NaN equal to NaN, outside the run record (uns/analysis:
inputs, options, timings) and the stage timings each modality keeps. Exit status 1 otherwise.
"""
import sys

import h5py
import numpy as np


def datasets(f):
    out = {}
    f.visititems(lambda name, obj: out.__setitem__(name, obj) if isinstance(obj, h5py.Dataset) else None)
    return out


def main() -> int:
    with h5py.File(sys.argv[1], "r") as a, h5py.File(sys.argv[2], "r") as b:
        da, db = datasets(a), datasets(b)
        record = lambda k: k.startswith("uns/analysis") or k.endswith("/seconds")   # the run record; stage timings
        only = sorted(k for k in set(da) ^ set(db) if not record(k))
        differ, compared = [], 0
        for k in sorted(set(da) & set(db)):
            if record(k):
                continue
            compared += 1
            x, y = da[k][()], db[k][()]
            same = np.shape(x) == np.shape(y) and (np.array_equal(x, y, equal_nan=True) if np.asarray(x).dtype.kind in "fc" else np.array_equal(x, y))
            if not same:
                differ.append(k)
        print(f"{compared} datasets compared outside the run record and timings; {len(differ)} differ; {len(only)} in one file only")
        for k in (differ + only)[:20]:
            print("  ", k)
        return 1 if differ or only else 0


if __name__ == "__main__":
    sys.exit(main())
