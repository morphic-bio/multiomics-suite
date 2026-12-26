#!/usr/bin/env python3
"""The library's port of numpy's default argsort against numpy.argsort, on arrays with many ties.

  check_numpy_argsort.py PROBE WORK_DIR

Arrays of several sizes drawn from a few values (so that most items are tied), from normal
values, sorted and reversed arrays, and arrays with NaN. Every permutation must equal numpy's.
"""
import os
import subprocess
import sys

import numpy as np

probe, work = sys.argv[1], sys.argv[2]
os.makedirs(work, exist_ok=True)
rng = np.random.RandomState(0)
cases = []
for n in (1, 2, 3, 16, 17, 18, 33, 100, 257, 1000, 4097, 36601, 100000):
    cases.append((f"ties{n}", rng.randint(0, 5, n).astype(np.float64)))
    cases.append((f"fewties{n}", np.round(rng.normal(size=n), 1)))
    cases.append((f"normal{n}", rng.normal(size=n)))
    cases.append((f"sorted{n}", np.sort(rng.randint(0, 50, n)).astype(np.float64)))
    cases.append((f"reversed{n}", np.sort(rng.randint(0, 50, n))[::-1].astype(np.float64)))
    cases.append((f"zeros{n}", np.where(rng.uniform(size=n) < 0.8, 0.0, rng.normal(size=n))))
    v = rng.normal(size=n)
    v[rng.uniform(size=n) < 0.1] = np.nan
    cases.append((f"nan{n}", v))
bad = 0
for name, v in cases:
    path = os.path.join(work, name + ".f64")
    np.ascontiguousarray(v, dtype=np.float64).tofile(path)
    out = os.path.join(work, name)
    subprocess.run([probe, "mode=argsort", f"out={out}", f"in={path}"], check=True)
    got = np.fromfile(os.path.join(out, "argsort.i64"), dtype=np.int64)
    ref = np.argsort(v)
    if not np.array_equal(got, ref):
        bad += 1
        print("DIFFERENT", name, int((got != ref).sum()), "positions of", v.size)
print(f"numpy {np.__version__}: {len(cases)} arrays, {bad} with a different permutation")
sys.exit(1 if bad else 0)
