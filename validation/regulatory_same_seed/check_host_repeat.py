"""Check a frozen-input R seed repeated on another host and under profiling."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

p = argparse.ArgumentParser()
p.add_argument('reference', type=Path)
p.add_argument('repeat', type=Path)
p.add_argument('output', type=Path)
p.add_argument('--seed', type=int, default=1)
a = p.parse_args()
for directory in (a.reference, a.repeat):
    record = json.loads((directory / f'complete-seed{a.seed}.json').read_text())
    assert record['status'] == 'complete' and record['seed'] == a.seed

result = {}
with h5py.File(a.reference / f'seed{a.seed}.h5') as f, \
        h5py.File(a.repeat / f'seed{a.seed}.h5') as g:
    for name in ('backgrounds', 'deviations', 'z'):
        x, y = f[name][:], g[name][:]
        assert x.shape == y.shape
        finite = np.isfinite(x) & np.isfinite(y)
        masks_equal = all(np.array_equal(test(x), test(y))
                          for test in (np.isnan, np.isposinf, np.isneginf))
        result[name] = dict(values=x.size,
                            equal=bool(np.array_equal(x, y, equal_nan=True)),
                            bit_equal=x.dtype == y.dtype and x.tobytes() == y.tobytes(),
                            nonfinite_patterns_equal=masks_equal,
                            max_abs=float(np.max(np.abs(x[finite] - y[finite]))))
result['pass'] = result['backgrounds']['equal'] and all(
    result[k]['nonfinite_patterns_equal'] and result[k]['max_abs'] <= 1e-10
    for k in ('deviations', 'z'))
a.output.write_text(json.dumps(result, indent=2) + '\n')
print(json.dumps(result, indent=2))
raise SystemExit(not result['pass'])
