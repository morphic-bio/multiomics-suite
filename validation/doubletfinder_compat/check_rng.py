"""Check the native RNG probe against public R exports, including stream position."""
import argparse
import json
import os
from pathlib import Path
import subprocess

import numpy as np

p = argparse.ArgumentParser()
p.add_argument('probe', type=Path)
p.add_argument('reference', type=Path)
p.add_argument('output', type=Path)
a = p.parse_args()
a.output.mkdir(parents=True, exist_ok=False)
fixtures = json.loads((a.reference / 'R_rng.json').read_text())
results = []
for seed, reference in fixtures.items():
    out = a.output / seed
    subprocess.run([str(a.probe), 'rng', str(out), seed], check=True,
                   env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'))
    uniform = np.fromfile(out / 'uniform.bin', dtype='<f8')
    normal = np.fromfile(out / 'normal.bin', dtype='<f8')
    ru = np.fromfile(a.reference / f'{seed}_uniform.bin', dtype='<f8')
    rz = np.fromfile(a.reference / f'{seed}_normal.bin', dtype='<f8')
    np.testing.assert_array_equal(uniform, ru)
    error = float(np.max(np.abs(normal - rz)))
    assert error < 4e-15, (seed, error)
    integer_count = subset_count = 0
    for population, values in reference['integers'].items():
        observed = np.fromfile(out / f'integers_{population}.bin', dtype='<i8')
        np.testing.assert_array_equal(observed, values)
        integer_count += len(observed)
    for population, values in reference['subsets'].items():
        observed = np.fromfile(out / f'subset_{population}.bin', dtype='<i8')
        np.testing.assert_array_equal(observed, np.atleast_1d(values))
        subset_count += len(observed)
    after = np.fromfile(out / 'after_normals.bin', dtype='<i8')
    np.testing.assert_array_equal(after, reference['after_normals'])
    results.append(dict(seed=int(seed), uniform_draws_exact=len(uniform),
                        integer_draws_exact=integer_count, subset_draws_exact=subset_count,
                        after_1999_normals_draws_exact=len(after),
                        normal_draws=len(normal), normal_max_abs_error=error))
(a.output / 'summary.json').write_text(json.dumps(results, indent=2) + '\n')
print(json.dumps(results, indent=2))
