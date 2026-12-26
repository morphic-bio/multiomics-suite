"""Per-capture R-chain oracle, explicit overrides, fallback and missing-label checks."""
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import h5py

from per_capture_fixture import fixture

exe, out = sys.argv[1], Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=False)
reference = Path(__file__).with_name('per_capture_reference')
common = [exe, 'run', '--min-rna-counts', '50', '--min-rna-genes', '30',
          '--rna-hvg', 'none', '--rna-reduction', 'none', '--markers', 'none',
          '--umap', 'no', '--threads', '1', '--seed', '1']
compat = ['--qc-compat', 'signac', '--doublet-compat', 'doubletfinder']


def run(name, data, extra=(), ok=True):
    path = out / (name + '.h5ad')
    data.write_h5ad(path)
    dest = out / name
    p = subprocess.run(common + ['--input-h5ad', str(path), '--out-dir', str(dest)] +
                       list(extra), capture_output=True, text=True)
    assert (p.returncode == 0) == ok, p.stderr
    if not ok:
        return p.stderr
    return json.loads((dest / 'run_record.json').read_text())


def table(name, file):
    return pd.read_csv(out / name / 'tables' / file, sep='\t')


for name, small in [('multi', False), ('small', True)]:
    data = fixture(small)
    record = run(name, data, compat)
    calls = table(name, 'cells_doublet_scoring.tsv')
    expected = pd.read_csv(reference / (name + '_calls.tsv'), sep='\t')
    assert calls.barcode.tolist() == data.obs_names.tolist() == expected.barcode.tolist()
    assert calls.doublet_class.tolist() == expected['class'].tolist()
    # CLI cell tables print eight significant digits; R exports the full precision scores.
    np.testing.assert_allclose(calls.doublet_score, expected.score, rtol=5e-8, atol=5e-9)
    kept = table(name, 'cells.tsv').barcode.tolist()
    assert kept == (reference / (name + '_kept.txt')).read_text().splitlines()
    expected_limits = json.loads((reference / (name + '_limits.json')).read_text())
    q = record['results']['cell_filter']['mitochondrial']
    assert q['sample_key'] == 'obs:capture'
    assert record['results']['doublets']['capture_key'] == 'obs:capture'
    assert record['params']['resolved']['qc_sample_key'] == 'obs:capture'
    assert record['params']['resolved']['doublet_sample_key'] == 'obs:capture'
    for capture, seed in [('DASA1', 153713598), ('DMSO1', 59088371)]:
        # HDF5 retains the binary64 limit; run_record.json prints ten significant digits.
        with h5py.File(out/name/'analysis.h5mu') as h5:
            actual = h5['uns/analysis/results/cell_filter/mitochondrial/per_sample/'+capture+'/threshold'][()]
        assert actual == expected_limits[capture], (capture, actual, expected_limits[capture])
        assert record['results']['doublets']['per_capture'][capture]['seed'] == seed
    assert list(record['results']['doublets']['per_capture']) == ['DASA1', 'DMSO1']

# Override each rule independently, with cheap fixed-pK scoring for routing checks.
data = fixture(True)
fast = ['--doublet-pk', '.1', '--doublet-n-features', '100', '--doublet-n-comps', '5']
explicit = run('explicit', data, compat + fast + ['--qc-sample-key', 'obs:capture',
                                                '--doublet-sample-key', 'obs:capture'])
automatic = run('automatic', data, compat + fast)
for file in ['cells.tsv', 'cells_before_qc.tsv', 'cells_doublet_scoring.tsv',
             'doublet_clusters.tsv', 'doublet_features.tsv']:
    assert (out/'explicit/tables'/file).read_bytes() == (out/'automatic/tables'/file).read_bytes()
q_only = run('qc_override', data, compat + fast + ['--qc-sample-key', 'auto'])
assert q_only['results']['cell_filter']['mitochondrial']['sample_key'] == 'obs:sample'
assert q_only['results']['doublets']['capture_key'] == 'obs:capture'
d_only = run('doublet_override', data, compat + fast + ['--doublet-sample-key', 'auto'])
assert d_only['results']['cell_filter']['mitochondrial']['sample_key'] == 'obs:capture'
assert d_only['results']['doublets']['capture_key'] == 'obs:sample'
pooled = run('pooled', data, compat + fast + ['--doublet-batch-mode', 'pooled'])
assert set(pooled['results']['doublets']['per_capture']) == {'all'}
assert pooled['results']['doublets']['per_capture']['all']['seed'] == 1

# The single-capture/no-column cases retain their old names, seeds, tables and result records.
for name, one in [('single', data[data.obs.capture == 'DMSO1'].copy()),
                  ('no_capture', data.copy())]:
    if name == 'no_capture':
        del one.obs['capture']
    a = run(name, one, compat + fast)
    b = run(name+'_auto', one, compat + fast + ['--qc-sample-key', 'auto', '--doublet-sample-key', 'auto'])
    assert a['results'] == b['results']
    assert a['params']['resolved'] == b['params']['resolved']
    for p in (out/name/'tables').iterdir():
        if p.name == 'stage_timings.tsv':
            continue
        assert p.read_bytes() == (out/(name+'_auto')/'tables'/p.name).read_bytes(), p.name

# A missing categorical value must not silently become another independent capture.
bad = data.copy()
bad.obs.loc[bad.obs_names[0], 'capture'] = np.nan
assert 'empty capture label' in run('missing', bad, compat + fast, ok=False)
# The old auto rule continues to ignore capture, including for own-mode defaults.
old = run('old_auto', bad, fast + ['--doublets', 'doubletfinder', '--qc-sample-key', 'auto'])
assert old['results']['doublets']['capture_key'] == 'obs:sample'
print('Per-capture chain calls, kept cells, limits, seed binding and overrides passed')
