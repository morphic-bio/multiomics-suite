"""Small configuration tests: no reference data, no biological benchmarks."""
import json
from pathlib import Path
import shutil
import subprocess
import sys

binary, directory = sys.argv[1], Path(sys.argv[2])
if directory.exists():
    shutil.rmtree(directory)
directory.mkdir(parents=True)

def resolve(name, value, code=0):
    path = directory / (name + '.json')
    path.write_text(json.dumps(value))
    run = subprocess.run([binary, 'resolve-spec', '--spec', str(path)],
                         capture_output=True, text=True)
    assert run.returncode == code, run.stderr + run.stdout
    return path, json.loads(run.stdout) if run.stdout else None

# The doublet method is named where a translation must resolve cleanly, so that these checks
# do not depend on the default method or on the build's XGBoost option.
spec = dict(schema_version=1, command='run', dialect='seurat', native={'doublets': 'scrublet'}, parameters={
    'NormalizeData.normalization.method': 'LogNormalize',
    'FindVariableFeatures.nfeatures': 2000,
    'RunPCA.npcs': 30, 'FindNeighbors.compute.SNN': True,
    'FindClusters.algorithm': 1, 'percent.mt.max': 20})
_, report = resolve('seurat', spec)
assert report['translation_complete']
assert report['resolved_options']['rna-n-pcs'] == '30'
assert report['resolved_options']['graph'] == 'snn'
assert report['resolved_options']['cluster'] == 'louvain'
assert report['resolved_options']['doublets'] == 'scrublet'
assert report['qc_convention'].startswith('explicit fixed')

_, report = resolve('snap', dict(schema_version=1, dialect='snapatac2', native={'doublets': 'scrublet'},
    parameters={'tl.spectral.n_comps': 15, 'pp.knn.n_neighbors': 50}))
assert report['resolved_options']['atac-reduction'] == 'spectral'
assert 'median + 3' in report['qc_convention']

_, report = resolve('scale_zero', dict(schema_version=1, dialect='seurat',
                                     parameters={'ScaleData.scale.max': 0}), 2)
assert 'ScaleData.scale.max' in report['unmapped']

bad = dict(spec, parameters=dict(spec['parameters'], dims=[2, 3, 4],
                                typo=1, **{'FindClusters.algorithm': 3}))
badpath, report = resolve('unmapped', bad, 2)
assert set(report['unmapped']) == {'dims', 'typo', 'FindClusters.algorithm'}
out = directory / 'must_not_exist'
run = subprocess.run([binary, 'run', '--spec', str(badpath), '--input-h5mu', 'missing.h5mu',
                      '--out-dir', str(out)], capture_output=True, text=True)
assert run.returncode != 0 and not out.exists() and 'unsupported' in run.stderr

_, report = resolve('native_typo', dict(schema_version=1, dialect='native',
                                       parameters={'rnna-n-pcs': 10, 'doublets': 'scrublet'}), 2)
assert 'rnna-n-pcs' in str(report['errors'])
_, report = resolve('conflict', dict(spec, native={'rna-n-pcs': 5}), 2)
assert 'native.rna-n-pcs' in report['unmapped']
_, report = resolve('native_fixed_qc', dict(schema_version=1, dialect='native',
                                          parameters={'max-rna-pct-mito': 20}), 2)
assert 'requires --dialect' in str(report['errors'])

for name, text in [('duplicate', '{"schema_version":1,"dialect":"native","dialect":"seurat"}'),
                   ('duplicate_param', '{"schema_version":1,"parameters":{"threads":1,"threads":2}}')]:
    path = directory / (name + '.json')
    path.write_text(text)
    run = subprocess.run([binary, 'resolve-spec', '--spec', str(path)], capture_output=True, text=True)
    assert run.returncode != 0 and 'duplicate' in run.stderr

# Native execution retains the exact original spec and an explicit override audit.
input_path = directory / 'input.h5mu'
subprocess.run([binary, 'synth', '--out', str(input_path), '--cells', '30'], check=True,
               stdout=subprocess.DEVNULL)
small = dict(schema_version=1, dialect='native', parameters={
    'input-h5mu': str(input_path), 'out-dir': str(directory/'run'),
    'threads': 2, 'cell-filter': 'none', 'doublets': 'none',
    'rna-reduction': 'none', 'atac-reduction': 'none', 'protein-norm': 'none',
    'joint': 'none', 'cluster': 'none', 'umap': False, 'markers': 'none'})
path, small_report = resolve('small', small)
assert small_report['qc_convention'].startswith('QC filtering disabled')
subprocess.run([binary, 'run', '--spec', str(path), '--threads', '1'], check=True,
               stdout=subprocess.DEVNULL)
record = json.loads((directory/'run/run_record.json').read_text())
provenance = record['params']['compatibility_spec']
assert json.loads(provenance['as_given_json']) == small
assert provenance['cli_overrides']['threads'] == {'value': '1', 'previous': '2'}
assert record['threads'] == 1
assert record['inputs']['compatibility_spec']['md5']
assert record['inputs']['compatibility_mappings']['md5']

# A typo supplied as an override must fail before creating a run directory.
run = subprocess.run([binary, 'run', '--spec', str(path), '--out-dir', str(out),
                      '--threds', '1'], capture_output=True, text=True)
assert run.returncode != 0 and not out.exists() and 'threds' in run.stderr
print('Spec mapping, unsupported-setting retention, conflict detection and native provenance passed')
