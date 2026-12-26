"""Tiny integration checks for fresh outputs, serial dependencies and failure records."""
import argparse
import copy
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys

binary, work = sys.argv[1], Path(sys.argv[2])
if work.exists():
    shutil.rmtree(work)
work.mkdir(parents=True)
path = Path(__file__).resolve().parents[3]/'validation/analysis_layer/scripts/phase78_run.py'
spec = importlib.util.spec_from_file_location('phase78_run', path)
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)
input_path = work/'input.h5mu'
subprocess.run([binary, 'synth', '--out', str(input_path), '--cells', '30'], check=True,
               stdout=subprocess.DEVNULL)
options = {'input-h5mu': '{input_h5mu}', 'threads': '{threads}', 'seed': '{seed}',
           'cell-filter': 'none', 'doublets': 'none', 'rna-reduction': 'none',
           'atac-reduction': 'none', 'joint': 'none', 'cluster': 'none',
           'umap': False, 'markers': 'none', 'protein-norm': 'none'}
manifest = {'schema_version': 1, 'case': 'tiny', 'scope': 'fresh_native_chain',
            'input_universe': '30 synthetic cells', 'required_modalities': ['rna', 'atac'],
            'stages': [{'name': 'first', 'command': 'run', 'options': options},
                       {'name': 'second', 'command': 'run',
                        'options': dict(options, **{'input-h5mu': '{first}/analysis.h5mu'})}]}
args = argparse.Namespace(manifest=str(work/'manifest.json'), paths=str(work/'paths.json'),
                          binary=binary, out=str(work/'output'), threads=1, seed=42, launcher_json=None)
Path(args.paths).write_text(json.dumps({'input_h5mu': str(input_path)}))
Path(args.manifest).write_text(json.dumps(manifest))
plan = runner.make_plan(args)
assert not Path(args.out).exists()
assert plan['stages'][1]['argv'][4] == '--input-h5mu'
assert str(Path(args.out)/'first/analysis.h5mu') in plan['stages'][1]['argv']
runner.execute(plan)
record = json.loads((Path(args.out)/'chain_record.json').read_text())
assert record['status'] == 'completed'
assert all(s['run_record_sha256'] and s['build'] for s in record['stages'])
try:
    runner.make_plan(args)
except ValueError as e:
    assert 'already exists' in str(e)
else:
    raise AssertionError('existing output accepted')

args.out = str(work/'failed')
bad = copy.deepcopy(manifest)
bad['stages'][1]['options']['input-h5mu'] = '/intentionally_missing_input.h5mu'
bad['stages'].append({'name': 'never', 'command': 'run', 'options': options})
Path(args.manifest).write_text(json.dumps(bad))
plan = runner.make_plan(args)
try:
    runner.execute(plan)
except RuntimeError:
    pass
else:
    raise AssertionError('failed stage did not stop chain')
record = json.loads((Path(args.out)/'chain_record.json').read_text())
assert record['status'] == 'failed'
assert [s['status'] for s in record['stages']] == ['completed', 'failed', 'planned']
assert not (Path(args.out)/'never').exists()

args.out = str(work/'uncreated')
bad = copy.deepcopy(manifest)
bad['stages'][0]['options']['input-h5mu'] = '{second}/analysis.h5mu'
Path(args.manifest).write_text(json.dumps(bad))
try:
    runner.make_plan(args)
except ValueError as e:
    assert 'forward reference' in str(e)
else:
    raise AssertionError('forward dependency accepted')
print('Case manifest preflight, native serial chain, freshness and failure retention passed')
