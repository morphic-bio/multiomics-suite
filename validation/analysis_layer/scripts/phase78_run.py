#!/usr/bin/env python3
"""Plan or serially execute a case manifest; metadata-only preflight, no shell eval.

The Python wrapper is validation orchestration. Every analysis stage is native C++.
Resources are supplied separately from methods so the same manifest works on Bridges-2.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import socket
import string
import subprocess
import sys
import time


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def load(path):
    def unique(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f'duplicate JSON key: {key}')
            result[key] = value
        return result
    return json.loads(Path(path).read_text(), object_pairs_hook=unique)


def scalar(value):
    if isinstance(value, bool):
        return str(value).lower()
    if isinstance(value, (str, int, float)) and str(value):
        return str(value)
    raise ValueError('options must be nonempty scalar values')


def inspect_h5mu(path, modalities, columns):
    import h5py
    with h5py.File(path, 'r') as f:
        missing = set(modalities) - set(f['mod'])
        if missing:
            raise ValueError(f'missing required modalities: {sorted(missing)}')
        missing = set(columns) - set(f['obs'])
        if missing:
            raise ValueError(f'missing required obs columns: {sorted(missing)}')
        shapes = {}
        for name, mod in f['mod'].items():
            x = mod['X']
            shapes[name] = [int(n) for n in (x.shape if isinstance(x, h5py.Dataset) else x.attrs['shape'])]
        return {'modality_shapes': shapes, 'obs_columns': sorted(f['obs']),
                'check_scope': 'HDF5 metadata only; count values and cell alignment checked by native stages'}


def make_plan(args):
    manifest, resources = load(args.manifest), load(args.paths)
    if manifest.get('schema_version') != 1:
        raise ValueError('manifest schema_version must be 1')
    allowed = {'schema_version', 'case', 'scope', 'input_universe', 'required_modalities',
               'required_obs', 'stages', 'limitations'}
    if set(manifest) - allowed:
        raise ValueError(f'unknown manifest fields: {sorted(set(manifest) - allowed)}')
    if manifest['scope'] not in ('fresh_native_chain', 'downstream_only'):
        raise ValueError('scope must be fresh_native_chain or downstream_only')
    if not manifest['input_universe'] or not manifest['stages']:
        raise ValueError('describe the input universe and at least one stage')
    out = Path(args.out).absolute()
    if out.exists():
        raise ValueError(f'output already exists: {out}')
    binary = Path(args.binary).resolve(strict=True)
    if not os.access(binary, os.X_OK):
        raise ValueError(f'binary is not executable: {binary}')
    if args.threads < 1 or args.seed < 0:
        raise ValueError('threads must be positive and seed nonnegative')
    if not isinstance(resources, dict):
        raise ValueError('paths must be a JSON object')
    names = [s['name'] for s in manifest['stages']]
    reserved = set(names) | {'threads', 'seed'}
    if len(names) != len(set(names)) or reserved & set(resources):
        raise ValueError('stage names must be unique and resources must not shadow stage names/threads/seed')
    context = {'threads': str(args.threads), 'seed': str(args.seed)}
    inputs = {}
    for key, value in resources.items():
        path = Path(value).absolute()
        if not path.exists():
            raise ValueError(f'missing resource {key}: {path}')
        context[key] = str(path)
        stat = path.stat()
        inputs[key] = {'path': str(path), 'kind': 'directory' if path.is_dir() else 'file',
                       'bytes': stat.st_size, 'mtime_ns': stat.st_mtime_ns}
    if 'input_h5mu' not in context:
        raise ValueError('paths must include input_h5mu')
    metadata = inspect_h5mu(context['input_h5mu'], manifest['required_modalities'], manifest.get('required_obs', []))
    launcher = load(args.launcher_json) if args.launcher_json else []
    if not isinstance(launcher, list) or not all(isinstance(x, str) and x for x in launcher):
        raise ValueError('launcher must be a JSON array of nonempty argv strings')
    stages = []
    formatter = string.Formatter()
    for stage in manifest['stages']:
        if set(stage) != {'name', 'command', 'options'}:
            raise ValueError('each stage requires exactly name, command, options')
        name, command = stage['name'], stage['command']
        if not re.fullmatch(r'[a-z][a-z0-9_]*', name):
            raise ValueError(f'invalid stage name: {name}')
        if command not in ('run', 'perturbation', 'regulatory'):
            raise ValueError(f'unsupported stage command: {command}')
        if not isinstance(stage['options'], dict) or 'out-dir' in stage['options']:
            raise ValueError('options must be an object; out-dir is controlled by the runner')
        if manifest['scope'] == 'fresh_native_chain' and not stages and command != 'run':
            raise ValueError('a fresh_native_chain must begin with run')
        argv = launcher + [str(binary), command, '--out-dir', str(out/name)]
        for key, value in stage['options'].items():
            if not re.fullmatch(r'[a-z][a-z0-9-]*', key):
                raise ValueError(f'invalid option name: {key}')
            value = scalar(value)
            for _, field, spec, conversion in formatter.parse(value):
                if field is not None and (field not in context or spec or conversion):
                    raise ValueError(f'unknown/forward reference or unsupported formatting: {field}')
            argv += ['--'+key, value.format_map(context)]
        stages.append({'name': name, 'argv': argv, 'status': 'planned'})
        context[name] = str(out/name)
    return {'schema_version': 1, 'case': manifest['case'], 'scope': manifest['scope'],
            'input_universe': manifest['input_universe'], 'limitations': manifest.get('limitations', []),
            'output': str(out), 'binary': str(binary), 'binary_sha256': digest(binary),
            'manifest': {'path': str(Path(args.manifest).resolve()), 'sha256': digest(args.manifest), 'as_given': manifest},
            'paths_sha256': digest(args.paths), 'resources': inputs, 'input_metadata': metadata,
            'threads': args.threads, 'seed': args.seed, 'stages': stages, 'status': 'preflight_passed'}


def execute(plan):
    out = Path(plan['output'])
    out.mkdir(parents=True, exist_ok=False)
    record = out/'chain_record.json'
    plan['host'] = {'hostname': socket.gethostname(), 'slurm_job_id': os.getenv('SLURM_JOB_ID'),
                    'slurm_partition': os.getenv('SLURM_JOB_PARTITION'), 'load_average': os.getloadavg(),
                    'platform': list(os.uname())}
    plan['status'] = 'running'
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS=str(plan['threads']))
    def save():
        temp = out/'chain_record.json.tmp'
        temp.write_text(json.dumps(plan, indent=2)+'\n')
        temp.replace(record)
    save()
    for stage in plan['stages']:
        start = time.time()
        stage.update(status='running', started_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(start)))
        save()
        try:
            with open(out/(stage['name']+'.log'), 'w') as log:
                completed = subprocess.run(stage['argv'], stdout=log, stderr=subprocess.STDOUT, env=env)
            stage['returncode'] = completed.returncode
            if completed.returncode:
                raise RuntimeError(f"stage {stage['name']} exited {completed.returncode}; see its log")
            native_record = out/stage['name']/'run_record.json'
            if not native_record.is_file():
                raise RuntimeError('stage did not produce run_record.json')
            stage['run_record_sha256'] = digest(native_record)
            stage['build'] = load(native_record).get('build')
            stage['status'] = 'completed'
        except BaseException as error:
            stage.update(status='failed', error=str(error))
            plan['status'] = 'failed'
            raise
        finally:
            stage['wall_seconds'] = time.time()-start
            save()
    plan['status'] = 'completed'
    save()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', required=True)
    parser.add_argument('--paths', required=True)
    parser.add_argument('--binary', required=True)
    parser.add_argument('--out', required=True)
    parser.add_argument('--threads', type=int, default=8)
    parser.add_argument('--seed', type=int, default=0)
    parser.add_argument('--launcher-json', help='Optional command prefix as JSON argv, e.g. apptainer exec with binds')
    parser.add_argument('--execute', action='store_true', help='Otherwise metadata-only preflight and command rendering')
    parser.add_argument('--require-slurm', action='store_true')
    args = parser.parse_args()
    if args.execute and args.require_slurm and not os.getenv('SLURM_JOB_ID'):
        parser.error('execution requires a Slurm allocation')
    try:
        plan = make_plan(args)
        if args.execute:
            execute(plan)
        print(json.dumps(plan, indent=2))
    except (ValueError, KeyError, OSError, RuntimeError) as error:
        print(f'phase78_run: {error}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
