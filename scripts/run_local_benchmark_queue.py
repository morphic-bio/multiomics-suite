#!/usr/bin/env python3
"""Execute a frozen, serialized benchmark plan with the STAR resource sampler.

The JSON plan owns argv/cwd/environment/output paths. Commands are never
interpreted by a shell, repeated, rebuilt, or automatically retried.
"""
import argparse
import fcntl
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import time
import traceback


def write_json(path, value):
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(value, indent=2) + '\n')
    temporary.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('plan', type=Path)
    args = parser.parse_args()
    plan = json.loads(args.plan.read_text())
    root = Path(plan['campaign_root'])
    status_path = root / 'STATUS.json'
    with (root / 'queue.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if status_path.exists():
            raise RuntimeError('Campaign already started; inspect its status, do not repeat it')
        spec = importlib.util.spec_from_file_location('resource_usage', plan['sampler'])
        sampler = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(sampler)
        state = dict(status='running', pid=os.getpid(), started_utc=sampler.utc(), steps=[])
        write_json(status_path, state)
        try:
            for step in plan['steps']:
                if subprocess.run(['pgrep', '-x', 'STAR'], stdout=subprocess.DEVNULL).returncode == 0:
                    raise RuntimeError('Another STAR process is active; refusing benchmark contention')
                if shutil.disk_usage(root).free < plan['minimum_free_disk_bytes']:
                    raise RuntimeError('Insufficient free disk space')
                if sampler.meminfo()['MemAvailable'] < plan['minimum_available_ram_bytes']:
                    raise RuntimeError('Insufficient available host RAM')
                record = root / 'measurements' / step['id']
                record.mkdir(parents=True, exist_ok=False)
                for directory in step.get('create_directories', []):
                    Path(directory).mkdir(parents=True, exist_ok=False)
                item = dict(id=step['id'], status='running', started_utc=sampler.utc(),
                            argv=step['argv'], cwd=step['cwd'])
                state['steps'].append(item)
                state['active_step'] = step['id']
                write_json(status_path, state)
                write_json(record / 'command.json', step)
                env = os.environ.copy()
                env.update(plan.get('environment', {}))
                env.update(step.get('environment', {}))
                start = time.monotonic()
                with (record / 'stdout.log').open('x') as log:
                    result = sampler.run_measured(
                        step['argv'], record, scratch=str(root), interval=5,
                        cwd=step['cwd'], env=env, stdout=log, stderr=subprocess.STDOUT,
                        stdin=subprocess.DEVNULL,
                    )
                item.update(status='passed' if result.returncode == 0 else 'failed',
                            exit_code=result.returncode, elapsed_seconds=time.monotonic()-start,
                            finished_utc=sampler.utc())
                write_json(status_path, state)
                if result.returncode:
                    raise RuntimeError(f"{step['id']} exited {result.returncode}; no automatic retry")
            state.update(status='completed', active_step=None, finished_utc=sampler.utc())
            write_json(status_path, state)
        except BaseException as error:
            state.update(status='failed', error=repr(error), finished_utc=sampler.utc())
            write_json(status_path, state)
            (root / 'failure.txt').write_text(traceback.format_exc())
            raise


if __name__ == '__main__':
    main()
