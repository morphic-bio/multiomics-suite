#!/usr/bin/env python3
"""Fresh matched PBMC run: suite vs Cell Ranger ARC + original R packages.

Defaults to the frozen 2M cloud ladder; full depth requires a verified input
receipt and explicit experiment. Requires dedicated CPU affinity. Timing includes
subprocess startup and output writing, but excludes
download, installation, checksums and auditing. One host-wide lock spans both
arms. Failure records are preserved and never produce a speed ratio.
"""
import argparse
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import time
import traceback

R_IMAGE = 'sha256:4b3eed2736194576a7f0001f5cc50498bb42185afbbc6ff5947b7f65c771df8a'
REF = Path('/data/refdata-cellranger-arc-GRCh38-2020-A-2.0.0')


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(8 << 20), b''):
            h.update(b)
    return h.hexdigest()


def write(path, value):
    tmp = path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(value, indent=2)+'\n')
    tmp.replace(path)


def sections(path):
    result, name = {}, None
    for row in csv.reader(path.read_text().splitlines()):
        if not row or not any(row) or row[0].startswith('#'):
            continue
        if row[0].startswith('['):
            name = row[0]; result[name] = []
        else:
            result[name].append(row)
    return result


def run_command(argv, cwd, name, env):
    record = {'argv': argv, 'cwd': str(cwd), 'started_unix': time.time(),
              'affinity': sorted(os.sched_getaffinity(0))}
    write(cwd/(name+'.command.json'), record)
    before = time.monotonic()
    with (cwd/(name+'.log')).open('w') as log:
        p = subprocess.run(['/usr/bin/time', '-v', '-o', str(cwd/(name+'.time.txt')),
                            *argv], cwd=cwd, env=env, stdout=log, stderr=subprocess.STDOUT)
    record.update(exit_code=p.returncode, wall_seconds=time.monotonic()-before,
                  ended_unix=time.time())
    write(cwd/(name+'.execution.json'), record)
    if p.returncode:
        raise RuntimeError(f'{name} failed ({p.returncode}); see {cwd}/{name}.log')
    return record

