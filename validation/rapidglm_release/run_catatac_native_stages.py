#!/usr/bin/env python3
"""Exercise native CAT stages on the frozen cloud 2M fixture; Python is a test driver.

Run on the existing 16-core validation VM. Never overwrites a previous run or
changes its FASTQs/reference. Product children receive a PATH without analysis
packages or interpreters; strace records execve/execveat for runtime auditing.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import time


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def write(path, value):
    path.write_text(json.dumps(value, indent=2) + '\n')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--experiment', type=Path, required=True)
    p.add_argument('--binary', type=Path, required=True)
    p.add_argument('--binary-sha256', required=True)
    p.add_argument('--out-dir', type=Path, required=True)
    a = p.parse_args()
    a.binary = a.binary.resolve()
    assert sha(a.binary) == a.binary_sha256, 'unexpected executable'
    assert sorted(os.sched_getaffinity(0)) == list(range(16)), 'requires dedicated cloud CPUs 0-15'
    root = a.out_dir.resolve()
    root.mkdir(parents=True, exist_ok=False)
    sections, section = {}, None
    for row in csv.reader(a.experiment.read_text().splitlines()):
        if not row or not any(row) or row[0].startswith('#'):
            continue
        if row[0].startswith('['):
            section = row[0]
            sections[section] = []
        else:
            sections[section].append(row)
    libraries = [dict(zip(sections['[libraries]'][0], row)) for row in sections['[libraries]'][1:]]
    guide = next(row for row in libraries if row['library_type'] == 'CRISPR Guide Capture')
    ref = Path(guide['star_feature_ref'])
    ids = {}
    for row in csv.DictReader(ref.open()):
        name = row.get('id', row.get('name'))
        assert name and re.fullmatch(r'.+_[0-9]+', name), name
        assert name not in ids or ids[name] == row['sequence'], name
        ids[name] = row['sequence']
    design = root / 'guide_to_target.tsv'
    with design.open('w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['guide_id', 'sequence', 'target', 'non_targeting', 'analysis_control_label'])
        for name, sequence in ids.items():
            target = name.rsplit('_', 1)[0]
            nt = target.startswith('NTC')
            w.writerow([name, sequence, target, str(nt).lower(), 'NT' if nt else ''])
    spec = root / 'analysis-spec.json'
    write(spec, {'schema_version': 1, 'command': 'run', 'dialect': 'native', 'parameters': {
        'cell-filter': 'thresholds', 'min-rna-counts': 50, 'min-rna-genes': 30,
        'min-atac-fragments': 25, 'min-tsse': 1, 'max-nucleosome-signal': 2,
        'doublets': 'iterative-xgb', 'doublet-stage': 'pre-qc', 'doublet-action': 'remove',
        'rna-n-hvg': 500, 'rna-n-pcs': 10, 'atac-n-comps': 10, 'tile-matrix': 'no',
        'markers': 'wilcoxon', 'seed': 0}})
    sections['[design]'] = [['guide_to_target', str(design)]]
    sections['[analysis]'] = [['spec', str(spec)], ['run', 'yes'], ['regulatory', 'yes'],
        ['atac_markers', 'lr'], ['perturbation', 'yes'], ['perturbation_type', 'KD'],
        ['unlabelled_cells', 'drop']]
    exp = root / 'experiment.csv'
    with exp.open('w') as f:
        w = csv.writer(f, lineterminator='\n')
        for name, rows in sections.items():
            w.writerow([name])
            w.writerows(rows)
            w.writerow([])
    runtime = root / 'runtime-bin'
    runtime.mkdir()
    helpers = ['sh', 'mkdir', 'rm', 'cat', 'gzip', 'zcat', 'awk', 'sed', 'sort',
               'ln', 'mv', 'cp', 'cut', 'wc', 'touch', 'head', 'tail', 'date', 'mkfifo']
    for name in helpers:
        src = shutil.which(name)
        assert src, name
        (runtime / name).symlink_to(src)
    env = {k: v for k, v in os.environ.items() if k != 'OPENBLAS_CORETYPE'}
    env.update(PATH=str(runtime), OPENBLAS_NUM_THREADS='8')
    cmd = [str(a.binary), 'count', '--experiment', str(exp), '--out-dir', str(root / 'count')]
    inputs = [{'path': str(f), 'sha256': sha(f), 'bytes': f.stat().st_size}
              for lib in libraries for f in sorted(Path(lib['fastqs']).glob('*.fastq.gz'))]
    assert len(inputs) == 8, 'expected CAT GEX pair, ATAC triplet and guide triplet'
    pre = {'binary': str(a.binary), 'binary_sha256': sha(a.binary), 'command': cmd,
        'driver_sha256': sha(Path(__file__)), 'input_files': inputs,
        'experiment_sha256': sha(exp), 'spec_sha256': sha(spec), 'guide_design_sha256': sha(design),
        'feature_reference': str(ref), 'feature_reference_sha256': sha(ref),
        'mapping_policy': 'Remove final guide-number suffix; explicit NTC prefix; pool NTCs as NT for Mixscape.',
        'qc_policy': 'Shallow-data mechanics test, not production QC qualification. Thresholds fixed before this run.',
        'runtime_PATH': str(runtime), 'runtime_helpers': helpers, 'affinity': sorted(os.sched_getaffinity(0)),
        'threads': {'rna': 8, 'atac': 8, 'analysis': 8},
        'bios': Path('/sys/class/dmi/id/bios_version').read_text().strip(),
        'trace_command': ['/usr/bin/strace', '-f', '-s', '4096', '-e', 'trace=execve,execveat', '-o', str(root/'exec.trace'), *cmd]}
    kernel = subprocess.check_output(['sudo', 'dmesg', '--ctime'], text=True)
    (root / 'kernel-before.txt').write_text(kernel)
    assert not re.search(r'hardware error|machine check|mce:|edac.*error', kernel, re.I)
    write(root / 'preflight.json', pre)
    with (root / 'dry-run.log').open('w') as log:
        # count --dry-run writes rendered plans, so it needs its own output
        # directory; the actual end-to-end command must start fresh.
        subprocess.run([*cmd[:-1], str(root / 'dry-run'), '--dry-run'], env=env,
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    start = time.monotonic()
    with (root / 'count.log').open('w') as log:
        result = subprocess.run(['/usr/bin/time', '-v', '-o', str(root/'count.time.txt'),
                                 *pre['trace_command']], env=env, stdout=log, stderr=subprocess.STDOUT)
    write(root / 'execution.json', {'exit': result.returncode, 'wall_seconds': time.monotonic() - start,
        'timing_note': 'One correctness run under exec tracing; no comparative timing claim.'})
    kernel = subprocess.check_output(['sudo', 'dmesg', '--ctime'], text=True)
    (root / 'kernel-after.txt').write_text(kernel)
    assert not re.search(r'hardware error|machine check|mce:|edac.*error', kernel, re.I)
    assert result.returncode == 0, 'count failed; inspect preserved logs'
    record = json.loads((root / 'count/multiomics_run.json').read_text())
    stages = {s['name']: s['status'] for s in record['stages']}
    assert stages == {name: 'complete' for name in ['processing', 'fragments', 'package',
                      'analysis_run', 'analysis_regulatory', 'analysis_perturbation']}, stages
    print(json.dumps({'stages': stages, 'root': str(root)}, indent=2), flush=True)


if __name__ == '__main__':
    main()
