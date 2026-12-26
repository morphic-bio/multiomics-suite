#!/usr/bin/env python3
"""Fresh 2M native checks for HIV, PBMC, DOGMA-plex and the three Zhao arms.

Validation driver only. Product commands run without R/Python on PATH. All
compute is serialized under the cloud timing lock supplied by the launcher.
"""
import argparse
import csv
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import time
import traceback

from run_catatac_native_stages import sha, write

SAMPLES = ['hiv', 'pbmc', 'dogmaplex', 'zhao_CRISPRi', 'zhao_CRISPRa', 'zhao_CRISPRko']
HELPERS = ['sh', 'mkdir', 'rm', 'cat', 'gzip', 'zcat', 'awk', 'sed', 'sort',
           'ln', 'mv', 'cp', 'cut', 'wc', 'touch', 'head', 'tail', 'date', 'mkfifo']


def render(a, name, root):
    source = a.ladder / 'experiments/2000000' / (name + '.csv')
    sections, section = {}, None
    for row in csv.reader(source.read_text().splitlines()):
        if not row or not any(row) or row[0].startswith('#'):
            continue
        if row[0].startswith('['):
            section = row[0]; sections[section] = []
        else:
            sections[section].append(row)
    libraries = [dict(zip(sections['[libraries]'][0], row)) for row in sections['[libraries]'][1:]]
    protein, zhao = name in ['hiv', 'dogmaplex'], name.startswith('zhao_')
    metadata = {}
    if zhao:
        rows = list(csv.DictReader(a.zhao_eligibility.open(), delimiter='\t'))
        ref = Path(next(lib['star_feature_ref'] for lib in libraries if lib['library_type'] == 'CRISPR Guide Capture'))
        refs = {r['id']: r['sequence'] for r in csv.DictReader(ref.open())}
        assert len(rows) == 551 and {r['guide_id']: r['sequence'] for r in rows} == refs
        assert sum(r['eligible_for_tests'] == '1' for r in rows) == 461
        assert sum(r['non_targeting'] == '1' for r in rows) == 39
        design = root / 'guide_to_target.tsv'
        with design.open('w') as f:
            w = csv.writer(f, delimiter='\t', lineterminator='\n')
            w.writerow(['guide_id', 'sequence', 'target', 'non_targeting', 'analysis_control_label', 'eligible_for_tests'])
            for r in rows:
                eligible, nt = r['eligible_for_tests'] == '1', r['non_targeting'] == '1'
                assert not nt or eligible
                w.writerow([r['guide_id'], r['sequence'], r['verified_target'] if eligible else '',
                            str(nt).lower(), 'NT' if nt else '', str(eligible).lower()])
        sections['[design]'] = [['guide_to_target', str(design)]]
        metadata['zhao_eligibility'] = {'path': str(a.zhao_eligibility), 'sha256': sha(a.zhao_eligibility)}
        metadata['guide_design'] = {'path': str(design), 'sha256': sha(design)}
        metadata['interpretation'] = 'Verified single-target vs NTC-only subset for Mixscape; mixed/unresolved guide cells excluded only at perturbation stage. High-MOI multi-target testing remains separate.'
    params = {'cell-filter': 'thresholds', 'min-rna-counts': 50, 'min-rna-genes': 30,
        'min-atac-fragments': 25, 'min-tsse': 1, 'max-nucleosome-signal': 2,
        'doublets': 'iterative-xgb', 'doublet-stage': 'pre-qc', 'doublet-action': 'remove',
        'rna-n-hvg': 500, 'rna-n-pcs': 10, 'atac-n-comps': 10, 'tile-matrix': 'no',
        'markers': 'wilcoxon', 'seed': 0}
    if protein:
        params.update({'protein-norm': 'dsb', 'protein-isotypes': 'auto'})
    spec = root / 'analysis-spec.json'
    write(spec, {'schema_version': 1, 'command': 'run', 'dialect': 'native', 'parameters': params})
    perturbation = zhao or name == 'dogmaplex'
    options = [['spec', str(spec)], ['run', 'yes'], ['regulatory', 'yes'], ['atac_markers', 'lr'],
               ['perturbation', 'yes' if perturbation else 'no']]
    if perturbation:
        kind = 'KD' if name == 'zhao_CRISPRi' else 'KO' if name == 'zhao_CRISPRko' else 'perturbed'
        options.extend([['perturbation_type', kind], ['unlabelled_cells', 'drop'], ['perturbation_neighbors', '5']])
    if name == 'dogmaplex':
        options.extend([['target_column', 'compound'], ['control', 'Vehicle'], ['signature_split', 'donor']])
        metadata['interpretation'] = 'Drug-response mechanics only; existing inferred plate/donor/dose map remains unconfirmed. Vehicle neighbors matched within donor, classification pooled; no dose/pseudobulk inference.'
    elif name == 'hiv':
        metadata['interpretation'] = 'No controlled perturbation design for Mixscape; imported HIV-state counts remain the approved disclosed exception.'
    elif name == 'pbmc':
        metadata['interpretation'] = 'Unperturbed RNA/ATAC sample; Mixscape and protein normalization not applicable.'
    sections['[analysis]'] = options
    exp = root / 'experiment.csv'
    with exp.open('w') as f:
        w = csv.writer(f, lineterminator='\n')
        for name_, rows in sections.items():
            w.writerow([name_]); w.writerows(rows); w.writerow([])
    inputs = []
    extra_executables = []
    for lib in libraries:
        path = Path(lib['fastqs'])
        files = [path] if path.is_file() else sorted(path.glob('*.fastq.gz'))
        assert files
        for f in files:
            inputs.append({'path': str(f), 'sha256': sha(f), 'bytes': f.stat().st_size})
        if lib.get('star_feature_ref'):
            path = Path(lib['star_feature_ref']); metadata[lib.get('star_library_id', '')] = {'path': str(path), 'sha256': sha(path)}
    for key, path in sections.get('[design]', []):
        if key in ['hash_sample_attributes', 'feature_call_conditions']:
            metadata[key] = {'path': path, 'sha256': sha(path)}
    for row in sections.get('[processing-options]', []):
        if row[0] == '--readFilesCommand':
            extra_executables.append({'path': row[1], 'sha256': sha(row[1]), 'role': 'existing FASTQ decompression helper'})
    return exp, spec, inputs, metadata, extra_executables, protein, perturbation


def command(cmd, log, env):
    start = time.monotonic()
    with log.open('w') as f:
        p = subprocess.run(cmd, env=env, stdout=f, stderr=subprocess.STDOUT)
    return {'exit': p.returncode, 'wall_seconds': time.monotonic() - start}


def run_case(a, name):
    root = a.out_dir / name
    root.mkdir(parents=True, exist_ok=False)
    exp, spec, inputs, metadata, helpers, protein, perturbation = render(a, name, root)
    runtime = root / 'runtime-bin'; runtime.mkdir()
    for name_ in HELPERS:
        src = shutil.which(name_); assert src
        (runtime / name_).symlink_to(src)
    env = {k: v for k, v in os.environ.items() if k != 'OPENBLAS_CORETYPE'}
    env.update(PATH=str(runtime), OPENBLAS_NUM_THREADS='8')
    cmd = [str(a.binary), 'count', '--experiment', str(exp), '--out-dir', str(root/'count')]
    trace = ['/usr/bin/strace', '-f', '-s', '4096', '-e', 'trace=execve,execveat', '-o', str(root/'exec.trace'), *cmd]
    pre = {'sample': name, 'binary': str(a.binary), 'binary_sha256': sha(a.binary),
        'baseline': str(a.baseline), 'baseline_sha256': sha(a.baseline), 'command': cmd,
        'driver_sha256': sha(Path(__file__)), 'input_files': inputs, 'metadata': metadata,
        'experiment_sha256': sha(exp), 'spec_sha256': sha(spec), 'protein': protein,
        'perturbation': perturbation, 'runtime_PATH': str(runtime), 'runtime_helpers': HELPERS,
        'extra_executables': helpers, 'affinity': sorted(os.sched_getaffinity(0)),
        'threads': {'rna': 8, 'atac': 8, 'analysis': 8},
        'qc_policy': 'Same shallow-data thresholds as CAT. Five signature neighbors for bounded screen smoke; no production calibration claim.',
        'trace_command': trace}
    write(root/'preflight.json', pre)
    kernel = subprocess.check_output(['sudo', 'dmesg', '--ctime'], text=True)
    (root/'kernel-before.txt').write_text(kernel)
    assert not re.search(r'hardware error|machine check|mce:|edac.*error', kernel, re.I)
    dry = command([*cmd[:-1], str(root/'dry-run'), '--dry-run'], root/'dry-run.log', env)
    assert dry['exit'] == 0
    execution = command(['/usr/bin/time', '-v', '-o', str(root/'count.time.txt'), *trace], root/'count.log', env)
    write(root/'execution.json', execution)
    assert execution['exit'] == 0, 'count failed; logs preserved'
    record = json.loads((root/'count/multiomics_run.json').read_text())
    expected = ['processing', 'fragments', 'package', 'analysis_run', 'analysis_regulatory']
    if perturbation:
        expected.append('analysis_perturbation')
    assert {s['name']: s['status'] for s in record['stages']} == dict.fromkeys(expected, 'complete')
    # Isolate each native analysis stage on the exact candidate input object.
    # The working binary predates the neutral label; its KD label is compared
    # after explicitly normalizing only the Mixscape class/type fields.
    replay = {}
    for s in record['stages']:
        if not s['name'].startswith('analysis_'):
            continue
        stage = s['name'][9:]
        old = s['commands'][0]['argv'][:]
        old[0] = str(a.baseline)
        old[old.index('--out-dir') + 1] = str(root/'baseline_analysis'/stage)
        if '--perturbation-type' in old:
            i = old.index('--perturbation-type') + 1
            if old[i] == 'perturbed':
                old[i] = 'KD'
        entry = {'command': old}
        entry.update(command(old, root/(stage+'-baseline.log'), env))
        replay[stage] = entry
        write(root/'baseline-execution.json', replay)
        assert entry['exit'] == 0, ('baseline analysis failed', stage)
    kernel = subprocess.check_output(['sudo', 'dmesg', '--ctime'], text=True)
    (root/'kernel-after.txt').write_text(kernel)
    assert not re.search(r'hardware error|machine check|mce:|edac.*error', kernel, re.I)
    from audit_other_native_stages import audit
    review = audit(root, a.ladder/'runs/2000000'/name/'candidate')
    write(root/'review.json', review)
    return {'passed': review['passed'], 'execution': execution, 'cells': review['cells'],
            'mixscape': review.get('mixscape'), 'protein': review.get('protein')}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ladder', type=Path, required=True)
    p.add_argument('--binary', type=Path, required=True)
    p.add_argument('--binary-sha256', required=True)
    p.add_argument('--baseline', type=Path, required=True)
    p.add_argument('--baseline-sha256', required=True)
    p.add_argument('--zhao-eligibility', type=Path, required=True)
    p.add_argument('--out-dir', type=Path, required=True)
    p.add_argument('--samples', nargs='+', default=SAMPLES, choices=SAMPLES)
    a = p.parse_args()
    assert sha(a.binary) == a.binary_sha256 and sha(a.baseline) == a.baseline_sha256
    assert sorted(os.sched_getaffinity(0)) == list(range(16))
    a.out_dir.mkdir(parents=True, exist_ok=True)
    summary = {}
    for name in a.samples:
        try:
            print('START', name, flush=True)
            summary[name] = run_case(a, name)
        except Exception as e:
            summary[name] = {'passed': False, 'error': str(e), 'traceback': traceback.format_exc()}
        write(a.out_dir/'summary.json', summary)
        print('FINISH', name, json.dumps(summary[name]), flush=True)
    assert all(r['passed'] for r in summary.values()), 'one or more checks failed; inspect summary'


if __name__ == '__main__':
    main()
