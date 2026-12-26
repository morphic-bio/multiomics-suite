#!/usr/bin/env python3
"""Analysis parity for Multiomics Suite 0.10.0: each analysis run is made once with a standalone
`multiomics-analyze` and once with `multiomics analyze`, and the two output directories are compared
file by file (compare_analysis_outputs.py). Not a timing measurement; run it under the shared host
lock so it does not overlap timed runs.

Cases (inputs and arguments as recorded in the analysis layer's evidence):
- Step 5c checks (validation/analysis_layer/step5c/scripts/run_checks.sh): regulatory on T1 with
  the default collection at seeds 42, 1, 2 and the unmodified release at seed 42; on T4 (HIC2
  knockdown) likewise. The bundled data are used as each build locates them (the standalone's
  source tree, the executable's embedded copy), not --motif-data-dir.
- Phase 3 T1 (t1_run_all.sh `ours`): the full pipeline on the 9,631 labelled cells.
- Phase 4 T1 (g4_da_runs.sh): logistic-regression DA on 512 peaks, monocyte vs B (RapidGLM).

usage: run_parity.py --standalone EXE --standalone-data-dir DIR --multiomics EXE --work DIR [--only NAME ...]
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
PY = '/data/analysis_layer_envs/py311/bin/python'
DATA = Path('/data/analysis_layer_testdata')
ARC = Path('/data/refdata-cellranger-arc-GRCh38-2020-A-2.0.0')
T1_H5MU = DATA / 'case_studies/continue_20260927/t1_default/analysis.h5mu'
T4_H5MU = DATA / 'phase56_final_20260928/t4_input/input.h5mu'
T4_FOREGROUND = DATA / 'phase56_final_20260928/t4_foreground.txt'
T1 = DATA / 'T1_pbmc10k_multiome'
DA = DATA / 'runs/g4_20260927/DA'
INPUT_SHA256 = {str(T1_H5MU): '11ac9e70550ea13680f5c18a3ec991125294faad9ad7f375a41fd9e24e8421dc',
                str(T4_H5MU): '367ac1fa457cec55033b04cb2cdc345dbb6cdb3cc851d94ec00540f7cc4edcc4'}
STEP5C_ENV = {'OPENBLAS_NUM_THREADS': '1', 'OMP_NUM_THREADS': '8'}


def cases():
    fasta = ['--fasta', str(ARC / 'fasta/genome.fa'), '--threads', '8']
    out = []
    for seed in (42, 1, 2):
        out.append((f't1_default_seed{seed}', ['regulatory', *fasta, '--input', str(T1_H5MU), '--seed', str(seed),
                    '--group-column', 'wnn_leiden', '--write-analysis', 'no'], STEP5C_ENV))
    out.append(('t1_release_seed42', ['regulatory', *fasta, '--input', str(T1_H5MU), '--seed', '42',
                '--group-column', 'wnn_leiden', '--write-analysis', 'no', '--motif-collection', 'jaspar2026'],
                STEP5C_ENV))
    t4 = ['--input', str(T4_H5MU), '--group-column', 'treatment_and_guidecapture',
          '--marker-groups', 'DASA_HIC2,DASA_NT', '--foreground', str(T4_FOREGROUND)]
    for seed in (42, 1, 2):
        out.append((f't4_default_seed{seed}', ['regulatory', *fasta, *t4, '--seed', str(seed),
                    '--write-analysis', 'yes' if seed == 42 else 'no'], STEP5C_ENV))
    out.append(('t4_release_seed42', ['regulatory', *fasta, *t4, '--seed', '42', '--write-analysis', 'no',
                '--motif-collection', 'jaspar2026'], STEP5C_ENV))
    out.append(('phase3_t1_ours', ['run', '--rna-h5', str(T1 / 'arc1.0.0/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5'),
                '--fragments', str(T1 / 'arc1.0.0/pbmc_granulocyte_sorted_10k_atac_fragments.tsv.gz'),
                '--chrom-sizes', str(ARC / 'fasta/genome.fa.fai'), '--gtf', str(ARC / 'genes/genes.gtf.gz'),
                '--threads', '8', '--seed', '0', '--cells', str(T1 / 'reference/labelled_cells.txt'),
                '--cell-filter', 'none', '--doublet-action', 'flag', '--write-h5ad', 'yes',
                '--write-tiles-h5ad', 'yes'], {}))
    features = ','.join((DA / 'features.txt').read_text().split())
    out.append(('phase4_t1_da', ['differential', '--input', str(DA / 'atac.h5ad'), '--modality', 'atac',
                '--method', 'da-lr', '--features', features, '--group-column', 'comparison',
                '--treatment', 'monocyte', '--control', 'B', '--threads', '8', '--seed', '0'], {}))
    return out


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def run(command, out_dir, env, log):
    start = time.monotonic()
    with open(log, 'w') as stream:
        result = subprocess.run([*command, '--out-dir', str(out_dir)], env=dict(os.environ, **env),
                                stdout=stream, stderr=subprocess.STDOUT)
    return {'argv': [*command, '--out-dir', str(out_dir)], 'env': env, 'exit_code': result.returncode,
            'wall_seconds_informational': round(time.monotonic() - start, 1)}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--standalone', type=Path, required=True)
    parser.add_argument('--standalone-data-dir', type=Path, required=True)
    parser.add_argument('--multiomics', type=Path, required=True)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--only', nargs='*')
    args = parser.parse_args()
    work = args.work.resolve()
    for path, expected in INPUT_SHA256.items():
        if sha256(path) != expected:
            raise SystemExit(f'input differs from the Step 5c record: {path}')
    identity = {'standalone': {'path': str(args.standalone), 'sha256': sha256(args.standalone),
                               'version': json.loads(subprocess.check_output([str(args.standalone), 'version']))},
                'in_binary': {'path': str(args.multiomics), 'sha256': sha256(args.multiomics),
                              'version': subprocess.check_output([str(args.multiomics), '--version'], text=True).strip(),
                              'analyze_version': json.loads(subprocess.check_output(
                                  [str(args.multiomics), 'analyze', 'version']))}}
    summary_path = work / 'parity_summary.json'
    summary = json.loads(summary_path.read_text()) if summary_path.exists() else {'cases': {}}
    summary.update(identity=identity, input_sha256=INPUT_SHA256)
    for name, command, env in cases():
        if args.only and name not in args.only:
            continue
        a, b = work / 'standalone' / name, work / 'in_binary' / name
        if a.exists() or b.exists():
            raise SystemExit(f'output exists: {a} or {b}')
        (work / 'logs').mkdir(parents=True, exist_ok=True)
        a.parent.mkdir(parents=True, exist_ok=True)
        b.parent.mkdir(parents=True, exist_ok=True)
        print('RUN', name, 'standalone', flush=True)
        ra = run([str(args.standalone), *command], a, env, work / 'logs' / f'{name}.standalone.log')
        print('RUN', name, 'in-binary', flush=True)
        rb = run([str(args.multiomics), 'analyze', *command], b, env, work / 'logs' / f'{name}.in_binary.log')
        report = work / 'comparisons' / f'{name}.json'
        report.parent.mkdir(exist_ok=True)
        compared = subprocess.run([PY, str(HERE / 'compare_analysis_outputs.py'), '--standalone', str(a),
                                   '--in-binary', str(b), '--standalone-data-dir', str(args.standalone_data_dir),
                                   '--report', str(report)], capture_output=True, text=True)
        result = json.loads(report.read_text()) if report.exists() else {}
        summary['cases'][name] = {'standalone': ra, 'in_binary': rb, 'comparison_exit': compared.returncode,
                                  'comparison': str(report), 'passed': result.get('passed', False)
                                  and ra['exit_code'] == 0 and rb['exit_code'] == 0,
                                  'counts': result.get('counts'),
                                  'differing_build_keys': result.get('build_identity', {}).get('differing_keys')}
        summary_path.write_text(json.dumps(summary, indent=2) + '\n')
        print('DONE', name, json.dumps({k: summary['cases'][name][k] for k in ('passed', 'counts')}), flush=True)
    summary['passed'] = bool(summary['cases']) and all(c['passed'] for c in summary['cases'].values())
    summary_path.write_text(json.dumps(summary, indent=2) + '\n')
    print('ALL', 'PASS' if summary['passed'] else 'FAIL', flush=True)
    return 0 if summary['passed'] else 1


if __name__ == '__main__':
    sys.exit(main())
