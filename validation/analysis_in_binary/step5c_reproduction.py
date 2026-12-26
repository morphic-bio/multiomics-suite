#!/usr/bin/env python3
"""Run the unchanged Step 5c evaluator on the `multiomics analyze` Step 5c runs and compare every
measured value with the recorded Step 5c evidence (Bridges-2 job 47261678, standalone binary
a1f8668a at f9229a6).

The evaluator (validation/analysis_layer/step5c/scripts/evaluate.py) reads a work directory with
results/<run>, inputs/ and ref/; this script builds one from the parity outputs by symbolic links.
Fields that name a run (directories, run-record hashes, source revisions, wall times, peak RSS,
the work directory, the build record and binary checksum) are not compared; every other value is,
exactly.

usage: step5c_reproduction.py PARITY_WORK MULTIOMICS OUT_DIR
"""
import hashlib
import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
PY = '/data/analysis_layer_envs/py311/bin/python'
DATA = Path('/data/analysis_layer_testdata')
RUNS = ['t1_default_seed42', 't1_default_seed1', 't1_default_seed2', 't1_release_seed42',
        't4_default_seed42', 't4_default_seed1', 't4_default_seed2', 't4_release_seed42']
RUN_FIELDS = {'directory', 'run_record_sha256', 'source_revision', 'total_wall_seconds', 'peak_rss_mib'}
TOP_SKIP = {'work_directory', 'build', 'binary_sha256'}


def leaves(value, path=''):
    if isinstance(value, dict):
        for key, item in value.items():
            yield from leaves(item, f'{path}/{key}')
    elif isinstance(value, list):
        for i, item in enumerate(value):
            yield from leaves(item, f'{path}[{i}]')
    else:
        yield path, value


def main():
    parity, multiomics, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), Path(sys.argv[3]).resolve()
    work = out / 'work'
    (work / 'results').mkdir(parents=True)
    (work / 'inputs').mkdir()
    for run in RUNS:
        (work / 'results' / run).symlink_to(parity / 'in_binary' / run)
    (work / 'results/build.json').write_text(
        subprocess.check_output([str(multiomics), 'analyze', 'version'], text=True))
    (work / 'binary.sha256').write_text(hashlib.sha256(multiomics.read_bytes()).hexdigest() + '  multiomics\n')
    for name, source in [('T1_input.h5mu', DATA / 'case_studies/continue_20260927/t1_default/analysis.h5mu'),
                         ('T4_input.h5mu', DATA / 'phase56_final_20260928/t4_input/input.h5mu'),
                         ('T1_labels.tsv', DATA / 'T1_pbmc10k_multiome/reference/cell_type_labels.tsv')]:
        (work / 'inputs' / name).symlink_to(source)
    (work / 'ref').symlink_to(DATA / 'step5c_20260929/stage/ref')
    evidence_path = out / 'step5c_checks_in_binary.json'
    subprocess.run([PY, str(REPO / 'validation/analysis_layer/step5c/scripts/evaluate.py'), str(work),
                    str(evidence_path)], check=True, stdout=(out / 'evaluate.log').open('w'), stderr=subprocess.STDOUT)
    mine = json.loads(evidence_path.read_text())
    recorded = json.loads((REPO / 'validation/analysis_layer/evidence/step5c_checks.json').read_text())
    compared, differences, only = 0, [], []
    for section in sorted(set(mine) | set(recorded)):
        if section in TOP_SKIP:
            continue
        a, b = dict(leaves(recorded.get(section))), dict(leaves(mine.get(section)))
        for path in sorted(set(a) | set(b)):
            if section == 'runs' and path.split('/')[-1] in RUN_FIELDS:
                continue
            if path not in a or path not in b:
                only.append(section + path)
                continue
            compared += 1
            if a[path] != b[path]:
                differences.append({'field': section + path, 'recorded': a[path], 'in_binary': b[path]})
    report = {'evaluator': 'validation/analysis_layer/step5c/scripts/evaluate.py (unchanged)',
              'recorded_evidence': 'validation/analysis_layer/evidence/step5c_checks.json',
              'in_binary_evidence': str(evidence_path), 'values_compared': compared,
              'values_differing': len(differences), 'differences': differences,
              'fields_on_one_side_only': only, 'identical': not differences and not only}
    (out / 'step5c_reproduction.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({k: report[k] for k in ('values_compared', 'values_differing', 'identical')}))
    for d in differences[:30]:
        print('DIFF', d['field'], d['recorded'], d['in_binary'])
    for f in only[:30]:
        print('ONLY', f)
    return 0 if report['identical'] else 1


if __name__ == '__main__':
    sys.exit(main())
