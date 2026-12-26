#!/usr/bin/env python3
"""Run seven authorized full-depth pairs after cloud PBMC upgrade validation.

One unit at a time: verify inputs, fresh counters/native/original R, audit, S3
archive with full readback. Scientific failures are retained and do not block
unrelated units. Infrastructure/preservation failures stop the queue.
"""
import argparse
import csv
from datetime import datetime, timedelta, timezone
import fcntl
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time

from run_pbmc import sections, sha, write
from stage_full_inputs import stage

PIN = '9bc218b088081ee2813f832c7e9469445747b73e'
ORDER = ['zhao_CRISPRa', 'zhao_CRISPRko', 'dogmaplex', 'zhao_CRISPRi', 'pbmc', 'catatac', 'hiv']
AUTHORIZATION = 'If that passes - then the other assays will pass. Begin the full analysis for all the sets.'


def lease():
    fields = dict(x.split('=', 1) for x in Path('/run/systemd/shutdown/scheduled').read_text().splitlines() if '=' in x)
    assert fields['MODE'] == 'poweroff'
    stop = datetime.fromtimestamp(int(fields['USEC']) / 1e6, timezone.utc)
    assert datetime.now(timezone.utc) + timedelta(hours=6) < stop, 'less than six hours remain before scheduled poweroff'
    return stop.isoformat()


def validate_gates(cloud, upgrade):
    paths = [upgrade / 'qualification/summary.json', upgrade / 'workflow.json',
             upgrade / 'pbmc-2m-v1/summary.json', cloud / 'reference-chains-control/full-inputs-plan.json']
    build, workflow, pbmc, inputs = [json.loads(p.read_text()) for p in paths]
    assert build['passed'] and build['reproducible'] and build['pin'] == PIN
    assert workflow['fixtures_passed']
    assert pbmc['passed'] and pbmc['rapidglm_commit'] == PIN and pbmc['samples']['pbmc']['passed']
    assert inputs['authorized'] and inputs['rapidglm']['commit'] == PIN
    assert set(x['name'] for x in inputs['samples']) == set(ORDER)
    return inputs, {str(p): sha(p) for p in paths}


def full_experiment(cloud, sample, staged, path):
    original = (cloud / 'fixed/ladder/experiments/2000000/pbmc.csv' if sample == 'pbmc'
                else cloud / ('native-stages-v2' if sample == 'catatac' else 'other-native-stages-v1/' + sample) / 'experiment.csv')
    exp = sections(original)
    columns = exp['[libraries]'][0]
    receipt = json.loads((staged / 'download.json').read_text())
    assert receipt['complete']
    selected = set()
    for row in exp['[libraries]'][1:]:
        lib = dict(zip(columns, row))
        if lib.get('star_input_format') == 'table':
            assert Path(lib['fastqs']).is_file()
            continue
        library = Path(lib['fastqs']).name
        files = [x for x in receipt['files'] if x['library'] == library]
        assert files, (sample, library)
        prefixes = {re.split(r'_S[0-9]+_L[0-9]+_', x['filename'])[0] for x in files}
        assert len(prefixes) == 1
        row[columns.index('fastqs')] = str(staged / 'inputs' / library)
        row[columns.index('sample')] = prefixes.pop()
        selected.update(x['path'] for x in files)
    assert selected == {x['path'] for x in receipt['files']}
    with path.open('w') as f:
        writer = csv.writer(f, lineterminator='\n')
        for name, rows in exp.items():
            writer.writerow([name]); writer.writerows(rows); writer.writerow([])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cloud', type=Path, required=True)
    p.add_argument('--upgrade', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--urls', type=Path, required=True)
    p.add_argument('--samples', nargs='+', choices=ORDER, default=ORDER,
                   help='Disjoint per-host assignment from the authorized seven units')
    p.add_argument('--archive-prefix', default='results/e2e110-20261006/full-campaign-v1')
    p.add_argument('--qualification-origin', default='this host',
                   help='Origin of the verified binary and PBMC gate when copied to an identical worker')
    p.add_argument('--initial-staging-service', help='Wait for the independently started first transfer')
    a = p.parse_args()
    assert len(a.samples) == len(set(a.samples)), 'duplicate sample assignment'
    assert Path('/sys/devices/virtual/dmi/id/sys_vendor').read_text().strip() == 'Amazon EC2'
    assert sorted(os.sched_getaffinity(0)) == list(range(16))
    inputs, gates = validate_gates(a.cloud, a.upgrade)
    # The scientific venv deliberately excludes the AWS SDK; use the existing
    # system transfer environment, as in earlier cloud preservation jobs.
    archive_python = '/usr/bin/python3'
    subprocess.run([archive_python, '-c', 'import boto3'], check=True)
    a.out.mkdir(parents=True, exist_ok=False)
    scripts = Path(__file__).resolve().parent
    plan = {'scope': 'assigned_full_depth_native_and_independent_original_chains', 'depth': 'full',
            'authorization': AUTHORIZATION, 'prioritization': 'Four shallow-failed units first',
            'order': a.samples, 'rapidglm_commit': PIN, 'gates': gates,
            'qualification_origin': a.qualification_origin, 'archive_prefix': a.archive_prefix,
            'scheduled_stop_utc': lease(), 'binary': str(a.upgrade / 'qualification/build-a/native/multiomics'),
            'scripts': {p.name: sha(p) for p in scripts.iterdir() if p.is_file() and p.suffix in ['.py', '.R']},
            'scope_limit': 'Seven existing biological units; DOGMA-plex lane 1. No pooled 28-lane analysis or cell typing.',
            'gate_interpretation': 'Author accepts PBMC upgrade comparison as launch gate. Other shallow reference failures remain failures, not assumed scientific passes.',
            'storage': 'Archive every attempt with full S3 readback. Remove disposable staged FASTQs only after successful archival; retain result directories.'}
    write(a.out / 'plan.json', plan)
    status = {'state': 'running', 'order': a.samples, 'samples': {}, 'started_unix': time.time()}
    write(a.out / 'status.json', status)
    if a.initial_staging_service:
        while subprocess.check_output(['systemctl', 'show', a.initial_staging_service, '-p', 'ActiveState', '--value'], text=True).strip() not in ['inactive', 'failed']:
            time.sleep(10)
    binary = a.upgrade / 'qualification/build-a/native/multiomics'
    build = a.upgrade / 'qualification/build-a/receipt.json'
    motifs = a.cloud / 'reference-chains-control/JASPAR2026_CORE_vertebrates_untrimmed.jaspar'
    for sample in a.samples:
        lease()
        root = a.out / sample
        root.mkdir()
        unit = next(x for x in inputs['samples'] if x['name'] == sample)
        write(root / 'plan.json', {'sample': sample, 'depth': 'full', 'unit': unit['unit'],
              'campaign_plan_sha256': sha(a.out / 'plan.json'), 'sources': unit['sources']})
        result = status['samples'][sample] = {'state': 'staging', 'steps': {}}
        write(a.out / 'status.json', status)
        staged = a.cloud / 'full-depth-staging' / sample
        # Reserve working space for both counters plus output archival before launch.
        assert shutil.disk_usage(a.out).free > 3 * unit['bytes'] + (100 << 30), 'insufficient SSD working space: ' + sample
        with (a.cloud / 'timing.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if not (staged / 'download.json').exists() or not json.loads((staged / 'download.json').read_text())['complete']:
                stage(a.cloud / 'reference-chains-control/full-inputs-plan.json', sample, a.urls, staged)
            receipt = json.loads((staged / 'download.json').read_text())
            expected = {(x['library'], x['filename']): (x['bytes'], x['sha256']) for x in unit['sources']}
            actual = {(x['library'], x['filename']): (x['verified_bytes'], x['verified_sha256']) for x in receipt['files']}
            assert receipt['complete'] and len(receipt['files']) == len(expected) and actual == expected
            shutil.copyfile(staged / 'download.json', root / 'inputs-receipt.json')
            full_experiment(a.cloud, sample, staged, root / 'experiment.csv')
        common = ['--cloud', str(a.cloud), '--binary', str(binary), '--build-receipt', str(build),
                  '--depth', 'full', '--experiment', str(root / 'experiment.csv'),
                  '--inputs-receipt', str(root / 'inputs-receipt.json'), '--motifs', str(motifs)]
        if sample == 'pbmc':
            commands = [('pair', [sys.executable, str(scripts / 'run_pbmc.py'), *common,
                         '--out', str(root / 'pair'), '--r-library', str(a.cloud / 'reference-chains-control/presto/library')]),
                        ('audit', [sys.executable, str(scripts / 'audit_pbmc.py'), str(root / 'pair')])]
        else:
            commands = [('counters', [sys.executable, str(scripts / 'run_remaining_counts.py'),
                         '--cloud', str(a.cloud), '--out', str(root / 'counters'), '--samples', sample,
                         '--depth', 'full', '--experiment', str(root / 'experiment.csv'),
                         '--inputs-receipt', str(root / 'inputs-receipt.json')]),
                        ('analysis', [sys.executable, str(scripts / 'run_remaining_analysis.py'), *common,
                         '--out', str(root / 'analysis'), '--samples', sample, '--counter-runs', str(root / 'counters'),
                         '--r-library', str(a.cloud / 'reference-chains-control/mixtools/library')])]
        for name, command in commands:
            result['state'] = name
            write(a.out / 'status.json', status)
            write(root / (name + '.launch.json'), {'argv': command, 'started_unix': time.time()})
            print('START FULL', sample, name, flush=True)
            with (root / (name + '.driver.log')).open('w') as f:
                rc = subprocess.run(command, stdout=f, stderr=subprocess.STDOUT).returncode
            result['steps'][name] = {'exit_code': rc}
            write(a.out / 'status.json', status)
        audit_path = root / ('pair/audit.json' if sample == 'pbmc' else 'analysis/' + sample + '/audit.json')
        result['audit'] = json.loads(audit_path.read_text()) if audit_path.exists() else {'error': 'audit missing'}
        result['functional_passed'] = bool(result['audit'].get('passed', result['audit'].get('core_passed', False)))
        result['passed'] = result['functional_passed'] and all(x['exit_code'] == 0 for x in result['steps'].values())
        if sample not in ['pbmc', 'hiv']:
            result['passed'] &= result['audit'].get('full_perturbation_coverage', False)
        result['state'] = 'archiving'
        write(root / 'result.json', result)
        write(a.out / 'status.json', status)
        with (a.cloud / 'timing.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            subprocess.run([archive_python, str(scripts / 'archive_results.py'), str(root), '--bucket', inputs['bucket'],
                            '--prefix', a.archive_prefix], check=True)
            receipt = json.loads(root.with_name(root.name + '.archive.json').read_text())
            assert receipt['sha256'] == receipt['readback_sha256']
            result['archive'] = receipt
            # These raw files remain immutable in the common S3 bucket; the exact
            # source manifest is in the fully verified result archive.
            assert staged == a.cloud / 'full-depth-staging' / sample and (staged / 'inputs').is_dir()
            shutil.rmtree(staged / 'inputs')
            root.with_name(root.name + '.tar.gz').unlink()
            write(staged / 'eviction.json', {'reason': 'reclaim full-input cache after verified result preservation',
                                          'result_archive': receipt, 'unix': time.time()})
        result['state'] = 'passed' if result['passed'] else 'failed_preserved'
        write(a.out / 'status.json', status)
        print('FINISH FULL', sample, result['state'], flush=True)
    status.update(state='complete', passed=all(x['passed'] for x in status['samples'].values()), ended_unix=time.time())
    write(a.out / 'status.json', status)
    if not status['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
