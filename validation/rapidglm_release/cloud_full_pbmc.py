#!/usr/bin/env python3
"""Start the authorized full-depth PBMC pair only after every cloud upgrade gate."""
import argparse
import csv
from datetime import datetime, timedelta, timezone
import json
import os
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'reference_chains'))
from run_pbmc import sections, sha, write


def scheduled_stop(path=Path('/run/systemd/shutdown/scheduled')):
    fields = dict(line.split('=', 1) for line in path.read_text().splitlines() if '=' in line)
    if fields.get('MODE') != 'poweroff':
        raise ValueError('expected an automatic poweroff schedule')
    return datetime.fromtimestamp(int(fields['USEC']) / 1e6, timezone.utc)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cloud', type=Path, required=True)
    p.add_argument('--upgrade', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    assert Path('/sys/devices/virtual/dmi/id/sys_vendor').read_text().strip() == 'Amazon EC2'
    assert sorted(os.sched_getaffinity(0)) == list(range(16))
    status = json.loads((a.upgrade / 'workflow.json').read_text())
    build = json.loads((a.upgrade / 'qualification/summary.json').read_text())
    repeats = json.loads((a.upgrade / 'native-2m/summary.json').read_text())
    assert status['fixtures_passed'] and build['passed'] and build['reproducible'] and repeats['passed']
    assert len(repeats['samples']) == 7 and all(x['passed'] for x in repeats['samples'].values())
    assert build['pin'] == '9bc218b088081ee2813f832c7e9469445747b73e'
    full_plan = json.loads((a.cloud / 'reference-chains-control/full-inputs-plan.json').read_text())
    assert full_plan['authorized'] and full_plan['rapidglm']['commit'] == build['pin']
    # Honor the actual host schedule, including author-approved extensions.
    # Preserve six hours for the full pair and its output archive.
    stop = scheduled_stop()
    assert datetime.now(timezone.utc) + timedelta(hours=6) < stop, 'insufficient remaining instance lease for full PBMC'
    staged = a.cloud / 'full-depth-staging/pbmc'
    receipt = json.loads((staged / 'download.json').read_text())
    assert receipt['complete'] and len(receipt['files']) == 16
    control = a.out.parent / (a.out.name + '-control')
    control.mkdir(parents=True, exist_ok=False)
    experiment = sections(a.cloud / 'fixed/ladder/experiments/2000000/pbmc.csv')
    columns = experiment['[libraries]'][0]
    for row in experiment['[libraries]'][1:]:
        kind = row[columns.index('library_type')]
        library = {'Gene Expression': 'gex', 'Chromatin Accessibility': 'atac'}[kind]
        row[columns.index('fastqs')] = str(staged / 'inputs' / library)
    with (control / 'experiment.csv').open('w') as f:
        writer = csv.writer(f, lineterminator='\n')
        for name, rows in experiment.items():
            writer.writerow([name]); writer.writerows(rows); writer.writerow([])
    binary = a.upgrade / 'qualification/build-a/native/multiomics'
    sources = Path(__file__).resolve().parents[1] / 'reference_chains'
    command = [sys.executable, str(sources / 'run_pbmc.py'), '--cloud', str(a.cloud),
        '--out', str(a.out), '--binary', str(binary), '--depth', 'full',
        '--experiment', str(control / 'experiment.csv'), '--inputs-receipt', str(staged / 'download.json'),
        '--build-receipt', str(a.upgrade / 'qualification/build-a/receipt.json'),
        '--motifs', str(a.cloud / 'reference-chains-control/JASPAR2026_CORE_vertebrates_untrimmed.jaspar'),
        '--r-library', str(a.cloud / 'reference-chains-control/presto/library')]
    plan = {'scope': 'full_depth_pbmc_native_and_fresh_original_reference', 'argv': command,
        'scheduled_stop_utc': stop.isoformat(), 'required_remaining_hours': 6,
        'authorization': full_plan['authorization'], 'rapidglm_commit': build['pin'],
        'gates': {str(p): sha(p) for p in [a.upgrade / 'workflow.json',
            a.upgrade / 'qualification/summary.json', a.upgrade / 'native-2m/summary.json']},
        'budget': 'Existing authorized instance; estimated 1-3 additional hours, approximately $2-6 at the previously quoted hourly rate. No new instance.',
        'scope_limit': 'First full biological unit. Other full arms remain queued for follow-up after reviewing this result.'}
    write(control / 'plan.json', plan)
    print(json.dumps(plan, indent=2), flush=True)
    subprocess.run(command, check=True)
    subprocess.run([sys.executable, str(sources / 'audit_pbmc.py'), str(a.out)], check=True)


if __name__ == '__main__':
    main()
