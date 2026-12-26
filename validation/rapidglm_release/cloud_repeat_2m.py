#!/usr/bin/env python3
"""Repeat seven native 2M arms; reuse each entire audited original-package arm.

All execution and numerical comparisons belong on the dedicated cloud host.
Reference times retain their original run identity and are not remeasured.
"""
import argparse
import fcntl
import json
import os
from pathlib import Path
import shutil
import sys
import time
import traceback

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'reference_chains'))
from run_pbmc import run_command, sha, write
from audit_remaining import audit as audit_remaining
from audit_pbmc import audit as audit_pbmc, strings
from run_pbmc import prepare as prepare_pbmc

PIN = '9bc218b088081ee2813f832c7e9469445747b73e'
SAMPLES = ['pbmc', 'catatac', 'hiv', 'dogmaplex', 'zhao_CRISPRi', 'zhao_CRISPRa', 'zhao_CRISPRko']


def counts_equal(old, new):
    result = {}
    with h5py.File(old) as left, h5py.File(new) as right:
        assert set(left['mod']) == set(right['mod']), 'modality set changed'
        for name in left['mod']:
            a, b = left['mod'][name], right['mod'][name]
            axes = []
            for axis in ['obs', 'var']:
                x, y = [strings(g[axis][g[axis].attrs['_index']]) for g in [a, b]]
                assert len(set(x)) == len(x) and len(set(y)) == len(y)
                assert set(x) == set(y), (name, axis, 'identities changed')
                pos = {v: i for i, v in enumerate(y)}
                axes.append([pos[v] for v in x])
            def matrix(g):
                d = g['layers/counts'] if 'layers/counts' in g else g['X']
                if isinstance(d, h5py.Dataset):
                    return sparse.csr_matrix(d[:])
                shape = tuple(d.attrs['shape'])
                ctor = sparse.csc_matrix if d.attrs.get('encoding-type') == 'csc_matrix' else sparse.csr_matrix
                return ctor((d['data'][:], d['indices'][:], d['indptr'][:]), shape=shape).tocsr()
            x, y = matrix(a), matrix(b)
            y = y[axes[0], :][:, axes[1]]
            assert (x != y).nnz == 0, (name, 'count matrix changed')
            result[name] = {'shape': list(x.shape), 'equal_counts': True}
    return result


def marker_comparison(old, new):
    paths = sorted((old / 'native/analysis/run/tables').glob('markers_atac_full.tsv*'))
    assert len(paths) == 1, 'need complete ATAC marker family'
    relative = paths[0].relative_to(old)
    a, b = [pd.read_csv(p, sep='\t', float_precision='round_trip') for p in [paths[0], new / relative]]
    keys = ['group', 'feature']
    a, b = [x.set_index(keys).sort_index() for x in [a, b]]
    assert a.index.equals(b.index) and a.columns.equals(b.columns), 'ATAC testing family changed'
    report = {'rows': len(a), 'columns': {}, 'passed': True}
    for column in a:
        x, y = a[column], b[column]
        if pd.api.types.is_numeric_dtype(x) and not pd.api.types.is_bool_dtype(x):
            xv, yv = x.to_numpy(float), y.to_numpy(float)
            mask = np.isfinite(xv) & np.isfinite(yv)
            close = bool(np.allclose(xv, yv, rtol=1e-6, atol=1e-10, equal_nan=True))
            report['columns'][column] = {'within_tolerance': close,
                'max_absolute_difference': float(np.max(np.abs(xv[mask] - yv[mask]))) if mask.any() else None}
        else:
            close = bool(x.fillna('<NA>').equals(y.fillna('<NA>')))
            report['columns'][column] = {'equal': close}
        report['passed'] &= close
    if 'padj' in a:
        report['discoveries_changed_0_05'] = int(((a.padj < .05) != (b.padj < .05)).sum())
        report['discoveries_changed_0_1'] = int(((a.padj < .1) != (b.padj < .1)).sum())
        report['passed'] &= report['discoveries_changed_0_05'] == report['discoveries_changed_0_1'] == 0
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cloud', type=Path, required=True)
    p.add_argument('--build', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--remaining-baseline', type=Path, required=True)
    p.add_argument('--samples', nargs='+', choices=SAMPLES, default=SAMPLES,
                   help='Independently validate selected arms; defaults to all seven.')
    a = p.parse_args()
    assert len(a.samples) == len(set(a.samples)), 'duplicate samples'
    assert Path('/sys/devices/virtual/dmi/id/sys_vendor').read_text().strip() == 'Amazon EC2'
    assert sorted(os.sched_getaffinity(0)) == list(range(16))
    build = json.loads((a.build / 'summary.json').read_text())
    assert build['passed'] and build['reproducible'] and build['pin'] == PIN
    binary = a.build / 'build-a/native/multiomics'
    assert sha(binary) == build['builds']['build-a']['binary_sha256']
    a.out.mkdir(parents=True, exist_ok=False)
    write(a.out / 'plan.json', {'scope': 'native_2m_upgrade_repeats', 'rapidglm_commit': PIN,
        'binary_sha256': sha(binary), 'build_summary_sha256': sha(a.build / 'summary.json'),
        'samples': a.samples, 'reference_timings_reused': True})
    summary = {'passed': False, 'rapidglm_commit': PIN, 'samples': {}}
    env = dict(os.environ, OPENBLAS_NUM_THREADS='8', OMP_NUM_THREADS='8')
    env.pop('OPENBLAS_CORETYPE', None)
    with (a.cloud / 'timing.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        for sample in a.samples:
            root = a.out / sample
            result = {'passed': False}
            summary['samples'][sample] = result
            try:
                old = a.cloud / 'reference-chains/pbmc-pair-v3' if sample == 'pbmc' else a.remaining_baseline / sample
                old = old.resolve()  # Preserve the true origin of whole reused arms.
                prior_audit = json.loads((old / 'audit.json').read_text())
                assert prior_audit.get('passed') if sample == 'pbmc' else prior_audit.get('core_passed'), 'baseline audit failed'
                prior_summary = json.loads((old / 'summary.json').read_text())
                if sample == 'pbmc':
                    prepare_pbmc(argparse.Namespace(out=root, cloud=a.cloud, binary=binary,
                        build_receipt=a.build / 'build-a/receipt.json', depth='2000000',
                        experiment=None, inputs_receipt=None, reference_run=old,
                        motifs=a.cloud / 'reference-chains-control/JASPAR2026_CORE_vertebrates_untrimmed.jaspar',
                        r_library=a.cloud / 'reference-chains-control/presto/library',
                        arc=Path('/data/cellranger-arc-2.2.0/bin/cellranger-arc')))
                    plan = json.loads((root / 'plan.json').read_text())
                else:
                    root.mkdir()
                    for name in ['experiment.csv', 'native-spec.json', 'guide_to_target.tsv']:
                        if (old / name).is_file():
                            (root / name).write_text((old / name).read_text().replace(str(old), str(root)))
                    (root / 'reference').symlink_to(os.path.relpath(old / 'reference', root), target_is_directory=True)
                    plan = json.loads((old / 'plan.json').read_text())
                plan.update(binary=str(binary), binary_sha256=sha(binary), rapidglm_commit=PIN,
                    native_baseline=str(old), native_baseline_plan_sha256=sha(old / 'plan.json'),
                    reference_reuse={'root': str(old / 'reference'), 'audit_sha256': sha(old / 'audit.json'),
                        'summary_sha256': sha(old / 'summary.json'), 'timings_reused': True,
                        'scope': 'Whole untouched original-package arm; no timing is newly measured.'})
                write(root / 'plan.json', plan)
                steps = {}
                start = time.monotonic()
                for name in ['native_count', 'native_regulatory', 'native_perturbation']:
                    if not (old / (name + '.command.json')).is_file():
                        assert name == 'native_perturbation' and sample in ['pbmc', 'hiv']
                        continue
                    command = json.loads((old / (name + '.command.json')).read_text())['argv']
                    command = [x.replace(str(old), str(root)) for x in command]
                    command[0] = str(binary)
                    print('START', sample, name, flush=True)
                    try:
                        steps[name] = run_command(command, root, name, env)
                    except RuntimeError:
                        steps[name] = json.loads((root / (name + '.execution.json')).read_text())
                        log = (root / (name + '.log')).read_text()
                        prior = json.loads((old / (name + '.execution.json')).read_text())
                        assert name == 'native_perturbation' and sample == 'zhao_CRISPRi' and prior['exit_code'] != 0 and 'insufficient Mixscape control cells' in log
                elapsed = time.monotonic() - start
                if sample == 'pbmc':
                    state = {'completed': True, 'arms': {'native': {'completed': True, 'steps': steps, 'wall_seconds': elapsed},
                        'reference': dict(prior_summary['arms']['reference'], timing_reused=True)}, 'comparison_eligible': False}
                else:
                    state = {'completed': all(v['exit_code'] == 0 for v in steps.values()), 'steps': steps}
                write(root / 'summary.json', state)
                audit = audit_pbmc(root) if sample == 'pbmc' else audit_remaining(root)
                write(root / 'audit.json', audit)
                result['functional'] = audit.get('passed', audit.get('core_passed', False))
                result['count_comparison'] = counts_equal(old / 'native/analysis/run/analysis.h5mu', root / 'native/analysis/run/analysis.h5mu')
                result['ATAC_markers'] = marker_comparison(old, root)
                result['native_seconds'] = elapsed
                result['steps_seconds'] = {k: v['wall_seconds'] for k, v in steps.items()}
                result['full_perturbation_coverage'] = audit.get('full_perturbation_coverage')
                result['passed'] = result['functional'] and result['ATAC_markers']['passed']
            except Exception as e:
                result.update(error=str(e), traceback=traceback.format_exc())
            root.mkdir(exist_ok=True)
            write(root / 'upgrade-comparison.json', result)
            write(a.out / 'summary.json', summary)
            print('FINISH', sample, result['passed'], flush=True)
    summary['passed'] = len(summary['samples']) == len(a.samples) and all(v['passed'] for v in summary['samples'].values())
    write(a.out / 'summary.json', summary)
    if not summary['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
