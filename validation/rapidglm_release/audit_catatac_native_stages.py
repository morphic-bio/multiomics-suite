#!/usr/bin/env python3
"""Check actual stage execution, cell propagation and external executable use."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re

import h5py
import numpy as np
import pandas as pd


def index(group):
    return group[group.attrs.get('_index', '_index')].asstr()[:].tolist()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root', type=Path)
    p.add_argument('--reference-run', type=Path, help='previous count run on the identical FASTQs')
    a = p.parse_args()
    root, count = a.root, a.root / 'count'
    load = lambda path: json.loads(path.read_text())
    pre = load(root / 'preflight.json')
    assert load(root / 'execution.json')['exit'] == 0
    run = load(count / 'multiomics_run.json')
    stages = {s['name']: s['status'] for s in run['stages']}
    assert len(stages) == 6 and all(v == 'complete' for v in stages.values())
    records = {s: load(count / 'analysis' / s / 'run_record.json')
               for s in ['run', 'regulatory', 'perturbation']}
    d = records['run']['results']['doublets']
    assert d['method'].startswith('iterative-xgb') and d['stage'] == 'pre-qc'
    assert d['n_predicted_doublets'] > 0 and d['n_removed'] > 0 and d['n_unscored_cells'] == 0
    before = pd.read_csv(count / 'analysis/run/tables/cells_before_qc.tsv', sep='\t')
    scored = pd.read_csv(count / 'analysis/run/tables/cells_doublet_scoring.tsv', sep='\t')
    after = pd.read_csv(count / 'analysis/run/tables/cells.tsv', sep='\t')
    assert before.barcode.tolist() == scored.barcode.tolist()
    assert len(before) == d['n_scoring_input_cells']
    passed = before.pass_qc.astype(bool) & ~scored.predicted_doublet.astype(bool)
    assert after.barcode.tolist() == before.loc[passed, 'barcode'].tolist(), 'QC/doublet propagation'
    assert not after.predicted_doublet.any()
    clusters = {c: int(after[c].nunique()) for c in ['rna_leiden', 'atac_leiden', 'wnn_leiden']}
    assert all(n > 1 for n in clusters.values()), clusters
    assert not records['run']['results']['unused_options']
    assignment = pd.read_csv(count / 'package/guide_targets.tsv', sep='\t', keep_default_na=False).set_index('barcode')
    assignment = assignment.loc[after.barcode]
    eligible = assignment.guide_target.ne('')
    expected = assignment.index[eligible].tolist()
    unlabelled = records['perturbation']['results']['unlabelled_cells']
    assert unlabelled['cells_in'] == len(after)
    assert unlabelled['cells_dropped'] == int((~eligible).sum())
    assert unlabelled['cells_kept'] == len(expected)
    axes = {}
    for s, cells in [('run', after.barcode.tolist()), ('regulatory', after.barcode.tolist()),
                     ('perturbation', expected)]:
        with h5py.File(count / 'analysis' / s / 'analysis.h5mu') as h:
            assert index(h['obs']) == cells
            axes[s] = {}
            for name, mod in h['mod'].items():
                assert index(mod['obs']) == cells, (s, name, 'cell alignment')
                axes[s][name] = [len(cells), len(index(mod['var']))]
            assert {'rna', 'atac', 'guide'} <= set(axes[s])
    with h5py.File(count / 'analysis/regulatory/motif_scores.h5ad') as h:
        x = h['X']
        values = x['data'][:] if isinstance(x, h5py.Group) else x[:]
        finite = np.isfinite(values)
        assert finite.any() and np.any(values[finite] != 0), 'chromVAR was not exercised'
        motif_values = {'finite': int(finite.sum()), 'missing': int((~finite).sum())}
    cells = pd.read_csv(count / 'analysis/perturbation/tables/cells.tsv', sep='\t', keep_default_na=False)
    assert cells.iloc[:, 0].tolist() == expected
    classifications = {c: cells[c].value_counts().to_dict() for c in cells if 'mixscape' in c.lower()}
    assert classifications, 'missing Mixscape classifications'
    models = pd.read_csv(count / 'analysis/perturbation/tables/mixscape_models.tsv', sep='\t')
    assert len(models) > 0, 'no Mixscape targets tested'
    effects = {}
    for path in sorted((count / 'analysis/perturbation/tables').glob('*effects*')):
        table = pd.read_csv(path, sep='\t')
        effects[path.name] = len(table)
    markers = pd.read_csv(count / 'analysis/run/tables/markers_atac_full.tsv.gz', sep='\t')
    assert len(markers) > 0 and markers.test_valid.any(), 'RapidGLM LR markers not exercised'
    trace = (root / 'exec.trace').read_text()
    successful = [line for line in trace.splitlines() if re.search(r'= 0\s*$', line)]
    executables, native_stages = Counter(), 0
    helpers = set(pre['runtime_helpers'])
    for line in successful:
        if 'execveat(' in line:
            assert 'AT_EMPTY_PATH' in line, line
            # Count's verified same-binary file descriptor; record its exact argv.
            assert '"multiomics"' in line or pre['binary'] in line, line
            native_stages += 1
        elif 'execve(' in line:
            match = re.search(r'execve\("([^"]+)"', line)
            assert match, line
            exe = match.group(1)
            assert exe == pre['binary'] or Path(exe).name in helpers, line
            executables[exe] += 1
    assert native_stages >= 6, 'stage process execution not captured'
    unchanged = []
    if a.reference_run:
        with h5py.File(count / 'package/DMSO1.h5mu') as new, \
             h5py.File(a.reference_run / 'package/DMSO1.h5mu') as old:
            assert index(new['obs']) == index(old['obs'])
            assert set(new['mod']) == set(old['mod'])
            for name in new['mod']:
                x, y = new['mod'][name], old['mod'][name]
                assert index(x['obs']) == index(y['obs']) and index(x['var']) == index(y['var'])
                for field in ['data', 'indices', 'indptr']:
                    assert np.array_equal(x['X'][field][:], y['X'][field][:]), (name, field)
                unchanged.append(name)
    report = {'passed': True, 'binary_sha256': pre['binary_sha256'], 'stages': stages,
        'packaged_count_modalities_exactly_equal_to_previous_run': unchanged,
        'cells': {'packaged': len(before), 'qc_pass': int(before.pass_qc.sum()),
                  'doublets_called_before_qc': d['n_predicted_doublets'], 'doublets_removed_after_qc': d['n_removed'],
                  'after_qc_and_doublets': len(after), 'perturbation_eligible': len(expected),
                  'unlabelled_or_mixed_dropped': int((~eligible).sum())},
        'clusters': clusters, 'modalities': axes, 'chromvar_values': motif_values,
        'mixscape': {'models': len(models), 'classifications': classifications},
        'effect_tables': effects, 'atac_lr': {'tested': len(markers), 'valid': int(markers.test_valid.sum())},
        'runtime_audit': {'same_binary_stage_execs': native_stages, 'external_helpers': dict(executables),
                          'R_Python_or_external_analysis_executables': []},
        'scope': 'Native CAT downsample stage coverage; no protein, arrayed-dose or full-depth biological qualification.'}
    (root / 'review.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
