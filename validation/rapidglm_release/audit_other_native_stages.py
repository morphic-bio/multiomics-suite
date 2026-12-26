#!/usr/bin/env python3
"""Audit six native 2M arms; this can be rerun without repeating processing."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re

import h5py
import numpy as np
import pandas as pd

from audit_catatac_native_stages import index
from run_catatac_native_stages import sha, write


def labels(values):
    return np.array([str(x).removesuffix(' perturbed') + ' KD' if str(x).endswith(' perturbed')
                     else 'KD' if x == 'perturbed' else x for x in values])


def equal(a, b):
    if a.shape != b.shape:
        return False
    if a.dtype.kind in 'fciub' and b.dtype.kind in 'fciub':
        return np.array_equal(a, b, equal_nan=True)
    return np.array_equal(a, b)


DOUBLET_TIMERS = {'preprocessing_seconds', 'feature_seconds', 'training_seconds'}


def without_doublet_timers(value):
    if isinstance(value, dict):
        return {k: without_doublet_timers(v) for k,v in value.items() if k not in DOUBLET_TIMERS}
    if isinstance(value, list):
        return [without_doublet_timers(v) for v in value]
    return value


def h5_compare(new, old, neutral=False):
    """Compare all scientific datasets, including full-precision probabilities.

    `uns` contains command/build/timing metadata and is excluded explicitly.
    Only the two categorical Mixscape class fields may have a label change.
    """
    checked = []
    with h5py.File(new) as a, h5py.File(old) as b:
        def paths(h):
            out = []
            h.visititems(lambda p, obj: out.append(p) if isinstance(obj, h5py.Dataset)
                         and 'uns' not in p.split('/') else None)
            return out
        aa, bb = paths(a), paths(b)
        assert aa == bb, (str(new), 'HDF5 dataset inventory', set(aa)^set(bb))
        special = set()
        if neutral:
            for p in aa:
                parts = p.split('/')
                if len(parts) > 1 and parts[-2] in ['mixscape_class', 'mixscape_class.global']:
                    special.add('/'.join(parts[:-1]))
            for p in special:
                ca, cb = a[p], b[p]
                assert {'codes', 'categories'} <= set(ca) and set(ca) == set(cb)
                va = ca['categories'].asstr()[:][ca['codes'][:]]
                vb = cb['categories'].asstr()[:][cb['codes'][:]]
                assert equal(labels(va), vb), (str(new), p, 'neutral class labels')
                checked.append(p)
        for p in aa:
            if '/'.join(p.split('/')[:-1]) in special:
                continue
            da, db = a[p], b[p]
            va = da.asstr()[()] if h5py.check_string_dtype(da.dtype) else da[()]
            vb = db.asstr()[()] if h5py.check_string_dtype(db.dtype) else db[()]
            assert equal(np.asarray(va), np.asarray(vb)), (str(new), p, 'scientific values differ')
            checked.append(p)
    return len(checked)


def compare_stage(new, old, neutral=False):
    report = {'hdf5_scientific_datasets': {}, 'tables': {},
              'excluded_metadata': 'HDF5 uns and stage_timings.tsv; run_record checked separately',
              'neutral_label_mapping': 'perturbed -> KD in Mixscape class fields only' if neutral else None}
    files = lambda p: sorted([*p.glob('*.h5mu'), *p.glob('*.h5ad')])
    assert [p.name for p in files(new)] == [p.name for p in files(old)]
    for p in files(new):
        report['hdf5_scientific_datasets'][p.name] = h5_compare(p, old/p.name, neutral)
    tables = lambda p: sorted(x.name for x in (p/'tables').iterdir() if x.name != 'stage_timings.tsv')
    assert tables(new) == tables(old)
    for name in tables(new):
        a, b = new/'tables'/name, old/'tables'/name
        if sha(a) == sha(b):
            report['tables'][name] = 'byte identical'
            continue
        x, y = [pd.read_csv(p, sep='\t', keep_default_na=False) for p in [a,b]]
        if neutral:
            for col in ['mixscape_class', 'mixscape_class.global']:
                if col in x:
                    x[col] = labels(x[col])
        pd.testing.assert_frame_equal(x, y, check_exact=True)
        report['tables'][name] = 'exact values (compression or recorded class-label normalization)'
    return report


def audit(root, reference, allow_insufficient_controls=False):
    count = root/'count'
    load = lambda path: json.loads(path.read_text())
    pre = load(root/'preflight.json')
    exit_code = load(root/'execution.json')['exit']
    run = load(count/'multiomics_run.json')
    stages = {s['name']: s['status'] for s in run['stages']}
    assert len(stages) == (6 if pre['perturbation'] else 5)
    limited = stages.get('analysis_perturbation') == 'failed'
    if limited:
        assert allow_insufficient_controls and pre['sample'].startswith('zhao_') and exit_code != 0
        assert all(v == 'complete' for k,v in stages.items() if k != 'analysis_perturbation')
        reason = 'error: insufficient Mixscape control cells in split: all'
        assert reason in (count/'logs/analysis_perturbation.analysis_perturbation.log').read_text()
        baseline_execution = load(root/'baseline-execution.json')
        assert baseline_execution['perturbation']['exit'] != 0
        assert reason in (root/'perturbation-baseline.log').read_text()
    else:
        assert exit_code == 0 and all(v == 'complete' for v in stages.values())
    analyses = ['run', 'regulatory'] + (['perturbation'] if pre['perturbation'] and not limited else [])
    records = {s: load(count/'analysis'/s/'run_record.json')['results'] for s in analyses}
    d = records['run']['doublets']
    assert d['method'].startswith('iterative-xgb') and d['stage'] == 'pre-qc'
    assert d['n_predicted_doublets'] > 0 and d['n_removed'] > 0 and d['n_unscored_cells'] == 0
    table = lambda p: pd.read_csv(p, sep='\t', keep_default_na=False)
    before = table(count/'analysis/run/tables/cells_before_qc.tsv')
    scored = table(count/'analysis/run/tables/cells_doublet_scoring.tsv')
    after = table(count/'analysis/run/tables/cells.tsv')
    assert before.barcode.tolist() == scored.barcode.tolist()
    assert len(before) == d['n_scoring_input_cells']
    passed = before.pass_qc.astype(bool) & ~scored.predicted_doublet.astype(bool)
    assert after.barcode.tolist() == before.loc[passed, 'barcode'].tolist(), 'QC/doublet propagation'
    assert not after.predicted_doublet.any()
    clusters = {c: int(after[c].nunique()) for c in ['rna_leiden', 'atac_leiden', 'wnn_leiden']}
    assert all(n > 1 for n in clusters.values()), clusters
    assert not records['run']['unused_options']
    expected, mixscape = [], None
    if pre['perturbation']:
        col, control = ('compound', 'Vehicle') if pre['sample'] == 'dogmaplex' else ('guide_target', 'NT')
        eligible = after[col].ne('')
        expected = after.loc[eligible, 'barcode'].tolist()
        if limited:
            ncontrol = int((after[col] == control).sum())
            assert ncontrol < 5 and len(expected) > ncontrol
            mixscape = {'status': 'insufficient_controls', 'models': 0, 'control_cells': ncontrol,
                        'minimum_control_cells': 5, 'neighbors': 5,
                        'baseline_reproduces_failure': True,
                        'interpretation': 'Pipeline stopped correctly; no fitted model or negative biological conclusion.'}
    if pre['perturbation'] and not limited:
        unlabelled = records['perturbation']['unlabelled_cells']
        assert all(unlabelled[k] == v for k,v in {'cells_in': len(after),
                   'cells_dropped': int((~eligible).sum()), 'cells_kept': len(expected)}.items())
        cells = table(count/'analysis/perturbation/tables/cells.tsv')
        assert cells.iloc[:,0].tolist() == expected
        assert (cells[col] == control).sum() >= 5
        if pre['sample'].startswith('zhao_'):
            assert not set(cells.guide_assignment_status) & {'unresolved_guide', 'mixed_target', 'no_call'}
            design = table(root/'guide_to_target.tsv')
            assert len(design) == 551 and (~design.eligible_for_tests.astype(bool)).sum() == 90
        models = table(count/'analysis/perturbation/tables/mixscape_models.tsv')
        assert len(models) > 0
        with h5py.File(count/'analysis/perturbation/perturbation_signature.h5ad') as h:
            assert index(h['obs']) == expected
            raw = h['obsm/control_neighbor_indices'][:]
            neighbors = raw.astype(int)
            assert raw.shape == (len(cells),5) and np.array_equal(raw, neighbors)
            assert (neighbors >= 0).all() and (neighbors < len(cells)).all()
            assert (cells[col].to_numpy()[neighbors] == control).all()
            if pre['sample'] == 'dogmaplex':
                donor = cells.donor.to_numpy()
                assert (donor[neighbors] == donor[:,None]).all(), 'donor-matched controls'
        mixscape = {'models': len(models), 'model_status': models.status.value_counts().to_dict(),
                    'control_cells': int((cells[col] == control).sum()), 'neighbors': 5,
                    'classifications': {c: cells[c].value_counts().to_dict() for c in cells if c.startswith('mixscape_class')},
                    'signature_split': 'donor' if pre['sample'] == 'dogmaplex' else None,
                    'record': records['perturbation']['mixscape'], 'lda': records['perturbation'].get('lda')}
    axes = {}
    for stage in analyses:
        wanted = expected if stage == 'perturbation' else after.barcode.tolist()
        with h5py.File(count/'analysis'/stage/'analysis.h5mu') as h:
            assert index(h['obs']) == wanted
            axes[stage] = {}
            for name, mod in h['mod'].items():
                assert index(mod['obs']) == wanted, (stage, name, 'cell alignment')
                axes[stage][name] = [len(wanted), len(index(mod['var']))]
            assert {'rna', 'atac'} <= set(axes[stage])
            if pre['sample'].startswith('zhao_'):
                assert axes[stage]['guide'][1] == 551
    with h5py.File(count/'analysis/regulatory/motif_scores.h5ad') as h:
        x = h['X']; values = x['data'][:] if isinstance(x,h5py.Group) else x[:]
        finite = np.isfinite(values)
        assert finite.any() and np.any(values[finite] != 0), 'chromVAR not exercised'
        motif_values = {'finite': int(finite.sum()), 'missing': int((~finite).sum())}
    protein = None
    if pre['protein']:
        protein = records['run']['protein']
        assert protein['normalization_used'] == 'dsb'
        assert protein['normalization']['n_empty_droplets'] > 0 and protein['normalization']['n_isotypes'] > 0
        assert after.protein_leiden.nunique() > 1
        clusters['protein_leiden'] = int(after.protein_leiden.nunique())
        with h5py.File(count/'analysis/run/analysis.h5mu') as h:
            x = h['mod/protein/X/data'][:]
            assert np.isfinite(x).all() and np.ptp(x) > 0
    markers = table(count/'analysis/run/tables/markers_atac_full.tsv.gz')
    assert len(markers) and markers.test_valid.any(), 'RapidGLM LR markers not exercised'
    unchanged = []
    current = list((count/'package').glob('*.h5mu'))
    prior = list((reference/'package').glob('*.h5mu'))
    assert len(current) == len(prior) == 1
    with h5py.File(current[0]) as new, h5py.File(prior[0]) as old:
        assert index(new['obs']) == index(old['obs']) and len(index(new['obs'])) == len(before)
        assert set(new['mod']) == set(old['mod'])
        for name in new['mod']:
            x,y = new['mod'][name],old['mod'][name]
            assert index(x['obs']) == index(y['obs']) and index(x['var']) == index(y['var'])
            for field in ['data','indices','indptr']:
                assert equal(x['X'][field][:],y['X'][field][:]), (name,field,'packaged counts')
            unchanged.append(name)
    baseline = {s: compare_stage(count/'analysis'/s, root/'baseline_analysis'/s,
                                pre['sample'] in ['dogmaplex','zhao_CRISPRa'] and s == 'perturbation') for s in analyses}
    for s in analyses:
        old = load(root/'baseline_analysis'/s/'run_record.json')['results']
        for key in ['doublets','protein','mixscape','mixscape_models','lda','unlabelled_cells']:
            if key in records[s]:
                x, y = records[s][key], old[key]
                if key == 'doublets':
                    x, y = without_doublet_timers(x), without_doublet_timers(y)
                if key == 'protein':
                    x, y = json.loads(json.dumps(x)), json.loads(json.dumps(y))
                    for value in [x,y]:
                        value.get('clusters', {}).pop('seconds', None)
                if key == 'mixscape' and isinstance(x,dict):
                    x = dict(x); y = dict(y)
                    if x.get('perturbation_type') == 'perturbed': x['perturbation_type'] = 'KD'
                assert x == y, (s, key, 'baseline scientific record')
    successful = [line for line in (root/'exec.trace').read_text().splitlines() if re.search(r'= 0\s*$',line)]
    executables, native_stages = Counter(), 0
    helpers, extra = set(pre['runtime_helpers']), {x['path'] for x in pre['extra_executables']}
    for line in successful:
        if 'execveat(' in line:
            assert 'AT_EMPTY_PATH' in line and ('"multiomics"' in line or pre['binary'] in line),line
            native_stages += 1
        elif 'execve(' in line:
            match = re.search(r'execve\("([^"]+)"',line); assert match,line
            exe = match.group(1)
            assert exe == pre['binary'] or Path(exe).name in helpers or exe in extra,line
            executables[exe] += 1
    assert native_stages >= len(stages)
    return {'passed': not limited, 'scientific_checks_passed': True, 'pipeline_complete': not limited,
        'status': 'insufficient_controls' if limited else 'complete',
        'sample': pre['sample'], 'binary_sha256': pre['binary_sha256'],
        'baseline_sha256': pre['baseline_sha256'], 'stages': stages,
        'packaged_count_modalities_exactly_equal_to_previous_run': unchanged,
        'cells': {'packaged':len(before), 'qc_pass':int(before.pass_qc.sum()),
                  'doublets_called_before_qc':d['n_predicted_doublets'], 'doublets_removed_after_qc':d['n_removed'],
                  'after_qc_and_doublets':len(after), 'perturbation_eligible':len(expected) if pre['perturbation'] else None},
        'clusters':clusters, 'modalities':axes, 'chromvar_values':motif_values, 'protein':protein,
        'mixscape':mixscape, 'atac_lr':{'tested':len(markers),'valid':int(markers.test_valid.sum())},
        'working_baseline_fixed_input_comparison':baseline,
        'excluded_doublet_record_timers': sorted(DOUBLET_TIMERS),
        'excluded_protein_record_timers': ['clusters.seconds'],
        'runtime_audit':{'same_binary_stage_execs':native_stages,'external_helpers':dict(executables),
                         'R_Python_or_external_analysis_executables':[]},
        'scope':pre['metadata']['interpretation'], 'qc_policy':pre['qc_policy']}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('--reference-run',type=Path,required=True)
    p.add_argument('--allow-insufficient-controls',action='store_true',
                   help='Verify a Zhao control-shortage failure against the same baseline failure; keep passed=false.')
    a = p.parse_args()
    result = audit(a.root,a.reference_run,a.allow_insufficient_controls)
    write(a.root/'review.json',result)
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
