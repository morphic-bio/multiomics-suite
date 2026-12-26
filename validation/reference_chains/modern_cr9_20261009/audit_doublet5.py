"""Verify executed R repeats and their actual use in downstream cell selection."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def check_doublets(out, require_downstream=True):
    root = out / 'doublet_runs' if require_downstream else out
    record = json.loads((root / 'record.json').read_text())
    assert record['completed'] and record['n_runs_requested'] == record['n_runs_completed'] == 5
    runs = record['runs']
    assert set(runs) == {'1', '2', '3', '4', '5'}
    assert len({r['seed'] for r in runs.values()}) == 5
    assert all(r['status'] == 'complete' and r['seconds'] > 0 for r in runs.values())
    assert record['parallel']['concurrent_runs'] == 1
    assert record['parallel']['BiocParallel_workers'] == 16
    aggregate = rows(root / 'aggregate.tsv')
    cells = [r['barcode'] for r in aggregate]
    assert len(cells) == len(set(cells)) == record['input_cells']
    scores, masks, evidence = [], [], {}
    for i in range(1, 6):
        p = root / f'run{i}.tsv'
        table = rows(p)
        assert [r['barcode'] for r in table] == cells
        scores.append([float(r['score']) for r in table])
        masks.append([r['include_in_training'] == 'TRUE' for r in table])
        assert (root / f'run{i}.rds').stat().st_size > 0
        evidence[p.name] = hashlib.sha256(p.read_bytes()).hexdigest()
    scores = np.array(scores)
    assert np.isfinite(scores).all() and np.all((scores >= 0) & (scores <= 1))
    mean = scores.mean(axis=0)
    observed = np.array([float(r['score']) for r in aggregate])
    assert np.allclose(mean, observed, rtol=0, atol=1e-14)
    majority = np.array(masks).sum(axis=0) >= 3
    assert np.array_equal(majority, [r['include_in_training'] == 'TRUE' for r in aggregate])
    threshold = record['threshold']
    assert np.isfinite(threshold) and 0 <= threshold <= 1
    calls = np.where(observed > threshold, 'doublet', 'singlet')
    assert np.array_equal(calls, [r['class'] for r in aggregate])
    assert sum(calls == 'doublet') == record['n_doublets']
    pooled = rows(root / 'threshold_input.tsv')
    real = [r for r in pooled if r['type'] == 'real']
    artificial = [r for r in pooled if r['type'] == 'doublet']
    assert len(artificial) == record['pooled_artificial_cells'] == sum(r['artificial_cells'] for r in runs.values())
    assert [r['barcode'] for r in real] == cells
    assert np.allclose([float(r['score']) for r in real], observed, rtol=0, atol=1e-14)
    if require_downstream:
        pipeline = json.loads((out / 'record.json').read_text())
        assert pipeline['doublet_protocol'] == record
        assert pipeline['config']['doublet_runs'] == 5
        assert pipeline['config']['doublet_aggregation'] == 'mean_score_pooled_artificial'
        assert pipeline['config']['doublet_capture_policy'] == 'one_capture'
        assert (out / 'input_cells.txt').read_text().splitlines() == cells
        qc = rows(out / 'qc.tsv')
        assert [r['barcode'] for r in qc] == cells
        assert np.allclose([float(r['doublet_score']) for r in qc], observed, rtol=0, atol=1e-14)
        assert [r['doublet_class'] for r in qc] == calls.tolist()
        retained = [r['barcode'] for r in qc if r['retained'] == 'TRUE']
        final = rows(out / 'cells.tsv')
        assert [r['barcode'] for r in final] == retained
        assert all(r['doublet_class'] == 'singlet' for r in final)
    return {'passed': True, 'executed_runs': 5, 'distinct_seeds': 5,
            'score_mean_verified': True, 'training_majority_verified': True,
            'downstream_selection_verified': require_downstream,
            'threshold': threshold, 'input_cells': len(cells),
            'doublets': record['n_doublets'], 'run_score_sha256': evidence}
