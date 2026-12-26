#!/usr/bin/env python3
"""Freeze a cell downsample with read depth for the CAT native Mixscape check.

Uses existing public, suite-counted CAT DMSO1 matrices and own ambient-FDR calls.
No published cell classes, Mixscape labels or new full-depth processing are used.
The fixed HIC2-vs-NT contrast is chosen before classification, not from its result.
"""
import argparse
from collections import Counter
import json
import os
from pathlib import Path

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
from scipy import io

from run_catatac_native_stages import sha


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--processing', type=Path, required=True)
    p.add_argument('--out-dir', type=Path, required=True)
    a = p.parse_args()
    root = a.out_dir
    root.mkdir(parents=True, exist_ok=False)
    mex = a.processing / 'outs/filtered_feature_bc_matrix'
    files = {name: mex / (name + '.gz') for name in ['matrix.mtx', 'features.tsv', 'barcodes.tsv']}
    files['own_calls'] = a.processing / 'outs/crispr_analysis/ambient_fdr/guide_fdr_calls_per_cell.csv'
    simple = list((a.processing / 'Solo.out/GeneFull/filtered').rglob('emptydrops_results.tsv'))
    assert len(simple) == 1
    files['simple_cells'] = simple[0]
    features = pd.read_csv(files['features.tsv'], sep='\t', header=None, keep_default_na=False)
    cells = pd.read_csv(files['barcodes.tsv'], sep='\t', header=None)[0].str.replace(r'-1$', '', regex=True)
    assert cells.is_unique
    simple = pd.read_csv(simple[0], sep='\t')
    simple = set(simple.loc[simple.is_simple_cell.eq(1), 'barcode'].str.replace(r'-1$', '', regex=True))
    calls = pd.read_csv(files['own_calls'], keep_default_na=False)
    assert set(calls.caller) == {'ambient-fdr'} and set(calls.default_fdr) == {.01}
    calls.index = calls.cell_barcode.str.replace(r'-1$', '', regex=True)
    assert calls.index.is_unique
    def target(call):
        if call in ['', 'None', 'NA']:
            return ''
        labels = {g.rsplit('_', 1)[0] for g in call.split('|')}
        if all(t.startswith('NTC') for t in labels):
            return 'NT'
        return 'HIC2' if labels == {'HIC2'} else ''
    labels = calls.feature_call.map(target).reindex(cells).fillna('')
    matrix = io.mmread(files['matrix.mtx']).tocsr().T.tocsr()
    rna = features[2].eq('Gene Expression').to_numpy()
    matrix = matrix[:, rna].tocsr()
    depth = np.asarray(matrix.sum(axis=1)).ravel()
    genes = np.asarray((matrix > 0).sum(axis=1)).ravel()
    eligible = cells.isin(simple).to_numpy() & (depth >= 1000) & (genes >= 200)
    rng = np.random.default_rng(61006)
    selected = []
    counts = {}
    for t in ['NT', 'HIC2']:
        ids = np.flatnonzero(eligible & labels.eq(t).to_numpy())
        assert len(ids) >= 100, (t, len(ids))
        selected.extend(rng.choice(ids, min(len(ids), 1024), replace=False))
        counts[t] = len(ids)
    selected = np.sort(selected)
    var = pd.DataFrame({'gene_symbols': features.loc[rna, 1].to_numpy()}, index=features.loc[rna, 0].to_numpy())
    assert var.index.is_unique
    obs = pd.DataFrame({'guide_target': labels.iloc[selected].to_numpy(),
                        'guide_call': calls.feature_call.reindex(cells.iloc[selected]).to_numpy()},
                       index=cells.iloc[selected].to_numpy())
    obj = ad.AnnData(matrix[selected].astype('float32'), obs=obs.copy(), var=var)
    obj.layers['counts'] = obj.X.copy()
    md.set_options(pull_on_update=False)
    m = md.MuData({'rna': obj})
    m.obs = obs
    m.write_h5mu(root / 'input.h5mu')
    record = {'schema': 'catatac-mixscape-depth-subset/1', 'sample': 'CAT-ATAC DMSO1',
        'source_processing': str(a.processing), 'inputs': {k: {'path': str(v), 'sha256': sha(v)} for k, v in files.items()},
        'selection': 'Own simple cells; own ambient-FDR single-target HIC2 or NTC-only; RNA >=1000 counts and >=200 genes; random maximum 1024 cells/arm; no phenotype label selection.',
        'seed': 61006, 'eligible_by_target': counts, 'selected_by_target': dict(Counter(obs.guide_target)),
        'cells': obs.index.tolist(), 'genes': matrix.shape[1], 'rna_counts_quantiles': np.quantile(depth[selected], [0, .5, 1]).tolist(),
        'input_h5mu_sha256': sha(root / 'input.h5mu'), 'affinity': sorted(os.sched_getaffinity(0)),
        'scope': 'Supplementary cell downsample at retained sequencing depth; not the 2M-read fixture and not a new full-depth run.'}
    (root / 'selection.json').write_text(json.dumps(record, indent=2) + '\n')
    print(json.dumps({k: v for k, v in record.items() if k not in ['cells', 'inputs']}, indent=2))


if __name__ == '__main__':
    main()
