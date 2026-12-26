#!/usr/bin/env python3
"""Audit repeated scDblFinder plus downstream results, including ARC-only PBMC."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from audit_doublet5 import check_doublets
from audit_modern_reference import audit, embedding, rows


def corrected(base, sample):
    if sample != 'pbmc':
        return audit(base, False)
    out = base / 'reference'
    r = json.loads((out / 'record.json').read_text())
    assert r['completed'] and r['config']['scope'] == 'independent_arc'
    assert r['config']['threads'] == 16
    assert all(s['status'] == 'complete' for s in r['stages'].values())
    required = ['scDblFinder_pre_qc','rna_normalize_hvg_pca','atac_tfidf_lsi',
                'wnn_leiden_umap','atac_markers_lr','motif_scan_chromvar','peak_gene_links','write_outputs']
    assert all(s in r['stages'] for s in required)
    assert all(np.isfinite(v) and v < 1e-4 for v in r['svd_validation'].values())
    dispatch = json.loads((out/'atac_marker_chunks/dispatch.json').read_text())
    assert dispatch['workers'] == len(set(dispatch['distinct_worker_pids'])) == 16
    for assay in ['rna','atac','motif','gene_activity']:
        table = rows(out/(assay+'_markers.tsv'))
        valid = [x for x in table if x.get('test_valid','true').lower()=='true']
        assert valid
        assert all(np.isfinite(float(x[k])) and 0 <= float(x[k]) <= 1
                   for x in valid for k in ['p_val','p_bh_group'])
    assert rows(out/'peak_gene_links.tsv')
    with h5py.File(out/'chromvar_scores.h5') as h:
        values = h['values'][:]
        assert np.isfinite(values).any() and np.std(values[np.isfinite(values)]) > 0
    return {'passed': True,'doublet_protocol':check_doublets(out),
            'retained_cells':r['retained_cells'],
            'scientific_agreement':'not_established_by_this_audit',
            'embeddings':{n:embedding(out/(n+'.tsv')) for n in
                          ['pca','lsi','rna.umap','atac.umap','wnn.umap']}}


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    p.add_argument('--sample',required=True)
    a = p.parse_args()
    try:
        result = corrected(a.root,a.sample)
    except Exception as exc:
        result = {'passed':False,'error':str(exc) or type(exc).__name__}
    (a.root/'audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(result,indent=2))
    raise SystemExit(0 if result['passed'] else 1)
