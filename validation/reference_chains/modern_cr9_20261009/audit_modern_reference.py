#!/usr/bin/env python3
"""Output/version/numerical checks, independent of native outputs or cell lists."""
import argparse
import csv
import json
import os
from pathlib import Path

os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import h5py
import numpy as np
from audit_doublet5 import check_doublets


def read(path):
    return json.loads(path.read_text())


def rows(path, delimiter='\t'):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def embedding(path, delimiter='\t'):
    with path.open() as stream:
        reader = csv.reader(stream, delimiter=delimiter)
        next(reader)
        data = np.array([[float(v) for v in row[1:]] for row in reader])
    assert data.ndim == 2 and min(data.shape) >= 2 and np.isfinite(data).all(), str(path)
    singular = np.linalg.svd(data-data.mean(0), compute_uv=False)
    assert singular[0] > 0 and singular[-1] > 1e-8*singular[0], str(path)+' degenerate'
    return {'shape': list(data.shape), 'rank_ratio': float(singular[-1]/singular[0])}


def audit(base, counters_only):
    counter = base/'counters'
    plan = read(counter/'plan.json')
    result = {'passed': False, 'scientific_agreement': 'not_established_by_this_audit',
              'counter_embeddings': {}, 'guide_floor': plan['CRISPR_min_UMI']}
    for name, version in [('cr','9.0.1'), ('arc','2.2.0')]:
        assert read(counter/(name+'.execution.json'))['exit_code'] == 0
        assert version in json.dumps(read(counter/name/'_versions'))
        state = read(counter/name/'_finalstate')
        assert state and not any(x['state'] == 'failed' for x in state)
        assert any(x['state'] == 'complete' and x['name'].endswith('_CS') for x in state)
        files = sorted((counter/name/'outs/analysis').rglob('*projection.csv'))
        assert files, name+' secondary embeddings missing'
        result['counter_embeddings'][name] = {str(p.relative_to(counter)): embedding(p, ',') for p in files}
    for p in ['arc/outs/atac_peaks.bed','arc/outs/atac_fragments.tsv.gz',
              'cr/outs/raw_feature_bc_matrix.h5','cr/outs/filtered_feature_bc_matrix.h5']:
        assert (counter/p).is_file() and (counter/p).stat().st_size > 0, p
    floor = plan['CRISPR_min_UMI']
    if floor is not None:
        calls = rows(counter/'cr/outs/crispr_analysis/protospacer_calls_per_cell.csv', ',')
        with h5py.File(counter/'cr/outs/filtered_feature_bc_matrix.h5') as handle:
            matrix = handle['matrix']
            ids = matrix['features/id'].asstr()[:].tolist()
            types = matrix['features/feature_type'].asstr()[:]
            guide_indices = {i for i,t in enumerate(types) if t == 'CRISPR Guide Capture'}
            barcodes = matrix['barcodes'].asstr()[:].tolist()
            bc_lookup = {b:i for i,b in enumerate(barcodes)}
            feature_lookup = {f:i for i,f in enumerate(ids)}
            assert len(bc_lookup) == len(barcodes)
            ptr = matrix['indptr'][:]
            pairs = called_cells = 0
            seen = set()
            for row in calls:
                bc = row['cell_barcode']
                assert bc not in seen
                seen.add(bc)
                text = row['feature_call']
                if not text or text in ['None','No guide molecules','No confident call']:
                    continue
                features = text.split('|')
                assert len(features) == int(row['num_features'])
                col = bc_lookup[bc]
                start, end = ptr[col:col+2]
                counts = dict(zip(matrix['indices'][start:end], matrix['data'][start:end]))
                for feature in features:
                    i = feature_lookup[feature]
                    assert i in guide_indices and counts.get(i,0) >= floor, (bc, feature, counts.get(i,0), floor)
                    pairs += 1
                called_cells += 1
            result['guide_calls'] = {'called_cells': called_cells, 'called_pairs': pairs,
                'filtered_cells': len(barcodes), 'fraction_called': called_cells/len(barcodes),
                'every_called_pair_meets_floor': True}
            assert pairs > 0, 'No guide/CellTag calls above the requested UMI floor'
    if not counters_only:
        out = base/'reference'
        record = read(out/'record.json')
        result['doublet_protocol'] = check_doublets(out)
        assert record['completed'] and record['config']['threads'] == 16
        assert record['config']['scope'] == 'independent_cr_arc'
        assert all(s['status'] == 'complete' for s in record['stages'].values())
        required = ['load_counts','scDblFinder_pre_qc','atac_tfidf_lsi','wnn_leiden_umap',
                    'atac_markers_lr','motif_scan_chromvar','peak_gene_links','write_outputs']
        assert all(s in record['stages'] for s in required)
        assert all(np.isfinite(v) and v < 1e-4 for v in record['svd_validation'].values())
        assert record['parallel']['future_workers'] == record['parallel']['BiocParallel_workers'] == 16
        dispatch = read(out/'atac_marker_chunks/dispatch.json')
        assert dispatch['workers'] == 16 and len(set(dispatch['distinct_worker_pids'])) == 16
        result['retained_cells'] = record['retained_cells']
        assert len(rows(out/'cells.tsv')) == result['retained_cells'] > 20
        result['embeddings'] = {n: embedding(out/(n+'.tsv')) for n in ['pca','lsi','rna.umap','atac.umap','wnn.umap']}
        assays = ['rna','atac','motif','gene_activity']
        if plan['sample'] in ['hiv','dogmaplex']:
            assays.append('protein')
            assert record['stages']['protein_dsb']['status'] == 'complete'
            assert record['protein']['empty_droplets'] >= 2 and record['protein']['isotypes']
            result['protein'] = record['protein']
            result['hash'] = record['hash']
            for n in ['protein.pca','protein.umap']:
                result['embeddings'][n] = embedding(out/(n+'.tsv'))
        result['markers'] = {}
        for assay in assays:
            table = rows(out/(assay+'_markers.tsv'))
            valid = [r for r in table if r.get('test_valid','true').lower() == 'true']
            assert valid, assay+' no valid marker tests'
            assert all(np.isfinite(float(r[k])) and 0 <= float(r[k]) <= 1 for r in valid for k in ['p_val','p_bh_group'])
            result['markers'][assay] = {'rows': len(table), 'valid': len(valid)}
        assert rows(out/'peak_gene_links.tsv'), 'No peak-gene links'
        with h5py.File(out/'chromvar_scores.h5') as handle:
            x = handle['values'][:]
            assert np.isfinite(x).any() and np.std(x[np.isfinite(x)]) > 0
        result['perturbation'] = record.get('perturbation', {'status': 'not_applicable'})
        assert result['perturbation'].get('lda', {}).get('status') != 'failed', 'Original R LDA failed'
        result['parallel_stages'] = {k: v['parallel'] for k,v in record['stages'].items()}
    result['passed'] = True
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--counters-only', action='store_true')
    args = parser.parse_args()
    try:
        result = audit(args.root, args.counters_only)
    except Exception as exc:
        result = {'passed': False, 'error': str(exc) or type(exc).__name__}
    output = args.root/('counter-audit.json' if args.counters_only else 'audit.json')
    output.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if result['passed'] else 1)
