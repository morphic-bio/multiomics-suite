#!/usr/bin/env python3
"""Audit completed PBMC arms and summarize observed agreement, not equivalence."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
from scipy import sparse, stats


REFERENCE_STAGES = ['load_counts','reference_annotation','assemble','scDblFinder_pre_qc',
    'fragment_qc','filter_cells','rna_normalize_hvg_pca','rna_neighbors_leiden_umap',
    'cluster_peak_calling','gene_activity','write_gene_activity','atac_tfidf_lsi',
    'atac_neighbors_leiden_umap','wnn_leiden_umap','rna_markers','atac_markers_lr',
    'motif_scan_chromvar','motif_markers','peak_gene_links','write_outputs']


def strings(ds):
    return ds.asstr()[:].tolist()


def column(g, key):
    x=g[key]
    if isinstance(x,h5py.Dataset):
        return x.asstr()[:].tolist() if x.dtype.kind in 'OSU' else x[:].tolist()
    cats=strings(x['categories']);return [cats[i] if i>=0 else None for i in x['codes'][:]]


def canonical(x):
    return x[:-2] if x.endswith('-1') else x


def ari(a,b):
    # Adjusted Rand index without a package dependency in the audit environment.
    _,ai=np.unique(a,return_inverse=True);_,bi=np.unique(b,return_inverse=True)
    table=np.zeros((ai.max()+1,bi.max()+1),dtype=np.int64)
    np.add.at(table,(ai,bi),1)
    choose=lambda n: np.sum(n*(n-1)/2)
    n=len(a);total=n*(n-1)/2
    left,right=choose(table.sum(1)),choose(table.sum(0))
    expected=left*right/total
    maximum=(left+right)/2
    return float((choose(table)-expected)/(maximum-expected)) if maximum!=expected else 1.0


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def count_agreement(root):
    """Raw RNA on common independently called cells/genes; no label borrowing."""
    ownfile=next((root/'native/package').glob('*.h5mu'))
    with h5py.File(ownfile) as f:
        r=f['mod/rna'];x=r['layers/counts'] if 'layers/counts' in r else r['X']
        a=sparse.csr_matrix((x['data'][:],x['indices'][:],x['indptr'][:]),shape=tuple(x.attrs['shape']))
        ac=[canonical(x) for x in strings(r['obs'][r['obs'].attrs['_index']])]
        ag=strings(r['var'][r['var'].attrs['_index']])
    with h5py.File(root/'reference/arc/outs/filtered_feature_bc_matrix.h5') as f:
        m=f['matrix']
        b=sparse.csc_matrix((m['data'][:],m['indices'][:],m['indptr'][:]),shape=tuple(m['shape'][:])).T.tocsr()
        bc=[canonical(x) for x in strings(m['barcodes'])]
        bg=strings(m['features/id']); types=strings(m['features/feature_type'])
        select=np.array([t=='Gene Expression' for t in types]);b=b[:,select]
        bg=[g for g,s in zip(bg,select) if s]
    assert len(set(ag))==len(ag) and len(set(bg))==len(bg)
    ci=sorted(set(ac)&set(bc));gi=sorted(set(ag)&set(bg))
    assert len(ci)>20 and len(gi)>1000
    apos,bpos={v:i for i,v in enumerate(ac)},{v:i for i,v in enumerate(bc)}
    ai,bi={v:i for i,v in enumerate(ag)},{v:i for i,v in enumerate(bg)}
    a=a[[apos[x] for x in ci],:][:,[ai[x] for x in gi]].astype(float)
    b=b[[bpos[x] for x in ci],:][:,[bi[x] for x in gi]].astype(float)
    at,bt=np.asarray(a.sum(1)).ravel(),np.asarray(b.sum(1)).ravel()
    ap,bp=np.asarray(a.sum(0)).ravel(),np.asarray(b.sum(0)).ravel()
    expressed=(ap+bp)>0
    delta=a-b
    return {'native_called_cells':len(ac),'ARC_called_cells':len(bc),'common_called_cells':len(ci),
        'common_genes':len(gi),'native_UMIs_on_common_axes':float(at.sum()),
        'ARC_UMIs_on_common_axes':float(bt.sum()),
        'absolute_count_difference_over_combined_UMIs':float(np.abs(delta.data).sum()/(at.sum()+bt.sum())),
        'per_cell_UMI_spearman':float(stats.spearmanr(at,bt)[0]),
        'expressed_gene_pseudobulk_spearman':float(stats.spearmanr(ap[expressed],bp[expressed])[0])}


def audit(root):
    summary=json.loads((root/'summary.json').read_text())
    assert summary['completed'] and set(summary['arms'])=={'native','reference'}
    assert all(x['completed'] for x in summary['arms'].values())
    r=root/'reference/downstream'
    rec=json.loads((r/'record.json').read_text())
    assert rec['completed'] and rec['config']['scope']=='independent_arc'
    assert rec['parallel']['OPENBLAS_CORETYPE']=='Haswell'
    assert all(np.isfinite(v) and v<1e-4 for v in rec['svd_validation'].values())
    assert not (root/'numerical_validation_failure.json').exists()
    for name in REFERENCE_STAGES:
        assert rec['stages'][name]['status']=='complete',name
    for arm in summary['arms'].values():
        assert all(s['exit_code']==0 for s in arm['steps'].values())
    arc=root/'reference/arc'
    finalstate=json.loads((arc/'_finalstate').read_text())
    top=[x for x in finalstate if x['name']=='SC_ATAC_GEX_COUNTER_CS']
    assert len(top)==1 and top[0]['state']=='complete', 'ARC pipestance did not complete'
    assert not any(x['state']=='failed' for x in finalstate)
    assert (arc/'outs/analysis').is_dir(), 'ARC secondary analysis absent'
    assert (arc/'outs/web_summary.html').stat().st_size>0
    native=json.loads((root/'native/multiomics_run.json').read_text())
    assert all(s['status']=='complete' for s in native['stages'])
    native_markers={}
    for assay in ['rna','atac','gene_activity']:
        rows=table(root/'native/analysis/run/tables'/('markers_'+assay+'.tsv'))
        valid=[x for x in rows if x.get('test_valid','true')=='true']
        assert valid,'native '+assay+' markers have no valid tests'
        for row in valid:
            assert all(np.isfinite(float(row[k])) and 0<=float(row[k])<=1 for k in ['pval','padj'])
        native_markers[assay]={'rows':len(rows),'valid':len(valid)}
    reg=json.loads((root/'native/analysis/regulatory/run_record.json').read_text())
    assert reg['params']['links'] is True
    assert 'peak_gene_links' in reg['stage_timings'], 'native links did not execute'
    assert reg['results']['link_tested_pairs']>0, 'native did not test any peak-gene links'
    native_motif=table(root/'native/analysis/regulatory/tables/motif_markers.tsv')
    assert native_motif, 'native motif markers are empty; full marker coverage is not established'
    native_motif_valid=[x for x in native_motif if x.get('test_valid','true')=='true']
    assert native_motif_valid, 'native motif markers have no valid tests'
    for row in native_motif_valid:
        for key in ['pval','padj']:
            assert np.isfinite(float(row[key])) and 0<=float(row[key])<=1
    refcells=table(r/'cells.tsv')
    ref={canonical(x['barcode']):x for x in refcells}
    assert len(ref)==len(refcells)==rec['retained_cells']
    for reduction in ['pca','lsi','rna.umap','atac.umap','wnn.umap']:
        rows=table(r/(reduction+'.tsv'))
        assert [x['barcode'] for x in rows]==[x['barcode'] for x in refcells]
        values=np.array([[float(v) for k,v in x.items() if k!='barcode'] for x in rows])
        assert np.isfinite(values).all() and values.std()>0,reduction
        singular=np.linalg.svd(values-values.mean(0),compute_uv=False)
        assert singular[-1]>1e-8*singular[0],reduction+' rank deficient'
    with h5py.File(root/'native/analysis/run/analysis.h5mu') as f:
        obs=f['obs'];cells=strings(obs[obs.attrs['_index']])
        clusters={c:column(obs,c) for c in ['rna_leiden','atac_leiden','wnn_leiden']}
        own={canonical(b):{c:clusters[c][i] for c in clusters} for i,b in enumerate(cells)}
        assert len(own)==len(cells)>20
        native_features={mod:len(f['mod'][mod]['var'][f['mod'][mod]['var'].attrs['_index']])
                         for mod in ['rna','atac']}
        for mod in ['rna','atac']:
            m=f['mod'][mod]
            assert strings(m['obs'][m['obs'].attrs['_index']])==cells
            for key in ['X_pca'] if mod=='rna' else ['X_lsi']:
                values=m['obsm'][key][:]
                assert np.isfinite(values).all() and values.std()>0
                singular=np.linalg.svd(values-values.mean(0),compute_uv=False)
                assert singular[-1]>1e-8*singular[0],mod+' rank deficient'
    common=sorted(own.keys() & ref.keys())
    assert len(common)>20
    clusters={key:{'native_groups':len({x[key] for x in own.values()}),
        'reference_groups':len({x[key] for x in ref.values()}),
        'ARI_on_common_cells':ari([str(own[b][key]) for b in common],[ref[b][key] for b in common])}
        for key in ['rna_leiden','atac_leiden','wnn_leiden']}
    assert all(v['native_groups']>1 and v['reference_groups']>1 for v in clusters.values())
    with h5py.File(r/'chromvar_scores.h5') as f:
        z=f['values'][:];finite=np.isfinite(z)
        assert finite.any() and np.std(z[finite])>0
        chromvar={'values':int(z.size),'finite':int(finite.sum()),'missing':int((~finite).sum())}
    markers={}
    for name in ['rna','atac','motif']:
        rows=table(r/(name+'_markers.tsv'))
        assert rows,name+' empty markers'
        valid=[x for x in rows if x.get('test_valid','TRUE')=='TRUE']
        assert valid,name+' no valid markers'
        p=np.array([float(x['p_val']) for x in valid])
        q=np.array([float(x['p_bh_group']) for x in valid])
        assert np.isfinite(p).all() and ((p>=0)&(p<=1)).all()
        assert np.isfinite(q).all() and ((q>=0)&(q<=1)).all()
        markers[name]={'rows':len(rows),'valid':len(valid),'groups':len({x['group'] for x in rows})}
    links=table(r/'peak_gene_links.tsv')
    assert links, 'No reference peak-gene link tests retained; review before claiming full coverage'
    depth=json.loads((root/'plan.json').read_text())['depth']
    result={'passed':True,'scope':f'PBMC {depth}; original-package functional chain, not numerical equivalence',
        'auditor_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'reference_origin':summary['arms']['reference'].get('origin_root'),
        'cells':{'native':len(own),'reference':len(ref),'common':len(common),
                 'jaccard':len(common)/len(own.keys() | ref.keys())},
        'clusters':clusters,'reference_chromvar':chromvar,'reference_markers':markers,
        'reference_svd_validation':rec['svd_validation'],
        'native_motif_markers':{'rows':len(native_motif),'valid':len(native_motif_valid)},
        'native_marker_tables':native_markers,
        'raw_RNA_agreement':count_agreement(root),
        'analysis_features':{'native':native_features,
                             'reference_recalled_peaks':len(table(r/'peaks.bed.tsv'))},
        'reference_peak_gene_links':len(links),
        'native_peak_gene_link_tests':reg['results']['link_tested_pairs'],
        'timings_seconds':{k:v['wall_seconds'] for k,v in summary['arms'].items()},
        'limitations':['One fresh run per arm; not a timing distribution.',
            'Own cell calls, independent filtering, peaks and clusters; workload sizes can differ.',
            'Native fuzzy graphs/paired-insertion peaks/strict motif policy differ from Seurat SNN/Signac fragments/motifmatchr.',
            'ARC built-in secondary remains enabled. R repeats relevant analysis after scDblFinder/QC and cluster peak calling; included explicitly in total.']}
    (root/'audit.json').write_text(json.dumps(result,indent=2)+'\n')
    summary['comparison_eligible']=True
    (root/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path)
    a=p.parse_args();print(json.dumps(audit(a.root),indent=2))
