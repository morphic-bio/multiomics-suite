#!/usr/bin/env python3
"""Functional gates for independent 2M pilots; agreement is descriptive only."""
import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np

from audit_pbmc import REFERENCE_STAGES, ari, canonical, column, strings, table


def marker_check(path,p='p_val',q='p_bh_group'):
    count=valid=0
    with path.open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            count+=1
            if row.get('test_valid','true').lower()!='true':continue
            values=[float(row[k]) for k in [p,q]]
            assert all(np.isfinite(x) and 0<=x<=1 for x in values),(str(path),row)
            valid+=1
    assert count>0 and valid>0,str(path)+' has no valid tests'
    return {'rows':count,'valid':valid}


def audit(root):
    plan=json.loads((root/'plan.json').read_text())
    sample=plan['sample'];r=root/'reference'
    result={'sample':sample,'core_passed':False,'errors':[],
        'interpretation':'Completion/numerical/output gates only. No biological agreement threshold.'}
    try:
        counter=Path(plan['counter_origin'])
        result['counter_embeddings']={}
        for name in ['arc','cr']:
            rec=json.loads((counter/(name+'.execution.json')).read_text())
            assert rec['exit_code']==0,name
            state=json.loads((counter/name/'_finalstate').read_text())
            assert state and not any(x['state']=='failed' for x in state),name
            assert any(x['state']=='complete' and x['name'].endswith('_CS') for x in state),name
            assert (counter/name/'outs/analysis').is_dir(),name+' secondary analysis'
            embeddings={}
            for path in sorted((counter/name/'outs/analysis').rglob('*projection.csv')):
                with path.open() as f:
                    reader=csv.reader(f);next(reader)
                    values=np.array([[float(v) for v in row[1:]] for row in reader])
                assert values.ndim==2 and np.isfinite(values).all(),str(path)
                sv=np.linalg.svd(values-values.mean(0),compute_uv=False)
                assert sv[-1]>1e-8*sv[0],str(path)+' rank deficient'
                embeddings[str(path.relative_to(counter/name/'outs'))]={'shape':list(values.shape),'rank_ratio':float(sv[-1]/sv[0])}
            assert embeddings,name+' no exported embeddings'
            result['counter_embeddings'][name]=embeddings
        rec=json.loads((r/'record.json').read_text())
        assert rec['completed'] and rec['config']['scope']=='independent_cr_arc'
        for name in REFERENCE_STAGES+['feature_identity','gene_activity_normalize','gene_activity_markers']:
            assert rec['stages'][name]['status']=='complete',name
        assert rec['parallel']['OPENBLAS_CORETYPE']=='Haswell'
        assert all(np.isfinite(v) and v<1e-4 for v in rec['svd_validation'].values())
        n=json.loads((root/'native/multiomics_run.json').read_text())
        assert all(s['status']=='complete' for s in n['stages'])
        reg=json.loads((root/'native/analysis/regulatory/run_record.json').read_text())
        assert reg['params']['links'] and reg['results']['link_tested_pairs']>0
        refcells=table(r/'cells.tsv')
        ref={canonical(x['barcode']):x for x in refcells}
        assert len(ref)==rec['retained_cells']>20
        reductions=['pca','lsi','rna.umap','atac.umap','wnn.umap']
        if sample in ['hiv','dogmaplex']:
            reductions+=['protein.pca','protein.umap']
            assert rec['stages']['protein_dsb']['status']=='complete'
            assert rec['protein']['empty_droplets']>=2 and rec['protein']['isotypes']
            with h5py.File(r/'protein_dsb.h5') as f:
                values=f['values'][:]
                features=strings(f['features']);cells=strings(f['cells'])
                assert cells==[x['barcode'] for x in refcells]
                eligibility=table(r/'protein_eligibility.tsv')
                assert features==[x['feature'] for x in eligibility]
                eligible=np.array([x['eligible'].lower()=='true' for x in eligibility])
                assert len(features)==rec['protein']['input_features']
                assert eligible.sum()==rec['protein']['scored_features']
                # hdf5r exposes R matrices in reversed dimension order to h5py.
                assert values.shape==(len(cells),len(features))
                assert np.isfinite(values[:,eligible]).all()
                assert np.isnan(values[:,~eligible]).all()
                assert not np.isinf(values).any()
                assert np.isfinite(values).sum()==rec['protein']['scored_features']*len(ref)
                assert np.isnan(values).sum()==rec['protein']['unscorable_features']*len(ref)
            result['protein']=rec['protein'];result['hash']=rec['hash']
        for reduction in reductions:
            rows=table(r/(reduction+'.tsv'))
            assert [x['barcode'] for x in rows]==[x['barcode'] for x in refcells]
            values=np.array([[float(v) for k,v in x.items() if k!='barcode'] for x in rows])
            assert np.isfinite(values).all() and values.std()>0,reduction
            sv=np.linalg.svd(values-values.mean(0),compute_uv=False)
            assert sv[-1]>1e-8*sv[0],reduction+' rank deficient'
        with h5py.File(root/'native/analysis/run/analysis.h5mu') as f:
            obs=f['obs'];cells=strings(obs[obs.attrs['_index']])
            clusters={key:column(obs,key) for key in ['rna_leiden','atac_leiden','wnn_leiden']}
            own={canonical(b):{k:v[i] for k,v in clusters.items()} for i,b in enumerate(cells)}
            for modality,key in [('rna','X_pca'),('atac','X_lsi')]:
                values=f['mod'][modality]['obsm'][key][:]
                assert np.isfinite(values).all() and values.std()>0
                sv=np.linalg.svd(values-values.mean(0),compute_uv=False)
                assert sv[-1]>1e-8*sv[0],modality+' rank deficient'
        common=sorted(own.keys() & ref.keys())
        result['cells']={'native':len(own),'reference':len(ref),'common':len(common),
            'jaccard':len(common)/len(own.keys()|ref.keys())}
        if len(common)>1:
            result['cluster_ARI']={key:ari([str(own[b][key]) for b in common],[ref[b][key] for b in common]) for key in clusters}
        assays=['rna','atac','motif','gene_activity']
        if sample in ['hiv','dogmaplex']:assays.append('protein')
        result['reference_markers']={name:marker_check(r/(name+'_markers.tsv')) for name in assays}
        result['native_markers']={name:marker_check(root/'native/analysis/run/tables'/('markers_'+name+'.tsv'),'pval','padj') for name in ['rna','atac','gene_activity']}
        result['native_markers']['motif']=marker_check(root/'native/analysis/regulatory/tables/motif_markers.tsv','pval','padj')
        with h5py.File(r/'chromvar_scores.h5') as f:
            x=f['values'][:];finite=np.isfinite(x)
            assert finite.any() and x[finite].std()>0
            result['chromvar']={'finite':int(finite.sum()),'missing':int((~finite).sum())}
        assert len(table(r/'peak_gene_links.tsv'))>0
        result['core_passed']=True
        if sample!='hiv':
            result['reference_perturbation']=rec['perturbation']
            log=(root/'native_perturbation.log').read_text()
            execution=json.loads((root/'native_perturbation.execution.json').read_text())
            result['native_perturbation']={'exit_code':execution['exit_code'],
                'expected_insufficient_controls':execution['exit_code']!=0 and 'insufficient Mixscape control cells' in log}
            assert execution['exit_code']==0 or result['native_perturbation']['expected_insufficient_controls'],'unexpected native perturbation failure'
            result['full_perturbation_coverage']=execution['exit_code']==0 and rec['perturbation']['fully_exercised']
    except Exception as e:
        result['core_passed']=False
        result['errors'].append(str(e) or type(e).__name__)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path)
    a=p.parse_args();result=audit(a.root)
    (a.root/'audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
    raise SystemExit(0 if result['core_passed'] else 1)
