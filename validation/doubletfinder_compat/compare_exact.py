"""Compare fixed-parent exports. Exact parts remain explicit, separate checks."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import subspace_angles,orthogonal_procrustes

p=argparse.ArgumentParser();p.add_argument('reference',type=Path);p.add_argument('native',type=Path);p.add_argument('output',type=Path)
a=p.parse_args();shapes=json.loads((a.native/'shapes.json').read_text())
def rmat(name):
    shape=json.loads((a.reference/(name+'.shape.json')).read_text())
    return np.fromfile(a.reference/(name+'.bin'),dtype='<f8').reshape((shape['rows'],shape['cols']),order='F')
def nmat(name):return np.fromfile(a.native/(name+'.bin'),dtype='<f8').reshape(shapes[name])
result={'steps':{},'passed':True,'scoring_steps_passed':True}
for prefix in ['initial',*[f'sweep{i}' for i in range(1,7)],'final1']:
    if prefix+'_pcs' not in shapes:continue
    nf=pd.read_csv(a.native/(prefix+'_features.tsv'),sep='\t').feature.to_list()
    nsf=pd.read_csv(a.native/(prefix+'_scaled_features.tsv'),sep='\t').feature.to_list()
    rf=pd.read_csv(a.reference/(prefix+'_features.tsv'),sep='\t').feature.to_list()
    sfpath=a.reference/(prefix+'_scaled_features.tsv')
    sf=pd.read_csv(sfpath,sep='\t').feature.to_list() if sfpath.exists() else rf
    row={'selected_set_equal':set(nf)==set(rf),'selected_order_equal':nf==rf,
         'feature_symmetric_difference':len(set(nf)^set(rf)),
         'scaling_features_equal':set(nsf)==set(sf)}
    shared=[f for f in sf if f in set(nsf)]
    ns=nmat(prefix+'_scaled')[:,[nsf.index(f) for f in shared]]
    rs=rmat(prefix+'_scaled').T[:,[sf.index(f) for f in shared]]
    row['scaled_max_abs_error']=float(np.max(np.abs(ns-rs)))
    npc=nmat(prefix+'_pcs');rpc=rmat(prefix+'_pcs')
    row['pca_min_subspace_cosine']=float(np.cos(subspace_angles(npc,rpc)).min())
    rot,_=orthogonal_procrustes(npc,rpc)
    row['pca_aligned_relative_error']=float(np.linalg.norm(npc@rot-rpc)/np.linalg.norm(rpc))
    row['passed']=row['selected_set_equal'] and row['scaling_features_equal'] and row['scaled_max_abs_error']<1e-9 and row['pca_min_subspace_cosine']>1-1e-8
    row['scoring_step_passed']=row['scaling_features_equal'] and row['scaled_max_abs_error']<1e-9 and row['pca_min_subspace_cosine']>1-1e-8
    result['scoring_steps_passed'] &= row['scoring_step_passed']
    result['steps'][prefix]=row;result['passed'] &= row['passed']
rrec=json.loads((a.reference/'record.json').read_text());nrec=json.loads((a.native/'record.json').read_text())
rc=pd.read_csv(a.reference/'aggregate.tsv',sep='\t').set_index('barcode');nc=pd.read_csv(a.native/'aggregate.tsv',sep='\t').set_index('barcode').loc[rc.index]
score_delta=np.abs(rc.score-nc.score)
result['scores']={'max_abs_error':float(score_delta.max()),'n_different':int((score_delta>1e-14).sum()),'calls_equal':bool((rc['class']==nc['class']).all()),'pK_equal':rrec['pK']==nrec['selected_pK'],'reference_pK':rrec['pK'],'native_pK':nrec['selected_pK']}
result['passed'] &= result['scores']['n_different']==0 and result['scores']['calls_equal'] and result['scores']['pK_equal']
result['scoring_steps_passed'] &= result['scores']['n_different']==0 and result['scores']['calls_equal'] and result['scores']['pK_equal']
if 'sweep1_scores' in shapes:
    ns=np.concatenate([nmat(f'sweep{i}_scores') for i in range(1,7)],axis=1);rs=rmat('sweep_scores')
    bc=pd.read_csv(a.reference/'sweep_statistics.tsv',sep='\t').BCreal.to_numpy()
    nbpath=a.native/'sweep_statistics.tsv'
    nb=pd.read_csv(nbpath,sep='\t').BCreal.to_numpy() if nbpath.exists() else np.array([v['BCreal'] for v in nrec['sweep_statistics'].values()])
    result['sweep']={'scores_max_abs_error':float(np.abs(ns-rs).max()),'scores_n_different':int((np.abs(ns-rs)>1e-14).sum()),'BC_max_abs_error':float(np.abs(nb-bc).max())}
    result['passed'] &= result['sweep']['scores_n_different']==0 and result['sweep']['BC_max_abs_error']<1e-9
    result['scoring_steps_passed'] &= result['sweep']['scores_n_different']==0 and result['sweep']['BC_max_abs_error']<1e-9
a.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
