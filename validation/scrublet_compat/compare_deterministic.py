#!/usr/bin/env python3
"""Compare exported Scrublet intermediates to the native validation hook."""
import argparse, json, subprocess
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy.linalg import svdvals, orthogonal_procrustes
from skimage.filters import threshold_minimum

p=argparse.ArgumentParser()
p.add_argument('--reference',type=Path,required=True)
p.add_argument('--native',type=Path,required=True)
p.add_argument('--probe',required=True)
p.add_argument('--out',type=Path,required=True)
a=p.parse_args()
trace=json.loads((a.native/'trace.json').read_text())
record=json.loads((a.native/'record.json').read_text())
result={}
with h5py.File(a.reference/'deterministic.h5') as h:
    result['selected_genes_equal']=bool(np.array_equal(trace['genes'],h['genes'][:]))
    result['expression_filter_equal']=bool(np.array_equal(trace['expression_filter'],np.flatnonzero(h['expression_filter'][:])))
    if not result['selected_genes_equal']:
        result['gene_symmetric_difference']=sorted(set(trace['genes'])^set(h['genes'][:].tolist()))
    if result['selected_genes_equal']:
        for name in ['normalized_obs','normalized_sim','scaled_obs','scaled_sim']:
            x=np.fromfile(a.native/(name+'.bin'),dtype='<f8').reshape(trace[name])
            y=h[name][:]
            result[name]={'max_absolute_error':float(np.max(np.abs(x-y))),
                          'relative_frobenius_error':float(np.linalg.norm(x-y)/np.linalg.norm(y)),
                          'allclose':bool(np.allclose(x,y,rtol=2e-12,atol=2e-10))}
        x=np.fromfile(a.native/'pcs_obs.bin',dtype='<f8').reshape(trace['pcs_obs'])
        y=h['pcs_obs'][:]
        qx=np.linalg.qr(x)[0]; qy=np.linalg.qr(y)[0]
        cos=svdvals(qx.T@qy)
        rotation,_=orthogonal_procrustes(x,y)
        result['pcs_obs']={'minimum_principal_angle_cosine':float(cos.min()),
                           'aligned_relative_error':float(np.linalg.norm(x@rotation-y)/np.linalg.norm(y)),
                           'subspace_agrees':bool(cos.min()>1-1e-10)}
        xs=np.fromfile(a.native/'pcs_sim.bin',dtype='<f8').reshape(trace['pcs_sim'])
        ys=h['pcs_sim'][:]
        result['pcs_sim_aligned_relative_error']=float(np.linalg.norm(xs@rotation-ys)/np.linalg.norm(ys))
    obs=pd.read_csv(a.native/'scores.tsv',sep='\t');sim=pd.read_csv(a.native/'simulated.tsv',sep='\t')
    for name,x in [('scores',obs.score),('errors',obs.error),('simulated_scores',sim.score),('simulated_errors',sim.error)]:
        y=h[name][:];d=np.abs(x.to_numpy()-y)
        result[name]={'max_absolute_error':float(d.max()),'n_different_at_1e_10':int((d>1e-10).sum()),'agree':bool(np.all(d<1e-10))}
    if result['selected_genes_equal']:
        # Independent exact searches may choose different members of a distance tie.
        # Audit every score discrepancy, then test the package's unmodified score/error
        # implementation on the native exact-neighbor indices through a test-only hook.
        import scrublet as scr
        no=h['pcs_obs'].shape[0];ns=h['pcs_sim'].shape[0];k=record['k_adjusted']
        native_neighbors=np.fromfile(a.native/'neighbors.bin',dtype='<i4').reshape(no+ns,k)
        native_scores=np.r_[obs.score,sim.score];reference_scores=np.r_[h['scores'][:],h['simulated_scores'][:]]
        pcs=np.r_[h['pcs_obs'][:],h['pcs_sim'][:]];tie_audit=[]
        rho=record['resolved']['expected_doublet_rate'];ratio=ns/no
        def sim_count(score):
            q=score*(1-rho)/(rho/ratio+score*(1-rho-rho/ratio))
            return int(round(q*(k+2)-1))
        for i in np.flatnonzero(np.abs(native_scores-reference_scores)>1e-10):
            distances=np.sum((pcs-pcs[i])**2,axis=1);distances[i]=np.inf
            boundary=np.partition(distances,k-1)[k-1];tol=1e-10*max(1.,boundary)
            strict=np.flatnonzero(distances<boundary-tol)
            tied=np.flatnonzero(np.abs(distances-boundary)<=tol)
            slots=k-len(strict);sim_strict=int((strict>=no).sum());sim_tied=int((tied>=no).sum())
            low=sim_strict+max(0,slots-(len(tied)-sim_tied));high=sim_strict+min(slots,sim_tied)
            nd=sim_count(native_scores[i]);pd_=sim_count(reference_scores[i])
            chosen=native_neighbors[i]
            valid=(len(set(chosen))==k and i not in chosen and set(strict)<=set(chosen)
                   and set(chosen)<=set(strict)|set(tied) and low<=nd<=high and low<=pd_<=high)
            tie_audit.append(dict(row=int(i),modality='observed' if i<no else 'simulated',
                                  native_sim_neighbors=nd,package_sim_neighbors=pd_,
                                  tied_indices=tied.tolist(),squared_distance_spread=float(np.ptp(distances[tied])),
                                  explained_by_cutoff_tie=bool(valid)))
        result['exact_neighbor_ties']=tie_audit
        package=object.__new__(scr.Scrublet)
        package.set_manifold(pcs[:no],pcs[no:]);package.n_neighbors=record['n_neighbors']
        package.expected_doublet_rate=rho;package.stdev_doublet_rate=record['resolved']['stdev_doublet_rate'];package.random_state=0
        namespace=scr.Scrublet._nearest_neighbor_classifier.__globals__
        original=namespace['get_knn_graph'];namespace['get_knn_graph']=lambda *args,**kwargs:native_neighbors
        try: package.calculate_doublet_scores(use_approx_neighbors=False)
        finally: namespace['get_knn_graph']=original
        common={}
        for name,got,expected in [('scores',native_scores,np.r_[package.doublet_scores_obs_,package.doublet_scores_sim_]),
                                  ('errors',np.r_[obs.error,sim.error],np.r_[package.doublet_errors_obs_,package.doublet_errors_sim_])]:
            delta=np.abs(got-expected)
            common[name]={'max_absolute_error':float(delta.max()),'agree':bool(np.all(delta<1e-10))}
        result['common_exact_neighbors']=common
    values=h['simulated_scores'][:]
    vector=a.out.with_suffix('.scores.txt');np.savetxt(vector,values,fmt='%.17g')
    native=float(subprocess.check_output([a.probe,'threshold',str(vector)],text=True))
    try: reference=float(threshold_minimum(values))
    except RuntimeError: reference=np.nan
    result['common_vector_threshold']={'native':native if np.isfinite(native) else None,
                                       'package':reference if np.isfinite(reference) else None,
                                       'equal':bool((np.isnan(native) and np.isnan(reference)) or abs(native-reference)<1e-14)}
    result['native_threshold']=record.get('threshold')
    result['exact_reference_threshold']=float(h.attrs['exact_threshold']) if np.isfinite(h.attrs['exact_threshold']) else None
result['passed']=all([result['selected_genes_equal'],result['expression_filter_equal'],
    all(result.get(k,{}).get('allclose',False) for k in ['normalized_obs','normalized_sim','scaled_obs','scaled_sim']),
    result.get('pcs_obs',{}).get('subspace_agrees',False),
    all(result[k]['agree'] for k in ['scores','errors','simulated_scores','simulated_errors']),result['common_vector_threshold']['equal']])
a.out.write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
