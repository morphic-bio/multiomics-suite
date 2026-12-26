"""Fixed-cell chromVAR variation, including the profiles whose scans differ."""
import argparse
import itertools
import json
from pathlib import Path
import h5py
import numpy as np
import pandas as pd

p=argparse.ArgumentParser();p.add_argument('reference',type=Path);p.add_argument('native',type=Path)
p.add_argument('output',type=Path);p.add_argument('--profile-table',type=Path);a=p.parse_args()
record=json.loads((a.reference/'record.json').read_text());assert record['status']=='complete'
nc,nm=record['cells'],record['motifs']
profiles=pd.read_csv(a.profile_table,sep='\t') if a.profile_table else pd.DataFrame({'profile':range(nm)})
assert len(profiles)==nm
subsets={'all':np.ones(nm,dtype=bool)}
if a.profile_table:subsets['scan_different']=profiles['different'].to_numpy()>0

def correlations(x,y):
    mask=np.isfinite(x)&np.isfinite(y);n=mask.sum(axis=0)
    x=np.where(mask,x,0.);y=np.where(mask,y,0.)
    sx,sy=x.sum(axis=0),y.sum(axis=0)
    with np.errstate(invalid='ignore',divide='ignore'):
        vx=(x*x).sum(axis=0)-sx*sx/n;vy=(y*y).sum(axis=0)-sy*sy/n
        c=((x*y).sum(axis=0)-sx*sy/n)/np.sqrt(vx*vy)
    return c

def summarize(c):
    c=c[np.isfinite(c)]
    return dict(profiles_correlated=len(c),correlation_min=float(c.min()),
                correlation_q05=float(np.quantile(c,.05)),correlation_median=float(np.median(c)),
                correlation_q95=float(np.quantile(c,.95)),correlation_max=float(c.max()))

rs,ns,backgrounds={},{},[]
for seed in range(1,6):
    with h5py.File(a.reference/f'seed{seed}.h5') as f:rs[seed]=f['z'][:];rb=f['backgrounds'][:].T
    assert rs[seed].shape==(nc,nm)
    ns[seed]=np.fromfile(a.native/f'seed{seed}/native-z.bin',dtype='<f8').reshape(nc,nm)
    nb=np.fromfile(a.native/f'seed{seed}/native-background.bin',dtype='<i4').reshape(rb.shape)
    backgrounds.append(dict(seed=seed,entries=rb.size,different=int(np.sum(rb!=nb))))
rows=[];vectors={}
for group,pairs,left,right in [
    ('within_R',itertools.combinations(range(1,6),2),rs,rs),
    ('within_native',itertools.combinations(range(1,6),2),ns,ns),
    ('between',itertools.product(range(1,6),repeat=2),rs,ns)]:
    vectors[group]={}
    for i,j in pairs:
        x,y=left[i],right[j];c=correlations(x,y);vectors[group][i,j]=c
        for subset,use in subsets.items():
            row=dict(group=group,subset=subset,seed_R_or_left=i,seed_native_or_right=j,same_seed=i==j,
                     finite_pattern_equal=bool(np.array_equal(np.isfinite(x[:,use]),np.isfinite(y[:,use]))),
                     finite_common=int(np.sum(np.isfinite(x[:,use])&np.isfinite(y[:,use]))),
                     left_finite=int(np.sum(np.isfinite(x[:,use]))),
                     right_finite=int(np.sum(np.isfinite(y[:,use]))))
            row.update(summarize(c[use]));rows.append(row)
frame=pd.DataFrame(rows);frame.to_csv(a.output.with_suffix('.tsv'),sep='\t',index=False)
summary=dict(cells=nc,motifs=nm,seeds=5,fixed_inputs=True,independent_motif_scanners=True,
             background_comparisons=backgrounds,groups={},same_seed={})
for (group,subset),rows in frame.groupby(['group','subset']):
    summary['groups'][group+'/'+subset]=dict(comparisons=len(rows),
        median_correlation_range=[float(rows.correlation_median.min()),float(rows.correlation_median.max())],
        median_of_medians=float(rows.correlation_median.median()),
        q05_range=[float(rows.correlation_q05.min()),float(rows.correlation_q05.max())],
        lowest_profile_correlation=float(rows.correlation_min.min()))
for subset in subsets:
    different=frame[(frame.group=='between')&(~frame.same_seed)&(frame.subset==subset)]
    summary['groups']['between_different_seeds/'+subset]=dict(comparisons=len(different),
        median_correlation_range=[float(different.correlation_median.min()),float(different.correlation_median.max())],
        median_of_medians=float(different.correlation_median.median()),
        q05_range=[float(different.correlation_q05.min()),float(different.correlation_q05.max())],
        lowest_profile_correlation=float(different.correlation_min.min()))
    same=frame[(frame.group=='between')&frame.same_seed&(frame.subset==subset)]
    summary['same_seed'][subset]=same.to_dict(orient='records')
with np.errstate(invalid='ignore'):
    rwithin=np.asarray(list(vectors['within_R'].values()))
    nwithin=np.asarray(list(vectors['within_native'].values()))
    rmin=np.nanmin(rwithin,axis=0);rmax=np.nanmax(rwithin,axis=0)
    nmin=np.nanmin(nwithin,axis=0);nmax=np.nanmax(nwithin,axis=0)
profiles=profiles.assign(R_within_min=rmin,R_within_max=rmax,native_within_min=nmin,native_within_max=nmax)
summary['same_seed_below_within_range']={}
slack=1e-12
for seed in range(1,6):
    c=vectors['between'][seed,seed];profiles[f'same_seed_{seed}']=c
    summary['same_seed_below_within_range'][seed]=dict(
        below_R=int(np.sum(c<rmin-slack)),below_native=int(np.sum(c<nmin-slack)),
        comparable_to_R=int(np.sum(np.isfinite(c)&np.isfinite(rmin))),numerical_slack=slack)
profiles.to_csv(a.output.with_suffix('.profiles.tsv'),sep='\t',index=False)
a.output.write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
