"""Check a complete regulatory CLI run against shared R motif/link inputs."""
import argparse
import json
from pathlib import Path
import h5py
import numpy as np
import pandas as pd

p=argparse.ArgumentParser();p.add_argument('run',type=Path);p.add_argument('links',type=Path)
p.add_argument('native',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
assert (a.run/'export/MANIFEST.tsv').is_file()
assert json.loads((a.links/'record.json').read_text())['status']=='complete'
r=pd.read_csv(a.links/'tested_pairs.tsv',sep='\t',float_precision='round_trip').set_index(['gene','peak'])
n=pd.read_csv(a.native/'tables/peak_gene_links.tsv',sep='\t',float_precision='round_trip').set_index(['gene','peak'])
common=r.index.intersection(n.index)
out=dict(pairs_equal=set(r.index)==set(n.index),R_pairs=len(r),native_pairs=len(n))
for nk,rk in [('correlation','score'),('z','zscore'),('pval','pvalue')]:
    out[nk+'_max_abs']=float(np.max(abs(n.loc[common,nk]-r.loc[common,rk])))
out['significant_pairs_equal']=set(r.index[r.pvalue<.05])==set(n.index[n.pval<.05])
nb=np.loadtxt(a.native/'backgrounds.tsv',dtype=np.int32)
with h5py.File(a.run/'export/07_motifs/background_peaks.h5') as f:rb=f['values'][:].T
out.update(background_mismatches=int(np.sum(nb!=rb)),background_entries=nb.size)
# CLI score X is CSR, cells x motifs. Match motif labels explicitly.
with h5py.File(a.native/'motif_scores.h5ad') as f:
    from scipy.sparse import csr_matrix
    x=f['X'];nv=csr_matrix((x['data'][:],x['indices'][:],x['indptr'][:]),shape=tuple(x.attrs['shape'])).toarray()
    index=f['var'].attrs['_index'];nn=f['var'][index].asstr()[:]
cfg=json.loads((a.run/'config.json').read_text())
# Reference score labels can repeat. Both exports retain the JASPAR column
# order, so identify each profile by its unique source ID, not its name.
ids=[line.split()[0][1:] for line in Path(cfg['motifs']).read_text().splitlines() if line.startswith('>')]
positions={name:i for i,name in enumerate(ids)};assert len(positions)==len(ids)
with h5py.File(a.run/'reference/chromvar_scores.h5') as f:
    assert f['values'].shape[1]==len(ids)
    rv=f['values'][:][:,[positions[name] for name in nn]]
valid=np.isfinite(nv)&np.isfinite(rv)
out.update(z_storage_max_abs=float(np.max(abs(nv[valid]-rv[valid]))),
           z_finite_equal=bool(np.array_equal(np.isfinite(nv),np.isfinite(rv))))
a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
raise SystemExit(not(out['pairs_equal'] and out['significant_pairs_equal'] and
                     out['background_mismatches']==0 and out['z_finite_equal']))
