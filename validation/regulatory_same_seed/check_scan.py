import argparse
import json
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

p=argparse.ArgumentParser();p.add_argument('run',type=Path);p.add_argument('prefix',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
with open(str(a.prefix)+'-matches.bin','rb') as f:
    nr,nc,nnz=np.fromfile(f,dtype='<i8',count=3)
    ptr=np.fromfile(f,dtype='<i8',count=nr+1);ix=np.fromfile(f,dtype='<i4',count=nnz);v=np.fromfile(f,dtype='<f4',count=nnz)
    x=sparse.csr_matrix((v,ix,ptr),shape=(nr,nc))
with h5py.File(a.run/'export/07_motifs/motif_matches.h5') as f:
    y=sparse.csc_matrix((f['data'][:] if 'data' in f else np.ones(len(f['indices'])),f['indices'][:],f['indptr'][:]),shape=tuple(f['shape'][:])).tocsr()
    peaks=f['row_names'].asstr()[:];names=f['col_names'].asstr()[:]
ids=pd.read_csv(str(a.prefix)+'-motifs.tsv',sep='\t')
assert x.shape==y.shape and len(ids)==len(names)
# TFBSTools gives a repeated profile name a .N suffix; column order is JASPAR order.
order_equal=all(n==r or n.startswith(r+'.') for n,r in zip(names,ids['name']))
assert order_equal, 'verify profile order before comparing'
diff=(x!=y).tocsc();shared=x.multiply(y).sum(axis=0).A1
nx=x.sum(axis=0).A1;ny=y.sum(axis=0).A1
gc=np.fromfile(str(a.prefix)+'-gc.bin',dtype='<f8')
rgc=pd.read_csv(a.run/'export/07_motifs/motif_peaks.tsv',sep='\t',float_precision='round_trip').set_index('peak').loc[peaks,'gc'].to_numpy()
table=ids.assign(R_name=names,R_hits=ny.astype(int),native_hits=nx.astype(int),different=np.diff(diff.indptr),shared=shared.astype(int))
table['jaccard']=np.divide(shared,nx+ny-shared,out=np.ones_like(shared),where=nx+ny-shared>0)
table.to_csv(str(a.output)+'.profiles.tsv',sep='\t',index=False)
out={'peaks':int(nr),'profiles':int(nc),'R_matches':int(y.nnz),'native_matches':int(x.nnz),
     'different_entries':int(diff.nnz),'profiles_identical':int((table.different==0).sum()),
     'gc_bit_equal':int((gc==rgc).sum()),'gc_max_abs':float(np.max(abs(gc-rgc))),
     'match_jaccard':float(shared.sum()/(x.nnz+y.nnz-shared.sum()))}
a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
