import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
from scipy import sparse
p=argparse.ArgumentParser();p.add_argument('run',type=Path);p.add_argument('out',type=Path);p.add_argument('--motifs',type=int,default=24);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
def read(path):
 with h5py.File(path) as f:
  x=sparse.csc_matrix((f['data'][:] if 'data' in f else np.ones(len(f['indices'])),f['indices'][:],f['indptr'][:]),shape=tuple(f['shape'][:]))
  return x,f['row_names'].asstr()[:],f['col_names'].asstr()[:]
assert (a.run/'export/MANIFEST.tsv').is_file()
x,peaks,cells=read(a.run/'export/03_peaks/peak_matrix.h5');m,mp,mn=read(a.run/'export/07_motifs/motif_matches.h5')
# The reference motif stage drops zero-total peaks (notably in HIV).
# Reproduce its input subset, preserving the exported motif peak order.
used=np.asarray(x.sum(axis=1)).ravel()>0
assert np.array_equal(peaks[used],mp)
x=x[used,:];peaks=peaks[used]
ix=np.unique(np.round(np.linspace(0,len(mn)-1,min(a.motifs,len(mn)))).astype(int));m=m[:,ix].tocsr();x=x.T.tocsr()
gc=pd.read_csv(a.run/'export/07_motifs/motif_peaks.tsv',sep='\t').set_index('peak').loc[peaks,'gc'].to_numpy()
with (a.out/'input.bin').open('wb') as f:
 for mat in [x,m]:
  np.asarray([*mat.shape,mat.nnz],dtype='<i8').tofile(f);mat.indptr.astype('<i8').tofile(f);mat.indices.astype('<i4').tofile(f);mat.data.astype('<f4').tofile(f)
 gc.astype('<f8').tofile(f)
(a.out/'input.json').write_text(json.dumps(dict(run=str(a.run),cells=len(cells),peaks=len(peaks),motif_indices=ix.tolist(),motif_names=mn[ix].tolist()),indent=2)+'\n')
print(x.shape,m.shape)
