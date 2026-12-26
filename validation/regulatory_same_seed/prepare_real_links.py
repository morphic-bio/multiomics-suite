import argparse
import json
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

p=argparse.ArgumentParser();p.add_argument('run',type=Path);p.add_argument('export',type=Path);p.add_argument('output',type=Path);p.add_argument('--all-genes',action='store_true');a=p.parse_args()
a.output.mkdir(parents=True,exist_ok=False)
assert json.loads((a.export/'record.json').read_text())['status']=='complete'
with h5py.File(a.run/'export/03_peaks/peak_matrix.h5') as f:
    x=sparse.csc_matrix((f['data'][:],f['indices'][:],f['indptr'][:]),shape=tuple(f['shape'][:])).T.tocsr()
    peaknames=f['row_names'].asstr()[:];cells=f['col_names'].asstr()[:]
assert list(cells)==(a.export/'cells.txt').read_text().splitlines()
meta=pd.read_csv(a.export/'peak_meta.tsv',sep='\t',float_precision='round_trip').set_index('peak').loc[peaknames]
gc=np.rint(meta.gc_percent.to_numpy()*meta.length.to_numpy()/100)/meta.length.to_numpy()
rna_names=(a.export/'rna_names.txt').read_text().splitlines()
shape=np.fromfile(a.export/'rna-shape.bin',dtype='<i4')
rna=sparse.csc_matrix((np.fromfile(a.export/'rna-data.bin',dtype='<f8'),np.fromfile(a.export/'rna-indices.bin',dtype='<i4'),np.fromfile(a.export/'rna-indptr.bin',dtype='<i4')),shape=tuple(shape)).T.tocsr()
genes=pd.read_csv(a.export/'genes.tsv',sep='\t',keep_default_na=False)
selected=set(rna_names if a.all_genes else (a.export/'selected_genes.txt').read_text().splitlines())
genes=genes.loc[genes.name.isin(selected)].drop_duplicates('name')
index={g:i for i,g in enumerate(rna_names)};rna=rna[:,[index[g] for g in genes.name]].tocsr()
peaks=[name.rsplit('-',2) for name in peaknames];chroms=list(dict.fromkeys(v[0] for v in peaks))
for chrom in genes.chrom:
    if chrom not in chroms:chroms.append(chrom)
with (a.output/'metadata.txt').open('w') as f:
    print(len(chroms),len(peaks),len(genes),file=f);print(*chroms,file=f)
    for name,(chrom,start,end),g in zip(peaknames,peaks,gc):print(name,chroms.index(chrom),int(start)-1,end,format(g,'.17g'),file=f)
    for row in genes.itertuples():print(row.name,chroms.index(row.chrom),row.start,row.end,row.strand,file=f)
with (a.output/'input.bin').open('wb') as f:
    for mat in [x,rna]:
        np.asarray([*mat.shape,mat.nnz],dtype='<i8').tofile(f);mat.indptr.astype('<i8').tofile(f);mat.indices.astype('<i4').tofile(f);mat.data.astype('<f4').tofile(f)
info=dict(cells=len(cells),peaks=len(peaks),genes=len(genes),gc_percent_exact=int(np.sum(gc*100==meta.gc_percent.to_numpy())),gc_percent_max_error=float(np.max(abs(gc*100-meta.gc_percent.to_numpy()))))
(a.output/'input.json').write_text(json.dumps(info,indent=2)+'\n');print(info)
