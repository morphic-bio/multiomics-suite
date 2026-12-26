"""Write aligned native containers from the saved R matrices and annotation."""
import argparse
import json
from pathlib import Path
import anndata as ad
import h5py
import mudata as mu
import numpy as np
import pandas as pd
from scipy import sparse

p=argparse.ArgumentParser();p.add_argument('run',type=Path);p.add_argument('links_export',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
a.output.mkdir(parents=True,exist_ok=False)
def read(path):
    with h5py.File(path) as f:
        x=sparse.csc_matrix((f['data'][:] if 'data' in f else np.ones(len(f['indices'])),f['indices'][:],f['indptr'][:]),shape=tuple(f['shape'][:]))
        return x,f['row_names'].asstr()[:],f['col_names'].asstr()[:]
x,peaks,cells=read(a.run/'export/03_peaks/peak_matrix.h5')
mt,mp,mn=read(a.run/'export/07_motifs/motif_matches.h5');assert np.array_equal(peaks,mp)
obs=pd.DataFrame(index=cells);pv=pd.DataFrame(index=peaks)
pv['interval']=[f'{chrom}:{int(start)-1}-{end}' for chrom,start,end in (v.rsplit('-',2) for v in peaks)]
atac=ad.AnnData(x.T.tocsr(),obs=obs.copy(),var=pv);atac.layers['counts']=atac.X.copy()
names=(a.links_export/'rna_names.txt').read_text().splitlines()
assert list(cells)==(a.links_export/'cells.txt').read_text().splitlines()
def rna(name):
    shape=np.fromfile(a.links_export/f'{name}-shape.bin',dtype='<i4')
    return sparse.csc_matrix((np.fromfile(a.links_export/f'{name}-data.bin',dtype='<f8'),np.fromfile(a.links_export/f'{name}-indices.bin',dtype='<i4'),np.fromfile(a.links_export/f'{name}-indptr.bin',dtype='<i4')),shape=tuple(shape)).T.tocsr()
r=ad.AnnData(rna('rna'),obs=obs.copy(),var=pd.DataFrame(index=names));r.layers['counts']=rna('raw')
mu.MuData({'atac':atac,'rna':r}).write_h5mu(a.output/'input.h5mu')
cfg=json.loads((a.run/'config.json').read_text())
ids=[line.split()[0][1:] for line in Path(cfg['motifs']).read_text().splitlines() if line.startswith('>')]
assert len(ids)==mt.shape[1]
gc=pd.read_csv(a.run/'export/07_motifs/motif_peaks.tsv',sep='\t',float_precision='round_trip').set_index('peak').loc[peaks,'gc']
matches=ad.AnnData(mt.tocsr(),obs=pd.DataFrame({'gc':gc},index=peaks),var=pd.DataFrame({'motif_name':mn},index=ids))
matches.write_h5ad(a.output/'matches.h5ad')
genes=pd.read_csv(a.links_export/'genes.tsv',sep='\t',keep_default_na=False)
with (a.output/'annotation.gtf').open('w') as f:
    for row in genes.itertuples():
        print(row.chrom,'reference','gene',row.start+1,row.end,'.',row.strand,'.',f'gene_id "{row.name}"; gene_name "{row.symbol}";',sep='\t',file=f)
(a.output/'input.json').write_text(json.dumps(dict(cells=len(cells),peaks=len(peaks),motifs=len(ids),genes=len(names)),indent=2)+'\n')
