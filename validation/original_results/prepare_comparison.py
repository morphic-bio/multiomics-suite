#!/usr/bin/env python3
"""Cache original-chain score vectors strictly for post-analysis comparisons."""
import argparse
import json
from pathlib import Path
import re

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from threadpoolctl import threadpool_limits

from biology_metrics import barcodes, locus_values, normalize, positions, strings, windows


def mex(path):
    path = Path(path)
    pick = lambda name: path / (name + '.gz') if (path / (name + '.gz')).exists() else path / name
    with threadpool_limits(limits=1):
        x = mmread(pick('matrix.mtx')).T.tocsr()
    features = pd.read_csv(pick('features.tsv'), sep='\t', header=None, dtype=str, keep_default_na=False)
    cells = barcodes(pd.read_csv(pick('barcodes.tsv'), sep='\t', header=None)[0])
    return cells, features, x


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('config',type=Path);ap.add_argument('out',type=Path)
    a=ap.parse_args();cfg=json.loads(a.config.read_text())
    assert not a.out.exists()
    output={}
    if cfg['sample']=='catatac':
        baseline=pd.read_csv(Path(cfg['baseline'])/'target_gene_expression_knockdown.tsv',sep='\t')
        targets=baseline.loc[baseline.paper_target_cells>0,'target'].tolist();assert len(targets)==17
        calls=pd.read_csv(cfg['calls_tsv'],sep='\t',index_col=0)
        calls.index=barcodes(calls.index)
        ref=pd.read_csv(cfg['guide_ref'],sep='\t',header=None,names=['target','guide','spacer'])
        guide_to_target=dict(zip(ref.guide.str.replace('-','_'),ref.target))
        label={}
        for cell,row in calls.iterrows():
            guides=[g.replace('-','_') for g,v in row.items() if str(v).upper() in ('TRUE','1')]
            assert all(g in guide_to_target for g in guides)
            observed={guide_to_target[g] for g in guides}
            targeted={g for g in observed if not g.startswith('NTC')}
            label[cell]=next(iter(targeted)) if len(targeted)==1 else 'NT' if not targeted and observed else ''
        with h5py.File(cfg['arc_h5']) as f:
            g=f['matrix'];types=strings(g['features/feature_type'][:]);genes=strings(g['features/name'][:]);cells=barcodes(g['barcodes'][:])
            data=g['data'];indices=g['indices'];ptr=g['indptr'][:];shape=tuple(g['shape'][:])
            selected=np.flatnonzero(types=='Gene Expression');scores=np.zeros((len(cells),len(targets)))
            for lo in range(0,len(cells),256):
                hi=min(lo+256,len(cells));b,e=int(ptr[lo]),int(ptr[hi]);block=sparse.csc_matrix((data[b:e],indices[b:e],ptr[lo:hi+1]-b),shape=(shape[0],hi-lo)).T.tocsr()
                rna=block[:,selected];names=genes[selected];totals=np.maximum(np.asarray(rna.sum(axis=1)).ravel(),1)
                for j,target in enumerate(targets):
                    scores[lo:hi,j]=np.log1p(np.asarray(rna[:,names==target].sum(axis=1)).ravel()/totals*1e4)
        output.update(rna_cells=cells,rna_scores=scores,rna_labels=np.asarray([label.get(c,'') for c in cells]),names=np.asarray(targets))
        pc,pf,pm=mex(cfg['peak_mex']);loci=windows(cfg['gtf'],targets)
        values,sizes=locus_values(pf[0].to_numpy(),pm,loci)
        output.update(atac_cells=pc,atac_scores=np.column_stack([values[t] for t in targets]),atac_labels=np.asarray([label.get(c,'') for c in pc]),atac_peaks=np.asarray([sizes[t] for t in targets]))
    else:
        cells,features,x=mex(cfg['mex'])
        keep=barcodes(pd.read_csv(cfg['cells'],sep='\t',header=None)[0])
        x=x[positions(cells,keep)];cells=keep
        rmask=features[2].to_numpy()=='Gene Expression';pmask=features[2].to_numpy()=='Antibody Capture'
        hashes=features.apply(lambda row: bool(re.search(r'\bhashtag[0-9]+',' '.join(row[:2]).lower())),axis=1).to_numpy()
        pmask &= ~hashes
        rna=normalize(x[:,rmask]);genes=features.loc[rmask,1].to_numpy();proteins=features.loc[pmask,0].to_numpy()
        raw=x[:,pmask].toarray().astype(float);logged=np.log1p(raw);centered=logged-logged.mean(axis=1)[:,None]
        refp=pd.read_csv(Path(cfg['baseline'])/'protein_marker_summary.tsv',sep='\t');refr=pd.read_csv(Path(cfg['baseline'])/'rna_program_summary.tsv',sep='\t')
        markers=refp.marker.tolist();marker_scores=[]
        for marker in markers:
            idx=np.flatnonzero(proteins==marker);assert len(idx)==1,marker
            marker_scores.append(centered[:,idx[0]])
        programs=[]
        for entry in refr.to_dict('records'):
            wanted=entry['paper_genes_used'].split(',');mask=np.isin(genes,wanted);assert mask.any()
            programs.append(np.asarray(rna[:,mask].mean(axis=1)).ravel())
        dna=pd.read_csv(cfg['hiv_dna'],sep='\t');rna_state=pd.read_csv(cfg['hiv_rna'],sep='\t')
        positive=set()
        for frame,count in [(dna,'copies'),(rna_state,'Copies')]:
            selected=frame.loc[frame.cell.str.startswith('YW8_') & (frame[count]>0),'cell'].str.removeprefix('YW8_')
            positive.update(barcodes(selected))
        output.update(cells=cells,positive=np.asarray([c in positive for c in cells]),protein_names=np.asarray(markers),protein_scores=np.column_stack(marker_scores),program_names=np.asarray(refr.program.tolist()),program_scores=np.column_stack(programs))
    np.savez_compressed(a.out,**output)
    a.out.with_suffix('.json').write_text(json.dumps({'purpose':'comparison-only; never input to suite run','config':cfg,'arrays':{k:list(v.shape) for k,v in output.items()}},indent=2)+'\n')
    print(a.out)

if __name__=='__main__':main()
