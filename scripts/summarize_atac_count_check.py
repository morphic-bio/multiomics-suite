#!/usr/bin/env python3
"""Summarize a completed fixed-peak ATAC audit without changing scientific outputs."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmread
from threadpoolctl import threadpool_limits

from compare_full_mex import axis, resolve


def peak_signal(root, shared_ids):
    ids=axis(resolve(root,['features.tsv']))
    with threadpool_limits(limits=2):
        matrix=mmread(resolve(root,['matrix.mtx'])).tocoo()
    if matrix.shape[0]!=len(ids):
        raise ValueError(f'Feature shape mismatch: {root}')
    counts=np.asarray(matrix.data,dtype=np.float64)
    totals=np.bincount(matrix.row,weights=counts,minlength=len(ids))
    squares=np.bincount(matrix.row,weights=counts*counts,minlength=len(ids))
    changed=np.array([value not in shared_ids for value in ids])
    selected=np.flatnonzero(changed)
    ranked=selected[np.argsort(squares[selected])[::-1][:10]]
    return dict(total_count_mass=float(totals.sum()),
                changed_peak_id_count_mass_fraction=float(totals[changed].sum()/totals.sum()),
                changed_peak_id_squared_count_fraction=float(squares[changed].sum()/squares.sum()),
                highest_signal_changed_ids=[dict(id=ids[i],count_mass=float(totals[i]),
                                                 squared_count_fraction=float(squares[i]/squares.sum())) for i in ranked])


def barcode_metrics(before,after,cells=None):
    columns=['atac_fragments','atac_peak_region_fragments']
    a=pd.read_csv(before,sep='\t',usecols=['barcode',*columns]).set_index('barcode')
    b=pd.read_csv(after,sep='\t',usecols=['barcode',*columns]).set_index('barcode')
    if not a.index.is_unique or not b.index.is_unique:
        raise ValueError('Duplicate barcode metrics IDs')
    basis=sorted(cells) if cells is not None else a.index.union(b.index)
    a=a.reindex(basis,fill_value=0)
    b=b.reindex(basis,fill_value=0)
    result={'barcode_count':len(basis)}
    for column in columns:
        x=a[column].to_numpy(dtype=float);y=b[column].to_numpy(dtype=float)
        result[column]=dict(before_sum=float(x.sum()),after_sum=float(y.sum()),
                            l1=float(np.abs(x-y).sum()),
                            pearson=float(np.corrcoef(x,y)[0,1]),
                            identical_barcodes=int((x==y).sum()))
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('audit_root',type=Path)
    args=parser.parse_args()
    root=args.audit_root
    for status in [root/'STATUS.json',root/'comparison/STATUS.json']:
        if json.loads(status.read_text())['status']!='completed':
            raise RuntimeError(f'Processing not complete: {status}')
    inputs=json.loads((root/'provenance/inputs.json').read_text())
    totals=json.loads((root/'fragment_record_totals.json').read_text())
    result={}
    for dataset,info in inputs['datasets'].items():
        old=Path(info['inputs']['old']['root']);new=Path(info['inputs']['new']['root'])
        old_mex=old/'atac/peak_mex';new_mex=new/'atac/peak_mex'
        shared=set(axis(resolve(old_mex,['features.tsv']))) & set(axis(resolve(new_mex,['features.tsv'])))
        fixed=root/dataset
        cells=set((fixed/'historical_paper_cells.tsv').read_text().splitlines())
        result[dataset]={
            'fragment_record_totals':totals[dataset],
            'peak_overlap':json.loads((fixed/'peak_overlap/results.json').read_text()),
            'comparisons':{scope:json.loads((root/'comparison'/f'{dataset}_{scope}.json').read_text())
                           for scope in ['counter_control','all_barcodes','paper_cells']},
            'barcode_metrics_all':barcode_metrics(fixed/'old/atac_metrics.tsv',fixed/'new/atac_metrics.tsv'),
            'barcode_metrics_paper_cells':barcode_metrics(fixed/'old/atac_metrics.tsv',fixed/'new/atac_metrics.tsv',cells),
            'native_peak_id_sensitivity':{'old':peak_signal(old_mex,shared),'new':peak_signal(new_mex,shared)},
        }
        print(dataset,'summarized',flush=True)
    with (root/'RESULTS.json').open('x') as stream:
        json.dump(result,stream,indent=2)
        stream.write('\n')


if __name__=='__main__':
    main()
