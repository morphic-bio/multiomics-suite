#!/usr/bin/env python3
"""Hashtag singlets/multiplets as an external proxy, with negatives excluded explicitly."""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd

p=argparse.ArgumentParser()
p.add_argument('--reference',type=Path,required=True)
p.add_argument('--native',type=Path,required=True)
p.add_argument('--default',type=Path,required=True)
p.add_argument('--hashtags',type=Path,required=True)
p.add_argument('--out',type=Path,required=True)
a=p.parse_args()
meta=json.loads((a.reference/'metadata.json').read_text());cells=meta['cells']
truth=pd.read_csv(a.hashtags,sep='\t').set_index('barcode')
assert truth.index.is_unique and set(cells)<=set(truth.index)
truth=truth.loc[cells];evaluable=truth.hash_classification.isin(['singlet','doublet']).to_numpy()
y=(truth.hash_classification=='doublet').to_numpy()[evaluable]
results=[]
info=meta['runs'][0];package=np.load(a.reference/f"seed{info['seed']}.npz")
predictions=[('package',info['seed'],package['calls'].astype(bool),info['calls_available'],info['threshold'])]
for label,path in [('native-compat',a.native),('native-default',a.default)]:
    table=pd.read_csv(path/'tables/cells_doublet_scoring.tsv',sep='\t').set_index('barcode')
    assert len(table)==len(cells) and set(table.index)==set(cells)
    table=table.loc[cells]
    record=json.loads((path/'run_record.json').read_text())
    available=bool(table.doublet_call_available.astype(str).str.lower().isin(['true','1']).all()) if 'doublet_call_available' in table else bool(table.doublet_score.notna().all())
    calls=table.predicted_doublet.astype(str).str.lower().isin(['true','1']).to_numpy()
    predictions.append((label,record['params']['resolved']['seed'],calls,available,None))
for label,seed,all_calls,available,threshold in predictions:
    calls=all_calls[evaluable]
    tp=int(np.count_nonzero(calls&y));fp=int(np.count_nonzero(calls&~y));fn=int(np.count_nonzero(~calls&y));tn=int(np.count_nonzero(~calls&~y))
    results.append(dict(tool=label,seed=seed,calls_available=available,n_all_calls=int(all_calls.sum()),
                        tp=tp,fp=fp,fn=fn,tn=tn,precision=tp/(tp+fp) if available and tp+fp else None,
                        recall=tp/(tp+fn) if available and tp+fn else None,threshold=threshold))
result=dict(n_pre_qc_cells=len(cells),n_evaluable=int(evaluable.sum()),n_hashtag_doublets=int(y.sum()),
            n_hashtag_singlets=int((~y).sum()),n_excluded_negative_or_other=int((~evaluable).sum()),
            barcode_mapping='exact, without suffix rewriting',results=results,
            limitation='Hashtags detect cross-tag multiplets; same-tag multiplets may be missed. These are proxy labels, not complete doublet truth.')
a.out.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
