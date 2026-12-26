"""Context only: saved scDblFinder calls and HIV hashtag labels, before QC."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

p=argparse.ArgumentParser()
p.add_argument('--reference',type=Path,required=True);p.add_argument('--native',type=Path,required=True)
p.add_argument('--scdblfinder',type=Path,required=True);p.add_argument('--default-hiv',type=Path,required=True)
p.add_argument('--hashtags',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
context=[];predictions=[]
def read(path,native=False):
    t=pd.read_csv(path,sep='\t').set_index('barcode')
    assert t.index.is_unique
    if native:t=t.rename(columns={'doublet_score':'score','doublet_class':'class'})
    assert t['class'].isin(['singlet','doublet']).all()
    return t[['score','class']]
def align(t,index):
    if set(t.index)!=set(index):
        canonical=lambda values:[c[:-2] if c.endswith('-1') else c for c in values]
        actual=canonical(t.index);wanted=canonical(index)
        assert len(set(actual))==len(actual) and len(set(wanted))==len(wanted)
        assert set(actual)==set(wanted)
        mapping=dict(zip(wanted,index));t=t.copy();t.index=[mapping[c] for c in actual]
    return t.loc[index]
for dataset in ['pbmc','catatac','hiv']:
    saved=read(a.scdblfinder/dataset/'reference/doublet_runs/aggregate.tsv')
    for seed in range(5):
        t=read(a.reference/f'{dataset}_seed{seed}'/'aggregate.tsv')
        s=align(saved,t.index)
        x=t['class'].eq('doublet');y=s['class'].eq('doublet');u=(x|y).sum()
        context.append(dict(dataset=dataset,R_DoubletFinder_seed=seed,cells=len(t),
                            DoubletFinder_calls=int(x.sum()),scDblFinder_calls=int(y.sum()),
                            jaccard=float((x&y).sum()/u) if u else 1.,
                            spearman=float(spearmanr(t.score,s.score).statistic)))
        if dataset=='hiv':predictions.append(('R-DoubletFinder',seed,t))
pd.DataFrame(context).to_csv(a.out/'scdblfinder-context.tsv',sep='\t',index=False)
for seed in [11,23,37,41,53]:
    predictions.append(('native-DoubletFinder',seed,read(a.native/f'hiv_seed{seed}'/'tables/cells_doublet_scoring.tsv',True)))
default_record=json.loads((a.default_hiv/'run_record.json').read_text())
assert default_record['params']['resolved']['doublet_runs']==5
predictions.append(('native-default-five-internal-runs',default_record['params']['resolved']['seed'],
                    read(a.default_hiv/'tables/cells_doublet_scoring.tsv',True)))
truth=pd.read_csv(a.hashtags,sep='\t').set_index('barcode');assert truth.index.is_unique
cells=predictions[0][2].index
# These public hash outputs omit the standard -1 suffix, while analysis MEX
# barcodes include it. Require a one-to-one suffix-only mapping; no fuzzy match.
keys=pd.Index([c[:-2] if c.endswith('-1') else c for c in cells])
assert keys.is_unique and set(keys)<=set(truth.index)
truth=truth.loc[keys];truth.index=cells
evaluable=truth.hash_classification.isin(['singlet','doublet'])
y=truth.hash_classification.eq('doublet')[evaluable].to_numpy();results=[]
for tool,seed,t in predictions:
    t=align(t,cells)
    c=t['class'].eq('doublet')[evaluable].to_numpy()
    tp=int((c&y).sum());fp=int((c&~y).sum());fn=int((~c&y).sum());tn=int((~c&~y).sum())
    results.append(dict(tool=tool,seed=seed,calls=int(t['class'].eq('doublet').sum()),tp=tp,fp=fp,fn=fn,tn=tn,
                        precision=tp/(tp+fp) if tp+fp else None,recall=tp/(tp+fn) if tp+fn else None))
pd.DataFrame(results).to_csv(a.out/'hiv-hashtag-context.tsv',sep='\t',index=False)
(a.out/'hiv-truth-record.json').write_text(json.dumps(dict(
    pre_qc_cells=len(cells),evaluable=int(evaluable.sum()),hashtag_doublets=int(y.sum()),
    hashtag_singlets=int((~y).sum()),excluded_negative_or_other=int((~evaluable).sum()),
    mapping='Exact hashtag/native barcodes in these fixtures; terminal -1 normalization is allowed only with unique complete matches. Saved scDblFinder reference tables carry the 10x -1 suffix.',
    limitation='Hashtags detect cross-tag multiplets and can miss same-tag doublets; context only, not a caller ranking or acceptance criterion.'),indent=2)+'\n')
