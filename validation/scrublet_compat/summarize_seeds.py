#!/usr/bin/env python3
"""All within- and between-tool pairs, on the same supplied pre-QC cells."""
import argparse, itertools, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

p=argparse.ArgumentParser()
p.add_argument('--reference',type=Path,required=True)
p.add_argument('--native',type=Path,required=True)
p.add_argument('--out',type=Path,required=True)
a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
metadata=json.loads((a.reference/'metadata.json').read_text())
cells=metadata['cells'];runs={'package':[],'native':[]};per_run=[]
for info in metadata['runs']:
    data=np.load(a.reference/f"seed{info['seed']}.npz")
    runs['package'].append((info['seed'],data['scores'],data['calls'].astype(bool) if info['calls_available'] else None))
    per_run.append(dict(tool='package',**info))
for path in sorted(a.native.glob('seed*')):
    record=json.loads((path/'run_record.json').read_text())
    score=pd.read_csv(path/'tables/cells_doublet_scoring.tsv',sep='\t').set_index('barcode')
    assert len(score)==len(cells) and set(score.index)==set(cells), 'pre-QC cell mismatch'
    score=score.loc[cells];r=record['results']['doublets']['per_batch']['all']
    calls=score.predicted_doublet.astype(str).str.lower().isin(['1','true']).to_numpy() if r['calls_available'] else None
    seed=int(path.name.removeprefix('seed'))
    runs['native'].append((seed,score.doublet_score.to_numpy(),calls))
    per_run.append(dict(tool='native',seed=seed,threshold=r['threshold'],calls_available=r['calls_available'],
                        n_called=int(calls.sum()) if calls is not None else None,selected_genes=r['n_genes']))
assert all(len(v)==5 for v in runs.values())
pairs=[]
def pair(kind,x,y):
    xs,xscore,xc=x;ys,yscore,yc=y
    jaccard=None
    if xc is not None and yc is not None:
        union=np.count_nonzero(xc|yc)
        jaccard=float(np.count_nonzero(xc&yc)/union) if union else 1.0
    pairs.append(dict(comparison=kind,seed_a=xs,seed_b=ys,jaccard=jaccard,
                      spearman=float(spearmanr(xscore,yscore).statistic)))
for name in runs:
    for x,y in itertools.combinations(runs[name],2): pair(name+'-'+name,x,y)
for x,y in itertools.product(runs['package'],runs['native']): pair('package-native',x,y)
summary=[]
for kind in ['package-package','native-native','package-native']:
    entries=[r for r in pairs if r['comparison']==kind]
    for metric in ['jaccard','spearman']:
        values=[r[metric] for r in entries if r[metric] is not None and np.isfinite(r[metric])]
        summary.append(dict(comparison=kind,metric=metric,n_pairs=len(entries),n_available=len(values),
                            mean=float(np.mean(values)) if values else None,
                            minimum=min(values) if values else None,maximum=max(values) if values else None))
target={}
for metric in ['jaccard','spearman']:
    ref=next(r for r in summary if r['comparison']=='package-package' and r['metric']==metric)
    cross=[r[metric] for r in pairs if r['comparison']=='package-native' and r[metric] is not None]
    target[metric]={'cross_pairs_below_package_range':sum(v<ref['minimum'] for v in cross),
                    'cross_pairs_above_package_range':sum(v>ref['maximum'] for v in cross)}
pd.DataFrame(per_run).to_csv(a.out/'runs.tsv',sep='\t',index=False)
pd.DataFrame(pairs).to_csv(a.out/'pairs.tsv',sep='\t',index=False)
pd.DataFrame(summary).to_csv(a.out/'summary.tsv',sep='\t',index=False)
(a.out/'target.json').write_text(json.dumps(target,indent=2)+'\n')
print(pd.DataFrame(summary).to_string(index=False));print(json.dumps(target,indent=2))
