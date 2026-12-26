"""All independent-seed pairs and literal observed-range acceptance checks."""
import argparse,itertools,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

p=argparse.ArgumentParser();p.add_argument('--reference',type=Path,required=True);p.add_argument('--native',type=Path,required=True)
p.add_argument('--dataset',required=True);p.add_argument('--out',type=Path,required=True)
p.add_argument('--native-seeds',type=int,nargs='+',default=list(range(5)))
a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
assert len(a.native_seeds)==5 and len(set(a.native_seeds))==5
tables={};runs=[];settings={}
for tool,seeds,root in [('R',range(5),a.reference),('native',a.native_seeds,a.native)]:
    for seed in seeds:
        d=root/f'{a.dataset}_seed{seed}'
        if tool=='R':
            table=pd.read_csv(d/'aggregate.tsv',sep='\t');rec=json.loads((d/'record.json').read_text())
            pk=rec['pK'];expected=rec['n_expected_adjusted'];seconds=rec['seconds']
        else:
            table=pd.read_csv(d/'tables/cells_doublet_scoring.tsv',sep='\t').rename(columns={'doublet_score':'score','doublet_class':'class'})
            rec=json.loads((d/'run_record.json').read_text());c=rec['results']['doublets']['per_capture']['all']
            pk=c['selected_pK'];expected=c['n_expected_adjusted'];seconds=None
        table=table.set_index('barcode')[['score','class']]
        if tables:
            index=next(iter(tables.values())).index
            assert set(table.index)==set(index);table=table.loc[index]
        tables[(tool,seed)]=table
        settings[(tool,seed)]=(pk,int((table['class']=='doublet').sum()))
        runs.append(dict(tool=tool,seed=seed,cells=len(table),calls=int((table['class']=='doublet').sum()),pK=pk,adjusted_expected=expected,R_seconds=seconds))
pairs=[]
for (ta,sa),(tb,sb) in itertools.combinations(tables,2):
    x=tables[(ta,sa)];y=tables[(tb,sb)];ca=x['class'].eq('doublet').to_numpy();cb=y['class'].eq('doublet').to_numpy()
    union=(ca|cb).sum();jac=(ca&cb).sum()/union if union else 1.
    pa,na=settings[(ta,sa)];pb,nb=settings[(tb,sb)]
    pairs.append(dict(comparison=f'{ta}-{tb}',seed_a=sa,seed_b=sb,jaccard=jac,
                      spearman=float(spearmanr(x.score,y.score).statistic),
                      pK_a=pa,pK_b=pb,calls_a=na,calls_b=nb,
                      pK_abs_difference=abs(pa-pb),calls_abs_difference=abs(na-nb)))
df=pd.DataFrame(pairs);summary=[]
for group,z in df.groupby('comparison',sort=False):
    row=dict(comparison=group,pairs=len(z))
    for metric in ['jaccard','spearman','pK_abs_difference','calls_abs_difference']:
        row.update({f'{metric}_{stat}':float(getattr(z[metric],stat)()) for stat in ['mean','min','max']})
    summary.append(row)
target={}
for metric in ['jaccard','spearman','pK_abs_difference','calls_abs_difference']:
    within=df.loc[df.comparison=='R-R',metric];cross=df.loc[df.comparison=='R-native',metric]
    target[metric]=dict(reference_pair_min=float(within.min()),reference_pair_max=float(within.max()),
                       cross_pairs_below_package_range=int((cross<within.min()).sum()),
                       cross_pairs_above_package_range=int((cross>within.max()).sum()))
target['all_between_pairs_inside_reference_ranges']=all(
    v['cross_pairs_below_package_range']==0 and v['cross_pairs_above_package_range']==0
    for v in target.values())
df.to_csv(a.out/'pairs.tsv',sep='\t',index=False);pd.DataFrame(summary).to_csv(a.out/'summary.tsv',sep='\t',index=False)
matched=df.loc[(df.comparison=='R-native') & (df.seed_a==df.seed_b)]
if len(matched):matched.to_csv(a.out/'matched_seeds.tsv',sep='\t',index=False)
pd.DataFrame(runs).to_csv(a.out/'runs.tsv',sep='\t',index=False);(a.out/'target.json').write_text(json.dumps(target,indent=2)+'\n')
print(pd.DataFrame(summary).to_string(index=False));print(json.dumps(target,indent=2))
