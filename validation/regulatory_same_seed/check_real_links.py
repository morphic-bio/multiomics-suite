import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd

p=argparse.ArgumentParser();p.add_argument('reference',type=Path);p.add_argument('native_prefix',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
assert json.loads((a.reference/'record.json').read_text())['status']=='complete'
r=json.loads((a.reference/'draws.json').read_text())
n=pd.read_csv(str(a.native_prefix)+'-draws.tsv',sep='\t')
rn=pd.read_csv(str(a.native_prefix)+'-table.tsv',sep='\t',float_precision='round_trip').set_index(['gene','peak'])
rr=pd.read_csv(a.reference/'tested_pairs.tsv',sep='\t',float_precision='round_trip').set_index(['gene','peak'])
rpairs=[(x['gene'],x['peak']) for x in r['draws']];npairs=list(zip(n.gene,n.peak))
out={'R_pairs':len(rpairs),'native_pairs':len(npairs),'pair_order_equal':rpairs==npairs}
rd={(x['gene'],x['peak']):x['background'] for x in r['draws']}
nd={(row.gene,row.peak):row.background.split(',') for row in n.itertuples()}
diff=[(p,sum(x!=y for x,y in zip(nd[p],rd[p]))) for p in nd if p in rd and nd[p]!=rd[p]]
out['background_pair_mismatches']=len(diff);out['first_mismatches']=diff[:8]
common=rr.index.intersection(rn.index)
for nk,rk in [('correlation','score'),('z','zscore'),('pval','pvalue')]:
    out[nk+'_max_abs']=float(np.max(abs(rn.loc[common,nk]-rr.loc[common,rk])))
out['returned_pairs_equal']=set(rr.index)==set(rn.index)
out['significant_pairs_equal']=set(rr.index[rr.pvalue<.05])==set(rn.index[rn.pval<.05])
a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
raise SystemExit(not (out['pair_order_equal'] and out['background_pair_mismatches']==0 and
                      out['returned_pairs_equal'] and out['significant_pairs_equal']))
