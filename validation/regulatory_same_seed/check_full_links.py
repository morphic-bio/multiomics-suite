"""Compare complete serial LinkPeaks tables, after checking both finish gates."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd

p = argparse.ArgumentParser()
p.add_argument('reference', type=Path)
p.add_argument('status', type=Path)
p.add_argument('native_prefix', type=Path)
p.add_argument('output', type=Path)
a = p.parse_args()
assert 'finished exit=0' in a.status.read_text(), 'reference process not complete'
assert json.loads((a.reference/'record.json').read_text())['status'] == 'complete'
r = pd.read_csv(a.reference/'tested_pairs.tsv', sep='\t', float_precision='round_trip').set_index(['gene','peak'])
n = pd.read_csv(str(a.native_prefix)+'-table.tsv', sep='\t', float_precision='round_trip').set_index(['gene','peak'])
assert r.index.is_unique and n.index.is_unique
shared = r.index.intersection(n.index)
out = dict(R_pairs=len(r), native_pairs=len(n), shared_pairs=len(shared),
           returned_pairs_equal=set(r.index) == set(n.index),
           R_only_pairs=len(r.index.difference(n.index)), native_only_pairs=len(n.index.difference(r.index)))
for nk,rk in [('correlation','score'),('z','zscore'),('pval','pvalue')]:
    x,y = n.loc[shared,nk].to_numpy(), r.loc[shared,rk].to_numpy()
    finite = np.isfinite(x) & np.isfinite(y)
    out[nk] = dict(max_abs=float(np.max(np.abs(x[finite]-y[finite]))),
                   correlation=float(np.corrcoef(x[finite],y[finite])[0,1]),
                   finite_pattern_equal=bool(np.array_equal(np.isfinite(x),np.isfinite(y))))
rs,ns = set(r.index[r.pvalue<.05]),set(n.index[n.pval<.05])
out.update(R_significant=len(rs),native_significant=len(ns),significant_pairs_equal=rs==ns,
           significant_shared=len(rs&ns),significant_jaccard=len(rs&ns)/len(rs|ns) if rs|ns else 1)
a.output.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
raise SystemExit(not (out['returned_pairs_equal'] and out['significant_pairs_equal'] and
                      all(out[k]['finite_pattern_equal'] for k in ('correlation','z','pval'))))
