"""Five matched biological runs: within/between link agreement on shared pairs.

Each seed retains that saved run's own cells/RNA. This table does not isolate
background randomness on a fixed matrix; same-seed comparisons do use the
identical inputs across tools.
"""
import argparse
import itertools
import json
from pathlib import Path
import numpy as np
import pandas as pd

p = argparse.ArgumentParser()
p.add_argument('reference_root', type=Path)
p.add_argument('native_root', type=Path)
p.add_argument('output', type=Path)
a = p.parse_args()
rs, ns = {}, {}
for seed in range(1, 6):
    directory = a.reference_root/f'runs_defaults/pbmc/seed{seed}/links_default'
    status = a.reference_root/f'logs/defaults_pbmc_seed{seed}-links.status'
    assert 'finished exit=0' in status.read_text()
    assert json.loads((directory/'record.json').read_text())['status'] == 'complete'
    rs[seed] = pd.read_csv(directory/'tested_pairs.tsv', sep='\t', float_precision='round_trip').rename(
        columns={'score': 'correlation', 'zscore': 'z', 'pvalue': 'pval'}).set_index(['gene','peak'])
    ns[seed] = pd.read_csv(a.native_root/f'pbmc-links-full-seed{seed}/native-table.tsv',
                         sep='\t', float_precision='round_trip').set_index(['gene','peak'])
    assert rs[seed].index.is_unique and ns[seed].index.is_unique
rows = []
for group, pairs, left, right in (
        ('within_R', itertools.combinations(range(1,6),2), rs, rs),
        ('within_native', itertools.combinations(range(1,6),2), ns, ns),
        ('between', itertools.product(range(1,6),repeat=2), rs, ns)):
    for i,j in pairs:
        x,y = left[i],right[j]
        shared = x.index.intersection(y.index)
        s,t = set(x.index[x.pval < .05]),set(y.index[y.pval < .05])
        row = dict(group=group, seed_left=i, seed_right=j, same_seed=i==j,
                   left_pairs=len(x), right_pairs=len(y), shared_pairs=len(shared),
                   pair_jaccard=len(shared)/(len(x)+len(y)-len(shared)),
                   left_significant=len(s), right_significant=len(t), significant_shared=len(s&t),
                   significant_jaccard=len(s&t)/len(s|t) if s|t else 1)
        for column in ('correlation','z','pval'):
            u,v = x.loc[shared,column].to_numpy(),y.loc[shared,column].to_numpy()
            ok = np.isfinite(u)&np.isfinite(v)
            row[column+'_correlation'] = float(np.corrcoef(u[ok],v[ok])[0,1]) if ok.sum()>1 else None
            row[column+'_max_abs'] = float(np.max(abs(u[ok]-v[ok]))) if ok.any() else None
        rows.append(row)
f = pd.DataFrame(rows)
f.to_csv(a.output.with_suffix('.tsv'),sep='\t',index=False)
summary = dict(seeds=5,fixed_inputs_across_seeds=False,matched_inputs_between_tools=True,groups={})
for group,g in f.groupby('group'):
    summary['groups'][group] = dict(comparisons=len(g))
    for column in ('pair_jaccard','significant_jaccard','correlation_correlation','z_correlation','pval_correlation'):
        summary['groups'][group][column] = [float(g[column].min()),float(g[column].median()),float(g[column].max())]
summary['same_seed'] = f[(f.group=='between')&f.same_seed].to_dict(orient='records')
a.output.write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
