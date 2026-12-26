"""Confirm a completed, all-defaults serial call equals the P=1 call filtered at .05."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd

p = argparse.ArgumentParser()
p.add_argument('tested', type=Path)
p.add_argument('tested_status', type=Path)
p.add_argument('defaults', type=Path)
p.add_argument('defaults_status', type=Path)
p.add_argument('native_prefix', type=Path)
p.add_argument('output', type=Path)
a = p.parse_args()
for directory, status in ((a.tested, a.tested_status), (a.defaults, a.defaults_status)):
    assert 'finished exit=0' in status.read_text(), 'reference process not complete'
    assert json.loads((directory/'record.json').read_text())['status'] == 'complete'

def read(path):
    x = pd.read_csv(path, sep='\t', float_precision='round_trip').set_index(['gene', 'peak'])
    assert x.index.is_unique
    return x

r = read(a.tested/'tested_pairs.tsv')
r = r.loc[r.pvalue < .05]
d = read(a.defaults/'peak_gene_links.tsv')
n = read(str(a.native_prefix)+'-table.tsv')
n = n.loc[n.pval < .05]
out = dict(R_filtered_pairs=len(r), R_defaults_pairs=len(d), native_pairs=len(n),
           R_pair_sets_equal=set(r.index) == set(d.index),
           native_pair_sets_equal=set(n.index) == set(d.index), numerical={})
shared = r.index.intersection(d.index)
for column in ('score', 'zscore', 'pvalue'):
    x, y = r.loc[shared, column].to_numpy(), d.loc[shared, column].to_numpy()
    out['numerical'][column] = dict(equal=bool(np.array_equal(x, y, equal_nan=True)),
        max_abs=float(np.nanmax(abs(x-y))) if len(x) else None)
a.output.write_text(json.dumps(out, indent=2)+'\n')
print(json.dumps(out, indent=2))
raise SystemExit(not (out['R_pair_sets_equal'] and out['native_pair_sets_equal'] and
                      all(v['equal'] for v in out['numerical'].values())))
