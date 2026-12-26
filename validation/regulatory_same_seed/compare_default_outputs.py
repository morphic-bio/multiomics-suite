"""Compare default products exactly, isolating their recorded runtime metadata."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import h5py
import numpy as np

p=argparse.ArgumentParser();p.add_argument('baseline',type=Path);p.add_argument('candidate',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
volatile={'host_at_start','host_at_end','stage_timings','total_stage_seconds','total_wall_seconds','peak_rss_mib'}
def stripped(record):
    out=json.loads(json.dumps(record))
    for key in volatile:out.pop(key,None)
    out['build'].pop('source_revision',None)
    return out
ra=json.loads((a.baseline/'run_record.json').read_text());rb=json.loads((a.candidate/'run_record.json').read_text())
result={'record_equal_except_runtime_and_revision':stripped(ra)==stripped(rb),
        'runtime_keys_excluded':sorted(volatile),'identity_key_excluded':'build/source_revision',
        'source_revisions':[ra['build']['source_revision'],rb['build']['source_revision']],'files':[]}
paths=sorted(str(p.relative_to(a.baseline)) for p in a.baseline.rglob('*') if p.is_file())
assert paths==sorted(str(p.relative_to(a.candidate)) for p in a.candidate.rglob('*') if p.is_file())
def ignored(path):
    prefix=r'(?:^|/)uns/(?:analysis/(?:regulatory/)?|provenance/)'
    return any(re.search(prefix+key+r'(?:/|$)',path) for key in volatile|{'build/source_revision'})
def same(x,y):
    x,y=np.asarray(x),np.asarray(y)
    if x.shape!=y.shape or x.dtype!=y.dtype:return False
    return bool(np.array_equal(x,y)) if x.dtype.kind in 'OUS' else x.tobytes()==y.tobytes()
for rel in paths:
    x,y=a.baseline/rel,a.candidate/rel
    byte_equal=hashlib.sha256(x.read_bytes()).digest()==hashlib.sha256(y.read_bytes()).digest()
    row={'file':rel,'file_bytes_equal':byte_equal}
    if x.suffix in ('.h5ad','.h5mu'):
        diffs=[];excluded=[]
        with h5py.File(x) as left,h5py.File(y) as right:
            names=['/'];left.visit(names.append);other=['/'];right.visit(other.append)
            if names!=other:diffs.append('HDF5 paths')
            for name in set(names)&set(other):
                if ignored(name):excluded.append(name);continue
                l,r=left[name],right[name]
                if set(l.attrs)!=set(r.attrs) or any(not same(l.attrs[k],r.attrs[k]) for k in l.attrs if k in r.attrs):diffs.append(name+' attributes')
                if isinstance(l,h5py.Dataset):
                    if not isinstance(r,h5py.Dataset) or not same(l[()],r[()]):diffs.append(name+' data')
        row.update(nonruntime_content_equal=not diffs,differences=diffs,excluded_runtime_paths=len(excluded))
    result['files'].append(row)
a.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
raise SystemExit(not result['record_equal_except_runtime_and_revision'] or
                 any(not row.get('nonruntime_content_equal', row['file_bytes_equal'])
                     for row in result['files'] if row['file']!='run_record.json'))
