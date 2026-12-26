#!/usr/bin/env python3
"""Byte comparison of result tables and exact comparison of HDF5 data, excluding provenance."""
import argparse, hashlib, json
from pathlib import Path
import h5py
import numpy as np

p=argparse.ArgumentParser()
p.add_argument('baseline',type=Path);p.add_argument('candidate',type=Path);p.add_argument('output',type=Path)
a=p.parse_args();tables=[]
base={p.relative_to(a.baseline/'tables') for p in (a.baseline/'tables').rglob('*') if p.is_file()}
candidate={p.relative_to(a.candidate/'tables') for p in (a.candidate/'tables').rglob('*') if p.is_file()}
assert base==candidate
for file in sorted(base):
    if file.name=='stage_timings.tsv': continue
    x=(a.baseline/'tables'/file).read_bytes();y=(a.candidate/'tables'/file).read_bytes()
    tables.append(dict(file=str(file),byte_identical=x==y,sha256=hashlib.sha256(x).hexdigest()))
r1=json.loads((a.baseline/'run_record.json').read_text());r2=json.loads((a.candidate/'run_record.json').read_text())
record_equal=r1['results']['doublets']==r2['results']['doublets']
with h5py.File(a.baseline/'analysis.h5mu') as x,h5py.File(a.candidate/'analysis.h5mu') as y:
    names=[];x.visititems(lambda name,obj:names.append(name) if isinstance(obj,h5py.Dataset) and 'uns/analysis' not in name else None)
    other=[];y.visititems(lambda name,obj:other.append(name) if isinstance(obj,h5py.Dataset) and 'uns/analysis' not in name else None)
    assert names==other
    mismatches=[]
    for name in names:
        xa=x[name][()];ya=y[name][()]
        equal=np.array_equal(xa,ya,equal_nan=True) if np.asarray(xa).dtype.kind in 'fc' else np.array_equal(xa,ya)
        if not equal: mismatches.append(name)
result=dict(tables=tables,doublet_record_identical=record_equal,hdf5_datasets_checked=len(names),
            hdf5_mismatches=mismatches,excluded='run provenance: source revision, command paths, dates and stage timing',
            passed=all(r['byte_identical'] for r in tables) and record_equal and not mismatches)
a.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
assert result['passed']
