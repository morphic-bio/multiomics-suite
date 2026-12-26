"""Compare biological outputs exactly, excluding explicitly named elapsed times."""
import argparse, hashlib, json
from pathlib import Path
import h5py
import numpy as np

p=argparse.ArgumentParser()
p.add_argument('baseline',type=Path);p.add_argument('candidate',type=Path);p.add_argument('output',type=Path)
a=p.parse_args()
files=lambda root:{f.relative_to(root/'tables') for f in (root/'tables').rglob('*') if f.is_file()}
assert files(a.baseline)==files(a.candidate)
tables=[]
for path in sorted(files(a.baseline)):
    if path.name=='stage_timings.tsv':continue
    x=(a.baseline/'tables'/path).read_bytes();y=(a.candidate/'tables'/path).read_bytes()
    tables.append(dict(file=str(path),byte_identical=x==y,sha256=hashlib.sha256(x).hexdigest()))

excluded=[]
def without_elapsed(record,collect=False):
    for capture,c in record.get('per_capture',{}).items():
        runs=c.get('runs',{})
        # DoubletFinder records a run count; iterative-xgb records run details.
        for run,r in (runs.get('per_run',{}) if isinstance(runs,dict) else {}).items():
            for key in ('preprocessing_seconds','feature_seconds','training_seconds'):
                if key in r:
                    del r[key]
                    if collect:excluded.append(f'per_capture/{capture}/runs/per_run/{run}/{key}')
    return record
x=json.loads((a.baseline/'run_record.json').read_text())['results']['doublets']
y=json.loads((a.candidate/'run_record.json').read_text())['results']['doublets']
record_equal=without_elapsed(x,True)==without_elapsed(y)
with h5py.File(a.baseline/'analysis.h5mu') as x,h5py.File(a.candidate/'analysis.h5mu') as y:
    names=[];other=[]
    x.visititems(lambda n,o:names.append(n) if isinstance(o,h5py.Dataset) and 'uns/analysis' not in n else None)
    y.visititems(lambda n,o:other.append(n) if isinstance(o,h5py.Dataset) and 'uns/analysis' not in n else None)
    assert names==other
    mismatches=[]
    for n in names:
        u=x[n][()];v=y[n][()]
        equal=np.array_equal(u,v,equal_nan=True) if np.asarray(u).dtype.kind in 'fc' else np.array_equal(u,v)
        if not equal:mismatches.append(n)
result=dict(tables=tables,doublet_record_equal_except_elapsed=record_equal,
            excluded_doublet_elapsed_fields=excluded,hdf5_datasets_checked=len(names),hdf5_mismatches=mismatches,
            excluded='Run provenance, source revision, command paths, dates, stage_timings.tsv, and explicitly listed elapsed seconds.',
            passed=all(t['byte_identical'] for t in tables) and record_equal and not mismatches)
a.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
assert result['passed']
