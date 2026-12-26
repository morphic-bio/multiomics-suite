#!/usr/bin/env python3
"""Compare independently produced, same-seed Mixscape classes on shared cells."""
import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd

from biology_metrics import barcodes

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('--native-classes', type=Path, required=True)
ap.add_argument('--r-run', type=Path, required=True)
ap.add_argument('--seed', type=int, required=True)
ap.add_argument('--out', type=Path, required=True)
a = ap.parse_args()
record = json.loads((a.r_run/'reference/record.json').read_text())
assert record['completed'] and record['config']['seed'] == a.seed
assert record['parallel']['OPENBLAS_CORETYPE'] == 'Haswell'
native_record = json.loads((a.native_classes.parent/'record.json').read_text())
assert native_record['seed'] == a.seed
rfile = a.r_run/'export/08b_perturbation/mixscape_classes.tsv'
left = pd.read_csv(a.native_classes, sep='\t', keep_default_na=False)
right = pd.read_csv(rfile, sep='\t', keep_default_na=False)
left['barcode'] = barcodes(left.barcode); right['barcode'] = barcodes(right.barcode)
assert left.barcode.is_unique and right.barcode.is_unique
shared = left.merge(right, on='barcode', validate='one_to_one')
target = shared.guide_target == shared.perturbation_target
classes = shared['mixscape_class.global'] == shared.mixscape_class_global
a.out.mkdir(parents=True, exist_ok=False)
shared.to_csv(a.out/'shared_classes.tsv', sep='\t', index=False)
result = dict(seed=a.seed, shared_cells=len(shared), target_agree=int(target.sum()),
              classes_agree=int(classes.sum()), fraction=float(classes.mean()),
              classes_agree_on_matching_targets=int((target & classes).sum()),
              OPENBLAS_CORETYPE='Haswell', authors_classes='Not deposited',
              native_sha256=hashlib.sha256(a.native_classes.read_bytes()).hexdigest(),
              r_sha256=hashlib.sha256(rfile.read_bytes()).hexdigest())
(a.out/'record.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result))
