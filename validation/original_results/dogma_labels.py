#!/usr/bin/env python3
"""Compare saved native DOGMA labels after each replay's own cell filtering."""
import argparse
import json
from pathlib import Path
import sys

import h5py
import pandas as pd

from biology_metrics import barcodes

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
from compare_dogmaplex_assignments import compare


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--object', type=Path, required=True)
    ap.add_argument('--conditions', type=Path, required=True)
    ap.add_argument('--authors', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    assert a.authors.is_file(), 'Cached author labels required; no data retrieval'
    with h5py.File(a.object) as f:
        cells = set(barcodes(f['obs/_index'][:]))
    labels = pd.read_csv(a.conditions, sep='\t')
    assert set(barcodes(labels.barcode)) >= cells
    labels = labels.loc[[c in cells for c in barcodes(labels.barcode)]]
    assert len(labels) == len(cells)
    authors = pd.read_csv(a.authors, sep='\t', index_col=0)
    report = compare(labels, authors)
    report['object'] = str(a.object)
    report['conditions'] = str(a.conditions)
    report['authors'] = str(a.authors)
    report['scope'] = 'Retained cells after native analysis filtering; labels from saved native processing'
    report['independence_limit'] = 'Agreement conditional on the saved hashtag-pair map, documented as inferred from author labels'
    report['biology_claim'] = False
    a.out.parent.mkdir(parents=True, exist_ok=True)
    assert not a.out.exists()
    a.out.write_text(json.dumps(report, indent=2) + '\n')


if __name__ == '__main__':
    main()
