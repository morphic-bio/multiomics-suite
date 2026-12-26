#!/usr/bin/env python3
"""Compare exported same-seed R results across hosts, without changing them."""
import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd
from sklearn.metrics import adjusted_rand_score


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--original', type=Path, required=True)
    ap.add_argument('--replica', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    records = [json.loads((p/'reference/record.json').read_text())
               for p in [a.original, a.replica]]
    assert all(r['completed'] for r in records)
    assert records[0]['config']['seed'] == records[1]['config']['seed']
    assert all(r['parallel']['OPENBLAS_CORETYPE'] == 'Haswell' for r in records)
    assert records[0]['config']['threads'] == records[1]['config']['threads']
    settings = json.loads((a.replica/'settings.json').read_text())
    if 'source_config_sha256' in settings:
        assert settings['source_config_sha256'] == sha(a.original/'config.json')
    result = dict(seed=records[0]['config']['seed'], OPENBLAS_CORETYPE='Haswell',
                  threads=records[0]['config']['threads'], files={}, partitions={})
    for name in ['export/01_doublets_qc/cells_kept.txt', 'export/02_rna/hvg_ordered.txt']:
        x, y = a.original/name, a.replica/name
        left, right = x.read_text().splitlines(), y.read_text().splitlines()
        sa, sb = set(left), set(right)
        result['files'][name] = dict(original_sha256=sha(x), replica_sha256=sha(y),
                                    byte_equal=x.read_bytes() == y.read_bytes(),
                                    original_rows=len(left), replica_rows=len(right),
                                    shared=len(sa & sb), union=len(sa | sb))
    for stage, name in [('rna', '02_rna/rna_clusters.tsv'),
                        ('atac', '04_atac/atac_clusters.tsv'),
                        ('joint', '05_joint/joint_clusters.tsv')]:
        paths = [root/'export'/name for root in [a.original, a.replica]]
        tables = [pd.read_csv(p, sep='\t', keep_default_na=False) for p in paths]
        assert all(t.barcode.is_unique for t in tables)
        joined = tables[0].merge(tables[1], on='barcode', suffixes=('_old', '_new'),
                                 validate='one_to_one')
        result['partitions'][stage] = dict(
            original_cells=len(tables[0]), replica_cells=len(tables[1]),
            shared_cells=len(joined),
            ari=adjusted_rand_score(joined.cluster_old, joined.cluster_new) if len(joined) else None,
            byte_equal=paths[0].read_bytes() == paths[1].read_bytes(),
            original_sha256=sha(paths[0]), replica_sha256=sha(paths[1]))
    a.out.parent.mkdir(parents=True, exist_ok=True)
    assert not a.out.exists()
    a.out.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
