#!/usr/bin/env python3
"""Resolve study gene IDs through the replay's own feature metadata.

The run command can replace an Ensembl index with unique gene symbols while
preserving gene_ids. Resolve that exact mapping, without guessing aliases or
reading reference fitted results. Counts, labels and hypotheses are unchanged.
"""
import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np

from biology_metrics import column


def feature_mapping(var):
    names = column(var, '_index')
    ids = column(var, 'gene_ids') if 'gene_ids' in var else names
    assert len(set(ids)) == len(ids) and len(set(names)) == len(names)
    return dict(zip(ids, names))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--object', type=Path, required=True)
    ap.add_argument('--sample', choices=['hiv', 'zhao_CRISPRa'], required=True)
    ap.add_argument('--definition', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    with h5py.File(a.object) as f:
        var = f['mod/rna/var']
        mapping = feature_mapping(var)
        record = {'object': str(a.object), 'sample': a.sample,
                  'mapping': 'RNA var gene_ids -> current unique feature index',
                  'features': len(mapping), 'modality_cells': {}, 'guide_call_coverage': {}}
        for modality, group in f['mod'].items():
            record['modality_cells'][modality] = len(group['obs/_index'])
        for scope, obs in [('global', f['obs'])] + ([('guide', f['mod/guide/obs'])] if 'guide' in f['mod'] else []):
            for key in ['guide_call', 'feature_call']:
                if key not in obs: continue
                calls = column(obs, key)
                n = np.asarray([0 if str(x) in ('', 'none', 'NA', 'nan') else len(str(x).split('|')) for x in calls])
                record['guide_call_coverage'][scope + '.' + key] = {'cells': len(n),
                    'called': int((n > 0).sum()), 'multiple': int((n > 1).sum())}
    with (a.out / 'gene_id_mapping.tsv').open('w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['gene_id', 'analysis_feature']); w.writerows(mapping.items())
    if a.sample == 'hiv':
        rows = []
        for line in a.definition.read_text().splitlines():
            fields = line.split('\t'); assert len(fields) > 2
            assert all(g in mapping for g in fields[2:]), fields[0]
            rows.append('\t'.join(fields[:2] + [mapping[g] for g in fields[2:]]))
        (a.out / 'programs.gmt').write_text('\n'.join(rows) + '\n')
        record['modules'] = len(rows)
    else:
        with a.definition.open() as f: pairs = list(csv.DictReader(f, delimiter='\t'))
        assert all(r['feature'] in mapping for r in pairs)
        with (a.out / 'rna_cis_pairs.tsv').open('w') as f:
            w = csv.writer(f, delimiter='\t', lineterminator='\n'); w.writerow(['feature', 'target', 'kind'])
            w.writerows((mapping[r['feature']], r['target'], r['kind']) for r in pairs)
        record['pairs'] = len(pairs)
    (a.out / 'record.json').write_text(json.dumps(record, indent=2) + '\n')
    print(json.dumps(record))


if __name__ == '__main__':
    main()
