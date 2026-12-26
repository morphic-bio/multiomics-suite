#!/usr/bin/env python3
"""Describe canonical PBMC marker panels in each analysis's own clusters.

There is no original-study quantitative acceptance threshold for this sample.
The fixed panels below are descriptive checks, not imported cell annotations.
Only reported marker rows are used: absence from a top-marker export does not
mean that a gene failed a test.
"""
import argparse
import json
from pathlib import Path

import pandas as pd

from biology_metrics import column, strings, h5py, r_manifest

PANELS = {
    'T_cells': ['CD3D', 'CD3E', 'TRAC'],
    'naive_memory_T': ['IL7R', 'CCR7', 'LTB'],
    'cytotoxic_T': ['CD8A', 'CD8B', 'CCL5'],
    'NK': ['NKG7', 'GNLY', 'KLRD1'],
    'B': ['MS4A1', 'CD79A', 'CD79B'],
    'classical_monocytes': ['LYZ', 'S100A8', 'S100A9'],
    'nonclassical_monocytes': ['FCGR3A', 'LST1', 'MS4A7'],
    'dendritic_cells': ['FCER1A', 'CD1C', 'CLEC10A'],
    'platelets': ['PPBP', 'PF4'],
}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--object', type=Path, required=True)
    ap.add_argument('--markers', type=Path, required=True)
    ap.add_argument('--r-run', type=Path)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    with h5py.File(a.object) as f:
        var = f['mod/rna/var']
        ids = strings(var['_index'][:])
        symbols = column(var, 'gene_symbols') if 'gene_symbols' in var else ids
    symbol_map = dict(zip(ids, symbols))
    m = pd.read_csv(a.markers, sep='\t', dtype={'group': str, 'cluster': str})
    # Preserve each producer's own adjustment; never re-adjust a top-marker list.
    q, fc = ('p_val_adj', 'avg_log2FC') if a.r_run else ('padj', 'logfc')
    m['symbol'] = m['feature'].map(symbol_map).fillna(m['feature'])
    rows, summaries = [], []
    for panel, genes in PANELS.items():
        part = m[m.symbol.isin(genes)].copy()
        part['panel'] = panel
        part['reported_positive_q05'] = (part[fc] > 0) & (part[q] < .05)
        rows.append(part)
        for group in sorted(m['group'].unique()):
            here = part[part['group'] == group]
            positive = sorted(set(here.loc[here.reported_positive_q05, 'symbol']))
            summaries.append({'panel': panel, 'cluster': group,
                              'positive_reported_markers_q05': ','.join(positive),
                              'n_positive_reported': len(positive), 'panel_size': len(genes)})
    pd.concat(rows).to_csv(a.out / 'marker_rows.tsv', sep='\t', index=False)
    pd.DataFrame(summaries).to_csv(a.out / 'panels_by_cluster.tsv', sep='\t', index=False)
    record = {'object': str(a.object), 'markers': str(a.markers), 'panels': PANELS,
              'interpretation': 'Descriptive own-cluster marker enrichment; no imported labels or biological gate',
              'absence': 'Not present in the reported marker table; may reflect export truncation',
              'adjustment_column': q}
    if a.r_run:
        record['actual_r'] = r_manifest(a.r_run)
    (a.out / 'record.json').write_text(json.dumps(record, indent=2) + '\n')


if __name__ == '__main__':
    main()
