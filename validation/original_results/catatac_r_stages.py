#!/usr/bin/env python3
"""Select study target/locus rows from actual R effect exports, unchanged."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from biology_metrics import column, h5py, r_manifest, windows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--object', type=Path, required=True)
    ap.add_argument('--effects', type=Path, required=True)
    ap.add_argument('--r-run', type=Path, required=True)
    ap.add_argument('--published', type=Path, required=True)
    ap.add_argument('--gtf', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    ref = pd.read_csv(a.published / 'target_gene_expression_knockdown.tsv', sep='\t')
    targets = list(ref.loc[ref.paper_target_cells > 0, 'target']); assert len(targets) == 17
    with h5py.File(a.object) as f:
        var = f['mod/rna/var']
        mapping = dict(zip(column(var, '_index'), column(var, 'gene_symbols')))
    rna = pd.read_csv(a.effects / 'rna_effects.tsv', sep='\t')
    rna['gene_symbol'] = rna.feature.map(mapping).fillna(rna.feature)
    selected = rna[(rna.target.isin(targets)) & (rna.target == rna.gene_symbol)].copy()
    selected.to_csv(a.out / 'target_gene_effects.tsv', sep='\t', index=False)
    atac = pd.read_csv(a.effects / 'atac_effects.tsv', sep='\t')
    coords = atac.feature.str.extract(r'^(.*?)[\-:](\d+)-(\d+)$'); assert coords.notna().all().all()
    chrom = coords[0]; left = coords[1].astype(int); right = coords[2].astype(int)
    loci = windows(a.gtf, targets); rows = []; summaries = []
    for target in targets:
        overlap = np.zeros(len(atac), dtype=bool)
        for c, start, end in loci[target]: overlap |= (chrom == c) & (right > start) & (left < end)
        part = atac[(atac.target == target) & overlap].copy(); rows.append(part)
        summaries.append(dict(target=target, reported_peak_tests=len(part),
                              positive_bonferroni05=int(((part.avg_log2FC > 0) & (part.p_val_adj < .05)).sum()),
                              negative_bonferroni05=int(((part.avg_log2FC < 0) & (part.p_val_adj < .05)).sum())))
    pd.concat(rows).to_csv(a.out / 'locus_peak_effects.tsv', sep='\t', index=False)
    pd.DataFrame(summaries).to_csv(a.out / 'locus_peak_summary.tsv', sep='\t', index=False)
    record = dict(actual_r=r_manifest(a.r_run), effects=str(a.effects),
                  missing_target_genes_in_effect_export=sorted(set(targets) - set(selected.target)),
                  interpretation='Unchanged FindMarkers exports; per-peak summaries are descriptive, not an aggregate-locus test')
    (a.out / 'record.json').write_text(json.dumps(record, indent=2) + '\n')


if __name__ == '__main__': main()
