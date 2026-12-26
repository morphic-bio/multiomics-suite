#!/usr/bin/env python3
"""Report native CAT-ATAC effect rows and matched-seed R Mixscape agreement.

The suite tests individual peaks; it has no aggregate +/-50 kb locus AUROC
stage. The separately reported locus AUROC is a comparison calculation.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from biology_metrics import barcodes, column, h5py, strings, windows, r_manifest


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--object', type=Path, required=True)
    ap.add_argument('--perturbation', type=Path, required=True)
    ap.add_argument('--published', type=Path, required=True)
    ap.add_argument('--r-run', type=Path)
    ap.add_argument('--gtf', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    ref = pd.read_csv(a.published / 'target_gene_expression_knockdown.tsv', sep='\t')
    targets = list(ref.loc[ref.paper_target_cells > 0, 'target']); assert len(targets) == 17
    with h5py.File(a.object) as f:
        var = f['mod/rna/var']
        ids = strings(var['_index'][:]); symbols = column(var, 'gene_symbols')
    mapping = dict(zip(ids, symbols))
    rna = pd.read_csv(a.perturbation / 'tables/rna_perturbation_effects.tsv', sep='\t')
    rna['gene_symbol'] = rna.feature.map(mapping).fillna(rna.feature)
    selected = rna[(rna.target.isin(targets)) & (rna.target == rna.gene_symbol)].copy()
    selected.to_csv(a.out / 'target_gene_effects.tsv', sep='\t', index=False)
    atac = pd.read_csv(a.perturbation / 'tables/atac_perturbation_effects.tsv', sep='\t')
    coordinates = atac.feature.str.extract(r'^(.*?)[\-:](\d+)-(\d+)$')
    assert coordinates.notna().all().all()
    chrom = coordinates[0]; left = coordinates[1].astype(int); right = coordinates[2].astype(int)
    loci = windows(a.gtf, targets)
    summaries = []
    peak_rows = []
    for target in targets:
        overlap = np.zeros(len(atac), dtype=bool)
        for c, start, end in loci[target]:
            overlap |= (chrom == c) & (right > start) & (left < end)
        rows = atac[(atac.target == target) & overlap].copy()
        peak_rows.append(rows)
        summaries.append({'target': target, 'reported_peak_tests': len(rows),
                          'positive_bh05': int(((rows.effect > 0) & (rows.padj < .05)).sum()),
                          'negative_bh05': int(((rows.effect < 0) & (rows.padj < .05)).sum()),
                          'interpretation': 'Descriptive per-peak tests, not an aggregate-locus significance gate'})
    pd.concat(peak_rows).to_csv(a.out / 'locus_peak_effects.tsv', sep='\t', index=False)
    pd.DataFrame(summaries).to_csv(a.out / 'locus_peak_summary.tsv', sep='\t', index=False)
    record = {'missing_target_genes_in_effect_export': sorted(set(targets) - set(selected.target)),
              'object': str(a.object),
              'aggregate_locus_stage_available': False,
              'authors_mixscape_classes': 'not deposited',
              'source_record': str(a.perturbation / 'run_record.json')}
    if a.r_run:
        record['actual_r'] = r_manifest(a.r_run)
        ours = pd.read_csv(a.perturbation / 'tables/cells.tsv', sep='\t', keep_default_na=False)
        other = pd.read_csv(a.r_run / 'export/08b_perturbation/mixscape_classes.tsv', sep='\t', keep_default_na=False)
        ours.index = barcodes(ours.barcode); other.index = barcodes(other.barcode)
        assert ours.index.is_unique and other.index.is_unique
        shared = ours.index.intersection(other.index)
        joined = pd.DataFrame({'native_target': ours.loc[shared, 'guide_target'],
                               'r_target': other.loc[shared, 'perturbation_target'],
                               'native_class': ours.loc[shared, 'mixscape_class.global'],
                               'r_class': other.loc[shared, 'mixscape_class_global']})
        joined['same_target'] = joined.native_target == joined.r_target
        joined['same_class'] = joined.native_class == joined.r_class
        joined.to_csv(a.out / 'mixscape_shared_cells.tsv', sep='\t', index_label='barcode')
        record['mixscape'] = {'shared_cells': len(shared), 'target_agreement': int(joined.same_target.sum()),
                              'class_agreement': int(joined.same_class.sum()),
                              'fraction': float(joined.same_class.mean()) if len(shared) else None}
    (a.out / 'record.json').write_text(json.dumps(record, indent=2) + '\n')


if __name__ == '__main__':
    main()
