#!/usr/bin/env python3
"""Compare native cis tests with the archived CRISPRa multiome supplement.

Published rows, including duplicate target-gene rows, remain separate. The
published RNA model is Normalisr with empirical calibration; the native model
is SCEPTRE. Accessibility uses different peak universes and test models.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def native_table(root, modality):
    name = 'association_' + modality
    path = root / ('association_cis_' + modality) / name / 'tables' / (name + '.tsv')
    x = pd.read_csv(path, sep='\t')
    assert not x.duplicated(['feature_id', 'target']).any()
    x['valid'] = x.test_valid.astype(str).str.lower().eq('true')
    return x


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--run', type=Path, required=True)
    ap.add_argument('--feature-map', type=Path, required=True)
    ap.add_argument('--published', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    rna = native_table(a.run, 'rna')
    feature_map = pd.read_csv(a.feature_map, sep='\t')
    assert feature_map.gene_id.is_unique and feature_map.analysis_feature.is_unique
    rna = rna.merge(feature_map, left_on='feature_id', right_on='analysis_feature',
                    how='left', validate='many_to_one')
    assert rna.gene_id.notna().all()
    rna = rna.set_index(['target', 'gene_id'])
    pub = pd.read_csv(a.published / 'published_CRISPRa_rna.tsv.gz', sep='\t')
    joins = pd.read_csv(a.published / 'published_CRISPRa_rna_gene_id_joins.tsv.gz', sep='\t')
    pub = pub.merge(joins, on='source_row', validate='one_to_one')
    pub['duplicate_published_key'] = pub.duplicated(['target_id_hg19', 'gene_symbol'], keep=False)
    rows = []
    for r in pub.to_dict('records'):
        key = (r['target_id_hg19'], r['reference_gene_ids'])
        out = dict(source_row=r['source_row'], target=r['target_id_hg19'], gene=r['gene_symbol'],
                   gene_id=r['reference_gene_ids'], duplicate_published_key=r['duplicate_published_key'],
                   published_p=r['P_value'], published_q=r['q_value'],
                   published_log_fold_change=r['log (Fold Change)'],
                   published_significant=bool(r['q_value'] < .1), join_status=r['join_status'])
        if r['join_status'] != 'unique':
            out['comparison_status'] = 'unresolved_gene_identity'
        elif key not in rna.index:
            out['comparison_status'] = 'outside_native_requested_cis_family'
        else:
            row = rna.loc[key]
            out.update(native_q=row.p_adj_bh, native_p=row.p_value, native_log2fc=row.log2fc,
                       native_fit_status=row.fit_status, native_test_valid=bool(row.valid),
                       native_nonzero_treatment=row.nonzero_treatment, native_nonzero_control=row.nonzero_control)
            out['comparison_status'] = 'tested' if row.valid else 'failed_native_pair_qc_or_fit'
            out['same_direction'] = bool(np.sign(row.log2fc) == np.sign(r['log (Fold Change)'])) if np.isfinite(row.log2fc) else None
            out['native_significant'] = bool(row.valid and row.p_adj_bh < .1)
            out['holds_direction_and_threshold'] = bool(out['native_significant'] and out['same_direction'])
        rows.append(out)
    rna_rows = pd.DataFrame(rows)
    rna_rows.to_csv(a.out / 'rna_published_rows.tsv.gz', sep='\t', index=False)
    rna_rows[rna_rows.published_significant].to_csv(a.out / 'rna_published_findings.tsv', sep='\t', index=False)

    native = native_table(a.run, 'atac')
    c = native.feature_id.str.extract(r'^(.*?)[\-:](\d+)-(\d+)$'); assert c.notna().all().all()
    native['chrom'] = c[0]; native['left'] = c[1].astype(int); native['right'] = c[2].astype(int)
    groups = {key: value for key, value in native.groupby('target')}
    pub = pd.read_csv(a.published / 'published_CRISPRa_atac.tsv.gz', sep='\t')
    coordinates = pub['Target chromatin accessbility peaks'].str.extract(r'^(.*?)[\-:](\d+)-(\d+)$')
    assert coordinates.notna().all().all()
    pub['chrom'] = coordinates[0]; pub['left'] = coordinates[1].astype(int); pub['right'] = coordinates[2].astype(int)
    summaries = []; detailed = []
    for r in pub.to_dict('records'):
        target = r['verified_target_id_hg19']; x = groups.get(target)
        out = dict(source_row=r['source_row'], target=target, published_peak=r['Target chromatin accessbility peaks'],
                   published_q=r['adjusted P_value'], published_effect=r['average log2 (Fold Change)'],
                   published_significant=bool(r['adjusted P_value'] < .1), target_mapping_eligible=r['target_mapping_eligible'])
        if x is None:
            out['comparison_status'] = 'no_native_cis_candidates_for_target'
            summaries.append(out); continue
        overlap = np.minimum(x.right, r['right']) - np.maximum(x.left, r['left'])
        use = (x.chrom == r['chrom']) & (overlap > 0)
        same = np.sign(x.log2fc) == np.sign(r['average log2 (Fold Change)'])
        significant = x.valid & (x.p_adj_bh < .1) & same
        reciprocal_half = use & (2 * overlap >= r['right'] - r['left']) & (2 * overlap >= x.right - x.left)
        exact = use & (x.left == r['left']) & (x.right == r['right'])
        out.update(comparison_status='peak_universe_comparison', overlapping_native_candidates=int(use.sum()),
                   reciprocal_half_candidates=int(reciprocal_half.sum()), exact_candidates=int(exact.sum()),
                   same_direction_significant_overlap=int((use & significant).sum()),
                   same_direction_significant_reciprocal_half=int((reciprocal_half & significant).sum()),
                   same_direction_significant_exact=int((exact & significant).sum()))
        summaries.append(out)
        if out['published_significant']:
            for _, v in x[use].iterrows():
                detailed.append(dict(source_row=r['source_row'],target=target,published_peak=out['published_peak'],
                                     native_peak=v.feature_id,native_q=v.p_adj_bh,native_log2fc=v.log2fc,
                                     native_fit_status=v.fit_status,overlap_bp=int(overlap.loc[v.name])))
    atac_rows = pd.DataFrame(summaries)
    atac_rows.to_csv(a.out / 'atac_published_rows.tsv.gz', sep='\t', index=False)
    atac_rows[atac_rows.published_significant].to_csv(a.out / 'atac_published_findings.tsv', sep='\t', index=False)
    pd.DataFrame(detailed).to_csv(a.out / 'atac_all_overlaps_for_published_findings.tsv', sep='\t', index=False)
    record = {'published_rna_rows': len(rna_rows), 'published_significant_rna_rows': int(rna_rows.published_significant.sum()),
              'published_atac_rows': len(atac_rows), 'published_significant_atac_rows': int(atac_rows.published_significant.sum()),
              'threshold': 'Published multiome FDR < 0.1; no threshold changed',
              'rna_difference': 'Normalisr empirical-null calibration versus native SCEPTRE and BH',
              'atac_difference': 'Published Seurat LR versus native SCEPTRE; each analysis has its own peak universe',
              'atac_matching': 'Every overlap retained; exact and reciprocal-half counts also shown; no best peak selected',
              'coordinate_limit': 'Printed published peaks treated as half-open for overlaps; GRCh38 consistency verified in archive, endpoint convention not independently established',
              'published_chain_rerun': 'Not available in supplied baselines',
              'actual_r_reference': 'No same-count Zhao reference supplied'}
    (a.out / 'record.json').write_text(json.dumps(record, indent=2) + '\n')


if __name__ == '__main__':
    main()
