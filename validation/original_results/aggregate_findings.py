#!/usr/bin/env python3
"""Aggregate comparison outputs without converting missing evidence to failures.

The manifest names a file, sample, mode, seed and definition for each input.
Shared-cell statistics and whole-cohort historical summaries stay separate.
This is a reporting helper, not an acceptance threshold or analysis stage.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def yes(value):
    # Concatenating Boolean exports with an all-missing column can promote
    # True/False to 1.0/0.0. Missing evidence is still excluded by the caller.
    return str(value).strip().lower() in ('true', '1', '1.0')


def values(group, column):
    return '; '.join(f"s{int(row.seed)}:{row[column]:.6g}" if pd.notna(row[column])
                     else f"s{int(row.seed)}:NA" for _, row in group.sort_values('seed').iterrows())


def summarize_directions(frame):
    rows = []
    keys = ['sample', 'definition', 'modality', 'finding', 'mode']
    for key, group in frame.groupby(keys, sort=False):
        assert group.seed.is_unique, key
        shared = group.shared_current_value.notna() & group.shared_published_chain_value.notna()
        fixed = group.shared_current_value.notna() & group.historical_published_value.notna()
        historical = group.mean_difference.notna()
        rows.append(dict(zip(keys, key), seeds_present=len(group), seeds_missing=5-len(group),
                         shared_evaluable=int(shared.sum()),
                         shared_direction_holds=int(group.loc[shared, 'shared_direction_agrees'].map(yes).sum()),
                         fixed_historical_shared_evaluable=int(fixed.sum()),
                         fixed_historical_shared_direction_holds=int((
                             np.sign(group.loc[fixed, 'shared_current_value']) ==
                             np.sign(group.loc[fixed, 'historical_published_value'])).sum()),
                         whole_cohort_direction_holds=int(group.loc[historical, 'same_direction_as_historical'].map(yes).sum()),
                         shared_values=values(group, 'shared_current_value'),
                         shared_comparator_values=values(group, 'shared_published_chain_value'),
                         whole_cohort_values=values(group, 'signed_auc' if key[0]=='catatac' else 'mean_difference'),
                         whole_cohort_mean_differences=values(group, 'mean_difference'),
                         historical_published_chain_value=group.historical_published_value.iloc[0],
                         historical_suite_counts_value=group.historical_suite_value.iloc[0]))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--manifest', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    entries = json.loads(a.manifest.read_text())['entries']
    a.out.mkdir(parents=True, exist_ok=False)
    directions = []; gene_tests = []; panels = []; labels = []; zhao = []; records = []
    seen = set()
    for entry in entries:
        path = Path(entry['file'])
        meta = {k: entry[k] for k in ['sample', 'mode', 'seed', 'definition']}
        key = tuple(meta.values()); assert key not in seen, key; seen.add(key)
        assert 1 <= meta['seed'] <= 5
        records.append(dict(entry, sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        if entry['kind'] == 'labels':
            data = json.loads(path.read_text())
            for kind, row in data['agreement'].items():
                labels.append(dict(meta, finding=kind, **row, shared_assigned=data['shared_assigned'],
                                   suite_cells=data['suite_cells'], independence_limit=data['independence_limit']))
            continue
        frame = pd.read_csv(path, sep='\t')
        for k, value in meta.items(): frame[k] = value
        if entry['kind'] == 'directions':
            # Historical numbers are outputs of the archived chain, not printed paper values.
            historical = next(c for c in ['historical_published_chain_signed_auc',
                                          'historical_published_chain_delta'] if c in frame)
            rerun = next((c for c in ['historical_suite_counts_published_analysis_signed_auc',
                                     'historical_suite_counts_delta'] if c in frame), None)
            frame['historical_published_value'] = frame[historical]
            frame['historical_suite_value'] = frame[rerun] if rerun else np.nan
            directions.append(frame)
        elif entry['kind'] == 'gene_tests':
            gene_tests.append(frame)
        elif entry['kind'] == 'panels':
            for panel, group in frame.groupby('panel', sort=False):
                best = int(group.n_positive_reported.max()); size = int(group.panel_size.iloc[0])
                panels.append(dict(meta, finding=panel, max_markers_one_cluster=best, panel_size=size,
                                   clusters_with_max=';'.join(group.loc[group.n_positive_reported==best, 'cluster'].astype(str))))
        elif entry['kind'] == 'zhao':
            zhao.append(frame)
        else:
            raise ValueError(entry['kind'])
    if directions:
        long = pd.concat(directions, ignore_index=True)
        for sample, group in long.groupby('sample'):
            group.to_csv(a.out / f'{sample}_directions_by_seed.tsv', sep='\t', index=False)
            summarize_directions(group).to_csv(a.out / f'{sample}_directions_summary.tsv', sep='\t', index=False)
    if gene_tests:
        pd.concat(gene_tests, ignore_index=True).to_csv(a.out / 'catatac_actual_stage_gene_tests.tsv', sep='\t', index=False)
    if panels:
        frame = pd.DataFrame(panels); frame.to_csv(a.out / 'pbmc_panels_by_seed.tsv', sep='\t', index=False)
        rows = []
        for (mode, finding), group in frame.groupby(['mode','finding'], sort=False):
            assert group.seed.is_unique
            rows.append(dict(mode=mode, finding=finding, seeds_present=len(group),
                             seeds_with_reported_full_panel=int((group.max_markers_one_cluster==group.panel_size).sum()),
                             markers_per_seed=values(group, 'max_markers_one_cluster'),panel_size=int(group.panel_size.iloc[0]),
                             interpretation='Descriptive exported-marker support, not a population acceptance gate'))
        pd.DataFrame(rows).to_csv(a.out / 'pbmc_panels_summary.tsv', sep='\t', index=False)
    if labels:
        pd.DataFrame(labels).to_csv(a.out / 'dogmaplex_labels_by_seed.tsv', sep='\t', index=False)
    if zhao:
        pd.concat(zhao, ignore_index=True).to_csv(a.out / 'zhao_published_findings_by_seed.tsv', sep='\t', index=False)
    (a.out / 'inputs.json').write_text(json.dumps(records, indent=2)+'\n')


if __name__ == '__main__':
    main()
