#!/usr/bin/env python3
"""Summarize scores actually produced by the HIV analysis stages.

These are kept separate from the manuscript's centered-log protein and mean-log
RNA summaries. In particular, the native protein effect stage uses CLR even
when the preceding run stage used dsb, and module scores subtract controls.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from biology_metrics import barcodes, effect, modality, positions, shared_pair


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--object', type=Path)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument('--r-stage-dir', type=Path)
    group.add_argument('--native-perturbation', type=Path)
    ap.add_argument('--published', type=Path, required=True)
    ap.add_argument('--comparison-cache', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    cache = np.load(a.comparison_cache, allow_pickle=False)
    baseline = {kind: pd.read_csv(a.published / filename, sep='\t') for kind, filename in
                [('protein', 'protein_marker_summary.tsv'), ('program', 'rna_program_summary.tsv')]}
    record = {'same_estimand_as_manuscript': False, 'comparison_only': True}
    if a.r_stage_dir:
        record['source_record'] = json.loads((a.r_stage_dir / 'record.json').read_text())
        modules = pd.read_csv(a.r_stage_dir / 'module_scores.tsv', sep='\t')
        protein = pd.read_csv(a.r_stage_dir / 'protein_dsb_scores.tsv', sep='\t')
        tests = pd.read_csv(a.r_stage_dir / 'ADT_DSB_infected_markers.tsv', sep='\t').set_index('feature')
        protein_definition = 'dsb values from saved actual R object'
        module_names = {p: p for p in baseline['program']['program']}
        test_columns = ['p_val', 'p_val_adj', 'avg_log2FC']
    else:
        assert a.object
        record['source_record'] = json.loads((a.native_perturbation / 'run_record.json').read_text())
        modules = pd.read_csv(a.native_perturbation / 'tables/cells.tsv', sep='\t', keep_default_na=False)
        cells, names, counts = modality(a.object, 'protein')
        counts = counts[positions(cells, barcodes(modules.barcode))].toarray().astype(float)
        log_counts = np.log1p(counts.astype(np.float32)).astype(np.float64)
        clr = np.log1p(counts / np.exp(log_counts.mean(axis=1))[:, None]).astype(np.float32)
        protein = pd.DataFrame(clr, columns=names)
        protein.insert(0, 'study_hiv_state', modules.study_hiv_state)
        protein.insert(0, 'barcode', modules.barcode)
        tests = pd.read_csv(a.native_perturbation / 'tables/protein_perturbation_effects.tsv', sep='\t')
        tests = tests[(tests.target == 'positive') & (tests.control == 'negative')].set_index('feature')
        assert not tests.index.duplicated().any()
        protein_definition = 'Native perturbation CLR, checked against exported group means; not run-stage dsb values'
        module_names = {p: 'module_' + p for p in baseline['program']['program']}
        test_columns = ['effect', 'pval', 'padj', 'padj_bonferroni']
    rows = []
    for kind, frame in [('protein', protein), ('program', modules)]:
        cells = barcodes(frame.barcode)
        labels = frame.study_hiv_state.to_numpy()
        for entry in baseline[kind].to_dict('records'):
            name = entry['marker' if kind == 'protein' else 'program']
            score_name = name if kind == 'protein' else module_names[name]
            if a.r_stage_dir and kind == 'protein':
                # Seurat's feature-name sanitation is visible in its exported names.
                score_name = name.replace('_', '-')
                assert sum(str(c).replace('_', '-') == score_name for c in frame.columns) == 1
            values = frame[score_name].to_numpy(dtype=float)
            row = dict(finding=name, modality=kind,
                       stage_metric=protein_definition if kind == 'protein' else 'matched-control-subtracted module score',
                       **effect(values, labels == 'positive', labels == 'negative'))
            row['historical_published_chain_delta'] = entry['paper_hiv_any_delta']
            row['same_direction_as_historical'] = bool(np.sign(row['mean_difference']) == np.sign(entry['paper_hiv_any_delta']))
            row.update(shared_pair(cache, kind, name, cells, values, labels, 'positive', 'negative'))
            if kind == 'protein':
                row['stage_feature_name'] = score_name
                row['in_effect_table'] = score_name in tests.index
                if score_name in tests.index:
                    for c in test_columns: row['stage_test_' + c] = tests.loc[score_name, c]
                    if a.native_perturbation:
                        expected = tests.loc[score_name, 'mean_target'] - tests.loc[score_name, 'mean_control']
                        assert np.isclose(row['mean_difference'], expected, rtol=1e-5, atol=1e-6), score_name
                        row['exported_stage_mean_difference'] = float(expected)
            rows.append(row)
    pd.DataFrame(rows).to_csv(a.out / 'findings.tsv', sep='\t', index=False)
    record['protein_definition'] = protein_definition
    record['program_definition'] = 'Control-subtracted score, unlike the paper mean over program genes'
    record['upstream_reference_labels_used'] = 'HIV state only, as authorized'
    (a.out / 'record.json').write_text(json.dumps(record, indent=2) + '\n')


if __name__ == '__main__':
    main()
