#!/usr/bin/env python3
"""Summarize the suite's dasatinib effect and regulatory tables without retesting.

The published RNA list has 138 up genes. Counts using the suite's BH column
and the original chain's nominal Bonferroni cutoff are both reported, without
changing either export or applying a different fold-change/detection filter.
Original SCT, cell-cycle regression and KD/NT selection are not implied.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

from biology_metrics import column, h5py, strings


def rows(path):
    with path.open() as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def number(row, key):
    try:
        value = float(row[key])
        return value if math.isfinite(value) else None
    except (ValueError, KeyError, TypeError):
        return None


def significant(row, column, direction):
    effect, adjusted = number(row, 'effect'), number(row, column)
    return effect is not None and adjusted is not None and effect * direction > 0 and adjusted < 0.05


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--effects', type=Path, required=True)
    parser.add_argument('--object', type=Path, required=True)
    parser.add_argument('--published-up', type=Path, required=True)
    parser.add_argument('--stratum', default='DASA')
    parser.add_argument('--target', default='HIC2')
    parser.add_argument('--control', default='NT')
    parser.add_argument('--motif-markers', type=Path)
    parser.add_argument('--motif-group', default='DASA_HIC2')
    parser.add_argument('--motif-enrichment', type=Path)
    parser.add_argument('--motif', default='MA0738.1')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    genes = [line.strip() for line in args.published_up.read_text().splitlines() if line.strip()]
    if len(genes) != len(set(genes)) or len(genes) != 138:
        raise ValueError('Expected the deposited list of 138 distinct up genes')
    inputs = [args.published_up, args.effects / 'run_record.json', args.object]
    stage = json.loads((args.effects / 'run_record.json').read_text())
    with h5py.File(args.object) as data:
        var = data['mod/rna/var']
        identifiers = strings(var['_index'][:])
        symbols = column(var, 'gene_symbols')
    mapping = dict(zip(identifiers, symbols))
    result = {'comparison': {'stratum': args.stratum, 'target': args.target, 'control': args.control},
              'published_up_gene_count': len(genes), 'rna': {}, 'atac': {},
              'motif_activity': {'status': 'not_supplied'},
              'motif_enrichment': {'status': 'not_supplied'},
              'stage_record': stage,
              'limits': ['No effect table is recomputed and no caller or test threshold is changed.',
                         'Native normalization, detection and fold-change filters may differ from the original SCT chain.',
                         'BH and Bonferroni columns have different correction families; both are retained.',
                         'A missing exported feature is unevaluable, not a measured zero.',
                         'The published motif-activity claim is directional, with no numerical significance cutoff.']}
    for modality in ['rna', 'atac']:
        path = args.effects / 'tables' / (modality + '_perturbation_effects.tsv')
        inputs.append(path)
        selected = [row for row in rows(path) if row['stratum'] == args.stratum
                    and row['target'] == args.target and row['control'] == args.control]
        features = [row['feature'] for row in selected]
        if len(features) != len(set(features)):
            raise ValueError('Duplicate features in the selected effect contrast')
        summary = result[modality]
        summary['exported_rows'] = len(selected)
        summary['status'] = 'evaluated' if selected else 'contrast_not_exported'
        summary['columns'] = {}
        if modality == 'rna':
            for row in selected:
                row['gene_symbol'] = mapping.get(row['feature'], row['feature'])
            symbol_counts = {}
            for row in selected:
                symbol_counts[row['gene_symbol']] = symbol_counts.get(row['gene_symbol'], 0) + 1
            ambiguous = {name for name, count in symbol_counts.items() if count > 1}
            summary['ambiguous_exported_gene_symbols'] = sorted(ambiguous)
            summary['ambiguous_symbol_policy'] = 'Retained in the exported rows; excluded from published-gene recovery sets.'
        for adjustment in ['padj', 'padj_bonferroni']:
            up = {row['feature'] for row in selected if significant(row, adjustment, 1)}
            down = {row['feature'] for row in selected if significant(row, adjustment, -1)}
            summary['columns'][adjustment] = {'cutoff': 0.05, 'positive': len(up), 'negative': len(down)}
            if modality == 'rna':
                gene_up = {row['gene_symbol'] for row in selected if row['feature'] in up} - ambiguous
                gene_down = {row['gene_symbol'] for row in selected if row['feature'] in down} - ambiguous
                summary['columns'][adjustment].update(
                    published_up_recovered=sorted(gene_up.intersection(genes)),
                    published_up_opposite=sorted(gene_down.intersection(genes)))
            if modality == 'atac':
                # An optional regulatory replay can consume this declared own-call
                # foreground. It is not the original chain's differently filtered set.
                name = 'gained_peaks_' + adjustment + '.txt'
                (args.out / name).write_text(''.join(feature + '\n' for feature in sorted(up)))
                summary['columns'][adjustment]['foreground_file'] = name
        if modality == 'rna':
            summary['published_genes_not_exported'] = sorted(set(genes) - set(symbol_counts))
            summary['ZFPM2'] = [row for row in selected if row['gene_symbol'] == 'ZFPM2']
        if selected:
            with (args.out / (modality + '_selected_effects.tsv')).open('w') as handle:
                writer = csv.DictWriter(handle, fieldnames=list(selected[0]), delimiter='\t')
                writer.writeheader(); writer.writerows(selected)
    if args.motif_markers:
        inputs.append(args.motif_markers)
        matched = [row for row in rows(args.motif_markers)
                   if row['group'] == args.motif_group and row['feature'] == args.motif]
        if len(matched) > 1:
            raise ValueError('Duplicate motif activity rows')
        result['motif_activity'] = {'status': 'evaluated' if matched else 'not_exported', 'rows': matched,
            'required_comparison': 'The regulatory replay must restrict marker-groups to DASA_HIC2,DASA_NT.'}
        if matched:
            inside, outside = number(matched[0], 'mean_in'), number(matched[0], 'mean_out')
            result['motif_activity']['mean_difference'] = inside - outside if inside is not None and outside is not None else None
            result['motif_activity']['evaluable_direction'] = inside is not None and outside is not None
    if args.motif_enrichment:
        inputs.append(args.motif_enrichment)
        matched = [row for row in rows(args.motif_enrichment) if row['motif'] == args.motif]
        if len(matched) > 1:
            raise ValueError('Duplicate motif enrichment rows')
        result['motif_enrichment'] = {'status': 'evaluated' if matched else 'not_exported', 'rows': matched,
            'required_provenance': 'Record which exported gained-peak list was supplied; the native motif collection differs from JASPAR2020.'}
        result['motif_enrichment']['evaluable'] = bool(matched and matched[0].get('status') == 'ok'
            and number(matched[0], 'fold_enrichment') is not None and number(matched[0], 'padj') is not None)
    result['inputs'] = [{'path': str(p), 'sha256': sha256(p)} for p in inputs]
    (args.out / 'findings.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
