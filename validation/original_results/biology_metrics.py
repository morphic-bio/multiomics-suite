#!/usr/bin/env python3
"""Compare exported findings without using reference labels during suite analysis.

The signed AUROC and HIV score definitions are those documented in the
manuscript. These comparison summaries are not native pipeline stages.
"""
import argparse
import gzip
import json
from pathlib import Path
import re

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata


def strings(x):
    return np.asarray([v.decode() if isinstance(v, bytes) else str(v) for v in x])


def barcodes(x):
    return np.asarray([re.sub(r'-1$', '', v) for v in strings(x)])


def column(group, name):
    x = group[name]
    if isinstance(x, h5py.Dataset):
        return strings(x[:]) if x.dtype.kind in 'OSU' else x[:]
    categories = strings(x['categories'][:])
    codes = x['codes'][:]
    return np.asarray([categories[i] if i >= 0 else '' for i in codes])


def csr(group):
    shape = tuple(int(v) for v in group.attrs['shape'])
    kind = group.attrs['encoding-type']
    constructor = sparse.csc_matrix if kind in ('csc_matrix', b'csc_matrix') else sparse.csr_matrix
    return constructor((group['data'][:], group['indices'][:], group['indptr'][:]), shape=shape).tocsr()


def modality(path, name):
    with h5py.File(path) as f:
        a = f['mod'][name]
        counts = csr(a['layers/counts'] if 'counts' in a['layers'] else a['X'])
        cells = barcodes(a['obs/_index'][:])
        names = column(a['var'], 'gene_symbols') if 'gene_symbols' in a['var'] else column(a['var'], '_index')
    return cells, names, counts


def positions(source, wanted):
    assert len(set(source)) == len(source), 'Duplicate cell identities'
    lookup = {v: i for i, v in enumerate(source)}
    assert all(v in lookup for v in wanted), 'Requested cells absent from own input'
    return np.asarray([lookup[v] for v in wanted])


def normalize(x):
    totals = np.asarray(x.sum(axis=1)).ravel()
    out = x.astype(np.float64, copy=True).tocsr()
    out.data = np.log1p(out.data / np.repeat(np.maximum(totals, 1), np.diff(out.indptr)) * 1e4)
    return out


def effect(x, target, control):
    x = np.asarray(x).ravel()
    a = x[target]; b = x[control]
    if not len(a) or not len(b):
        return {'n_target': len(a), 'n_control': len(b), 'mean_difference': None, 'signed_auc': None}
    assert np.isfinite(a).all() and np.isfinite(b).all()
    u = rankdata(np.r_[a, b], method='average')[:len(a)].sum() - len(a) * (len(a) + 1) / 2
    return {'n_target': int(len(a)), 'n_control': int(len(b)),
            'mean_difference': float(a.mean() - b.mean()),
            'signed_auc': float(2 * u / (len(a) * len(b)) - 1)}


def windows(gtf, genes):
    result = {g: [] for g in genes}
    opener = gzip.open if str(gtf).endswith('.gz') else open
    with opener(gtf, 'rt') as f:
        for line in f:
            if line.startswith('#'): continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 9 or fields[2] != 'gene': continue
            match = re.search(r'gene_name "([^"]+)"', fields[8])
            if not match or match[1] not in result: continue
            tss = int(fields[4] if fields[6] == '-' else fields[3])
            result[match[1]].append((fields[0], max(0, tss - 1 - 50000), tss + 50000))
    assert all(result.values()), 'Missing target locus'
    return result


def locus_values(names, counts, loci):
    parsed = [re.match(r'^(.*?)[\-:](\d+)-(\d+)$', n) for n in names]
    assert all(parsed), 'Unrecognized peak coordinate'
    chrom = np.asarray([m[1] for m in parsed]); start = np.asarray([int(m[2]) for m in parsed]); end = np.asarray([int(m[3]) for m in parsed])
    total = np.maximum(np.asarray(counts.sum(axis=1)).ravel(), 1)
    scores = {}; sizes = {}
    for gene, regions in loci.items():
        use = np.zeros(len(names), bool)
        for c, left, right in regions: use |= (chrom == c) & (end > left) & (start < right)
        sizes[gene] = int(use.sum())
        scores[gene] = np.log1p(np.asarray(counts[:, use].sum(axis=1)).ravel() / total * 1e4)
    return scores, sizes


def r_manifest(run):
    manifest = run / 'export/MANIFEST.tsv'
    assert manifest.is_file()
    settings = json.loads((run / 'settings.json').read_text())
    assert settings['run_facts']['OPENBLAS_CORETYPE'] == 'Haswell'
    return {'manifest': str(manifest), 'OPENBLAS_CORETYPE': 'Haswell',
            'seed': settings['run_facts']['seed'], 'packages': settings['packages']}


def shared_pair(cache, kind, finding, cells, values, labels, target, control):
    if cache is None: return {}
    cat = kind in ('rna', 'atac')
    reference_cells = cache[kind + '_cells'] if cat else cache['cells']
    reference_lookup = {c: i for i, c in enumerate(reference_cells)}
    own = np.asarray([i for i, c in enumerate(cells) if c in reference_lookup])
    ref = np.asarray([reference_lookup[cells[i]] for i in own])
    names = cache['names'] if cat else cache[kind + '_names']
    feature = np.flatnonzero(names == finding); assert len(feature) == 1, finding
    reference_values = cache[kind + '_scores'][ref, feature[0]]
    reference_labels = cache[kind + '_labels'][ref] if cat else np.where(cache['positive'][ref], 'positive', 'negative')
    if not cat:
        assert np.array_equal(labels[own], reference_labels), 'Imported HIV state differs on shared cells'
    ours = effect(values[own], labels[own] == target, labels[own] == control)
    theirs = effect(reference_values, reference_labels == target, reference_labels == control)
    metric = 'signed_auc' if cat else 'mean_difference'
    agreement = None if ours[metric] is None or theirs[metric] is None else bool(np.sign(ours[metric]) == np.sign(theirs[metric]))
    return {'shared_cells': len(own), 'shared_current_value': ours[metric],
            'shared_published_chain_value': theirs[metric], 'shared_direction_agrees': agreement,
            'shared_current_target_cells': ours['n_target'], 'shared_current_control_cells': ours['n_control'],
            'shared_published_target_cells': theirs['n_target'], 'shared_published_control_cells': theirs['n_control']}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--sample', choices=['catatac', 'hiv'], required=True)
    ap.add_argument('--object', type=Path, required=True, help='Native analysis object, or own raw counts for an R comparison')
    ap.add_argument('--r-run', type=Path)
    ap.add_argument('--published', type=Path, required=True, help='Historical parity tables; comparison use only')
    ap.add_argument('--gtf', type=Path)
    ap.add_argument('--comparison-cache', type=Path)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    cells, genes, counts = modality(a.object, 'rna')
    record = {'sample': a.sample, 'object': str(a.object), 'comparison_only': True,
              'upstream_cells_or_labels_replaced': False,
              'historical_baseline': str(a.published),
              'historical_numbers_are': 'published-chain rerun/deposited-count summaries, not article numerical tables'}
    if a.r_run:
        record['r'] = r_manifest(a.r_run)
        kept = barcodes((a.r_run / 'export/01_doublets_qc/cells_kept.txt').read_text().split())
        idx = positions(cells, kept); counts = counts[idx]; cells = kept
    x = normalize(counts)
    record['cells'] = len(cells)
    rows = []
    cache = np.load(a.comparison_cache, allow_pickle=False) if a.comparison_cache else None
    if a.sample == 'catatac':
        baselines = {kind: pd.read_csv(a.published / filename, sep='\t').set_index('target') for kind, filename in
                     [('rna', 'target_gene_expression_knockdown.tsv'), ('atac', 'target_locus_accessibility_summary.tsv')]}
        targets = list(baselines['rna'].index[baselines['rna']['paper_target_cells'] > 0])
        assert len(targets) == 17
        if a.r_run:
            lab = pd.read_csv(a.r_run / 'export/08b_perturbation/perturbation_labels.tsv', sep='\t', keep_default_na=False)
            lab.index = barcodes(lab.barcode)
            labels = lab.loc[cells, 'perturbation_target'].to_numpy()
            with h5py.File(a.r_run / 'export/03_peaks/peak_matrix.h5') as f:
                peaks = strings(f['row_names'][:]); pc = barcodes(f['col_names'][:]); shape = tuple(f['shape'][:])
                pm = sparse.csc_matrix((f['data'][:], f['indices'][:], f['indptr'][:]), shape=shape).T.tocsr()
            pm = pm[positions(pc, cells)]
        else:
            with h5py.File(a.object) as f:
                oc = barcodes(f['obs/_index'][:]); labels = column(f['obs'], 'guide_target')[positions(oc, cells)]
            pc, peaks, pm = modality(a.object, 'atac'); pm = pm[positions(pc, cells)]
        loci = windows(a.gtf, targets)
        atac, n_peaks = locus_values(peaks, pm, loci)
        record['controls'] = int((labels == 'NT').sum())
        record['labelled_targets'] = {str(t): int((labels == t).sum()) for t in np.unique(labels)}
        for gene in targets:
            gene_columns = np.flatnonzero(genes == gene)
            assert len(gene_columns), gene
            score = np.asarray(x[:, gene_columns].sum(axis=1)).ravel()
            for kind, values in [('rna', score), ('atac', atac[gene])]:
                row = dict(finding=gene, modality=kind, **effect(values, labels == gene, labels == 'NT'))
                row['historical_published_chain_signed_auc'] = float(baselines[kind].loc[gene, 'paper_signed_auc'])
                row['historical_suite_counts_published_analysis_signed_auc'] = float(baselines[kind].loc[gene, 'suite_signed_auc'])
                row['same_direction_as_historical'] = None if row['signed_auc'] is None else bool(np.sign(row['signed_auc']) == np.sign(row['historical_published_chain_signed_auc']))
                row['threshold'] = 'direction only, as manuscript; no significance cutoff invented'
                row['peaks_in_locus'] = n_peaks[gene] if kind == 'atac' else None
                row.update(shared_pair(cache, kind, gene, cells, values, labels, gene, 'NT'))
                rows.append(row)
        record['metric_stage'] = 'External summary of own counts/calls; native effect tables are retained separately'
        record['comparison_scope'] = 'All independently retained cells; historical comparator numbers retain their original cell universe. A separate shared-cell recomputation is required.'
    else:
        sc, _, state = modality(a.object, 'state'); state = state[positions(sc, cells)]
        positive = np.asarray((state > 0).sum(axis=1)).ravel() > 0
        labels = np.where(positive, 'positive', 'negative')
        record['hiv_positive'] = int(positive.sum())
        pc, proteins, protein_counts = modality(a.object, 'protein'); protein_counts = protein_counts[positions(pc, cells)]
        protein_log = np.log1p(protein_counts.toarray().astype(float))
        centered = protein_log - protein_log.mean(axis=1)[:, None]
        seurat_clr = np.log1p(protein_counts.toarray() / np.exp(protein_log.mean(axis=1))[:, None])
        ref = pd.read_csv(a.published / 'protein_marker_summary.tsv', sep='\t')
        for entry in ref.to_dict('records'):
            idx = np.flatnonzero(proteins == entry['marker']); assert len(idx) == 1, entry['marker']
            for label, values in [('protein_paper_centered_log', centered[:, idx[0]]), ('protein_suite_clr', seurat_clr[:, idx[0]])]:
                row = dict(finding=entry['marker'], modality=label, **effect(values, positive, ~positive))
                row['historical_published_chain_delta'] = float(entry['paper_hiv_any_delta'])
                row['historical_suite_counts_delta'] = float(entry['star_hiv_any_delta'])
                row['same_direction_as_historical'] = bool(np.sign(row['mean_difference']) == np.sign(row['historical_published_chain_delta']))
                row.update(shared_pair(cache, 'protein', entry['marker'], cells, values, labels, 'positive', 'negative'))
                rows.append(row)
        ref = pd.read_csv(a.published / 'rna_program_summary.tsv', sep='\t')
        for entry in ref.to_dict('records'):
            wanted = entry['paper_genes_used'].split(','); idx = [i for i, g in enumerate(genes) if g in wanted]
            assert idx, entry['program']
            score = np.asarray(x[:, idx].mean(axis=1)).ravel()
            row = dict(finding=entry['program'], modality='rna_paper_mean_log', **effect(score, positive, ~positive))
            row['historical_published_chain_delta'] = float(entry['paper_hiv_any_delta'])
            row['historical_suite_counts_delta'] = float(entry['star_hiv_any_delta'])
            row['same_direction_as_historical'] = bool(np.sign(row['mean_difference']) == np.sign(row['historical_published_chain_delta']))
            row.update(shared_pair(cache, 'program', entry['program'], cells, score, labels, 'positive', 'negative'))
            row['genes_used'] = ','.join(genes[idx]); rows.append(row)
        record['metric_stage'] = 'External same-estimand summary, distinct from native control-subtracted module scores and dsb values'
        record['comparison_scope'] = 'All independently retained cells; original comparator uses exonic RNA and its original shared-cell set; current input includes introns'
    if cache is not None:
        record['comparison_cache'] = str(a.comparison_cache)
        record['comparison_scope'] += '; shared_* fields recompute both sides on their current shared cells, each retaining its own calls, counts and feature set'
    pd.DataFrame(rows).to_csv(a.out / 'findings.tsv', sep='\t', index=False)
    (a.out / 'record.json').write_text(json.dumps(record, indent=2) + '\n')
    print(json.dumps({'sample': a.sample, 'cells': len(cells), 'rows': len(rows), 'out': str(a.out)}))


if __name__ == '__main__':
    main()
