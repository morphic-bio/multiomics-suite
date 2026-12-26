#!/usr/bin/env python3
"""Separate retained-cell and peak/count surfaces in comparison calculations.

No analysis is rerun, and no cell set, label, or matrix is fed into a pipeline.
Using the common saved count surface is a labelled diagnostic, not a new result.
"""
import argparse
import gc
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from biology_metrics import barcodes, column, effect, locus_values, modality, positions, windows


def scores(path, loci, need_labels=True):
    cells, peaks, matrix = modality(path, 'atac')
    values, counts = locus_values(peaks, matrix, loci)
    del matrix
    gc.collect()
    labels = None
    if need_labels:
        with h5py.File(path) as f:
            obs_cells = barcodes(f['obs/_index'][:])
            labels = column(f['obs'], 'guide_target')[positions(obs_cells, cells)]
    return cells, labels, values, counts


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root', type=Path, required=True)
    ap.add_argument('--gtf', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    targets = ['CNOT2', 'PQBP1', 'ZNF669']
    loci = windows(a.gtf, targets)
    base_cells, _, base_values, base_peaks = scores(a.root/'inputs/catatac/input.h5mu', loci, False)
    rows = []; checks = []
    for seed in range(1, 6):
        version = 'runs-v3' if seed == 1 else 'runs-v4'
        objects = {mode: a.root/version/'catatac'/mode/f'seed{seed}/run/analysis.h5mu'
                   for mode in ['native', 'r']}
        data = {mode: scores(path, loci) for mode, path in objects.items()}
        common = sorted(set(data['native'][0]) & set(data['r'][0]))
        shared_labels = {mode: data[mode][1][positions(data[mode][0], common)] for mode in data}
        checks.append(dict(seed=seed, shared_cells=len(common),
                           same_labels=int(np.sum(shared_labels['native'] == shared_labels['r']))))
        for mode, (cells, labels, values, peak_counts) in data.items():
            for cohort, kept in [('own_cells', cells), ('shared_cells', common)]:
                own = positions(cells, kept); base = positions(base_cells, kept)
                group = labels[own]
                for target in targets:
                    for surface, value, n in [
                            ('analysis_peaks_and_counts', values[target][own], peak_counts[target]),
                            ('common_saved_count_surface', base_values[target][base], base_peaks[target])]:
                        rows.append(dict(seed=seed, mode=mode, cohort=cohort, surface=surface,
                                         target=target, peaks_in_locus=n, comparison_cells=len(kept),
                                         **effect(value, group == target, group == 'NT')))
    pd.DataFrame(rows).to_csv(a.out/'effects.tsv', sep='\t', index=False)
    (a.out/'record.json').write_text(json.dumps(dict(
        comparison_only=True, upstream_changed=False, checks=checks,
        interpretation='Fixed-cell comparisons isolate the peak/count surface from cell selection. They do not independently distinguish peak calling, overlap rules and normalization, or validate those implementations.'), indent=2)+'\n')


if __name__ == '__main__':
    main()
