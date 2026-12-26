#!/usr/bin/env python3
"""Build cis hypotheses from coordinates, before reading any published effects.

RNA candidates use the archived strand-aware gene-boundary TSS map. ATAC uses
each run's own peaks and distance to the nearest covered base. The inclusive
one-megabase window is the study's scope; it does not reproduce its Normalisr
RNA model or Seurat accessibility model. Native association pair QC is unchanged.
"""
import argparse
import csv
import json
from pathlib import Path


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def peak_distance(start, end, position):
    """BED interval and one-based anchor; distance to nearest covered base."""
    if end <= start:
        raise ValueError('Empty or reversed peak')
    point = position - 1
    return max(start - point, point - (end - 1), 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--targets', type=Path, required=True)
    ap.add_argument('--loci', type=Path, required=True)
    ap.add_argument('--rna-candidates', type=Path)
    ap.add_argument('--rna-features', type=Path)
    ap.add_argument('--peaks', type=Path)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    assert bool(a.rna_candidates) != bool(a.peaks)
    assert not a.out.exists()
    eligible = {r['target'] for r in table(a.targets) if r['kind'] == 'discovery'}
    loci = {r['target_id_hg19']: r for r in table(a.loci)
            if r['target_id_hg19'] in eligible}
    pairs = set()
    if a.rna_candidates:
        assert a.rna_features
        features = set(a.rna_features.read_text().splitlines())
        for row in table(a.rna_candidates):
            target = row['target_id_hg19']; gene = row['gene_id']
            if target in loci and gene in features:
                pairs.add((gene, target, 'discovery'))
        modality = 'rna'
    else:
        by_chrom = {}
        for target, row in loci.items():
            by_chrom.setdefault(row['chrom_hg38'], []).append((target, int(row['position_hg38_1based'])))
        with a.peaks.open() as f:
            for line in f:
                if not line.strip() or line.startswith('#'): continue
                row = line.rstrip().split('\t')
                chrom, start, end = row[0], int(row[1]), int(row[2])
                name = row[3] if len(row) > 3 and row[3] not in ('', '.') else '{}:{}-{}'.format(chrom, start, end)
                for target, position in by_chrom.get(chrom, []):
                    if peak_distance(start, end, position) <= 1000000:
                        pairs.add((name, target, 'discovery'))
        modality = 'atac'
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open('w') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(['feature', 'target', 'kind']); writer.writerows(sorted(pairs))
    record = {'modality': modality, 'pairs': len(pairs), 'verified_loci_in_design': len(loci),
              'targets_with_candidates': len({x[1] for x in pairs}), 'window_bp': 1000000,
              'published_effects_or_significance_read': False,
              'testing_family': 'cis discovery candidates; association retains its own pair QC and BH over tested pairs',
              'negative_controls': 'No invented cis window for non-targeting guides; not an empirical-null reproduction'}
    a.out.with_suffix('.json').write_text(json.dumps(record, indent=2) + '\n')
    print(json.dumps(record))


if __name__ == '__main__':
    main()
