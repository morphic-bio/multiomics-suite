#!/usr/bin/env python3
"""Package a known simple/rescue cell fixture without a processing engine run."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import h5py

exe, root = sys.argv[1], Path(sys.argv[2])
root.mkdir(parents=True, exist_ok=False)
processing = root / 'processing'


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def mex(path, features, barcodes, matrix):
    write(path / 'features.tsv', features)
    write(path / 'barcodes.tsv', barcodes)
    write(path / 'matrix.mtx', '%%MatrixMarket matrix coordinate integer general\n' + matrix)


mex(processing / 'outs/raw_feature_bc_matrix', 'g1\tG1\tGene Expression\n',
    'a-1\nb-1\nc-1\n', '1 3 3\n1 1 4\n1 2 5\n1 3 6\n')
mex(root / 'atac', 'chr1:10-20\tchr1:10-20\tPeaks\n', 'a-1\nb-1\n',
    '1 2 2\n1 1 2\n1 2 3\n')
write(root / 'metrics.tsv', 'barcode\tatac_fragments\na-1\t2\nb-1\t3\n')
table = processing / 'Solo.out/GeneFull/filtered/emptydrops_results.tsv'
write(table, 'barcode\tis_simple_cell\nc-1\ttrue\nb-1\tfalse\na-1\ttrue\n')


def package(name, profile, error=None):
    out = root / name
    command = [exe, 'package', '--profile', profile, '--processing', str(processing),
               '--out-dir', str(out), '--id', 'fixture', '--atac-peak-mex', str(root / 'atac'),
               '--atac-metrics', str(root / 'metrics.tsv')]
    result = subprocess.run(command, capture_output=True, text=True)
    if error:
        assert result.returncode and error in result.stderr, result.stderr
        return
    assert result.returncode == 0, result.stderr
    assert (out / 'cells.tsv').read_text() == 'c\na\n'
    policy = json.loads((out / 'packaging_record.json').read_text())['final_cell_policy']
    assert policy['selection'] == 'is_simple_cell' and policy['cells'] == 2
    assert policy['barcodes_sha256'] == hashlib.sha256((out / 'simple_cells.tsv').read_bytes()).hexdigest()
    with h5py.File(out / 'fixture.h5mu') as h:
        assert list(h['obs/_index'].asstr()[:]) == ['c', 'a']
        assert list(h['mod/rna/X/data'][:]) == [6, 4]
        assert list(h['mod/atac/X/indptr'][:]) == [0, 0, 1]
        assert list(h['mod/atac/X/data'][:]) == [2]


for profile in ('catatac', 'protein'):
    package(profile, profile)
write(table, 'barcode\tis_simple_cell\na-1\ttrue\na-1\ttrue\n')
package('duplicate', 'catatac', 'Invalid final cell set')
write(table, 'barcode\tis_simple_cell\nb-1\tfalse\n')
package('empty', 'protein', 'Invalid final cell set')
table.unlink()
package('missing', 'catatac', 'EmptyDrops simple-cell table')
print('Final-cell selection, ordering, modality alignment and input errors passed')
