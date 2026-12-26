#!/usr/bin/env python3
"""Compare production MEX counts by identity using sparse numeric storage.

Unlike the small-fixture comparator, this does not allocate a Python tuple
and dictionary entry for every nonzero. No dense feature-by-barcode array is
constructed. Axis identifiers are exact; suffixes are not silently stripped.
"""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.io import mmread
from threadpoolctl import threadpool_limits


def resolve(root, names):
    for name in names:
        for suffix in ('', '.gz'):
            path = root / (name + suffix)
            if path.is_file():
                return path
    raise FileNotFoundError(f'Missing {names} under {root}')


def axis(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt') as stream:
        values = [line.rstrip('\n').split('\t')[0] for line in stream if line.strip()]
    if len(values) != len(set(values)):
        raise ValueError(f'Duplicate axis IDs: {path}')
    return values


def load(root, barcodes=None):
    axes = [axis(resolve(root, ['features.tsv', 'genes.tsv', 'features.txt'])),
            axis(resolve(root, ['barcodes.tsv', 'barcodes.txt']))]
    with threadpool_limits(limits=2):
        matrix = mmread(resolve(root, ['matrix.mtx'])).tocoo()
    if matrix.shape != tuple(map(len, axes)):
        raise ValueError(f'Matrix shape/axis mismatch: {root}')
    if not np.isfinite(matrix.data).all() or (matrix.data < 0).any():
        raise ValueError(f'Invalid counts: {root}')
    if barcodes is not None:
        keep = np.array([value in barcodes for value in axes[1]], dtype=bool)
        remap = np.cumsum(keep)-1
        entries = keep[matrix.col]
        matrix = sparse.coo_matrix((matrix.data[entries],
                                    (matrix.row[entries], remap[matrix.col[entries]])),
                                   shape=(len(axes[0]), int(keep.sum())))
        axes[1] = [value for value, present in zip(axes[1], keep) if present]
    return axes, matrix


def align(matrix, axes, indices, shape):
    rows = np.fromiter((indices[0][value] for value in axes[0]), dtype=np.int64)
    cols = np.fromiter((indices[1][value] for value in axes[1]), dtype=np.int64)
    result = sparse.coo_matrix((matrix.data, (rows[matrix.row], cols[matrix.col])), shape=shape).tocsc()
    result.sum_duplicates()
    result.eliminate_zeros()
    return result


def compare(before, after, barcodes=None):
    old_axes, old = load(before, barcodes)
    new_axes, new = load(after, barcodes)
    unions = [sorted(set(a) | set(b)) for a, b in zip(old_axes, new_axes)]
    indices = [{value: i for i, value in enumerate(values)} for values in unions]
    shape = tuple(map(len, unions))
    old = align(old, old_axes, indices, shape)
    new = align(new, new_axes, indices, shape)
    old_sum, new_sum = float(old.sum()), float(new.sum())
    delta = old-new
    delta.eliminate_zeros()
    l1 = float(np.abs(delta.data).sum())
    old_cells, new_cells = set(old_axes[1]), set(new_axes[1])
    common_cells = old_cells & new_cells
    axes_equal = all(set(a) == set(b) for a, b in zip(old_axes, new_axes))
    mass = old_sum+new_sum
    products = old.multiply(new.astype(np.float64))
    observed = old.nnz + new.nnz - products.nnz
    cross = float(products.sum())
    old_sq = float(np.dot(old.data.astype(np.float64), old.data))
    new_sq = float(np.dot(new.data.astype(np.float64), new.data))
    variance_old = old_sq - old_sum*old_sum/observed if observed else 0
    variance_new = new_sq - new_sum*new_sum/observed if observed else 0
    pearson = ((cross-old_sum*new_sum/observed)/np.sqrt(variance_old*variance_new)
               if variance_old > 0 and variance_new > 0 else None)
    # Count concordance here includes gained/lost coordinates. Peak interval
    # identity is exact; this is not an interval-overlap comparison.
    return dict(before=str(before), after=str(after),
                before_shape=list(map(len, old_axes)), after_shape=list(map(len, new_axes)),
                before_nnz=old.nnz, after_nnz=new.nnz, before_sum=old_sum, after_sum=new_sum,
                shared_barcodes=len(common_cells), lost_barcodes=len(old_cells-new_cells),
                gained_barcodes=len(new_cells-old_cells),
                barcode_jaccard=len(common_cells)/len(old_cells | new_cells) if old_cells | new_cells else 1.0,
                changed_coordinates=delta.nnz, l1=l1,
                count_pearson_nonzero_union=float(pearson) if pearson is not None else None,
                count_weighted_jaccard=(mass-l1)/(mass+l1) if mass+l1 else 1.0,
                counts_equal=delta.nnz == 0, axes_equal=axes_equal)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('before', type=Path)
    parser.add_argument('after', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--barcodes', type=Path,
                        help='Compare only these exact barcode IDs (first column); no new cell calling')
    args = parser.parse_args()
    selected = set(axis(args.barcodes)) if args.barcodes else None
    result = compare(args.before, args.after, selected)
    if args.barcodes:
        result['barcode_filter'] = str(args.barcodes)
        result['requested_barcodes'] = len(selected)
    with args.output.open('x') as stream:
        json.dump(result, stream, indent=2)
        stream.write('\n')


if __name__ == '__main__':
    main()
