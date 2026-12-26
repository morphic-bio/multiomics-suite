#!/usr/bin/env python3
"""Compare one analysis run of the standalone `multiomics-analyze` with the same run of
`multiomics analyze` (Multiomics Suite 0.10.0 analysis-parity gate).

Files are paired by relative path. Each pair gets one verdict:
- identical: the bytes are equal;
- equal_after_path_normalization (text, gzip text): equal after replacing each run's
  output directory with <OUT> and the standalone's data directory with the embedded
  prefix, the only strings that name where a run or its data lived;
- equal_content (JSON): the documents are equal after the same path normalization,
  with run-record timing and host fields removed (including every step's `seconds`)
  and the build identity compared separately (below);
- equal_content (HDF5): every group, dataset (dtype, shape, values) and attribute is
  equal after the same normalization, except step `seconds`, with the `build` subtree
  compared separately.
  HDF5 files are never byte-identical run to run: HDF5 records each object's
  modification time. The report counts differing bytes and how many lie in 32-bit
  words that read as a time in both files;
- skipped: logs and stage_timings.tsv hold timings only;
- equal_content (the report's inventory.tsv): the rows are equal once the size and SHA-256 of
  the files that are never byte-identical run to run are taken out: HDF5 objects (above) and
  the stages' run_record.json (clocks and host fields). Such a row is compared by the file's
  name; the file itself is compared, by content, where it lies. Every other row is compared
  whole. The report's pages, figures and metrics hold no size, checksum or duration and are
  compared as any other text or JSON file.
Anything else is a difference and fails the comparison. Build identity (`build`
subtrees in JSON and HDF5) may differ only in ALLOWED_BUILD_KEYS; the report lists
every key that differed and example values.

usage: compare_analysis_outputs.py --standalone DIR --in-binary DIR --standalone-data-dir DIR
                                   --report OUT.json
"""
import argparse
import gzip
import json
import re
import struct
import sys
from pathlib import Path

import h5py
import numpy as np

# Build-identity keys that may differ between a standalone build (manifest paths,
# system HDF5/HTSlib, data on disk) and the composed executable (sources lock,
# static HTSlib 1.23, data compiled in, host identity).
ALLOWED_BUILD_KEYS = {'source_resolution', 'dependencies/rapidmacs_linkage', 'dependencies/htslib',
                      'data/location', 'data/files', 'data/sha256',
                      'host/executable', 'host/version', 'host/input_digest'}
VOLATILE = {'stage_timings', 'host_at_start', 'host_at_end', 'host', 'total_stage_seconds', 'total_wall_seconds',
            'peak_rss_mib', 'load_average', 'mtime_ns', 'started_utc'}
SKIPPED_SUFFIXES = ('.log',)
SKIPPED_NAMES = {'stage_timings.tsv'}
EMBEDDED = 'embedded:analysis/data'
H5_SUFFIXES = ('.h5ad', '.h5mu', '.h5')
# 2026-01-01 .. 2027-01-01, the window in which these runs record object times.
TIME_WINDOW = (1767225600, 1798761600)


class Normalizer:
    def __init__(self, root, data_dir=None):
        self.root, self.data_dir = str(root), str(data_dir) if data_dir else None

    def text(self, s):
        s = s.replace(self.root, '<OUT>')
        if self.data_dir:
            s = s.replace(self.data_dir, EMBEDDED)
        return s


def volatile(key):
    # Build subtrees are taken out before this check, so their "host" stays identity.
    # `seconds` is the elapsed time a step records next to its results (author approval,
    # 29 Sep 2026: step durations are run records, not results).
    return key in VOLATILE or key == 'seconds' or key.endswith('_seconds')


# The threads each peak-calling group got (`peaks/groups/<group>/threads`): the scheduler gives a
# group a share of the threads free when it starts, so the count varies run to run. Author
# approval, 30 Sep 2026: these are run records, like the step durations. Only this path is
# excluded; every other `threads` field is compared.
VOLATILE_PATH = re.compile(r'(^|/)peaks/groups/[^/]+/threads$')


def volatile_path(path):
    return bool(VOLATILE_PATH.search(path))


def normalize(obj, norm, builds, where=''):
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            if k == 'build' and isinstance(v, dict):
                builds.append((where + '/build', v))
                continue
            if volatile(k) or volatile_path(where + '/' + k):
                continue
            out[k] = normalize(v, norm, builds, where + '/' + k)
        return out
    if isinstance(obj, list):
        return [normalize(v, norm, builds, where) for v in obj]
    if isinstance(obj, str):
        return norm.text(obj)
    return obj


def flatten(d, prefix=''):
    out = {}
    for k, v in d.items():
        if isinstance(v, dict):
            out.update(flatten(v, prefix + k + '/'))
        else:
            out[prefix + k] = v
    return out


def h5_content(path, norm, builds):
    items = {}

    def value(x):
        if isinstance(x, bytes):
            return norm.text(x.decode('utf-8', 'surrogateescape'))
        if isinstance(x, str):
            return norm.text(x)
        if isinstance(x, np.ndarray) and x.dtype.kind in 'OSU':
            return [value(v) for v in x.ravel().tolist()]
        return x

    with h5py.File(path, 'r') as f:
        def visit(name, obj):
            parts = name.split('/')
            if 'build' in parts:
                i = parts.index('build')
                if isinstance(obj, h5py.Dataset):
                    builds.setdefault('/'.join(parts[:i]), {})['/'.join(parts[i + 1:])] = value(obj[()])
                return
            if any(volatile(p) for p in parts) or volatile_path(name):
                return
            attrs = {k: value(v) for k, v in obj.attrs.items()}
            if isinstance(obj, h5py.Dataset):
                items[name] = ('dataset', str(obj.dtype), obj.shape, value(obj[()]), attrs)
            else:
                items[name] = ('group', attrs)
        f.visititems(visit)
        items['/'] = ('group', {k: value(v) for k, v in f.attrs.items()})
    return items


def report_inventory(path):
    """True for the inventory the report stage writes (report/inventory.tsv)."""
    return path.name == 'inventory.tsv' and path.parent.name == 'report'


def inventory_rows(text):
    """The inventory's rows; a row of an HDF5 object or of a stage record keeps the file's name only."""
    rows = []
    for line in text.splitlines():
        cells = line.split('\t')
        by_name = cells[0].endswith(H5_SUFFIXES) or cells[0].rsplit('/', 1)[-1] == 'run_record.json'
        rows.append(cells[:1] if by_name else cells)
    return rows


def equal_values(x, y):
    if isinstance(x, np.ndarray) or isinstance(y, np.ndarray):
        x, y = np.asarray(x), np.asarray(y)
        if x.shape != y.shape or x.dtype != y.dtype:
            return False
        if x.dtype.kind in 'fc':
            return bool(np.array_equal(x, y, equal_nan=True))
        return bool(np.array_equal(x, y))
    if isinstance(x, float) and isinstance(y, float) and np.isnan(x) and np.isnan(y):
        return True
    if isinstance(x, dict) and isinstance(y, dict):
        return x.keys() == y.keys() and all(equal_values(x[k], y[k]) for k in x)
    if isinstance(x, (list, tuple)) and isinstance(y, (list, tuple)):
        return len(x) == len(y) and all(equal_values(a, b) for a, b in zip(x, y))
    return x == y


def leaf_differences(a, b, path=''):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in list(a) + [k for k in b if k not in a]:
            yield from leaf_differences(a.get(k), b.get(k), path + '/' + k)
    elif isinstance(a, list) and isinstance(b, list) and len(a) == len(b) and \
            any(isinstance(x, (dict, list)) for x in a + b):
        for i, (x, y) in enumerate(zip(a, b)):
            yield from leaf_differences(x, y, f'{path}[{i}]')
    elif not equal_values(a, b):
        yield path, a, b


def timestamp_bytes(pa, pb):
    """Differing bytes of two equal-length files, and how many lie in a 32-bit
    little-endian word that reads as a 2026 time in both files."""
    a, b = pa.read_bytes(), pb.read_bytes()
    if len(a) != len(b):
        return {'same_size': False, 'size_a': len(a), 'size_b': len(b)}
    va, vb = np.frombuffer(a, np.uint8), np.frombuffer(b, np.uint8)
    positions = np.flatnonzero(va != vb)
    explained = 0
    for p in positions.tolist():
        for o in range(max(0, p - 3), min(p, len(a) - 4) + 1):
            ta, tb = struct.unpack_from('<I', a, o)[0], struct.unpack_from('<I', b, o)[0]
            if TIME_WINDOW[0] <= ta < TIME_WINDOW[1] and TIME_WINDOW[0] <= tb < TIME_WINDOW[1]:
                explained += 1
                break
    return {'same_size': True, 'differing_bytes': int(positions.size), 'in_time_words': explained,
            'all_in_time_words': explained == positions.size}


def files(root):
    return {str(p.relative_to(root)): p for p in sorted(root.rglob('*')) if p.is_file()}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--standalone', type=Path, required=True)
    parser.add_argument('--in-binary', type=Path, required=True)
    parser.add_argument('--standalone-data-dir', type=Path, required=True)
    parser.add_argument('--report', type=Path, required=True)
    args = parser.parse_args()
    A, B = args.standalone.resolve(), args.in_binary.resolve()
    na, nb = Normalizer(A, args.standalone_data_dir), Normalizer(B)
    fa, fb = files(A), files(B)
    report = {'standalone': str(A), 'in_binary': str(B), 'standalone_data_dir': str(args.standalone_data_dir),
              'only_standalone': sorted(set(fa) - set(fb)), 'only_in_binary': sorted(set(fb) - set(fa)),
              'files': {}, 'build_identity': {}}
    build_pairs = []
    for rel in sorted(set(fa) & set(fb)):
        pa, pb = fa[rel], fb[rel]
        entry = {}
        if pa.name in SKIPPED_NAMES or pa.name.endswith(SKIPPED_SUFFIXES):
            entry['verdict'] = 'skipped'
        elif pa.read_bytes() == pb.read_bytes():
            entry['verdict'] = 'identical'
        elif report_inventory(pa):
            ra, rb = inventory_rows(na.text(pa.read_text())), inventory_rows(nb.text(pb.read_text()))
            entry['verdict'] = 'equal_content' if ra == rb else 'different'
            entry['rows_by_name'] = sum(len(r) == 1 for r in ra)
            if ra != rb:
                entry['differences'] = [r[0] for r in ra if r not in rb][:10] + [r[0] for r in rb if r not in ra][:10]
        elif pa.suffix in H5_SUFFIXES:
            ba, bb = {}, {}
            ca, cb = h5_content(pa, na, ba), h5_content(pb, nb, bb)
            diffs = [k for k in sorted(set(ca) | set(cb)) if k not in ca or k not in cb or not equal_values(ca[k], cb[k])]
            entry['verdict'] = 'equal_content' if not diffs else 'different'
            entry['objects_compared'] = len(ca)
            entry['bytes'] = timestamp_bytes(pa, pb)
            if diffs:
                entry['differences'] = diffs[:20]
            for where in sorted(set(ba) | set(bb)):
                build_pairs.append((rel + ':' + where, ba.get(where, {}), bb.get(where, {})))
        elif pa.suffix == '.json':
            da, db = [], []
            ja = normalize(json.loads(pa.read_text()), na, da)
            jb = normalize(json.loads(pb.read_text()), nb, db)
            diffs = [p for p, _, _ in leaf_differences(ja, jb)]
            entry['verdict'] = 'equal_content' if not diffs else 'different'
            if diffs:
                entry['differences'] = diffs[:20]
            if [w for w, _ in da] != [w for w, _ in db]:
                entry['verdict'] = 'different'
                entry['build_locations'] = [[w for w, _ in da], [w for w, _ in db]]
            for (wa, va), (_, vb) in zip(da, db):
                build_pairs.append((rel + ':' + wa, flatten(va), flatten(vb)))
        else:
            ta, tb = pa.read_bytes(), pb.read_bytes()
            if pa.suffix == '.gz':
                ta, tb = gzip.decompress(ta), gzip.decompress(tb)
            same = na.text(ta.decode('utf-8', 'surrogateescape')) == nb.text(tb.decode('utf-8', 'surrogateescape'))
            entry['verdict'] = 'equal_after_path_normalization' if same else 'different'
        report['files'][rel] = entry
    differing = {}
    for where, ba, bb in build_pairs:
        for key in set(ba) | set(bb):
            if not equal_values(ba.get(key), bb.get(key)):
                differing.setdefault(key, [str(ba.get(key)), str(bb.get(key))])
    report['build_identity'] = {'records_compared': len(build_pairs), 'differing_keys': sorted(differing),
                                'allowed_keys': sorted(ALLOWED_BUILD_KEYS), 'examples': differing,
                                'only_allowed_keys_differ': set(differing) <= ALLOWED_BUILD_KEYS}
    counts = {}
    for entry in report['files'].values():
        counts[entry['verdict']] = counts.get(entry['verdict'], 0) + 1
    report['counts'] = counts
    report['passed'] = (not report['only_standalone'] and not report['only_in_binary']
                        and counts.get('different', 0) == 0 and report['build_identity']['only_allowed_keys_differ']
                        and report['build_identity']['records_compared'] > 0)
    args.report.write_text(json.dumps(report, indent=2, default=str) + '\n')
    print(json.dumps({'passed': report['passed'], 'counts': counts,
                      'differing_build_keys': report['build_identity']['differing_keys']}, indent=None))
    return 0 if report['passed'] else 1


if __name__ == '__main__':
    sys.exit(main())
