#!/usr/bin/env python3
"""Compare the CTest outputs of two analysis-layer builds: a standalone multiomics-analyze and
`multiomics analyze` (0.10.0). A copy of validation/analysis_layer/build_adaptation/
compare_build_outputs.py with two additions, both listed in the report: build identity may also
differ in the keys the composed executable adds (data/*: data compiled in; host/*: the executable
and its input digest), and the standalone's data directory is normalized to the embedded prefix
(embedded:analysis/data), the path under which the executable reads the same bytes.

Every output file of every suite is paired by relative path. Data must be identical:
- HDF5 (.h5ad/.h5mu): every dataset value and attribute;
- JSON: the full document;
- text and gzip text: the bytes.
Provenance that legitimately differs is normalized first and reported, never silently accepted:
- the build directory prefix and mkdtemp names in strings;
- run-record timing and host fields (stage_timings, host*, *_seconds, peak_rss_mib, timestamps);
- the build identity (`build`), compared separately: only the keys listed in EXPECTED_BUILD may differ;
- hashes and sizes of files that themselves embed paths or provenance (IDENTITY keys: an input's
  md5/bytes/sha256, a chain's binary/run-record hashes). Every such difference is listed in the
  report under provenance_identity_differences; any other difference fails the comparison.
Logs and stage_timings.tsv hold timings only and are skipped (listed in the report).

usage: compare_ctest_outputs.py BUILD_A BUILD_B OUTPUT.json STANDALONE_DATA_DIR [EXE_A EXE_B]
"""
import gzip
import json
import re
import sys
from pathlib import Path

import h5py
import numpy as np

A, B, OUT = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), Path(sys.argv[3])
DATA_A = sys.argv[4]
EXE_A, EXE_B = (sys.argv[5:7] if len(sys.argv) == 7 else (None, None))
# Every output-producing suite in run_analysis_suites.sh. resolved_sources checks
# CMake resolution and emits a log only; it is checked by the runner's exit code.
SUITES = ['roundtrip', 'compatibility_spec', 'case_manifest', 'short_motifs', 'motif_collection',
          'regulatory_perturbation', 'regulatory_compat', 'mixscape_compat', 'effect_compat',
          'qc_pipeline', 'peak_fragment_weight', 'peak_compat_signac', 'supplied_doublets',
          'pool_captures', 'iterative_doublets', 'doubletfinder', 'rna_compat',
          'scanpy_run_compat', 'snapatac2_run', 'snapatac2_later_steps', 'atac_compat',
          'qc_compat', 'protein_compat', 'atac_markers', 'marker_compat',
          'differential_pipeline', 'association_stage', 'association_promoters',
          'scrublet_compat', 'graph_cluster_compat', 'scanpy_leiden_run',
          'scanpy_compat', 'snapatac2_compat', 'snapatac2_steps']
VOLATILE = {'stage_timings', 'host_at_start', 'host_at_end', 'host', 'total_stage_seconds', 'total_wall_seconds',
            'peak_rss_mib', 'load_average', 'mtime_ns', 'started_utc', 'CPU_affinity'}
IDENTITY = {'md5', 'bytes', 'sha256', 'paths_sha256', 'binary_sha256', 'run_record_sha256'}
EXPECTED_BUILD = {'source_resolution', 'dependencies/rapidmacs_linkage', 'dependencies/htslib',
                  'data/location', 'data/files', 'data/sha256',
                  'host/executable', 'host/version', 'host/input_digest'}
SKIPPED_SUFFIXES = ('.log',)
SKIPPED_NAMES = {'stage_timings.tsv'}
RUN = re.compile(r'(run_|tmp)[a-z0-9_]{8}')


def volatile(key):
    # Same elapsed-step rule as compare_analysis_outputs.py; no score tolerance.
    return key in VOLATILE or key == 'seconds' or key.endswith('_seconds')


def checkpoint_identities(root):
    """Only normalize a plan ID that successful run records independently name.

    The ID hashes build identity, physical input bytes and absolute CLI paths.
    Every scientific input/option/result is still compared independently below.
    Unverified plans keep their literal ID and fail if it differs.
    """
    aliases, evidence = {}, []
    for plan in root.rglob('plan.txt'):
        lines = plan.read_text().splitlines()
        if not lines or lines[0] != 'rapidglm-tiles-1':
            continue
        ids = [line.split()[1] for line in lines if re.fullmatch(r'fingerprint [0-9a-f]{64}', line)]
        if len(ids) != 1:
            raise SystemExit(f'invalid checkpoint identity: {plan}')
        records = []
        for record in plan.parent.parent.rglob('run_record.json'):
            checkpoint = json.loads(record.read_text()).get('results', {}).get('checkpoint', {})
            if checkpoint and Path(checkpoint['directory']).resolve() == plan.parent.resolve():
                if checkpoint['fingerprint'] != ids[0]:
                    raise SystemExit(f'checkpoint plan/record mismatch: {record}')
                records.append(str(record.relative_to(root)))
        if records:
            relative = str(plan.relative_to(root))
            if ids[0] in aliases and aliases[ids[0]] != '<CHECKPOINT:' + relative + '>':
                raise SystemExit(f'ambiguous checkpoint identity: {plan}')
            aliases[ids[0]] = '<CHECKPOINT:' + relative + '>'
            evidence.append(dict(plan=relative, fingerprint=ids[0], records=sorted(records)))
    return aliases, evidence


CHECKPOINT_A, CHECKPOINT_EVIDENCE_A = checkpoint_identities(A)
CHECKPOINT_B, CHECKPOINT_EVIDENCE_B = checkpoint_identities(B)


def normalize_text(s, root):
    executable = EXE_A if root == A else EXE_B
    if executable:
        s = s.replace(executable, '<EXECUTABLE>')
    aliases = CHECKPOINT_A if root == A else CHECKPOINT_B
    for fingerprint, identity in aliases.items():
        s = s.replace(fingerprint, identity)
    # Tile headers record elapsed time alongside strict task/thread counts.
    s = re.sub(r'(?m)^(# rapidglm-tile-1 tasks=\d+ seconds=)[+\d.eE-]+', r'\1<ELAPSED>', s)
    return RUN.sub(r'\1*', s.replace(DATA_A, 'embedded:analysis/data').replace(str(root), '<BUILD>'))


def normalize(obj, root, build_diffs, where=''):
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            if volatile(k):
                continue
            if k == 'build' and isinstance(v, dict):
                build_diffs.append((where, v))
                continue
            out[k] = normalize(v, root, build_diffs, where + '/' + k)
        return out
    if isinstance(obj, list):
        return [normalize(v, root, build_diffs, where) for v in obj]
    if isinstance(obj, str):
        return normalize_text(obj, root)
    return obj


def flatten(d, prefix=''):
    out = {}
    for k, v in d.items():
        if isinstance(v, dict):
            out.update(flatten(v, prefix + k + '/'))
        else:
            out[prefix + k] = v
    return out


def h5_content(path, root, build_parts):
    items = {}

    def value(x):
        if isinstance(x, bytes):
            return normalize_text(x.decode('utf-8', 'surrogateescape'), root)
        if isinstance(x, str):
            return normalize_text(x, root)
        if isinstance(x, np.ndarray) and x.dtype.kind in 'OSU':
            return [value(v) for v in x.ravel().tolist()]
        return x

    with h5py.File(path, 'r') as f:
        def visit(name, obj):
            parts = name.split('/')
            if any(volatile(p) for p in parts):
                return
            if 'build' in parts:
                if isinstance(obj, h5py.Dataset):
                    i = parts.index('build')
                    build_parts.setdefault('/'.join(parts[:i]), {})['/'.join(parts[i + 1:])] = value(obj[()])
                return
            attrs = {k: value(v) for k, v in obj.attrs.items()}
            if isinstance(obj, h5py.Dataset):
                items[name] = ('dataset', str(obj.dtype), obj.shape, value(obj[()]), attrs)
            else:
                items[name] = ('group', attrs)
        f.visititems(visit)
        items['/'] = ('group', {k: value(v) for k, v in f.attrs.items()})
    return items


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


def classify(rel, diffs, suite_report, identity):
    real = []
    for path, x, y in diffs:
        key = path.rstrip('/').split('/')[-1].split('[')[0]
        if key in IDENTITY:
            identity.append(dict(file=rel, key=path, a=str(x), b=str(y)))
        else:
            real.append(path)
    return real


def files(root, suite):
    base = root / suite
    found = {}
    for p in sorted(base.rglob('*')):
        if p.is_file():
            rel = RUN.sub(r'\1*', str(p.relative_to(root)))
            if rel in found:
                raise SystemExit(f'ambiguous mkdtemp pairing in {root}: {rel}')
            found[rel] = p
    return found


report = dict(build_a=str(A), build_b=str(B), suites={}, build_identity={}, all_identical=True)
report['normalization'] = dict(executables=[EXE_A, EXE_B], elapsed_step_key='seconds',
                             affinity_key='CPU_affinity',
                             checkpoint_identities_a=CHECKPOINT_EVIDENCE_A,
                             checkpoint_identities_b=CHECKPOINT_EVIDENCE_B,
                             tile_header='elapsed seconds only; tasks and threads remain strict',
                             numerical_tolerance=0)
identity = []
build_seen = {}
for suite in SUITES:
    fa, fb = files(A, suite), files(B, suite)
    s = dict(files_a=len(fa), files_b=len(fb), missing_outputs=not fa or not fb,
             only_a=sorted(set(fa) - set(fb)), only_b=sorted(set(fb) - set(fa)),
             identical_bytes=0, identical_after_normalization=0, skipped_timing_files=[], differing=[])
    for rel in sorted(set(fa) & set(fb)):
        pa, pb = fa[rel], fb[rel]
        if pa.name in SKIPPED_NAMES or pa.name.endswith(SKIPPED_SUFFIXES):
            s['skipped_timing_files'].append(rel)
            continue
        if pa.read_bytes() == pb.read_bytes():
            s['identical_bytes'] += 1
            continue
        same = False
        detail = ''
        if pa.suffix in ('.h5ad', '.h5mu', '.h5'):
            ba, bb = {}, {}
            ca, cb = h5_content(pa, A, ba), h5_content(pb, B, bb)
            keys = sorted(set(ca) | set(cb))
            diffs = [(k, ca.get(k), cb.get(k)) for k in keys if k not in ca or k not in cb or not equal_values(ca[k], cb[k])]
            real = classify(rel, diffs, s, identity)
            same = not real
            detail = real[:10]
            for where in set(ba) | set(bb):
                build_seen.setdefault(rel + ':' + where, (ba.get(where, {}), bb.get(where, {})))
        elif pa.suffix == '.json':
            da, db = [], []
            ja = normalize(json.loads(pa.read_text()), A, da)
            jb = normalize(json.loads(pb.read_text()), B, db)
            real = classify(rel, list(leaf_differences(ja, jb)), s, identity)
            same = not real
            detail = real[:10]
            for (wa, va), (wb, vb) in zip(da, db):
                build_seen.setdefault(rel + ':' + wa, (flatten(va), flatten(vb)))
        else:
            ta, tb = pa.read_bytes(), pb.read_bytes()
            if pa.suffix == '.gz':
                ta, tb = gzip.decompress(ta), gzip.decompress(tb)
            same = normalize_text(ta.decode('utf-8', 'surrogateescape'), A) == \
                normalize_text(tb.decode('utf-8', 'surrogateescape'), B)
            detail = '' if same else 'text differs after path normalization'
        if same:
            s['identical_after_normalization'] += 1
        else:
            s['differing'].append(dict(file=rel, detail=detail))
    if s['missing_outputs'] or s['only_a'] or s['only_b'] or s['differing']:
        report['all_identical'] = False
    report['suites'][suite] = s
report['provenance_identity_differences'] = identity
# Build identity: only the expected keys may differ between the two builds.
differing_keys = set()
for where, (ba, bb) in build_seen.items():
    for k in set(ba) | set(bb):
        if not equal_values(ba.get(k), bb.get(k)):
            differing_keys.add(k)
report['build_identity'] = dict(records_compared=len(build_seen), differing_keys=sorted(differing_keys),
                                expected_differences=sorted(EXPECTED_BUILD),
                                only_expected_keys_differ=differing_keys <= EXPECTED_BUILD)
if not differing_keys <= EXPECTED_BUILD:
    report['all_identical'] = False
example = next(iter(build_seen.values()), ({}, {}))
report['build_identity']['example'] = {k: [example[0].get(k), example[1].get(k)] for k in sorted(differing_keys)}
OUT.write_text(json.dumps(report, indent=2, default=str) + '\n')
print(json.dumps({k: v for k, v in report.items() if k not in ('suites', 'provenance_identity_differences')},
                 indent=2, default=str))
print(f"provenance identity differences (listed in the report): {len(identity)} in "
      f"{len({d['file'] for d in identity})} files; keys {sorted({d['key'].split('/')[-1] for d in identity})}")
for suite, s in report['suites'].items():
    print(f"{suite}: {s['identical_bytes']} identical bytes, {s['identical_after_normalization']} identical after "
          f"normalization, {len(s['differing'])} differing, only_a {len(s['only_a'])}, only_b {len(s['only_b'])}, "
          f"skipped {len(s['skipped_timing_files'])}, missing_outputs {s['missing_outputs']}")
sys.exit(0 if report['all_identical'] else 1)
