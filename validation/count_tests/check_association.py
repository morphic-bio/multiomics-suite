#!/usr/bin/env python3
"""Checks of the association stage of a finished `multiomics count` run.

    check_association.py RUN_DIR --bin MULTIOMICS --out DIR [--same-as OTHER_RUN_DIR] [--cpus 16-31]

1. The stage is complete and its record is evaluable.
2. Every eligible target has requested pairs in every discovery test: in its tally, or in the
   table of a supplied list (a check). Whether each target also has a pair that passed the
   test's requirements depends on depth: it is reported
   (every_eligible_target_has_a_tested_pair, targets_without_any_tested_pair), not a check.
3. Each test's table equals `multiomics analyze differential` run by hand with the recorded
   command line (another --out-dir), byte for byte.
4. The cells the test kept: at high MOI every cell (cells with several guides included); at low
   MOI the cells with exactly one guide. The record's cells per target equal an independent
   count from the object's guide calls and the rendered guide table.
5. With --same-as: the pairs and tables equal those of the other run (a repeat).
Writes DIR/results.json and exits 1 when a check fails.
"""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def text_column(group):
    """A string column of an AnnData frame: an array, or a categorical (codes, categories)."""
    import h5py
    if isinstance(group, h5py.Dataset):
        return [v.decode() if isinstance(v, bytes) else str(v) for v in group[:]]
    categories = [v.decode() if isinstance(v, bytes) else str(v) for v in group['categories'][:]]
    return ['' if c < 0 else categories[c] for c in group['codes'][:]]


def recount(object_path, guides_table, column):
    import h5py
    target = {}
    for line in Path(guides_table).read_text().splitlines()[1:]:
        guide, label, _ = line.split('\t')
        target[guide] = label
    with h5py.File(object_path, 'r') as f:
        obs = f['mod/guide/obs'] if column in f['mod/guide/obs'] else f['obs']
        calls = text_column(obs[column])
    per_target, several, one, none = {}, 0, 0, 0
    for call in calls:
        guides = [g for g in call.split('|') if g] if call not in ('', 'none') else []
        for label in {target[g] for g in guides}:
            per_target[label] = per_target.get(label, 0) + 1
        several += len(guides) > 1
        one += len(guides) == 1
        none += len(guides) == 0
    return per_target, several, one, none, len(calls)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('run_dir', type=Path)
    parser.add_argument('--bin', required=True, type=Path)
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('--same-as', type=Path)
    parser.add_argument('--cpus', default='16-31')
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    stage = args.run_dir / 'analysis/association'
    run = json.loads((args.run_dir / 'multiomics_run.json').read_text())
    record = json.loads((stage / 'run_record.json').read_text())
    summary = json.loads((args.run_dir / 'outs/summary.json').read_text())
    results, params = record['results'], record['params']['resolved']
    checks = {}

    statuses = {s['name']: s['status'] for s in run['stages']}
    checks['stage_complete'] = statuses.get('analysis_association') == 'complete' and run['status'] == 'complete'
    checks['record_evaluable'] = results['status'] == 'evaluated' and results['pairs_tested'] > 0
    in_run = run.get('association') or run.get('pooled', {}).get('association')
    checks['summary_and_record_carry_the_stage'] = (
        summary.get('association', {}).get('pairs_tested') == results['pairs_tested']
        and in_run is not None and in_run['pairs_tested'] == results['pairs_tested']
        and summary['association']['rapidglm_tag'] == params['rapidglm_tag'] ==
        (json.loads((Path(__file__).resolve().parents[2] / 'compatibility_manifest.json').read_text())['analysis_components']['rapidglm']['tag'] or 'untagged')
        and summary['association']['moi'] == params['moi'] == summary['perturbation_design']['moi'])
    design = summary['perturbation_design']
    high = params['moi'] == 'high'
    checks['controls_follow_the_moi'] = (
        params['control_group'] == ('complement' if high else 'nt_cells')
        and params['resampling_mechanism'] == ('crt' if high else 'permutations'))
    checks['mixscape_follows_the_moi'] = (
        design['mixscape']['status'] == ('skipped' if high else 'planned')
        and ('analysis_perturbation' in statuses) == (not high) and bool(design['mixscape']['reason']))

    tests = {}
    tested_targets = set()
    requested_everywhere = True
    discovery_targets = set()
    for line in Path(record['params']['command_line_options']['targets']).read_text().splitlines()[1:]:
        target, kind = line.split('\t')
        if kind == 'discovery':
            discovery_targets.add(target)
    every_table_equal = True
    cells_kept_ok = True
    for name, test in results['tests'].items():
        entry = {'status': test['status'], 'pairs_requested': test['pairs_requested']}
        tests[name] = entry
        if test['status'] == 'not_run':
            entry['reason'] = test['reason']
            continue
        entry.update(pairs_tested=test['pairs_tested'], pairs_failed=test['pairs_failed'],
                     by_family=test['by_family'])
        if 'targets_without_a_tested_pair' in test:
            entry['targets_without_a_tested_pair'] = test['targets_without_a_tested_pair']
            tested_targets |= set(test.get('pairs_tested_per_target', {}))
            # A test without a list counts every requested pair by target in its tally; the
            # table of a list has a row for every requested pair.
            if 'tally' in test:
                rows = [line.rstrip('\n').split('\t') for line in list(open(test['tally']))[1:]]
                in_table = {row[0] for row in rows if row[1] == 'discovery' and int(row[2]) > 0}
            else:
                rows = [line.split('\t') for line in list(open(test['table']))[1:]]
                in_table = {row[2] for row in rows if row[4] == 'discovery'}
            entry['targets_with_requested_pairs'] = len(in_table & discovery_targets)
            requested_everywhere &= discovery_targets <= in_table
        # By hand: the recorded command line, another output directory.
        argv = list(test['argv'])
        out_dir = args.out / 'by_hand' / name
        if out_dir.exists():
            subprocess.run(['rm', '-rf', str(out_dir)], check=True)
        argv[argv.index('--out-dir') + 1] = str(out_dir)
        log = args.out / f'by_hand_{name}.log'
        with open(log, 'w') as handle:
            code = subprocess.run(['taskset', '-c', args.cpus, str(args.bin), 'analyze'] + argv,
                                  stdout=handle, stderr=subprocess.STDOUT).returncode
        by_hand = out_dir / 'tables' / f'{name}.tsv'
        entry['by_hand_exit'] = code
        entry['table_sha256'] = sha256(test['table'])
        entry['by_hand_table_sha256'] = sha256(by_hand) if by_hand.exists() else None
        entry['table_rows'] = sum(1 for _ in open(test['table'])) - 1
        entry['table_equals_by_hand'] = code == 0 and entry['table_sha256'] == entry['by_hand_table_sha256']
        every_table_equal &= entry['table_equals_by_hand']
        # The cells the test kept.
        own = json.loads(Path(test['record']).read_text())
        kept = own['results'].get('retained_cells_after_assignment_qc')
        expected = results['cells'] if high else results['cells_with_one_guide']
        entry['cells_kept_by_the_test'] = kept
        entry['cells_expected'] = expected
        cells_kept_ok &= kept == expected
        if high:
            header = open(test['table']).readline().rstrip('\n').split('\t')
            n_cells, valid = header.index('n_cells'), header.index('test_valid')
            sizes = {line.split('\t')[n_cells] for line in list(open(test['table']))[1:]
                     if line.split('\t')[valid] == 'True'}
            entry['n_cells_of_tested_pairs'] = sorted(sizes)
            cells_kept_ok &= sizes <= {str(results['cells'])}
    checks['every_table_equals_the_test_by_hand'] = every_table_equal and any(
        t.get('table_equals_by_hand') for t in tests.values())
    checks['cells_kept_follow_the_moi'] = cells_kept_ok

    eligible = [t for t in results['cells_per_target']]
    untested = sorted(discovery_targets - tested_targets)
    checks['every_eligible_target_has_requested_pairs_in_every_discovery_table'] = (
        requested_everywhere and len(discovery_targets) == results['targets'])
    checks['record_lists_the_targets_without_a_tested_pair'] = (
        sorted(results['targets_without_a_tested_pair']) == untested
        and results['targets_with_a_tested_pair'] == len(discovery_targets) - len(untested))

    options = record['params']['command_line_options']
    per_target, several, one, none, cells = recount(options['input'], options['guides'], params['guide_calls_column'])
    recorded = results['cells_per_target']
    checks['cells_per_target_equal_an_independent_count'] = (
        all(per_target.get(t, 0) == n for t, n in recorded.items())
        and several == results['cells_with_several_guides'] and one == results['cells_with_one_guide']
        and none == results['cells_without_guides'] and cells == results['cells'])

    out = {'run_dir': str(args.run_dir), 'binary': str(args.bin), 'binary_sha256': sha256(args.bin),
           'moi': params['moi'], 'control_group': params['control_group'],
           'resampling_mechanism': params['resampling_mechanism'], 'rapidglm_tag': params['rapidglm_tag'],
           'cells': results['cells'], 'cells_with_several_guides': results['cells_with_several_guides'],
           'cells_with_one_guide': results['cells_with_one_guide'], 'targets': results['targets'],
           'eligible_targets_listed': len(eligible), 'targets_without_any_tested_pair': untested,
           'every_eligible_target_has_a_tested_pair': not untested,
           'tests_not_evaluable': results['tests_not_evaluable'],
           'pairs_requested': results['pairs_requested'], 'pairs_tested': results['pairs_tested'],
           'pairs_failed': results['pairs_failed'], 'discoveries': results['discoveries'],
           'mixscape': design['mixscape'], 'perturbation_tests': summary.get('perturbation_tests'),
           'tests': tests}
    if args.same_as:
        other = json.loads((args.same_as / 'analysis/association/run_record.json').read_text())['results']
        same = {}
        for name, test in results['tests'].items():
            theirs = other['tests'].get(name, {})
            same[name] = (test.get('pairs_sha256') == theirs.get('pairs_sha256')
                          and test.get('tally_sha256') == theirs.get('tally_sha256')
                          and test.get('table_sha256') == theirs.get('table_sha256'))
        out['same_as'] = {'run_dir': str(args.same_as), 'tests': same}
        checks['repeat_gives_identical_pairs_and_tables'] = bool(same) and all(same.values()) and \
            set(other['tests']) == set(results['tests'])
    out['checks'] = checks
    out['pass'] = all(checks.values())
    (args.out / 'results.json').write_text(json.dumps(out, indent=2) + '\n')
    print(json.dumps({'pass': out['pass'], 'checks': checks}, indent=1))
    sys.exit(0 if out['pass'] else 1)


if __name__ == '__main__':
    main()
