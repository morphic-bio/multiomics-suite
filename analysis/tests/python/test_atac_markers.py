"""Peak markers: per-group DA parity, filter boundaries, tiny groups, peaks with counts in one arm
only, and exact thread invariance."""
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
from scipy import sparse, stats

exe, root = sys.argv[1], Path(sys.argv[2])
max_test_threads = max(1, min(16, int(os.environ.get('MSA_TEST_MAX_THREADS', '16'))))
root.mkdir(parents=True, exist_ok=True)
md.set_options(pull_on_update=False)
rng = np.random.default_rng(91)
x = rng.poisson(0.7, (122, 130)).astype(np.float32)
x[:60, 0] += rng.poisson(0.8, 60)
x[:, 1:5] = 0
x[:3, 1] = 1  # exactly 5% of A
x[:2, 2] = 500  # below 5% in both arms, but must still contribute depth
x[60:64, 3] = 1  # retained through the rest arm of A
x[-1] = 1000  # missing label, excluded from every comparison
labels = ['A'] * 60 + ['B'] * 60 + ['singleton', '']
a = ad.AnnData(sparse.csr_matrix(x), obs=pd.DataFrame({'group': labels}, index=[f'c{i}' for i in range(122)]),
               var=pd.DataFrame(index=[f'chr1:{i*100}-{i*100+50}' for i in range(130)]))
a.layers['counts'] = a.X.copy()
m = md.MuData({'atac': a})
m.obs = a.obs.copy()
source = root / 'input.h5mu'
m.write_h5mu(source)
common = [exe, 'run', '--input-h5mu', str(source), '--cell-filter', 'none', '--doublets', 'none',
          '--atac-reduction', 'none', '--cluster', 'none', '--umap', 'no', '--markers', 'none',
          '--marker-groups', 'obs:group']


def run(name, extra=(), error=None):
    dest = root / name
    extra = list(extra)
    if '--threads' not in extra:
        extra += ['--threads', str(min(8, max_test_threads))]
    p = subprocess.run(common + ['--out-dir', str(dest)] + extra, capture_output=True, text=True)
    if error:
        assert p.returncode and error in p.stderr, p.stderr
        return
    assert p.returncode == 0, p.stderr
    return dest, json.loads((dest / 'run_record.json').read_text())


def table(path):
    return pd.read_csv(path, sep='\t', float_precision='round_trip')


baseline = None
for threads in sorted({1, min(4, max_test_threads), max_test_threads}):
    dest, rec = run(f'lr{threads}', ['--threads', str(threads)])
    full = table(dest / 'tables/markers_atac_full.tsv.gz')
    top = table(dest / 'tables/markers_atac.tsv')
    assert len(top) == 200
    assert set(full.group) == {'A', 'B'}
    assert a.var_names[1] in set(full[full.group == 'A'].feature)
    assert a.var_names[2] not in set(full.feature)
    assert a.var_names[4] not in set(full.feature)
    assert a.var_names[3] in set(full[full.group == 'A'].feature)
    record = rec['results']['markers']['atac']
    assert record['rows_per_group'] == 100 and record['full_rows_per_group'] == 0
    assert record['threads'] == threads and record['n_groups'] == 3
    assert record['tested'] == len(full) and record['untested'] == 390 - len(full)
    assert record['per_group']['2']['status'] == 'insufficient_cells'
    assert record['cells_excluded_missing_group'] == 1
    obj = md.read_h5mu(dest / 'analysis.h5mu')
    assert obj.uns['analysis']['markers']['atac']['tested'] == len(full)
    payload = [(dest / f'tables/{f}').read_bytes() for f in ('markers_atac.tsv', 'markers_atac_full.tsv.gz')]
    if baseline is None:
        baseline = payload
        reference = full
    else:
        assert payload == baseline, 'marker files differ with thread count'

# The displayed cap follows --marker-top; it never changes the full test family.
for cap in (3, 0):
    dest, rec = run(f'top_{cap}', ['--marker-top', str(cap)])
    assert rec['results']['markers']['atac']['rows_per_group'] == cap
    assert (dest / 'tables/markers_atac_full.tsv.gz').read_bytes() == baseline[1]
    displayed = table(dest / 'tables/markers_atac.tsv')
    assert len(displayed) == (6 if cap else len(reference))
    for group in ('A', 'B'):
        expected = reference[reference.group == group]
        if cap:
            expected = expected.head(cap)
        pd.testing.assert_frame_equal(displayed[displayed.group == group].reset_index(drop=True),
                                      expected.reset_index(drop=True))
run('negative_top', ['--marker-top', '-1'], error='--marker-top must be nonnegative')

# Compare the public differential CLI, preserving raw full-assay depth before selection.
for group in ('A', 'B'):
    subset = a[:-1].copy()
    subset.obs['comparison'] = np.where(subset.obs.group == group, 'in', 'rest')
    path = root / f'da_{group}.h5ad'
    subset.write_h5ad(path)
    rows = reference[reference.group == group].set_index('feature').sort_index()
    features = [f for f in a.var_names if f in rows.index]
    dest = root / f'da_{group}'
    p = subprocess.run([exe, 'differential', '--input', str(path), '--out-dir', str(dest),
                        '--modality', 'atac', '--method', 'da-lr', '--group-column', 'comparison',
                        '--treatment', 'in', '--control', 'rest', '--features', ','.join(features),
                        '--threads', '4'], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    da = table(dest / 'tables/da-lr.tsv').set_index('feature_id').sort_index()
    for marker, differential in [('pval', 'p_value'), ('padj', 'p_adj_bh'),
                                  ('coefficient', 'coefficient'), ('standard_error', 'standard_error')]:
        np.testing.assert_array_equal(rows[marker].values, da[differential].values)
    cp10k = np.log1p(x[:-1] * (10000 / x[:-1].sum(axis=1))[:, None]).astype(np.float32)
    inside = np.array(labels[:-1]) == group
    effect = np.log2(np.expm1(cp10k[inside].astype(float)).mean(axis=0) + 1) - np.log2(np.expm1(cp10k[~inside].astype(float)).mean(axis=0) + 1)
    expected = pd.Series(effect, index=a.var_names).loc[rows.index]
    np.testing.assert_allclose(rows.logfc, expected, atol=2e-6)

for method in ('lr', 'wilcoxon'):
    for cutoff in ('0', '1'):
        dest, rec = run(f'{method}_{cutoff}', ['--atac-markers', method, '--atac-marker-min-pct', cutoff])
        data = table(dest / 'tables/markers_atac_full.tsv.gz')
        assert len(data) == (260 if cutoff == '0' else 0)
        assert rec['results']['markers']['atac']['untested'] == 390 - len(data)
    dest, rec = run(method + '_boundary', ['--atac-markers', method, '--atac-marker-min-pct', '0.050000001'])
    assert a.var_names[1] not in set(table(dest / 'tables/markers_atac_full.tsv.gz').feature)

dest, _ = run('disabled', ['--atac-markers', 'none'])
assert not list((dest / 'tables').glob('markers_atac*'))
for cutoff in ('-0.1', '1.01', 'nan'):
    run('bad_' + cutoff, ['--atac-marker-min-pct', cutoff], 'between 0 and 1')
run('bad_test', ['--atac-markers', 'unknown'], 'atac-markers')

# A single labelled cell/group is reported, with no tests even at min_pct=0.
label_file = root / 'labels.tsv'
label_file.write_text('c0\tLone\n')
dest, rec = run('single', ['--marker-groups', 'file:' + str(label_file), '--atac-marker-min-pct', '0'])
assert rec['results']['markers']['atac']['tested'] == 0
assert rec['results']['markers']['atac']['untested'] == 130

# Peaks with counts in one arm only. The coefficient is infinite; the LR statistic is the limit of
# the likelihood. Reference: Newton iterations on the full model, run until the likelihood stops
# moving (the diverging coefficient has then carried it to its supremum).
def log_likelihood(design, y, offset=0.0):
    """Maximized (or limiting) logistic log likelihood and the last coefficients."""
    b = np.zeros(design.shape[1])
    last = ll = -np.inf
    for _ in range(400):
        mu = 1 / (1 + np.exp(-(design @ b + offset)))
        h = design.T @ (design * (mu * (1 - mu))[:, None])
        d = np.sqrt(np.diag(h))
        if not np.all(d > 1e-150):
            break
        try:
            b = b + np.linalg.solve(h / d / d[:, None], design.T @ (y - mu) / d) / d
        except np.linalg.LinAlgError:
            break
        eta = design @ b + offset
        ll = float(np.sum(-y * np.logaddexp(0, -eta) - (1 - y) * np.logaddexp(0, eta)))
        if abs(ll - last) <= 1e-15 * abs(ll):
            break
        last = ll
    return ll, b


rng = np.random.default_rng(20261011)
sizes = {'A': 60, 'B': 70, 'C': 30}
labels = np.repeat(list(sizes), list(sizes.values()))
n = len(labels)
x = rng.poisson(0.6, (n, 40)).astype(np.float32)
x[:60, 0] += rng.poisson(1.0, 60)   # ordinary, enriched in A
x[:, 1:8] = 0
x[5:25, 1] = rng.integers(1, 4, 20)  # only inside A
x[63:100, 2] = 1                     # only inside B
x[:60, 3] = rng.integers(1, 3, 60)   # every cell of A and no other: complete separation for A
x[:, 4] = 2                          # constant: aliased with the intercept, never testable
x[10:16, 5] = 5                      # only inside A, every count 5
x[2:60, 6] = 1                       # all of A but its two deepest cells: for A, the zero-count
x[:2, 7] = 4000                      # cells are themselves separated by depth; 7 is depth only
names = [f'chr1:{i*100}-{i*100+50}' for i in range(40)]
a = ad.AnnData(sparse.csr_matrix(x), var=pd.DataFrame(index=names),
               obs=pd.DataFrame({'group': labels, 'shift': rng.normal(0, 0.5, n)}, index=[f'c{i}' for i in range(n)]))
a.layers['counts'] = a.X.copy()
m = md.MuData({'atac': a})
m.obs = a.obs.copy()
source = root / 'separated.h5mu'
m.write_h5mu(source)
counts = x.astype(float)
nuisance = np.c_[np.ones(n), np.log(counts.sum(axis=1))]
payload = None
for threads in (1, 4):
    dest = root / f'separated{threads}'
    p = subprocess.run(common[:3] + [str(source)] + common[4:] + ['--out-dir', str(dest), '--threads', str(threads)],
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    current = (dest / 'tables/markers_atac_full.tsv.gz').read_bytes()
    assert payload is None or current == payload, 'separated peaks differ with thread count'
    payload = current
full = table(dest / 'tables/markers_atac_full.tsv.gz')
record = json.loads((dest / 'run_record.json').read_text())['results']['markers']['atac']
assert names[7] not in set(full.feature)
limit_rows = invalid_rows = 0
for g, group in enumerate(sizes):
    y = (labels == group).astype(float)
    rows = full[full.group == group].set_index('feature')
    reduced, _ = log_likelihood(nuisance, y)
    statuses = {}
    for name, row in rows.iterrows():
        j = names.index(name)
        inside, outside = (counts[y == 1, j] > 0).sum(), (counts[y == 0, j] > 0).sum()
        expected = 'converged'
        if j == 4:
            expected = 'rank_deficient'
        elif (inside > 0) != (outside > 0):
            expected = 'separation' if (group, j) == ('A', 6) else 'separation_limit'
        assert row.fit_status == expected, (group, j, row.fit_status)
        if expected in ('rank_deficient', 'separation'):
            assert not row.test_valid and np.isnan([row.pval, row.z, row.statistic]).all() and row.padj == 1
            statuses[expected] = statuses.get(expected, 0) + 1
            continue
        alternative, coefficients = log_likelihood(np.c_[nuisance, counts[:, j]], y)
        statistic = 2 * (alternative - reduced)
        assert row.test_valid
        np.testing.assert_allclose(row.statistic, statistic, rtol=1e-9, atol=1e-11)  # atol: rounding of the two sums
        np.testing.assert_allclose(row.pval, stats.chi2.sf(statistic, 1), rtol=1e-8)
        if expected == 'converged':
            np.testing.assert_allclose(row.coefficient, coefficients[2], rtol=1e-6)
            assert row.standard_error > 0 and row.z == np.copysign(np.sqrt(row.statistic), row.coefficient)
        else:
            assert np.isnan(row.coefficient) and np.isnan(row.standard_error)
            assert row.z == (1 if inside else -1) * np.sqrt(row.statistic)
            limit_rows += 1
    # Benjamini-Hochberg over the group's tested peaks; a missing P counts as 1.
    p = rows.pval.fillna(1).values
    order = np.argsort(p, kind='stable')
    q = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    np.testing.assert_allclose(rows.padj.values[order], np.minimum(q, 1), rtol=1e-12)
    per_group = record['per_group'][str(g)]
    assert per_group['invalid_by_status'] == statuses and per_group['invalid'] == sum(statuses.values())
    assert per_group['separation_limit'] == (rows.fit_status == 'separation_limit').sum()
    invalid_rows += sum(statuses.values())
# A: peaks 1, 2, 3, 5; B and C: peaks 1, 2, 3, 6 and, for B, 5 (C's rest arm has it below 5%).
assert limit_rows == 13 == record['separation_limit']
assert record['invalid'] == invalid_rows == 4 and record['invalid_by_status'] == {'rank_deficient': 3, 'separation': 1}
complete = full[(full.group == 'A') & (full.feature == names[3])].iloc[0]
np.testing.assert_allclose(complete.statistic, -2 * log_likelihood(nuisance, (labels == 'A').astype(float))[0], rtol=1e-12)

# The differential CLI takes the same path; with an offset, the limit is fitted with the offset.
comparison = a.copy()
comparison.obs['comparison'] = np.where(labels == 'A', 'in', 'rest')
path = root / 'separated_da.h5ad'
comparison.write_h5ad(path)
rows = full[full.group == 'A'].set_index('feature')
y = (labels == 'A').astype(float)
for name, extra in (('plain', []), ('offset', ['--offset-column', 'shift'])):
    dest = root / f'separated_da_{name}'
    p = subprocess.run([exe, 'differential', '--input', str(path), '--out-dir', str(dest), '--modality', 'atac',
                        '--method', 'da-lr', '--group-column', 'comparison', '--treatment', 'in', '--control', 'rest',
                        '--features', ','.join(rows.index), '--threads', '4'] + extra, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    da = table(dest / 'tables/da-lr.tsv').set_index('feature_id')
    results = json.loads((dest / 'run_record.json').read_text())['results']
    limit = da.fit_status == 'separation_limit'
    assert set(da.index[limit]) == {names[j] for j in (1, 2, 3, 5)} and results['n_separation_limit_tests'] == 4
    assert da.test_valid[limit].all() and (da.separation[limit] == 1).all() and (da.coefficient_boundary[limit] == 1).all()
    assert da.coefficient[limit].isna().all() and da.standard_error[limit].isna().all()
    assert (da.coefficient_boundary[da.fit_status == 'converged'] == 0).all()
    assert results['invalid_tests_by_status'] == {'rank_deficient': 1, 'separation': 1}
    assert results['n_invalid_tests_retained'] == 2 and not da.test_valid[[names[4], names[6]]].any()
    if name == 'plain':
        for marker, differential in [('pval', 'p_value'), ('padj', 'p_adj_bh'), ('statistic', 'statistic'),
                                      ('coefficient', 'coefficient'), ('fit_status', 'fit_status')]:
            np.testing.assert_array_equal(rows[marker].values, da[differential].values)
    else:
        shift = a.obs['shift'].values
        reduced, _ = log_likelihood(nuisance, y, shift)
        for j in (0, 1, 2, 5):
            statistic = 2 * (log_likelihood(np.c_[nuisance, counts[:, j]], y, shift)[0] - reduced)
            np.testing.assert_allclose(da.statistic[names[j]], statistic, rtol=1e-9, atol=1e-11)
        np.testing.assert_allclose(da.statistic[names[3]], -2 * reduced, rtol=1e-12)
print('Peak marker checks passed: DA identity, filter boundaries, tiny groups, one-arm peaks, thread byte identity')
