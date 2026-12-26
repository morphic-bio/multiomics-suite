"""Default motif collection (runbook Step 5c): substitution metadata, collection identity,
unscorable reporting, unchanged-profile incidence and hash pinning, on a small synthetic genome."""
import json
import pathlib
import shutil
import subprocess
import sys

import anndata as ad
import mudata as mu
import numpy as np
import pandas as pd
from scipy import sparse

binary, root = sys.argv[1], pathlib.Path(sys.argv[2])
data = pathlib.Path(sys.argv[3]) if len(sys.argv) > 3 else pathlib.Path(__file__).resolve().parents[2] / 'data/motifs'
if root.exists():
    shutil.rmtree(root)
root.mkdir(parents=True)
mu.set_options(pull_on_update=False)
UNTRIMMED_SHA = 'cb31c69008215438ee3fe7cb0c784f310138c4671a25837a6a605fafe3507c27'
RELEASE_SHA = '4005b5449ba07d9b58495f51143186e7e3959efd0ad670770fbddf57bf941e8f'
audit = json.loads((data / 'JASPAR2026_untrimmed_swaps.json').read_text())['profiles_by_original_id']

rng = np.random.default_rng(7)
length = 80_000
genome = ''.join(rng.choice(list('ACGT'), length))
(root / 'genome.fa').write_text('>chr1\n' + genome + '\n')
(root / 'genome.fa.fai').write_text(f'chr1\t{length}\t6\t{length}\t{length + 1}\n')
n, p = 40, 150
cells = pd.Index([f'c{i}' for i in range(n)])
peaks = pd.Index([f'chr1:{i * 520}-{i * 520 + 501}' for i in range(p)])
counts = rng.poisson(3, (n, p)).astype('float32')
atac = ad.AnnData(sparse.csr_matrix(counts), obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=peaks))
atac.layers['counts'] = atac.X.copy()
m = mu.MuData({'atac': atac})
m.obs['group'] = ['a'] * 20 + ['b'] * 20
m.write(root / 'input.h5mu')
(root / 'foreground.txt').write_text('\n'.join(peaks[:30]) + '\n')


def run(name, extra, ok=True, scan_only=True):
    cmd = [binary, 'regulatory', '--input', str(root / 'input.h5mu'), '--out-dir', str(root / name),
           '--threads', '2', '--seed', '3'] + extra
    if scan_only:
        cmd += ['--scan-only', 'yes']
    r = subprocess.run(cmd, text=True, capture_output=True)
    assert (r.returncode == 0) == ok, (name, r.stdout, r.stderr)
    return root / name, r


fasta = ['--fasta', str(root / 'genome.fa')]
# 1. The default is the pinned same-core untrimmed collection.
default, _ = run('default', fasta)
h = ad.read_h5ad(default / 'peak_motifs.h5ad')
record = json.loads((default / 'run_record.json').read_text())
coll = record['results']['motif_collection']
assert record['params']['motif_collection'] == 'jaspar2026-untrimmed'
assert coll['name'] == 'jaspar2026-untrimmed' and coll['default'] is True
assert coll['sha256'] == UNTRIMMED_SHA and coll['sha256_matches_pin'] is True
assert coll['source_sha256'] == RELEASE_SHA
assert coll['profiles_in_collection'] == 1019 and coll['substitutions_in_collection'] == 665
assert coll['profiles_selected'] == 1019 and coll['substitutions_selected'] == 665
table = coll['substitutions']
assert len(table['jaspar_current_id']) == len(table['substituted_predecessor_id']) == 665
assert h.n_vars == 1019 and int(h.var['substituted'].sum()) == 665
by_scanned = {}
for current, r in audit.items():
    swapped = r['status'] == 'swapped' and r['core_verified']
    by_scanned[r['replacement_id'] if swapped else current] = (current, swapped, r)
for motif, row in h.var.iterrows():
    current, swapped, r = by_scanned[motif]
    assert row['jaspar_current_id'] == current
    assert bool(row['substituted']) == swapped
    if swapped:
        assert row['substituted_predecessor_id'] == motif == r['replacement_id'] != current
        assert row['flank_columns_added_left'] == r['left_flank']
        assert row['flank_columns_added_right'] == r['right_flank']
        assert row['flank_columns_added'] == r['left_flank'] + r['right_flank'] == r['replacement_width'] - r['original_width'] > 0
    else:
        assert row['substituted_predecessor_id'] == '' and row['flank_columns_added'] == 0 and motif == current
sub = dict(zip(table['jaspar_current_id'], table['substituted_predecessor_id']))
assert sub['MA0738.2'] == 'MA0738.1' and sub['MA0014.4'] == 'MA0014.3'
hic2 = h.var.loc['MA0738.1']
assert hic2['jaspar_current_id'] == 'MA0738.2' and hic2['flank_columns_added_left'] == 0 and hic2['flank_columns_added_right'] == 3
# Unscorable profiles are reported, with no incidence.
unscorable = record['results']['unscorable_motifs']
flagged = h.var_names[h.var['scan_status'] == 'unattainable_pvalue']
assert list(flagged) == unscorable['ids'] and unscorable['count'] == len(flagged) > 0
assert (~h.var['scorable']).sum() == len(flagged)
assert np.asarray(h[:, flagged].X.sum(axis=0)).ravel().sum() == 0

# 2. The unmodified release stays available as a flag; unchanged profiles have identical incidence.
release, _ = run('release', fasta + ['--motif-collection', 'jaspar2026'])
g = ad.read_h5ad(release / 'peak_motifs.h5ad')
rr = json.loads((release / 'run_record.json').read_text())['results']
assert rr['motif_collection']['sha256'] == RELEASE_SHA and rr['motif_collection']['default'] is False
assert rr['motif_collection']['substitutions_in_collection'] == 0 and not g.var['substituted'].any()
assert (g.var['jaspar_current_id'] == g.var_names).all()
unchanged = h.var_names[~h.var['substituted'].astype(bool)]
assert len(unchanged) == 354 and set(unchanged) <= set(g.var_names)
a, b = h[:, unchanged].X.tocsc(), g[:, unchanged].X.tocsc()
assert (a != b).nnz == 0
assert rr['unscorable_motifs']['count'] > unscorable['count']

# 3. A full run: unscorable profiles have missing scores and are outside tests; never zero.
full, _ = run('full', fasta + ['--foreground', str(root / 'foreground.txt'), '--group-column', 'group',
                             '--background-iterations', '10', '--background-bins', '5'], scan_only=False)
z = ad.read_h5ad(full / 'motif_scores.h5ad')
for column in ['jaspar_current_id', 'substituted', 'substituted_predecessor_id', 'flank_columns_added', 'scorable']:
    assert column in z.var
assert np.isnan(z[:, flagged].X.toarray()).all() and (z.var.loc[flagged, 'valid_cells'] == 0).all()
enr = pd.read_csv(full / 'tables/motif_enrichment.tsv', sep='\t', index_col=0)
assert set(enr.loc[flagged, 'status']) == {'unscorable'} and enr.loc[flagged, ['pval', 'padj']].isna().all().all()
tested = enr[enr.status == 'ok']
assert len(tested) == 1019 - len(flagged) and tested.pval.notna().all()
order = np.argsort(tested.pval.to_numpy())
ranked = tested.pval.to_numpy()[order] * len(tested) / np.arange(1, len(tested) + 1)
expected = np.minimum.accumulate(ranked[::-1])[::-1].clip(max=1)
np.testing.assert_allclose(tested.padj.to_numpy()[order], expected, rtol=1e-12)
excluded = json.loads((full / 'run_record.json').read_text())['results']['markers_excluded_nonfinite']
assert set(flagged) <= set(excluded)
motif = mu.read(full / 'analysis.h5mu')['motif']
assert int(motif.var['substituted'].sum()) == 665

# 4. Precomputed matches carry the substitution and scorability metadata forward.
pre, _ = run('precomputed', ['--matches', str(default / 'peak_motifs.h5ad'), '--background-iterations', '10',
                             '--background-bins', '5'], scan_only=False)
y = ad.read_h5ad(pre / 'motif_scores.h5ad')
pd.testing.assert_series_equal(y.var['jaspar_current_id'], h.var['jaspar_current_id'])
assert (y.var['substituted'] == h.var['substituted']).all() and (y.var['scorable'] == h.var['scorable']).all()
assert np.isnan(y[:, flagged].X.toarray()).all()
precord = json.loads((pre / 'run_record.json').read_text())['results']
assert precord['motif_collection']['original_scan_collection']['sha256'] == UNTRIMMED_SHA
assert precord['unscorable_motifs']['ids'] == unscorable['ids']

# 5. A bundled collection that differs from its pin is refused; unknown collections are refused.
copy = root / 'motifs_copy'
shutil.copytree(data, copy)
with open(copy / 'JASPAR2026_CORE_vertebrates_untrimmed.jaspar', 'a') as f:
    f.write('\n')
_, r = run('tampered', fasta + ['--motif-data-dir', str(copy)], ok=False)
assert 'differs from its pinned SHA-256' in r.stderr
_, r = run('unknown', fasta + ['--motif-collection', 'jaspar2024'], ok=False)
assert 'unknown motif collection' in r.stderr
(copy / 'JASPAR2026_untrimmed_swaps.json').unlink()
shutil.copy(data / 'JASPAR2026_CORE_vertebrates_untrimmed.jaspar', copy / 'JASPAR2026_CORE_vertebrates_untrimmed.jaspar')
_, r = run('no_audit', fasta + ['--motif-data-dir', str(copy)], ok=False)
assert 'requires its swap audit' in r.stderr
help_text = subprocess.run([binary, '--help-regulatory'], text=True, capture_output=True, check=True).stdout
assert 'jaspar2026-untrimmed|jaspar2026 [jaspar2026-untrimmed]' in help_text
assert 'strict|max-score|summit|cluster|summit-or-cluster [strict]' in help_text
print('default motif collection, substitution metadata, unscorable reporting and pin checks passed')
