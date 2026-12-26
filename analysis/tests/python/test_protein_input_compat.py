"""Check the chain-written background and DSB oracle, feature routing and overrides."""
import json
from pathlib import Path
import subprocess
import sys
import h5py
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp
from anndata.experimental import read_elem
from protein_input_fixture import write_inputs

exe, out = sys.argv[1], Path(sys.argv[2])
reference = Path(__file__).with_name('protein_input_reference')
a, names, counts, proteins = write_inputs(out)
base = [exe, 'run', '--input-h5ad', str(out / 'rna.h5ad'), '--protein-raw-mex', str(out / 'raw'),
        '--protein-compat', 'dsb', '--protein-norm', 'dsb', '--protein-features', str(out / 'proteins.txt'),
        '--min-rna-counts', '50', '--min-rna-genes', '30', '--doublets', 'none', '--rna-hvg', 'none',
        '--rna-reduction', 'none', '--markers', 'none', '--umap', 'no', '--cluster', 'none',
        '--joint', 'none', '--threads', '1', '--seed', '1']


def run(name, extra=(), ok=True, command=None):
    dest = out / name
    p = subprocess.run((command or base) + ['--out-dir', str(dest)] + list(extra), capture_output=True, text=True)
    assert (p.returncode == 0) == ok, p.stderr
    if not ok:
        return p.stderr
    rec = json.loads((dest / 'run_record.json').read_text())
    with h5py.File(dest / 'analysis.h5mu') as f:
        x = read_elem(f['mod/protein/X']).toarray()
        obs = f['mod/protein/obs/_index'].asstr()[:].tolist()
        var = f['mod/protein/var/_index'].asstr()[:].tolist()
    return rec, obs, var, x


record, obs, var, x = run('compat')
assert record['results']['protein']['normalization_used'] == 'dsb'
assert var == proteins
expected = pd.read_csv(reference / 'protein_dsb.tsv', sep='\t', index_col=0)
assert obs == expected.index.tolist() and var == expected.columns.tolist()
np.testing.assert_allclose(x, expected.to_numpy(), atol=2e-5, rtol=2e-6)
background = (reference / 'background.txt').read_text().splitlines()
assert record['results']['protein']['input_background_barcodes'] == background
assert len(background) == record['results']['protein']['n_empty_droplets']
assert 'CELL0080-1' not in background and 'CELL0081-1' in background
assert 'CELL0082-1' in background and 'CELL0083-1' not in background

# Selecting the same rows physically before loading gives identical arithmetic.
_, obs2, var2, y = run('physical', ['--protein-raw-mex', str(out / 'selected')])
assert obs == obs2 and var == var2 and x.tobytes() == y.tobytes()
# An embedded antibody modality can supply the same candidate universe without a raw MEX.
embedded = ad.AnnData(sp.hstack([a.X, sp.csr_matrix(counts)], format='csr'), obs=a.obs.copy(),
    var=pd.DataFrame({'feature_types': ['Gene Expression']*a.n_vars+['Antibody Capture']*len(names)},
                     index=a.var_names.tolist()+names))
embedded.write_h5ad(out / 'embedded.h5ad')
_, obs3, var3, z = run('embedded', ['--input-h5ad', str(out / 'embedded.h5ad'), '--protein-raw-mex', ''])
assert obs == obs3 and var == var3 and x.tobytes() == z.tobytes()
# Explicit opt-out restores the legacy no-background CLR fallback.
legacy, _, _, _ = run('legacy', ['--dsb-input-background', 'no'])
assert legacy['results']['protein']['normalization_used'] == 'clr'
assert 'input_background_barcodes' not in legacy['results']['protein']
not_called, _, _, _ = run('not_called', ['--dsb-empty-droplets', 'not-called'])
assert not_called['results']['protein']['normalization_used'] == 'clr'

# With genuine raw non-cell barcodes, the option is inert.
kept = a[np.asarray(a.X.sum(1)).ravel() > 0].copy()
kept.write_h5ad(out / 'kept.h5ad')
one = run('raw_empty_on', ['--input-h5ad', str(out / 'kept.h5ad')])
two = run('raw_empty_off', ['--input-h5ad', str(out / 'kept.h5ad'), '--dsb-input-background', 'no'])
assert one[0]['results'] == two[0]['results']
assert one[3].tobytes() == two[3].tobytes()
assert 'input_background_used' not in one[0]['results']['protein']

for case, content, error in [('missing', 'not-a-protein\n', 'missing feature'),
                              ('duplicate', proteins[0] + '\n' + proteins[0] + '\n', 'duplicate feature'),
                              ('empty', '', 'at least one')]:
    path = out / (case + '.txt')
    path.write_text(content)
    assert error in run(case, ['--protein-features', str(path)], ok=False)

(out / 'identity.json').write_text(json.dumps(dict(cells=len(obs), proteins=len(var), background=len(background),
    max_absolute_difference=float(np.max(np.abs(x-expected.to_numpy()))),
    background_identical=True, physical_selection_bit_identical=True, raw_empty_noop=True), indent=2) + '\n')
