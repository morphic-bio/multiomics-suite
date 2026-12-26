"""The report: pages from a finished run stage. The page data and every figure are valid JSON, every figure's source is in
the inventory with its checksum, the pinned plotly.js is written unchanged, two reports of the same outputs are the same
bytes, and a second run of the same data in another directory gives the same pages."""
import hashlib
import json
import pathlib
import re
import shutil
import subprocess
import sys

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
from scipy import sparse

exe, root = sys.argv[1], pathlib.Path(sys.argv[2])
if root.exists():
    shutil.rmtree(root)
root.mkdir(parents=True)
PLOTLY_SHA256 = '8ef4c6ab1369f0019611cbcd2d5b8aafef23e5d19ef58c39d4b4249831fe2180'

# Three groups of cells, each with its own block of genes: the run stage finds clusters and markers.
rng = np.random.default_rng(5)
n, g = 300, 240
x = rng.poisson(0.4, (n, g)).astype(np.float32)
for k in range(3):
    x[k * 100:(k + 1) * 100, k * 40:(k + 1) * 40] += rng.poisson(4, (100, 40))
rna = ad.AnnData(sparse.csr_matrix(x), obs=pd.DataFrame(index=[f'c{i}' for i in range(n)]), var=pd.DataFrame(index=[f'g{j}' for j in range(g)]))
rna.layers['counts'] = rna.X.copy()
md.MuData({'rna': rna}).write_h5mu(root / 'input.h5mu')
analysis = root / 'analysis'


def run_stage(to):
    subprocess.run([exe, 'run', '--input-h5mu', str(root / 'input.h5mu'), '--out-dir', str(to / 'run'), '--cell-filter', 'none', '--doublets', 'none', '--threads', '2', '--seed', '3'], check=True)


run_stage(analysis)


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def report(name, extra=(), of=analysis):
    out = of / name
    p = subprocess.run([exe, 'report', '--analysis-dir', str(of), '--out-dir', str(out), '--title', 'a test', *extra], capture_output=True, text=True)
    return out, p


out, p = report('report')
assert p.returncode == 0, p.stderr
html = (out / 'index.html').read_text()
assert '<script src="assets/plotly-3.7.0.min.js"></script>' in html and '__' + 'DATA__' not in html
assert sha(out / 'assets/plotly-3.7.0.min.js') == PLOTLY_SHA256
data = json.loads(re.search(r'<script type="application/json" id="report-data">(.*?)</script>', html, re.S).group(1).replace('<\\/', '</'))
ids = [s['id'] for s in data['sections']]
assert ids[0] == 'summary' and ids[-1] == 'methods' and 'embedding' in ids and 'markers' in ids, ids
assert 'perturbation_qc' not in ids and 'tracks' not in ids and 'regulatory' not in ids   # their inputs are absent
e = data['embedding']
assert len(e['coords']['rna']['x']) == n and len(e['cat']['rna_leiden']['codes']) == n and e['default'] == 'rna_leiden'
assert len(e['cat']['rna_leiden']['levels']) >= 3 and any(o.startswith('gene:') for grp in e['groups'] for o in grp['options'])
cells = pd.read_csv(analysis / 'run/tables/cells.tsv', sep='\t')
assert data['tiles'][0] == {'value': f'{len(cells):,}', 'label': 'cells kept'}

# Every figure of the page is also a file, and both are Plotly figures.
items = [i for s in data['sections'] for i in s['items']]
figures = {i['id']: i['fig'] for i in items if 'fig' in i}
assert figures and {f.stem for f in (out / 'figures').glob('*.json')} == set(figures)
for k, f in figures.items():
    assert json.loads((out / f'figures/{k}.json').read_text()) == f and f['data'] and 'layout' in f, k
assert json.loads((out / 'metrics.json').read_text())['cells']['singlets_kept'] == len(cells)

# Every source named on the page is in the inventory, with the size and checksum of the file. The page lists the
# files by name; it holds no size, checksum or duration.
inventory = pd.read_csv(out / 'inventory.tsv', sep='\t').set_index('file')
named = {s for i in items for s in i.get('sources', [])}
assert named and named <= set(inventory.index), named - set(inventory.index)
listed = next(i for i in items if i['id'] == 'inventory')['table']
assert listed['columns'] == ['File'] and [r[0] for r in listed['rows']] == list(inventory.index)
assert not any(str(v) in html for v in inventory['sha256']) and 'stage_times' not in {i['id'] for i in items}
for f, row in inventory.iterrows():
    path = root / f
    assert path.exists() and path.stat().st_size == row['bytes'] and sha(path) == row['sha256'], f
rec = json.loads((out / 'run_record.json').read_text())
assert rec['results']['pages'] == 1 and rec['results']['figures'] == len(figures) and rec['results']['source_files'] == len(inventory)

# The same outputs give the same report, byte for byte; only the record of the stage holds clocks.
again, p = report('report_again')
assert p.returncode == 0, p.stderr
files = sorted(str(f.relative_to(out)) for f in out.rglob('*') if f.is_file())
assert files == sorted(str(f.relative_to(again)) for f in again.rglob('*') if f.is_file())
for f in files:
    assert f == 'run_record.json' or (out / f).read_bytes() == (again / f).read_bytes(), f

# A second run of the same data, in another directory: other object and record bytes, the same pages and figures.
other = root / 'elsewhere/analysis'
run_stage(other)
assert sha(other / 'run/analysis.h5mu') != sha(analysis / 'run/analysis.h5mu')
second, p = report('report', of=other)
assert p.returncode == 0, p.stderr
assert files == sorted(str(f.relative_to(second)) for f in second.rglob('*') if f.is_file())
for f in files:
    assert f in ('run_record.json', 'inventory.tsv') or (out / f).read_bytes() == (second / f).read_bytes(), f
mine, theirs = (pd.read_csv(d / 'inventory.tsv', sep='\t').set_index('file') for d in (out, second))
assert list(mine.index) == list(theirs.index)
for f in mine.index:   # only objects and records differ between the two runs
    assert f.endswith(('.h5mu', '.h5ad', 'run_record.json')) or tuple(mine.loc[f]) == tuple(theirs.loc[f]), f

# Fewer cells drawn than kept: a fixed stride, stated on the page.
few, p = report('report_few', ['--max-cells', '1000'])
assert p.returncode == 0 and json.loads((few / 'run_record.json').read_text())['results']['cells_drawn_on_embeddings'] == n
_, p = report('report')
assert p.returncode != 0 and 'new or empty' in p.stderr
_, p = report('report_bad', ['--no-such-option', '1'])
assert p.returncode != 0 and 'unknown option' in p.stderr
p = subprocess.run([exe, 'report', '--analysis-dir', str(root), '--out-dir', str(root / 'nothing')], capture_output=True, text=True)
assert p.returncode != 0 and 'no finished run stage' in p.stderr
# One confirmed and one screened pair for A. B only has a screened pair.
# The fourth row failed pair QC and must not enter the denominator.
cells["guide_target"] = ["A", "B", "NT"] * (len(cells) // 3)
cells["guide_call"] = cells["guide_target"]
cells["guide_count"] = 1
cells.to_csv(analysis / "run/tables/cells.tsv", sep="\t", index=False)
assoc = analysis / "association"
assoc.mkdir()
(assoc / "run_record.json").write_text(json.dumps({
    "params": {"resolved": {"tests": ["rna"], "alpha": .1, "moi": "high"}},
    "results": {"tests": {"rna": {"alpha": .05}}, "held_out_bh": 2,
                "prior_exceeded": True, "prior_warning": "WARNING: Check prior_r for rna."}}))
for test in ("association_rna", "association_rna_positive"):
    folder = assoc / "rna" / test / "tables"
    folder.mkdir(parents=True)
    header = "target\tkind\ttest_valid\tfit_status\tp_value\tp_adj_bh\tmean_ratio_log2\tlog2fc\tlog2fc_se\tfeature_name\tfeature_id\n"
    text = ("A\tdiscovery\tTrue\tok\t0.03\t0.09\t0.2\t0.2\t0.1\tg1\tg1\n"
            "A\tdiscovery\tFalse\tnot_promoted\tNA\t1\tNA\tNA\tNA\tg2\tg2\n"
            "B\tdiscovery\tFalse\tnot_promoted\tNA\t1\tNA\tNA\tNA\tg3\tg3\n"
            "B\tdiscovery\tFalse\tfailed_pair_qc\tNA\tNA\tNA\tNA\tNA\tg4\tg4\n")
    if test.endswith("_positive"):
        text = "A\tpositive\tTrue\tok\t0.01\t0.01\t0.2\t0.2\t0.1\tA\tA\n"
    (folder / (test + ".tsv")).write_text(header + text)
out, p = report("adaptive")
assert p.returncode == 0, p.stderr
metrics = json.loads((out / "metrics.json").read_text())["association"]["rna"]
assert metrics["discovery_tests"] == 3 and metrics["discoveries"] == 0 and metrics["alpha"] == .05
html = (out / "index.html").read_text()
assert "0 discoveries in 3 tests at BH 0.05" in html and "on_target_rna" in html
assert "Check prior_r for rna" in html and "2 held-out controls pass" in html
assert "prior_warning" in html and "control_warning" in html
pages = [file.read_text() for file in (out / "targets").glob("*.html")]
assert len(pages) == 2 and all('"screened"' in page for page in pages)
assert any("2 tests. 0 pass at BH 0.05" in page for page in pages)


def page_data(file):
    text = re.search(r'<script type="application/json" id="report-data">(.*?)</script>', file.read_text(), re.S).group(1)
    return json.loads(text.replace('<\\/', '</'))


def items_of(page):
    return {i['id']: i for s in page['sections'] for i in s['items']}


def target_row(page):
    table = items_of(page)['target_table']['table']
    return table['columns'], {r[0]['text'] if isinstance(r[0], dict) else r[0]: r for r in table['rows']}


# High MOI with Mixscape: 200 cells carry A, 100 of them only A (50 KO, 50 NP). The other carriers have no class.
calls = (["A"] * 2 + ["A|B"] * 2 + ["B", "NT"]) * (len(cells) // 6)
classes = (["KO", "NP", None, None, "NP", "NT"]) * (len(cells) // 6)
cells["guide_target"] = calls
cells["guide_call"] = calls
cells.to_csv(analysis / "run/tables/cells.tsv", sep="\t", index=False)
record = json.loads((assoc / "run_record.json").read_text())
record["results"]["target_guides"] = {"A": ["A"], "B": ["B"]}
(assoc / "run_record.json").write_text(json.dumps(record))
tables = analysis / "perturbation/tables"
tables.mkdir(parents=True)
pd.DataFrame({"barcode": cells["barcode"], "mixscape_class.global": classes,
              "mixscape_initial_projection": np.arange(len(cells)) % 7}).dropna().to_csv(tables / "cells.tsv", sep="\t", index=False)
(tables / "rna_perturbation_effects.tsv").write_text("target\tfeature\teffect\tpval\tpadj\nA\tg1\t0.5\t0.01\t0.02\nB\tg3\t0.1\t0.5\t0.6\n")
out, p = report("high_moi_mixscape")
assert p.returncode == 0, p.stderr
main = page_data(out / "index.html")
bars = {t['name']: dict(zip(t['x'], t['y'])) for t in items_of(main)['cells_per_target']['fig']['data']}
assert [bars[k]['A'] for k in ('KO', 'NP', 'NT', 'not classified')] == [50, 50, 0, 100], bars
columns, rows = target_row(main)
assert rows['A'][1] == '200' and rows['A'][columns.index('Mixscape KO, of classified cells')] == '50%', rows['A']
page = page_data(out / "targets/A.html")
assert {'value': '50%', 'label': 'classified KO of 100 cells with a Mixscape class'} in page['tiles'], page['tiles']
# The perturbation stage's effects were not requested pairs.
assert 'pairs_association_rna' in items_of(page) and 'pairs_effects_rna' not in items_of(page)

# A plain low-MOI association keeps its wording; a Normalisr one names its coefficients.
shutil.rmtree(analysis / "perturbation")
cells["guide_target"] = ["A", "B", "NT"] * (len(cells) // 3)
cells["guide_call"] = cells["guide_target"]
cells.to_csv(analysis / "run/tables/cells.tsv", sep="\t", index=False)
for test in ("association_rna", "association_rna_positive"):
    shutil.copytree(assoc / "rna" / test, assoc / test)
for method, name in (("sceptre", "plain"), ("normalisr", "normalisr")):
    (assoc / "run_record.json").write_text(json.dumps({"params": {"resolved": {"method": method, "alpha": .1}}, "results": {}}))
    out, p = report(name)
    assert p.returncode == 0, p.stderr
    main = page_data(out / "index.html")
    columns, _ = target_row(main)
    hover = items_of(main)['discovery_rna']['fig']['data'][0]['hovertemplate']
    page = page_data(out / "targets/A.html")
    note = items_of(page)['volcano_association_rna']['note']
    if method == "sceptre":
        assert 'Own gene, log2 FC' in columns and 'log2 ratio' in hover and note == '1 tests; 1 pass.', (columns, hover, note)
    else:
        assert 'Own gene, log2 coefficient' in columns and 'log2 coefficient' in hover, (columns, hover)
        assert note == '2 tests. 1 pass at BH 0.1.', note   # the screened pair counts
print('report test passed')
