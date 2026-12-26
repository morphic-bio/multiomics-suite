"""Compare a native diagnostic probe to fixtures exported through Signac's API."""
import argparse
import json
from pathlib import Path
import subprocess
import numpy as np

p = argparse.ArgumentParser()
p.add_argument('probe', type=Path)
p.add_argument('reference', type=Path)
p.add_argument('out', type=Path)
a = p.parse_args()
a.out.mkdir(parents=True, exist_ok=True)
results = []
for fixture in sorted(a.reference.glob('links-*.json')):
    r = json.loads(fixture.read_text())
    seed = r['seed']
    peaks, genes = r['peaks'], r['genes']
    chroms = list(dict.fromkeys(x['chrom'] for x in peaks))
    counts = np.asarray(r['counts'])
    rna = np.asarray(r['rna'])[[r['rna_names'].index(g['name']) for g in genes]]
    inp = a.out / f'input-{seed}.txt'
    with inp.open('w') as f:
        print(seed, len(peaks), counts.shape[1], len(genes), len(chroms), file=f)
        print(*chroms, file=f)
        for peak, gc in zip(peaks, r['gc']):
            print(peak['name'], chroms.index(peak['chrom']), peak['start'], peak['end'], gc, file=f)
        for gene in genes:
            print(gene['name'], chroms.index(gene['chrom']), gene['start'], gene['end'], gene['strand'], file=f)
        np.savetxt(f, counts, fmt='%.17g')
        np.savetxt(f, rna, fmt='%.17g')
    out = a.out / f'native-{seed}.json'
    subprocess.run([str(a.probe), str(inp), str(out)], check=True)
    n = json.loads(out.read_text())
    draws = [n['draws'][str(i)] for i in range(len(n['draws']))]
    rp = [(x['gene'], x['peak']) for x in r['draws']]
    npairs = [(x['gene'], x['peak']) for x in draws]
    result = dict(seed=seed, tested_pairs_R=len(rp), tested_pairs_native=len(npairs),
                  tested_pair_order_equal=rp == npairs)
    common = { (x['gene'],x['peak']): x['background'] for x in r['draws'] }
    unequal = [(x['gene'], x['peak'], sum(a != b for a,b in zip(x['background'], common[(x['gene'],x['peak'])])))
               for x in draws if (x['gene'],x['peak']) in common and x['background'] != common[(x['gene'],x['peak'])]]
    result['background_pairs_unequal'] = len(unequal)
    result['first_background_differences'] = unequal[:5]
    table = n['table']
    if 'columns' in table:
        table = table['columns']
    result['table_keys'] = list(table)
    # The diagnostic Frame writer emits column arrays.
    if isinstance(table.get('gene'), dict):
        table = {k:v['data'] for k,v in table.items()}
    for key, values in n.get('numeric_17', {}).items():
        table[key] = [float(x) for x in values]
    if 'gene' in table:
        nr = {(g, pk): i for i,(g,pk) in enumerate(zip(table['gene'],table['peak']))}
        rr = {(x['gene'],x['peak']):x for x in r['links']}
        result['returned_pairs_equal'] = nr.keys() == rr.keys()
        for native_key, r_key in [('correlation','score'),('z','zscore'),('pval','pvalue')]:
            diffs = [abs(table[native_key][i]-rr[pair][r_key]) for pair,i in nr.items() if pair in rr]
            result[native_key+'_max_abs'] = max(diffs,default=None)
        result['significant_pairs_equal'] = {p for p,i in nr.items() if table['pval'][i]<.05} == {p for p,row in rr.items() if row['pvalue']<.05}
    results.append(result)
    print(json.dumps(result), flush=True)
(a.out/'comparison.json').write_text(json.dumps(results,indent=2)+'\n')
