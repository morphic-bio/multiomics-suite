"""Resolved options, overrides, annotation order, and repeatable CLI outputs."""
import json
import os
from pathlib import Path
import subprocess
import sys
import anndata as ad
import mudata as mu
import numpy as np
import pandas as pd
from scipy import sparse

binary, root = sys.argv[1], Path(sys.argv[2])
if "MSA_REGULATORY_TEST_PARENT" in os.environ:
    root = Path(os.environ["MSA_REGULATORY_TEST_PARENT"]) / root.name
root.mkdir(parents=True, exist_ok=False)
nc, npk = 37, 90
cell = np.arange(1, nc+1)[:, None]
peak = np.arange(1, npk+1)[None, :]
counts = ((cell*11+peak*7+cell*peak+cell*cell) % 23 * (peak % 7+1)).astype(np.float32)
chrom = [f'chr{i//30+1}' for i in range(npk)]
names = [f'{chrom[i]}:{1000*(i%30)}-{1000*(i%30)+100+i%3}' for i in range(npk)]
obs = pd.DataFrame(index=[f'cell{i}' for i in range(nc)])
atac = ad.AnnData(sparse.csr_matrix(counts), obs=obs.copy(), var=pd.DataFrame(index=names))
atac.layers['counts'] = atac.X.copy()
raw = np.column_stack([counts[:,1]+counts[:,3],counts[:,31]+counts[:,34]])
rna = ad.AnnData(sparse.csr_matrix(np.log1p(raw/raw.sum(axis=1)[:,None]*1e4)),
                 obs=obs.copy(),var=pd.DataFrame(index=['g1','g2']))
rna.layers['counts'] = sparse.csr_matrix(raw)
mu.MuData({'atac':atac,'rna':rna}).write_h5mu(root/'input.h5mu')
gc = (np.arange(npk)*13 % 113+15)/137
mm = ((np.arange(npk)[:,None]+np.arange(3)[None,:]) % 3==0).astype(np.float32)
ad.AnnData(sparse.csr_matrix(mm),obs=pd.DataFrame({'gc':gc},index=names),
           var=pd.DataFrame(index=['m1','m2','m3'])).write_h5ad(root/'matches.h5ad')
# Signac mode obtains the combined C/G fraction from the peak sequences.
rng=np.random.default_rng(17)
with (root/'genome.fa').open('w') as fasta,(root/'genome.fa.fai').open('w') as index:
    for i in range(1,4):
        fasta.write(f'>chr{i}\n');offset=fasta.tell()
        fasta.write(''.join(rng.choice(list('ACGT'),100000))+'\n')
        index.write(f'chr{i}\t100000\t{offset}\t100000\t100001\n')
(root/'genes.gtf').write_text('chr2\ttest\tgene\t2001\t2400\t.\t+\t.\tgene_id "g2"; gene_name "g2";\n'
                             'chr1\ttest\tgene\t2001\t2400\t.\t+\t.\tgene_id "g1"; gene_name "g1";\n')
base = [binary,'regulatory','--input',str(root/'input.h5mu'),'--matches',str(root/'matches.h5ad'),
        '--fasta',str(root/'genome.fa'),'--gtf',str(root/'genes.gtf'),'--links','yes',
        '--threads','1','--seed','42','--write-analysis','no','--background-iterations','7',
        '--link-backgrounds','7','--link-pvalue','1']
def run(name, args, success=True, command=None):
    out=root/name
    p=subprocess.run((base if command is None else command)+['--out-dir',str(out)]+args,text=True,capture_output=True)
    if success:
        assert p.returncode==0,p.stderr
        return out,json.loads((out/'run_record.json').read_text())
    assert p.returncode!=0 and not out.exists(),p.stderr

compat=['--motif-compat','chromvar','--link-compat','signac']
a,ar=run('compat',compat)
b,br=run('repeat',compat)
# Compatibility must retain numeric bias bits, not round through display text.
assert np.array_equal(ad.read_h5ad(a/'peak_motifs.h5ad').obs['gc'].to_numpy(),gc)
single=['--motif-background','sequence','--motif-gc-denominator','all','--background-draw','chromvar',
        '--link-window','overlap','--link-detection','more','--link-sampler','signac','--link-rng','r',
        '--link-p-column','one-sided','--link-p-adjust','none','--link-trans','prefix','--link-min-peaks','2',
        '--rna-layer','X','--link-rna-normalization','none','--link-gene-order','annotation',
        '--link-gc-source','sequence']
c,cr=run('singles',single)
for path in ['backgrounds.tsv','tables/peak_gene_links.tsv']:
    assert (a/path).read_bytes()==(b/path).read_bytes()==(c/path).read_bytes()
for other in [b,c]:
    x,y=ad.read_h5ad(a/'motif_scores.h5ad'),ad.read_h5ad(other/'motif_scores.h5ad')
    assert np.array_equal(x.X.toarray(),y.X.toarray(),equal_nan=True)
table=pd.read_csv(a/'tables/peak_gene_links.tsv',sep='\t')
assert table.gene.iloc[0]=='g2' and 'padj' not in table.columns
params=ar['params'] if 'params' in ar else ar['parameters']
assert params['link_compatibility']['rng']=='r'
assert params['link_compatibility']['backgrounds']==7
assert params['link_compatibility']['pvalue_cutoff']==1
assert params['link_compatibility']['gc_source']=='sequence'
assert params['motif_compatibility']['precomputed_gc_precision']=='stored numeric values'
assert params['motif_compatibility']['iterations']==7
_,over=run('override',compat+['--link-window','midpoint','--link-p-column','two-sided',
                              '--link-p-adjust','bh','--background-draw','native'])
params=over['params'] if 'params' in over else over['parameters']
assert params['link_compatibility']['window']=='midpoint'
assert params['link_compatibility']['p_column']=='two-sided'
assert params['link_compatibility']['adjustment']=='bh'
assert params['motif_compatibility']['draw']=='native'
default_out,default=run('native',[])
params=default['params'] if 'params' in default else default['parameters']
assert 'motif_compatibility' not in params and 'link_compatibility' not in params
native_out,_=run('explicit_native',['--motif-compat','native','--link-compat','native'])
for path in ['backgrounds.tsv','tables/peak_gene_links.tsv']:
    assert (default_out/path).read_bytes()==(native_out/path).read_bytes()
run('bad_seed',compat+['--seed','2147483648'],success=False)
run('bad_rule',['--link-window','unknown'],success=False)
# The default link method may be spelled out; no other method exists.
spelled_out,_=run('link_method',['--link-method','correlation'])
assert (default_out/'tables/peak_gene_links.tsv').read_bytes()==(spelled_out/'tables/peak_gene_links.tsv').read_bytes()
run('bad_link_method',['--link-method','bma'],success=False)

# The workflow's chromVAR input has only observed peaks. Automatic selection
# must equal an independently subsetted input, including the scan's sequence
# background, while the output ATAC assay and the link input keep every peak.
excluded = [0, 31, 89]
keep = np.delete(np.arange(npk), excluded)
zero_counts = counts.copy(); zero_counts[:, excluded] = 0
zero_atac = atac.copy(); zero_atac.X = sparse.csr_matrix(zero_counts)
zero_atac.layers['counts'] = zero_atac.X.copy()
mu.MuData({'atac': zero_atac, 'rna': rna.copy()}).write_h5mu(root/'zero.h5mu')
mu.MuData({'atac': zero_atac[:, keep].copy(), 'rna': rna.copy()}).write_h5mu(root/'subset.h5mu')
ad.read_h5ad(root/'matches.h5ad')[keep, :].copy().write_h5ad(root/'subset_matches.h5ad')
(root/'small.jaspar').write_text('>m1 motif1\nA [ 8 1 1 1 8 1 1 1 ]\nC [ 1 8 1 1 1 8 1 1 ]\nG [ 1 1 8 1 1 1 8 1 ]\nT [ 1 1 1 8 1 1 1 8 ]\n')
for source in ['matches', 'jaspar']:
    commands = []
    for name in ['zero', 'subset']:
        cmd = base.copy()
        cmd[cmd.index('--input')+1] = str(root/(name+'.h5mu'))
        if source == 'matches':
            cmd[cmd.index('--matches')+1] = str(root/('matches.h5ad' if name=='zero' else 'subset_matches.h5ad'))
        else:
            idx = cmd.index('--matches'); cmd[idx:idx+2] = ['--motifs',str(root/'small.jaspar')]
        cmd[cmd.index('--links')+1] = 'no'
        cmd[cmd.index('--write-analysis')+1] = 'yes'
        commands.append(cmd)
    automatic, record = run('zero_'+source, compat, command=commands[0])
    manual, _ = run('subset_'+source, compat, command=commands[1])
    selection = record['results']['motif_peak_selection']
    assert selection['input_peaks']==npk and selection['retained_peaks']==len(keep)
    assert selection['excluded_zero_count_peaks']==[names[i] for i in excluded]
    assert (automatic/'backgrounds.tsv').read_bytes()==(manual/'backgrounds.tsv').read_bytes()
    for filename in ['peak_motifs.h5ad','motif_scores.h5ad']:
        x,y = ad.read_h5ad(automatic/filename),ad.read_h5ad(manual/filename)
        assert list(x.obs_names)==list(y.obs_names) and list(x.var_names)==list(y.var_names)
        assert np.array_equal(x.X.toarray(),y.X.toarray(),equal_nan=True)
    saved = mu.read_h5mu(automatic/'analysis.h5mu')
    assert list(saved.mod['atac'].var_names)==names
    assert np.array_equal(saved.mod['atac'].layers['counts'].toarray(),zero_counts)
    if source == 'matches':
        cmd=base.copy();cmd[cmd.index('--input')+1]=str(root/'zero.h5mu')
        z,_=run('zero_links',compat,command=cmd)
        full,_=run('zero_links_full_assay',['--link-compat','signac'],command=cmd)
        assert (z/'tables/peak_gene_links.tsv').read_bytes()==(full/'tables/peak_gene_links.tsv').read_bytes()
print('regulatory compatibility CLI checks passed')
