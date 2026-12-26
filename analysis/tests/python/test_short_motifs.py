"""Small end-to-end collection, summit validation and provenance checks."""
import sys,subprocess,pathlib,json
import numpy as np,anndata as ad,mudata as mu
from scipy import sparse
exe=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
out=pathlib.Path(__import__('tempfile').mkdtemp(prefix='run_',dir=out))
mu.set_options(pull_on_update=False)
seq='ACGT'*150
f=out/'ref.fa';f.write_text('>chr1\n'+seq+'\n');(out/'ref.fa.fai').write_text(f'chr1\t{len(seq)}\t6\t{len(seq)}\t{len(seq)+1}\n')
a=ad.AnnData(sparse.csr_matrix(np.ones((2,3),dtype=np.float32)),var=__import__('pandas').DataFrame(index=['chr1:0-501','chr1:10-511','chr1:20-521']))
a.layers['counts']=a.X;m=mu.MuData({'atac':a});m.obs=a.obs.copy();inp=out/'input.h5mu';m.write_h5mu(inp)
panel=out/'short.jaspar';panel.write_text('>M short\nA [100 0 0 0]\nC [0 100 0 0]\nG [0 0 100 0]\nT [0 0 0 100]\n')
def run(name,extra,ok=True):
 p=subprocess.run([str(exe),'regulatory','--input',str(inp),'--out-dir',str(out/name),'--fasta',str(f),'--scan-only','yes','--threads','1']+extra,text=True,capture_output=True)
 assert (p.returncode==0)==ok,(p.stdout,p.stderr)
 return out/name
for policy in ['strict','max-score','summit','cluster','summit-or-cluster']:
 dest=run(policy,['--motifs',str(panel),'--short-motif-policy',policy]);h=ad.read_h5ad(dest/'peak_motifs.h5ad')
 assert 'annotation_rule' in h.layers
 assert h.X.nnz==(0 if policy=='strict' else 3)
 r=json.load(open(dest/'run_record.json'));assert r['results']['scan']['short_motif_policy']==policy
 if policy in ['summit','cluster','summit-or-cluster']:assert (dest/'short_motif_nulls.tsv.gz').exists()
ids=out/'ids.txt';ids.write_text('MA0738.2\n')
dest=run('collection',['--motif-collection','jaspar2026-untrimmed','--motif-ids',str(ids)])
h=ad.read_h5ad(dest/'peak_motifs.h5ad');assert list(h.var_names)==['MA0738.1']
ref=json.load(open(dest/'run_record.json'))['results']['scan']['per_motif']['MA0738.1']['reference'];assert ref['swapped'] and ref['core_verified']
a.var_names=['chr1:0-500','chr1:10-510','chr1:20-520'];m=mu.MuData({'atac':a});m.obs=a.obs.copy();m.write_h5mu(inp)
run('missing_summits',['--motifs',str(panel),'--short-motif-policy','summit'],False)
s=out/'summits.bed';s.write_text('chr1\t250\t251\tchr1:0-500\nchr1\t260\t261\tchr1:10-510\nchr1\t270\t271\tchr1:20-520\n')
run('explicit_summits',['--motifs',str(panel),'--short-motif-policy','summit','--summits',str(s)])
s.write_text(s.read_text()+'chr1\t250\t251\tchr1:0-500\n')
run('duplicate_summits',['--motifs',str(panel),'--short-motif-policy','summit','--summits',str(s)],False)
print('short motif CLI and provenance checks passed')

# An attainable replacement remains ordinary PWM scanning even without summits.
ids.write_text('MA0738.2\n')
run('rescued_without_summits',['--motif-collection','jaspar2026-untrimmed','--motif-ids',str(ids),'--short-motif-policy','summit-or-cluster'])
