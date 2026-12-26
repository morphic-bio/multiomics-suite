"""ATAC positive controls: strand/boundary overlap, QC retention and fixed-budget identity."""
from pathlib import Path
import json,os,subprocess,sys
import anndata as ad,mudata as md,numpy as np,pandas as pd
from scipy import sparse
exe,out=sys.argv[1],Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
md.set_options(pull_on_update=False);rng=np.random.default_rng(2026);n=400
calls=['a']*80+['b']*80+['c']*20+['nt1']*110+['nt2']*110;cells=[f'cell{i}' for i in range(n)]
rna=ad.AnnData(sparse.csr_matrix(rng.poisson(5,(n,3)).astype('float32')),obs=pd.DataFrame(index=cells),var=pd.DataFrame(index=['A','B','G0']));rna.layers['counts']=rna.X.copy()
peaks=['a_hit','a_rare','a_left_touch','a_right_touch','b_hit','b_left_touch','b_right_touch','outside']
starts=[4990,4800,2990,5501,15999,13490,16000,100];ends=[5010,4820,3000,5511,16001,13499,16010,150]
y=rng.poisson(7,(n,len(peaks))).astype('float32');y[:80,0]=rng.poisson(1,80);y[80:160,4]=rng.poisson(1,80);y[:,1]=0;y[:4,1]=2
atac=ad.AnnData(sparse.csr_matrix(y),obs=pd.DataFrame(index=cells),var=pd.DataFrame({'chrom':['chr1']*7+['chr2'],'chromStart':starts,'chromEnd':ends},index=peaks));atac.layers['counts']=atac.X.copy()
guide=ad.AnnData(sparse.csr_matrix((n,6),dtype='float32'),obs=pd.DataFrame(index=cells),var=pd.DataFrame(index=['a','b','c','d','nt1','nt2']))
m=md.MuData({'rna':rna,'atac':atac,'guide':guide});m.obs=pd.DataFrame({'guide_call':calls},index=cells);m.write_h5mu(out/'input.h5mu')
(out/'guides.tsv').write_text('id\ttarget\tnon_targeting\na\tA\t0\nb\tB\t0\nc\tC\t0\nd\tD\t0\nnt1\tNT1\t1\nnt2\tNT2\t1\n');(out/'targets.tsv').write_text('target\tkind\nA\tdiscovery\nB\tdiscovery\nC\tdiscovery\nD\tdiscovery\nNT1\tnegative\nNT2\tnegative\n');(out/'chrom.sizes').write_text('chr1\t20000\nchr2\t10000\n')
(out/'genes.gtf').write_text('chr1\tfixture\tgene\t5001\t9000\t.\t+\t.\tgene_id "idA"; gene_name "A";\nchr1\tfixture\tgene\t5001\t9000\t.\t+\t.\tgene_id "idAduplicate"; gene_name "A";\nchr1\tfixture\tgene\t10001\t14000\t.\t-\t.\tgene_id "idB"; gene_name "B";\nchr2\tfixture\tgene\t7001\t8000\t.\t+\t.\tgene_id "idD"; gene_name "D";\n')
common=[exe,'association','--input',str(out/'input.h5mu'),'--guides',str(out/'guides.tsv'),'--targets',str(out/'targets.tsv'),'--moi','low','--threads','1','--seed','7']
annotation=['--gtf',str(out/'genes.gtf'),'--chrom-sizes',str(out/'chrom.sizes')]
def run(name,extra=(),error=None):
 p=subprocess.run(common+['--out-dir',str(out/name)]+list(extra),capture_output=True,text=True)
 if error:
  assert p.returncode!=0 and error in p.stderr,(p.returncode,p.stderr);return
 assert p.returncode==0,p.stderr
 return json.loads((out/name/'run_record.json').read_text())
legacy=run('legacy');none=run('explicit_none',['--atac-positive-controls','none'])
assert list(legacy['results']['tests'])==['association_rna','association_rna_positive','association_atac']
for t in legacy['results']['tests']:
 assert (out/'legacy'/t/'tables'/f'{t}.tsv').read_bytes()==(out/'explicit_none'/t/'tables'/f'{t}.tsv').read_bytes()
rec=run('promoter',['--atac-positive-controls','promoter',*annotation]);r=rec['results'];par=rec['params']['resolved']
assert list(r['tests'])==['association_rna','association_rna_positive','association_atac','association_atac_positive']
assert (out/'promoter/pairs/atac_positive.tsv').read_text()=='feature\ttarget\tkind\na_hit\tA\tpositive\na_rare\tA\tpositive\nb_hit\tB\tpositive\n'
w=pd.read_csv(out/'promoter/pairs/atac_promoters.tsv',sep='\t');assert list(w.loc[w.target=='A','start'])==[3000,3000] and list(w.loc[w.target=='A','end'])==[5501,5501]
assert tuple(w.loc[w.target=='B',['start','end','tss']].iloc[0])==(13499,16000,13999)
assert r['positive_controls']['atac_targets_without_annotation']==['C']
assert r['positive_controls']['atac_targets_without_overlapping_peak']==['D']
assert r['positive_controls']['atac_promoter_peaks_per_target']=={'A':2,'B':1,'C':0,'D':0}
positive=r['tests']['association_atac_positive'];assert positive['fixed_budgets'] and positive['pairs_requested']==3 and positive['pairs_tested']==2 and positive['pairs_failed']==1
for flag,value in [('--sequential-screen','no'),('--early-stop-p','0'),('--approximation','no')]:assert positive['argv'][positive['argv'].index(flag)+1]==value
rows=pd.read_csv(positive['table'],sep='\t');assert rows.loc[rows.feature_id=='a_rare','fit_status'].item()=='failed_pair_qc'
assert (rows.loc[rows.test_valid,'mean_ratio_log2']<0).all() and (rows.loc[rows.test_valid,'p_adj_bh']<=.1).all()
main=r['tests']['association_atac'];assert main['pairs_left_out']==2
mr=pd.read_csv(main['table'],sep='\t');assert not (((mr.target=='A')&(mr.feature_id=='a_hit'))|((mr.target=='B')&(mr.feature_id=='b_hit'))).any()
assert ((mr.target=='B')&(mr.feature_id=='a_hit')).any()
argv=list(positive['argv']);argv[argv.index('--out-dir')+1]=str(out/'by_hand');subprocess.run([exe,*argv],check=True,capture_output=True)
assert (out/'by_hand/tables/association_atac_positive.tsv').read_bytes()==Path(positive['table']).read_bytes()
# RNA scientific tables do not change when the independent ATAC positive family is requested.
for t in ['association_rna','association_rna_positive']:assert (out/'legacy'/t/'tables'/f'{t}.tsv').read_bytes()==(out/'promoter'/t/'tables'/f'{t}.tsv').read_bytes()
run('missing_annotation',['--atac-positive-controls','promoter'],'needs --gtf and --chrom-sizes')
run('no_atac',['--atac-positive-controls','promoter',*annotation,'--modalities','rna'],'needs the atac modality')
run('bad_mode',['--atac-positive-controls','all'],'must be none or promoter')
run('unused_annotation',annotation,'need --atac-positive-controls promoter')
print('ATAC promoter controls: overlap, strand, fixed budgets, family split, failed-QC rows and legacy/RNA identity pass')
