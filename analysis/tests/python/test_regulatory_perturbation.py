"""Round-trip, arithmetic oracle, and validation of native Phase 5/6 commands."""
import json
import os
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
if "MSA_REGULATORY_TEST_PARENT" in os.environ:
    root = pathlib.Path(os.environ["MSA_REGULATORY_TEST_PARENT"]) / root.name
elif root.exists():
    shutil.rmtree(root)
root.mkdir(parents=True)
rng = np.random.default_rng(42)
n, p, q = 40, 120, 8
cells = pd.Index([f'c{i}' for i in range(n)])
peaks = pd.Index([f'chr1:{i*100}-{i*100+80}' for i in range(p)])
counts = rng.poisson(3, (n,p)).astype('float32')
hits = (rng.random((p,q)) < .2).astype('float32')
hits[:, -1] = 0
atac = ad.AnnData(sparse.csr_matrix(counts), obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=peaks))
atac.layers['counts'] = atac.X.copy()
rna = ad.AnnData(sparse.csr_matrix(rng.poisson(2, (n,100)).astype('float32')),
                 obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=[f'g{j}' for j in range(100)]))
rna.layers['counts'] = rna.X.copy()
rna.obs['rna_only']='preserved'
rna.obsm['X_test'] = rng.normal(size=(n,3))
m = mu.MuData({'rna': rna, 'atac': atac})
m.obs['target'] = ['NT']*20+['A']*20
m.obs['cluster'] = (['one']*10+['two']*10)*2
m.obs['marker_group']=['keep_a']*10+['keep_b']*10+['outside']*20
m.write(root/'input.h5mu')
match = ad.AnnData(sparse.csr_matrix(hits), obs=pd.DataFrame({'gc': rng.uniform(.3,.7,p)}, index=peaks),
                  var=pd.DataFrame({'motif_name':[f'TF{j}' for j in range(q)]}, index=[f'M{j}' for j in range(q)]))
match.write(root/'matches.h5ad')
bg = rng.integers(0,p,(p,12))
np.savetxt(root/'backgrounds.tsv',bg,fmt='%d',delimiter='\t')
cmd = [binary,'regulatory','--input',str(root/'input.h5mu'),'--matches',str(root/'matches.h5ad'),
       '--backgrounds',str(root/'backgrounds.tsv'),'--threads','2','--group-column','marker_group','--marker-groups','keep_a,keep_b','--out-dir',str(root/'regulatory')]
subprocess.run(cmd, check=True)
z = ad.read_h5ad(root/'regulatory/motif_scores.h5ad')
assert json.loads((root/'regulatory/run_record.json').read_text())['results']['marker_cells_included']==20
assert json.loads((root/'regulatory/run_record.json').read_text())['threads']==2
assert set(pd.read_csv(root/'regulatory/tables/motif_markers.tsv',sep='\t')['group'])=={'keep_a','keep_b'}
expectation = counts.sum(axis=0,dtype='float64')/counts.sum(dtype='float64')
depth = counts.sum(axis=1,dtype='float64')
for j in range(q-1):
    idx = np.flatnonzero(hits[:,j])
    expected = expectation[idx].sum()*depth
    raw = counts[:,idx].sum(axis=1,dtype='float64')/expected-1
    sampled = np.stack([counts[:,bg[idx,b]].sum(axis=1,dtype='float64')/(expectation[bg[idx,b]].sum()*depth)-1 for b in range(bg.shape[1])])
    dev = raw-sampled.mean(axis=0)
    np.testing.assert_allclose(z.layers['deviations'][:,j].toarray().ravel(),dev,rtol=2e-6,atol=1e-7)
    np.testing.assert_allclose(z.X[:,j].toarray().ravel(),dev/sampled.std(axis=0,ddof=1),rtol=2e-6,atol=1e-6)
assert np.isnan(z.X[:,-1].toarray()).all()
# Exercise the explicit finite-cell policy and preserve unscorable rows as invalid.
finite_cmd=cmd.copy();finite_cmd[-1]=str(root/'finite_markers')
subprocess.run(finite_cmd+['--marker-missing','finite','--marker-min-cells','3'],check=True)
finite=pd.read_csv(root/'finite_markers/tables/motif_markers.tsv',sep='\t')
assert len(finite)==2*q
assert finite.loc[finite.feature=='M7','pval'].isna().all()
assert (~finite.loc[finite.feature=='M7','test_valid']).all()
from scipy.stats import mannwhitneyu
scores=z.X.toarray()
for row in finite.itertuples():
    if not row.test_valid: continue
    j=int(row.feature[1:]);a=scores[:10,j];b=scores[10:20,j]
    if row.group=='keep_b': a,b=b,a
    a=a[np.isfinite(a)];b=b[np.isfinite(b)]
    expected=mannwhitneyu(a,b,alternative='two-sided',method='asymptotic',use_continuity=True).pvalue
    np.testing.assert_allclose(row.pval,expected,rtol=1e-5,atol=1e-7)
    assert row.n_group==len(a) and row.n_rest==len(b)
updated=mu.read(root/'regulatory/analysis.h5mu')
assert list(updated.mod)==['rna','atac','motif']
assert updated['motif'].obs_names.equals(cells)
(root/'sets.gmt').write_text('test\tfixture\tg0\tg1\n')
(root/'controls.gmt').write_text('test\tfixture\tg2\tg3\n')
(root/'cycle.gmt').write_text('S\tfixture\tg0\tg1\nG2M\tfixture\tg2\tg3\n')
subprocess.run([binary,'perturbation','--input',str(root/'input.h5mu'),'--out-dir',str(root/'perturbation'),
 '--gene-sets',str(root/'sets.gmt'),'--control-sets',str(root/'controls.gmt'),'--cell-cycle',str(root/'cycle.gmt'),
 '--module-bins','4','--module-controls','3','--target-column','target','--embedding','X_test','--pcs','3',
 '--neighbors','5','--threads','2','--effect-cluster','cluster'],check=True)
updated=mu.read(root/'perturbation/analysis.h5mu')
assert json.loads((root/'perturbation/run_record.json').read_text())['threads']==2
raw=rna.X.toarray().astype('float64');log=np.log1p(raw/raw.sum(axis=1,keepdims=True)*1e4)
np.testing.assert_allclose(updated.obs['module_test'],log[:,:2].mean(axis=1)-log[:,2:4].mean(axis=1),atol=5e-7)
assert (updated.obs['mixscape_class.global'].iloc[:20]=='NT').all()
assert (updated['rna'].obs['rna_only']=='preserved').all()
assert set(updated.obs['Phase']).issubset({'S','G2M','G1','Undecided'})
effect=pd.read_csv(root/'perturbation/tables/rna_perturbation_effects.tsv',sep='\t')
assert set(effect.stratum)=={'one','two'}
assert (effect.n_target==10).all() and (effect.n_control==10).all()
# Effect tables. Default (the set named none): Seurat 5's thresholds and fold change and a floor of
# ten detecting cells; untested genes are not listed.
record=json.loads((root/'perturbation/run_record.json').read_text())
lr='rapidglm' in json.loads(subprocess.run([binary,'--version'],capture_output=True,text=True,check=True).stdout)['dependencies']
keys=('effect_compat','effect_min_pct','effect_min_feature_cells','effect_logfc','effect_fold_change')
v4,v5='log2(mean(expm1)+1) difference','log2((sum(expm1(x))+1)/n) difference'
assert [record['params'][k] for k in keys+('effect_atac_test','effect_atac_min_pct','effect_atac_min_feature_cells')]==[
    'none',.01,10,.1,v5,'lr',.05,3]
for key in ('effect_pct_round','effect_continuity','effect_min_group_cells','effect_atac_depth','effect_atac_fold_change',
            'effect_compat_reference','effect_compat_not_reproduced'):
    assert key not in record['params'],key  # written only when one of the options is given
def bh(pv,family):
    order=np.argsort(pv,kind='stable');out=np.empty(len(pv));run=1.
    for r in range(len(pv)-1,-1,-1):
        run=min(run,pv[order[r]]*family/(r+1));out[order[r]]=run
    return out
def expected_effects(a,b,min_pct,min_cells,logfc,new_fold,continuity=False):
    rows=[];family=0
    for j in range(rna.n_vars):
        x,y=log[a,j],log[b,j];k=max((x>0).sum(),(y>0).sum())
        fc=(np.log2((np.expm1(x).sum()+1)/len(a))-np.log2((np.expm1(y).sum()+1)/len(b)) if new_fold else
            np.log2(np.expm1(x).mean()+1)-np.log2(np.expm1(y).mean()+1))
        assert logfc==0 or abs(abs(fc)-logfc)>1e-5  # the fixture has no gene at the threshold
        if max((x>0).mean(),(y>0).mean())<min_pct or k<min_cells: continue
        family+=1  # a gene under the fold-change threshold stays in the BH family with P=1
        if abs(fc)<logfc: continue
        rows.append((f'g{j}',fc,mannwhitneyu(x,y,alternative='two-sided',method='asymptotic',use_continuity=continuity).pvalue,
                     (x>0).mean(),(y>0).mean()))
    t=pd.DataFrame(rows,columns=['feature','effect','pval','pct_target','pct_control']).set_index('feature')
    t['padj']=bh(t.pval.to_numpy(),family);t['padj_bonferroni']=np.minimum(1,t.pval*rna.n_vars)
    return t,family
strata={'one':(np.arange(20,30),np.arange(0,10)),'two':(np.arange(30,40),np.arange(10,20))}
def check_effects(table,record,min_pct,min_cells,logfc,new_fold,continuity=False):
    per=record['results']['effects']['rna']['per_comparison']
    assert per['stratum']==['one','two'] and per['target']==['A','A']
    for i,(name,(a,b)) in enumerate(strata.items()):
        got=table[table.stratum==name].set_index('feature');want,family=expected_effects(a,b,min_pct,min_cells,logfc,new_fold,continuity)
        assert set(got.index)==set(want.index)
        for column in want.columns:
            np.testing.assert_allclose(got.loc[want.index,column],want[column],rtol=2e-5,atol=2e-6)
        assert (np.diff(got.z)<=0).all()
        assert per['tested'][i]==len(got) and per['bh_family'][i]==family==len(got)+per['dropped_logfc'][i]
        assert per['dropped_min_pct'][i]+per['dropped_min_feature_cells'][i]+family==rna.n_vars
        assert per['called_bh_0_05'][i]==(got.padj<.05).sum() and per['called_bonferroni_0_05'][i]==(got.padj_bonferroni<.05).sum()
    return len(table)
assert 0<check_effects(effect,record,.01,10,.1,True)<2*rna.n_vars
peak_effect=pd.read_csv(root/'perturbation/tables/atac_perturbation_effects.tsv',sep='\t')
assert list(peak_effect.columns[-5:])==['coefficient','standard_error','statistic','test_valid','fit_status']
assert list(peak_effect.columns[:15])==list(effect.columns)
assert record['results']['effects']['atac']['logfc']=='not applied to accessibility'
def run_effects(name,*options):
    subprocess.run([binary,'perturbation','--input',str(root/'input.h5mu'),'--out-dir',str(root/name),
     '--target-column','target','--embedding','X_test','--pcs','3','--neighbors','5','--threads','2',
     '--effect-cluster','cluster','--write-analysis','no',*options],check=True)
    return (pd.read_csv(root/name/'tables/rna_perturbation_effects.tsv',sep='\t'),
            pd.read_csv(root/name/'tables/atac_perturbation_effects.tsv',sep='\t'),
            json.loads((root/name/'run_record.json').read_text()))
# The earlier tables through explicit options: every feature, the Seurat 4 fold change, BH over all features.
# (--effect-ties all and --effect-atac-fold-change mean-diff are spelled out since the Seurat sets hold the tie term
# of FindMarkers' test and the accessibility options.)
all_genes,all_peaks,record=run_effects('effects_earlier','--effect-compat','seurat4','--effect-min-pct','0',
                                       '--effect-min-feature-cells','0','--effect-logfc','0','--effect-pct-round','none',
                                       '--effect-continuity','no','--effect-ties','all','--effect-min-group-cells','5',
                                       '--effect-atac-test','wilcoxon','--effect-atac-fold-change','mean-diff')
assert check_effects(all_genes,record,0,0,0,False)==2*rna.n_vars and len(all_peaks)==2*p
assert record['results']['effects']['atac']['effect']=='normalized mean difference' and record['params']['effect_atac_logfc']==0
assert (all_peaks.fit_status=='ok').all() and all_peaks.coefficient.isna().all() and (all_peaks.statistic==all_peaks.z).all()
assert [record['params'][k] for k in ('effect_atac_test','effect_atac_min_pct','effect_atac_min_feature_cells')]==['wilcoxon',0,0]
# Mixscape does not depend on the effect options.
for name in ('mixscape_models.tsv','mixscape_markers.tsv'):
    assert (root/'effects_earlier/tables'/name).read_bytes()==(root/'perturbation/tables'/name).read_bytes()
previous=pd.read_csv(root/'perturbation/tables/cells.tsv',sep='\t');now=pd.read_csv(root/'effects_earlier/tables/cells.tsv',sep='\t')
for column in now.columns: assert now[column].equals(previous[column])  # the first run also has module and cycle scores
# The Seurat sets: FindMarkers' thresholds and fold change, no cell floor, the continuity correction
# (the fractions of this fixture are tenths, which rounding leaves); single options over a set. The
# BH family keeps the genes under the fold-change threshold.
# The sets also hold the tie term of FindMarkers' test (--effect-ties below-largest) and the accessibility options
# (Wilcoxon on the log-TF-IDF values, Signac's fold change, the set's thresholds). The expected P values here are
# scipy's, with every tie group in the term, and the default accessibility table is the LR one: both are asked for
# by single options (LR_PEAKS, --effect-ties all), and the sets alone are checked for their rows and records.
LR_PEAKS=('--effect-atac-test','lr','--effect-atac-min-pct','0.05','--effect-atac-min-feature-cells','3','--effect-atac-logfc','0',
          '--effect-atac-fold-change','mean-diff')
genes4,peaks4,record=run_effects('effects_seurat4','--effect-compat','seurat4','--effect-ties','all',*LR_PEAKS)
assert [record['params'][k] for k in keys]==['seurat4',.1,0,.25,v4]
assert [record['params'][k] for k in ('effect_pct_round','effect_continuity','effect_min_group_cells')]==['3',True,3]
assert 0<check_effects(genes4,record,.1,0,.25,False,True)<2*rna.n_vars
genes5,peaks5,record=run_effects('effects_seurat5','--effect-compat','seurat5','--effect-ties','all',*LR_PEAKS)
assert [record['params'][k] for k in keys]==['seurat5',.01,0,.1,v5]
assert 'FindMarkers' in record['params']['effect_compat_reference']
assert sum('this run was given' in x for x in record['params']['effect_compat_not_reproduced'])==6  # ties and five accessibility options
assert len(effect)<check_effects(genes5,record,.01,0,.1,True,True)<2*rna.n_vars
set5,set5_peaks,record=run_effects('effects_seurat5_set','--effect-compat','seurat5')
assert not any('this run was given' in x for x in record['params']['effect_compat_not_reproduced'])
assert [record['params'][k] for k in ('effect_ties','effect_atac_test','effect_atac_min_pct','effect_atac_min_feature_cells','effect_atac_logfc',
                                      'effect_atac_fold_change')]==['below-largest','wilcoxon',.01,0,.1,'signac']
assert set(zip(set5.stratum,set5.feature))==set(zip(genes5.stratum,genes5.feature))  # the tie term moves P values, not rows
merged=set5.merge(genes5,on=['stratum','feature'],suffixes=('','_all'))
assert (merged.pval>=merged.pval_all).all() and (merged.effect==merged.effect_all).all()  # a smaller tie term: a larger variance
assert set5_peaks.coefficient.isna().all() and (set5_peaks.fit_status=='ok').all() and (set5_peaks.effect.abs()>=.1).all()
assert 'Signac' in record['results']['effects']['atac']['effect'] and record['results']['effects']['atac']['logfc']==.1
own,_,record=run_effects('effects_no_floor','--effect-min-feature-cells','0')
assert [record['params'][k] for k in keys]==['none',.01,0,.1,v5] and record['params']['effect_atac_min_feature_cells']==3
assert len(effect)<check_effects(own,record,.01,0,.1,True)<2*rna.n_vars
assert set(zip(own.stratum,own.feature))==set(zip(genes5.stratum,genes5.feature))  # the same rows, another P
over,_,record=run_effects('effects_override','--effect-logfc','0.5','--effect-min-feature-cells','9','--effect-min-pct','0.95',
                          '--effect-atac-test','wilcoxon')
check_effects(over,record,.95,9,.5,True)
# The Wilcoxon test of accessibility takes the floors of the Wilcoxon tests unless its own are given.
assert [record['params'][k] for k in ('effect_atac_min_pct','effect_atac_min_feature_cells')]==[.95,9]
if lr:  # the LR test of accessibility under none (5% floor, three cells), and under a Seurat set by its single options
    assert peak_effect.test_valid.all() and set(peak_effect.fit_status)<={'converged','separation_limit'}
    np.testing.assert_allclose(peak_effect.z.abs(),np.sqrt(peak_effect.statistic),rtol=1e-12)
    assert peaks4.equals(peak_effect) and peaks5.equals(peak_effect)
for bad in (['--effect-compat','seurat3'],['--effect-atac-test','mast'],['--effect-min-pct','2'],['--effect-logfc','-1'],
            ['--effect-atac-min-feature-cells','-1']):
    assert subprocess.run([binary,'perturbation','--input',str(root/'input.h5mu'),'--out-dir',str(root/'effects_bad'),
     '--target-column','target',*bad],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL).returncode!=0
# Mixscape options that follow Seurat's RunMixscape: resolved and recorded only when given; the default record and
# model table are those of earlier builds.
def run_mixscape(name,*options,ok=True):
    done=subprocess.run([binary,'perturbation','--input',str(root/'input.h5mu'),'--out-dir',str(root/name),'--target-column','target',
     '--embedding','X_test','--pcs','3','--neighbors','5','--threads','2','--effects','no','--write-analysis','no',*options],
     capture_output=True,text=True)
    assert (done.returncode==0)==ok,(name,done.stderr[-1500:])
    if not ok: return done.stderr
    return json.loads((root/name/'run_record.json').read_text()),pd.read_csv(root/name/'tables/mixscape_models.tsv',sep='\t')
mixscape_keys=('mixscape_compat','mixscape_em_start','mixscape_em_at_cap','mixscape_lda_genes','mixscape_compat_reference','mixscape_compat_not_reproduced')
plain_record,plain_models=run_mixscape('mixscape_plain')
for key in mixscape_keys: assert key not in plain_record['params'],key
assert 'em_fits_at_cap' not in plain_models.columns and '0.25,0.5,0.75' in plain_record['results']['mixscape']['em_initialization']
compat_record,compat_models=run_mixscape('mixscape_seurat5','--mixscape-compat','seurat5')
assert [compat_record['params'][k] for k in mixscape_keys[:4]]==['seurat5','r','classify','class']
assert (root/'mixscape_seurat5/tables/mixscape_lda_genes.tsv').read_text()=='target\tgene\n'  # no class has differential genes here
assert not (root/'mixscape_plain/tables/mixscape_lda_genes.tsv').exists()
assert 'RunMixscape' in compat_record['params']['mixscape_compat_reference'] and 'CalcPerturbSig' in compat_record['params']['mixscape_compat_reference']
# The value also sets the embedding, its components and the neighbours (X_pca, 15, 20), which this fixture gives itself
# (--embedding X_test --pcs 3 --neighbors 5): the record names the three and nothing else.
given=[x for x in compat_record['params']['mixscape_compat_not_reproduced'] if 'this run was given' in x]
assert len(given)==3 and all(any(o in x for x in given) for o in ('--embedding X_test','--pcs 3','--neighbors 5')),given
assert [compat_record['params'][k] for k in ('mixscape_de_test','signature_features','embedding')]==['seurat5','variable','X_test']
assert compat_record['params']['mixscape_compat_sets']=={'embedding':'X_pca','pcs':15,'neighbors':20,'signature_features':'variable','min_de_genes':5,
    'min_cells':5,'iterations':10,'logfc':.25,'de_pvalue':.05,'mixscape_de_test':'seurat5','mixscape_em_start':'r','mixscape_em_at_cap':'classify',
    'mixscape_lda_genes':'class','lda_pcs':10}
assert 'em_fits_at_cap' in compat_models.columns and '0.41640' in compat_record['results']['mixscape']['em_initialization']
assert compat_models.drop(columns='em_fits_at_cap').equals(plain_models)  # no target of this fixture has differential genes
single_record,single_models=run_mixscape('mixscape_single','--mixscape-em-start','r')
assert [single_record['params'][k] for k in mixscape_keys[:4]]==['none','r','unclassified','target'] and 'mixscape_compat_reference' not in single_record['params']
assert 'em_fits_at_cap' not in single_models.columns
over_record,_=run_mixscape('mixscape_override','--mixscape-compat','seurat5','--mixscape-em-at-cap','unclassified','--mixscape-lda-genes','target')
assert any('--mixscape-em-at-cap unclassified' in x for x in over_record['params']['mixscape_compat_not_reproduced'])
assert any('--mixscape-lda-genes target' in x for x in over_record['params']['mixscape_compat_not_reproduced'])
assert not (root/'mixscape_override/tables/mixscape_lda_genes.tsv').exists()
for bad,message in ((['--mixscape-compat','seurat4'],'--mixscape-compat must be none or seurat5'),
                    (['--mixscape-em-start','random'],'--mixscape-em-start must be three or r'),
                    (['--mixscape-em-at-cap','np'],'--mixscape-em-at-cap must be unclassified or classify'),
                    (['--mixscape-lda-genes','all'],'--mixscape-lda-genes must be target or class'),
                    (['--signature-features','hvg'],'--signature-features must be de, variable or all'),
                    (['--mixscape-de-test','seurat4'],'--mixscape-de-test must be suite or seurat5'),
                    (['--mixscape-compat','seurat5','--mixscape','no','--gene-sets',str(root/'sets.gmt')],'need Mixscape')):
    assert message in run_mixscape('mixscape_bad',*bad,ok=False),bad
# Protein: Wilcoxon on per-cell CLR; the effect is the CLR mean difference and its threshold is in log2 units.
adt=rng.poisson(20,(n,12)).astype('float32');adt[20:,:2]*=2;adt[:,11]=0;adt[20:22,11]=1
protein=ad.AnnData(sparse.csr_matrix(adt),obs=pd.DataFrame(index=cells),var=pd.DataFrame(index=[f'ab{j}' for j in range(12)]))
protein.layers['counts']=protein.X.copy()
with_protein=mu.MuData({'rna':rna,'atac':atac,'protein':protein});with_protein.obs['target']=['NT']*20+['A']*20
with_protein.write(root/'input_protein.h5mu')
clr=np.log1p(adt/np.exp(np.log1p(adt.astype('float64')).sum(axis=1,keepdims=True)/12))
difference=clr[20:].mean(axis=0)-clr[:20].mean(axis=0)
def protein_effects(name,keep,family,*options):
    subprocess.run([binary,'perturbation','--input',str(root/'input_protein.h5mu'),'--out-dir',str(root/name),'--target-column','target',
     '--mixscape','no','--effects','yes','--effect-modalities','protein','--write-analysis','no',*options],check=True)
    got=pd.read_csv(root/name/'tables/protein_perturbation_effects.tsv',sep='\t').set_index('feature');names=[f'ab{j}' for j in keep]
    assert sorted(got.index)==sorted(names)
    want=np.array([mannwhitneyu(clr[20:,j],clr[:20,j],alternative='two-sided',method='asymptotic',use_continuity=False).pvalue for j in keep])
    np.testing.assert_allclose(got.loc[names,'effect'],difference[keep],rtol=2e-5,atol=2e-6)
    np.testing.assert_allclose(got.loc[names,'pval'],want,rtol=1e-9)
    np.testing.assert_allclose(got.loc[names,'padj'],bh(want,family),rtol=1e-9)
    np.testing.assert_allclose(got.loc[names,'padj_bonferroni'],np.minimum(1,want*12),rtol=1e-9)
    return json.loads((root/name/'run_record.json').read_text())['results']['effects']['protein']['per_comparison']
# seurat5: ab11 is seen in two target cells and falls to the cell floor; the antibodies under
# |effect|/ln 2 = 0.1 stay in the BH family of eleven. Without the floor ab11 joins the family.
keep=[j for j in range(11) if abs(difference[j])/np.log(2)>=.1]
assert 2<=len(keep)<11 and abs(difference[11])/np.log(2)<.1
per=protein_effects('effects_protein',keep,11)
assert per['dropped_min_feature_cells']==[1] and per['dropped_logfc']==[11-len(keep)] and per['bh_family']==[11]
per=protein_effects('effects_protein_no_floor',keep,12,'--effect-min-feature-cells','0')
assert per['dropped_min_feature_cells']==[0] and per['dropped_logfc']==[12-len(keep)] and per['bh_family']==[12]
sig=updated['perturbation']; neigh=sig.obsm['control_neighbor_indices'].astype(int)
assert ((neigh>=0)&(neigh<20)).all()
for j,g in enumerate(sig.var_names):
    k=rna.var_names.get_loc(g)
    np.testing.assert_allclose(sig.X[:,j].toarray().ravel(),np.log1p(np.expm1(log[neigh,k]).mean(axis=1))-log[:,k],atol=5e-7)
# Refuse positional joins and reusing an output directory.
assert subprocess.run(cmd,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL).returncode != 0
match=match[::-1].copy();match.write(root/'bad_matches.h5ad')
cmd[cmd.index('--matches')+1]=str(root/'bad_matches.h5ad');cmd[-1]=str(root/'bad_order')
assert subprocess.run(cmd,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL).returncode != 0
print('Phase 5/6 arithmetic, labels, missingness, and h5mu round trips passed')

# A malformed coordinate must fail instead of silently truncating an integer token.
(root/'genome.fa').write_text('>chr1\n'+'ACGT'*3000+'\n')
(root/'genome.fa.fai').write_text('chr1\t12000\t6\t12000\t12001\n')
bad=m.copy();bad['atac'].var_names=[peaks[0]+'oops']+list(peaks[1:]);bad.write(root/'bad_coordinates.h5mu')
match=ad.read_h5ad(root/'matches.h5ad');match.obs_names=bad['atac'].var_names;match.write(root/'bad_coordinate_matches.h5ad')
result=subprocess.run([binary,'regulatory','--input',str(root/'bad_coordinates.h5mu'),
 '--matches',str(root/'bad_coordinate_matches.h5ad'),'--fasta',str(root/'genome.fa'),
 '--out-dir',str(root/'bad_coordinates')],capture_output=True,text=True)
assert result.returncode!=0 and 'invalid peak interval coordinate' in result.stderr

# Peak-gene links. With --link-min-correlation 0 --link-pvalue 1 every cis pair is tested and returned;
# the table does not depend on the thread count.
(root/'link_genome.fa').write_text('>chr1\n'+'ACGT'*3000+'\n>chr2\n'+'ACGT'*3000+'\n')
(root/'link_genome.fa.fai').write_text('chr1\t12000\t6\t12000\t12001\nchr2\t12000\t12013\t12000\t12001\n')
link_peaks=[f'chr{1+i%2}:{i//2*100}-{i//2*100+80}' for i in range(p)]
linked=m.copy();linked['atac'].var_names=link_peaks;linked.write(root/'link_input.h5mu')
match=ad.read_h5ad(root/'matches.h5ad');match.obs_names=link_peaks;match.write(root/'link_matches.h5ad')
(root/'link_genes.gtf').write_text(''.join(
 f'chr{1+j%2}\tfixture\tgene\t{1+j*500}\t{400+j*500}\t.\t{"+-"[j%3==0]}\t.\tgene_id "g{j}"; gene_name "g{j}";\n' for j in range(20)))
def run_links(name,threads,*options):
    subprocess.run([binary,'regulatory','--input',str(root/'link_input.h5mu'),'--matches',str(root/'link_matches.h5ad'),
     '--backgrounds',str(root/'backgrounds.tsv'),'--fasta',str(root/'link_genome.fa'),'--gtf',str(root/'link_genes.gtf'),
     '--links','yes','--write-analysis','no','--threads',threads,'--out-dir',str(root/name),*options],check=True)
    return (root/name/'tables/peak_gene_links.tsv').read_bytes(), json.loads((root/name/'run_record.json').read_text())
every_pair=('--link-min-correlation','0','--link-pvalue','1')
link_tables=[run_links(f'links_{threads}',threads,*every_pair)[0] for threads in ('1','4')]
links=pd.read_csv(root/'links_1/tables/peak_gene_links.tsv',sep='\t')
assert len(links)==20*p//2 and (links.status=='ok').all() and (links.background_count==p//2).all()
assert link_tables[0]==link_tables[1]
# The default is Signac's rule: |correlation| > 0.05 and one-sided P (pval / 2) < 0.05. With fewer
# backgrounds than candidate peaks the background is a seeded draw, so a returned row equals the
# every-pair row only if a peak's background does not depend on which pairs are tested.
few=('--link-backgrounds','25')
every_bytes,every_record=run_links('links_every','2',*few,*every_pair)
default_bytes,record=run_links('links_default_1','1',*few)
assert default_bytes==run_links('links_default_4','4',*few)[0]
every=pd.read_csv(root/'links_every/tables/peak_gene_links.tsv',sep='\t')
default=pd.read_csv(root/'links_default_1/tables/peak_gene_links.tsv',sep='\t')
assert (every.background_count==25).all() and (every.link==np.arange(len(every))).all()
screen=every.correlation.abs()>.05
rule=screen&(every.pval/2<.05)
assert 0<rule.sum()<screen.sum()<len(every)
assert list(default.link)==list(every.link[rule])
def rows(data):  # link -> the row's text without padj
    lines=[line.split('\t') for line in data.decode().splitlines()]
    column=lines[0].index('padj')
    return {line[0]:line[:column]+line[column+1:] for line in lines[1:]}
every_rows,default_rows=rows(every_bytes),rows(default_bytes)
assert all(default_rows[link]==every_rows[link] for link in default_rows)
# padj: BH over every correlated pair, from the two-sided pval, a pair below the cutoff counting as 1.
results=record['results']
family=results['link_bh_family_size']
pvalue=np.where(screen,every.pval,1.);order=np.argsort(pvalue)
adjusted=np.empty(family);adjusted[order]=np.minimum.accumulate((pvalue[order]*family/np.arange(1,family+1))[::-1])[::-1]
np.testing.assert_allclose(default.padj,np.minimum(adjusted,1)[rule],rtol=1e-6)
assert (default.padj.to_numpy()>=every.padj[rule].to_numpy()*(1-1e-6)).all()
assert family==len(every)==results['link_pairs_correlated']==every_record['results']['link_bh_family_size']
assert results['link_pairs_passing_min_correlation']==screen.sum()==results['link_tested_pairs']
assert results['link_pairs_returned']==len(default)==rule.sum()
assert record['params']['link_min_correlation']==.05 and record['params']['link_pvalue']==.05
assert every_record['params']['link_min_correlation']==0 and every_record['params']['link_pvalue']==1
assert every_record['results']['link_pairs_returned']==len(every)==every_record['results']['link_pairs_passing_min_correlation']
refused=subprocess.run([binary,'regulatory','--input',str(root/'link_input.h5mu'),'--matches',str(root/'link_matches.h5ad'),
 '--fasta',str(root/'link_genome.fa'),'--gtf',str(root/'link_genes.gtf'),'--links','yes','--link-pvalue','0',
 '--out-dir',str(root/'links_bad')],capture_output=True,text=True)
assert refused.returncode!=0 and '--link-pvalue in (0, 1]' in refused.stderr, refused.stderr

# --unlabelled-cells: cells with an empty or missing target label stop the run by default, and are
# left out (and counted) with drop.
gap = mu.read(root/'input.h5mu')
gap.obs['target_gap'] = pd.Categorical(['NT']*18 + [np.nan]*2 + ['A']*18 + ['']*2)
gap.write(root/'input_gap.h5mu')
base = [binary,'perturbation','--input',str(root/'input_gap.h5mu'),'--target-column','target_gap','--embedding','X_test',
        '--pcs','3','--neighbors','5','--threads','2']
default = subprocess.run(base+['--out-dir',str(root/'gap_default')],capture_output=True,text=True)
assert default.returncode != 0 and 'missing label in target_gap' in default.stderr, default.stderr
dropped = subprocess.run(base+['--out-dir',str(root/'gap_drop'),'--unlabelled-cells','drop'],capture_output=True,text=True)
assert dropped.returncode == 0, dropped.stderr
assert 'unlabelled cells: dropped 4 of 40 cells with no target_gap label' in dropped.stderr, dropped.stderr
record = json.loads((root/'gap_drop/run_record.json').read_text())
assert record['params']['unlabelled_cells'] == 'drop'
assert record['results']['unlabelled_cells'] == {'policy':'drop','column':'target_gap','cells_in':40,
                                                 'cells_dropped':4,'cells_kept':36}
kept = mu.read(root/'gap_drop/analysis.h5mu')
assert kept.n_obs == 36 and list(kept.obs_names) == [f'c{i}' for i in list(range(18))+list(range(20,38))]
assert kept['rna'].n_obs == 36 and kept['atac'].n_obs == 36
assert kept.uns['analysis']['perturbation']['results']['unlabelled_cells']['cells_dropped'] == 4
assert (kept.obs['mixscape_class.global'].iloc[:18]=='NT').all()
cells = pd.read_csv(root/'gap_drop/tables/cells.tsv',sep='\t')
assert len(cells) == 36
# All labelled: drop leaves everything and records zero.
subprocess.run([binary,'perturbation','--input',str(root/'input.h5mu'),'--target-column','target','--embedding','X_test',
                '--pcs','3','--neighbors','5','--threads','2','--out-dir',str(root/'gap_none'),'--unlabelled-cells','drop'],
               check=True)
assert json.loads((root/'gap_none/run_record.json').read_text())['results']['unlabelled_cells']['cells_dropped'] == 0
assert json.loads((root/'perturbation/run_record.json').read_text())['params']['unlabelled_cells'] == 'error'
for bad in (['--unlabelled-cells','keep'], ):
    r = subprocess.run(base+['--out-dir',str(root/'gap_bad')]+bad,capture_output=True,text=True)
    assert r.returncode != 0 and '--unlabelled-cells must be error or drop' in r.stderr, r.stderr
r = subprocess.run([binary,'perturbation','--input',str(root/'input_gap.h5mu'),'--out-dir',str(root/'gap_nocol'),
                    '--gene-sets',str(root/'sets.gmt'),'--unlabelled-cells','drop'],capture_output=True,text=True)
assert r.returncode != 0 and '--unlabelled-cells drop requires --target-column' in r.stderr, r.stderr

# A peak whose reference sequence is all N (an assembly gap) has no GC content and no motif site. A run
# that scans and analyses in one step leaves it out of the motif analysis and the links, names it in the
# record, and gives every other peak what it gets when that peak is not in the input. --scan-only keeps
# every peak for the later --matches step and stops on such a peak.
grng=np.random.default_rng(7)
gap_seq={c:grng.choice(list('ACGT'),12000) for c in ('chr1','chr2')}
gap_peak=link_peaks[6]
assert gap_peak=='chr1:300-380'
gap_seq['chr1'][250:450]='N'
with (root/'gap_genome.fa').open('w') as fasta,(root/'gap_genome.fa.fai').open('w') as index:
    for c in ('chr1','chr2'):
        fasta.write(f'>{c}\n');offset=fasta.tell();fasta.write(''.join(gap_seq[c])+'\n')
        index.write(f'{c}\t12000\t{offset}\t12000\t12001\n')
(root/'gap.jaspar').write_text('>g1 gap1\nA [ 8 1 1 1 8 1 ]\nC [ 1 8 1 1 1 8 ]\nG [ 1 1 8 1 1 1 ]\nT [ 1 1 1 8 1 1 ]\n'
                               '>g2 gap2\nA [ 1 1 8 8 1 1 ]\nC [ 1 8 1 1 1 1 ]\nG [ 8 1 1 1 1 8 ]\nT [ 1 1 1 1 8 1 ]\n')
kept_peaks=[x for x in link_peaks if x!=gap_peak]
without=mu.MuData({'rna':linked['rna'].copy(),'atac':linked['atac'][:,kept_peaks].copy()})
for column in ('target','cluster','marker_group'): without.obs[column]=linked.obs[column]
without.write(root/'gap_without.h5mu')
def run_gap(name,source,*options):
    return subprocess.run([binary,'regulatory','--input',str(root/source),'--motifs',str(root/'gap.jaspar'),
        '--motif-pvalue','0.05','--fasta',str(root/'gap_genome.fa'),'--gtf',str(root/'link_genes.gtf'),'--links','yes',
        '--link-min-correlation','0','--link-pvalue','1','--write-analysis','no','--threads','2',
        '--out-dir',str(root/name),*options],capture_output=True,text=True)
with_gap=run_gap('gap_with','link_input.h5mu')
assert with_gap.returncode==0, with_gap.stderr
reference=run_gap('gap_reference','gap_without.h5mu')
assert reference.returncode==0, reference.stderr
selection=json.loads((root/'gap_with/run_record.json').read_text())['results']['motif_peak_selection']
assert selection['input_peaks']==p and selection['retained_peaks']==p-1
assert selection['excluded_peaks_without_reference_bases']==[gap_peak]
assert 'motif_peak_selection' not in json.loads((root/'gap_reference/run_record.json').read_text())['results']
assert '1 peak(s) without reference bases' in with_gap.stderr, with_gap.stderr
for filename in ('backgrounds.tsv','tables/peak_gene_links.tsv'):
    assert (root/'gap_with'/filename).read_bytes()==(root/'gap_reference'/filename).read_bytes(), filename
gap_links=pd.read_csv(root/'gap_with/tables/peak_gene_links.tsv',sep='\t')
assert len(gap_links)>0 and gap_peak not in set(gap_links['peak'])
for filename in ('peak_motifs.h5ad','motif_scores.h5ad'):
    a,b=ad.read_h5ad(root/'gap_with'/filename),ad.read_h5ad(root/'gap_reference'/filename)
    assert list(a.obs_names)==list(b.obs_names) and list(a.var_names)==list(b.var_names)
    assert np.array_equal(a.X.toarray(),b.X.toarray(),equal_nan=True), filename
    for layer in a.layers: assert np.array_equal(a.layers[layer].toarray(),b.layers[layer].toarray(),equal_nan=True)
gap_motifs=ad.read_h5ad(root/'gap_with/peak_motifs.h5ad')
assert list(gap_motifs.obs_names)==kept_peaks and gap_motifs.X.sum()>0
assert np.array_equal(gap_motifs.obs['gc'].to_numpy(),ad.read_h5ad(root/'gap_reference/peak_motifs.h5ad').obs['gc'].to_numpy())
scan_only=run_gap('gap_scan_only','link_input.h5mu','--scan-only','yes')
assert scan_only.returncode!=0 and 'peak has no A/C/G/T bases' in scan_only.stderr, scan_only.stderr
print('reference-base rule: the peak in an assembly gap is left out and named; the others are unchanged')
