"""DoubletFinder preset, count overrides, capture handling and input validation."""
import json,os,subprocess,sys
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

exe,destination=sys.argv[1:3];out=Path(destination);out.mkdir(parents=True,exist_ok=False)
rng=np.random.default_rng(8261)
rates=np.exp(rng.normal(0,1,(160,280)))
x=sparse.csr_matrix(rng.poisson(rates).astype(np.float32))
data=ad.AnnData(x,obs=pd.DataFrame({'capture':['a']*80+['b']*80},index=[f'cell{i}' for i in range(160)]),
               var=pd.DataFrame(index=[f'gene{i}' for i in range(280)]))
data.write_h5ad(out/'counts.h5ad')
base=[exe,'run','--input-h5ad',str(out/'counts.h5ad'),'--cell-filter','none',
      '--rna-hvg','none','--rna-reduction','none','--markers','none','--umap','no','--threads','1']
def run(name,extra,ok=True):
    p=subprocess.run(base+extra+['--out-dir',str(out/name)],capture_output=True,text=True)
    assert (p.returncode==0)==ok,p.stderr
    if ok:return json.loads((out/name/'run_record.json').read_text())
# These numerical controls intentionally pool the fixture. Capture-auto has its own oracle test.
opts=['--doublet-compat','doubletfinder','--doublet-sample-key','auto','--doublet-pk','0.1','--doublet-n-features','100',
      '--doublet-n-comps','5','--doublet-action','flag','--doublet-expected-count','10',
      '--doublet-homotypic-proportion','0.2']
r=run('preset',opts);d=r['results']['doublets'];c=d['per_capture']['all']
assert d['method']=='doubletfinder' and d['stage']=='pre-qc'
assert c['n_expected']==10 and c['n_expected_adjusted']==8 and d['n_predicted_doublets']==8
assert c['pN']==.25 and c['n_features']==100 and c['n_comps']==5 and c['runs']==1
assert c['pca_tolerance']==1e-5
assert c['rng']=='R-compatible Mersenne-Twister / Inversion / Rejection'
assert c['scale_clip']=='upper only' and c['scaling_features'].startswith('original')
assert c['not_reproduced'] and c['selected_pK']==.1
table=pd.read_csv(out/'preset/tables/cells_doublet_scoring.tsv',sep='\t')
assert len(table)==160 and (table.doublet_class=='doublet').sum()==8
assert table.doublet_score.between(0,1).all() and 'doublet_probability' not in table
parallel=run('parallel',opts+['--threads','4'])
parallel_table=pd.read_csv(out/'parallel/tables/cells_doublet_scoring.tsv',sep='\t')
pd.testing.assert_frame_equal(table,parallel_table)
assert parallel['results']['doublets']['per_capture']['all']['threads']==4
z=run('zero',opts+['--doublet-expected-count','0'])
assert z['results']['doublets']['n_predicted_doublets']==0
g=run('captures',opts+['--doublet-sample-key','obs:capture'])
assert set(g['results']['doublets']['per_capture'])=={'a','b'}
assert g['results']['doublets']['n_predicted_doublets']==16
sweep_opts=['--doublets','doubletfinder','--doublet-n-features','100','--doublet-n-comps','5',
             '--doublet-sweep-pn','0.1,0.2','--doublet-sweep-pk','0.1,0.2',
             '--doublet-homotypic','no','--doublet-action','flag']
sweep=run('sweep',sweep_opts)
sweep_parallel=run('sweep_parallel',sweep_opts+['--threads','4'])
for key in ['sweep_statistics','pK_selection','selected_pK']:
    assert sweep['results']['doublets']['per_capture']['all'][key]==sweep_parallel['results']['doublets']['per_capture']['all'][key]
assert (out/'sweep/tables/cells_doublet_scoring.tsv').read_bytes()==(out/'sweep_parallel/tables/cells_doublet_scoring.tsv').read_bytes()
run('disabled',['--doublet-compat','doubletfinder','--doublets','none'])
for key,value in [('doublet-pn','1'),('doublet-pk','0'),('doublet-pca-tolerance','nan'),
                  ('doublet-expected-count','999'),('doublet-sweep-pn','0.2,0.1'),
                  ('doublet-homotypic-proportion','1.1'),('doublet-scale-max','-1'),
                  ('doublet-n-comps','4294967303'),('doublet-threshold','0.3'),
                  ('doublet-modality','atac')]:
    run('invalid_'+key,opts+['--'+key,value],ok=False)
run('invalid_R_seed',opts+['--seed','2147483648'],ok=False)

# Original row/column order is a replayable parameter. Reversing both input axes
# and restoring their initial identifier order must reproduce scores and calls,
# including separate-capture seeds, while output rows stay in the loaded order.
assert c['scale_arithmetic'].startswith('Seurat 5.3.0 sparse')
assert c['loess_arithmetic'].startswith('Initial gene order')
assert r['params']['resolved']['doublet_cell_order']=='input'
assert r['params']['resolved']['doublet_gene_order']=='input'
order=out/'initial_cells.txt';genes=out/'initial_genes.txt'
order.write_text('\n'.join(data.obs_names)+'\n');genes.write_text('\n'.join(data.var_names)+'\n')
reverse=data[::-1,::-1].copy();reverse.write_h5ad(out/'reversed.h5ad')
pos=base.index('--input-h5ad')+1;base[pos]=str(out/'reversed.h5ad')
restored=run('restored_order',opts+['--doublet-cell-order',str(order),'--doublet-gene-order',str(genes)])
restored_table=pd.read_csv(out/'restored_order/tables/cells_doublet_scoring.tsv',sep='\t')
assert list(restored_table.barcode)==list(reverse.obs_names)
for columns in [['doublet_score','doublet_class','predicted_doublet']]:
    pd.testing.assert_frame_equal(table.set_index('barcode')[columns].sort_index(),restored_table.set_index('barcode')[columns].sort_index())
for key in ['scoring_cell_order_sha256','scoring_gene_order_sha256','n_expected_adjusted','selected_pK']:
    assert restored['results']['doublets']['per_capture']['all'][key]==r['results']['doublets']['per_capture']['all'][key]
assert list(pd.read_csv(out/'restored_order/tables/doublet_input_order.tsv',sep='\t').barcode)==list(data.obs_names)
assert list(pd.read_csv(out/'restored_order/tables/doublet_gene_order.tsv',sep='\t').gene)==list(data.var_names)
restored_captures=run('restored_captures',opts+['--doublet-cell-order',str(order),'--doublet-gene-order',str(genes),'--doublet-sample-key','obs:capture'])
for capture in ['a','b']:
    for key in ['scoring_cell_order_sha256','scoring_gene_order_sha256','n_expected_adjusted','selected_pK']:
        assert restored_captures['results']['doublets']['per_capture'][capture][key]==g['results']['doublets']['per_capture'][capture][key]
base[pos]=str(out/'counts.h5ad')
for name,ids in [('missing',list(data.obs_names[:-1])),('duplicate',list(data.obs_names[:-1])+[data.obs_names[0]]),('unknown',list(data.obs_names[:-1])+['absent'])]:
    path=out/(name+'_order.txt');path.write_text('\n'.join(ids)+'\n')
    run('invalid_order_'+name,opts+['--doublet-cell-order',str(path)],ok=False)
run('invalid_loess_arithmetic',opts+['--doublet-loess-arithmetic','unknown'],ok=False)
run('loess_arithmetic_without_caller',['--doublets','none','--doublet-loess-arithmetic','seurat5'],ok=False)
run('invalid_scale_arithmetic',opts+['--doublet-scale-arithmetic','unknown'],ok=False)
run('scale_without_caller',['--doublets','none','--doublet-scale-arithmetic','seurat'],ok=False)

# The annotation clusters behind the homotypic share and the variable genes of the step are among the stage's
# tables. The three single options that follow R's loess, R's irlba and Seurat's neighbour search in the caller are
# set by --doublet-compat doubletfinder and recorded when set; --doublets doubletfinder alone is the caller as
# released, and the three options given beside the value return it.
c=run('clusters',opts[:-2])['results']['doublets']['per_capture']['all']          # the share from the caller's own clusters
assert 'after a run' in c['loess_cut'] and c['pca_extra_work']==7 and c['annotation_neighbors'].startswith('Annoy, 50 trees')
as_released=['--doublets','doubletfinder']+opts[2:-2]
plain=run('clusters_released',as_released)['results']['doublets']['per_capture']['all']
assert 'loess_cut' not in plain and 'pca_extra_work' not in plain and 'annotation_neighbors' not in plain
back=run('clusters_value_released',opts[:-2]+['--doublet-loess-cut','before','--doublet-pca-extra-work','auto','--doublet-cluster-knn','exact','--doublet-scale-arithmetic','dense','--doublet-loess-arithmetic','native'])
assert 'loess_cut' not in back['results']['doublets']['per_capture']['all']
for name in ('doublet_clusters.tsv','doublet_features.tsv','cells_doublet_scoring.tsv'):
    assert (out/'clusters_released/tables'/name).read_bytes()==(out/'clusters_value_released/tables'/name).read_bytes(),name
clusters=pd.read_csv(out/'clusters/tables/doublet_clusters.tsv',sep='\t');features=pd.read_csv(out/'clusters/tables/doublet_features.tsv',sep='\t')
assert list(clusters.barcode)==[f'cell{i}' for i in range(160)] and set(clusters.capture)=={'all'}
assert list(features['rank'])==list(range(1,101)) and features.gene.is_unique and set(features.gene)<=set(data.var_names)
share=float((clusters.cluster.value_counts(normalize=True)**2).sum())
assert abs(share-c['homotypic_proportion'])<1e-9
given=pd.read_csv(out/'preset/tables/doublet_clusters.tsv',sep='\t')              # a given share: no clusters are made
assert len(given)==0 and len(pd.read_csv(out/'preset/tables/doublet_features.tsv',sep='\t'))==100
c=run('rules',as_released+['--doublet-loess-cut','after','--doublet-pca-extra-work','7'])['results']['doublets']['per_capture']['all']
assert 'after a run' in c['loess_cut'] and c['pca_extra_work']==7 and 'annotation_neighbors' not in c
c=run('search',as_released+['--doublet-cluster-knn','annoy'])['results']['doublets']['per_capture']['all']
assert 'loess_cut' not in c and c['annotation_neighbors'].startswith('Annoy, 50 trees')
run('invalid_search',opts+['--doublet-cluster-knn','hnsw'],ok=False)
run('search_without_caller',['--doublets','none','--doublet-cluster-knn','annoy'],ok=False)
run('invalid_cut',opts+['--doublet-loess-cut','upper'],ok=False)
run('invalid_work',opts+['--doublet-pca-extra-work','0'],ok=False)
run('cut_without_caller',['--doublets','none','--doublet-loess-cut','after'],ok=False)

# Constructed counts with overlapping groups (the generator of validation/doubletfinder_compat/
# make_annotation_counts.py). doubletfinder_annotation/ holds what the reference chain's steps give for them in
# Seurat 5.3.0 with seed 3 (export_annotation_reference.R): the 200 variable genes in order, the annotation clusters
# from 15 components (more than the six groups carry, so the last ones have close singular values) and the
# homotypic share. With R's cut rule in the fit and R's working dimension in the PCA the caller gives the same
# genes in the same order, the same clusters cell for cell and the same share; as released (a wider working
# subspace) it gives the same genes and another partition.
SIZES=[200,150,100,70,50,30]
def annotation_counts():
    r=np.random.RandomState(4711);group=np.repeat(np.arange(len(SIZES)),SIZES)
    depth=np.exp(r.normal(0.0,0.3,600));rate=np.tile(r.gamma(0.8,1.2,500),(len(SIZES),1))
    for g in range(len(SIZES)): rate[g,25*g:25*(g+1)]*=1.5+0.1*g
    m=r.poisson(depth[:,None]*rate[group]).astype(np.int64);m[:,499]+=1
    return m
ref=Path(__file__).resolve().parent/'doubletfinder_annotation'
ad.AnnData(sparse.csr_matrix(annotation_counts().astype(np.float32)),obs=pd.DataFrame(index=[f'cell{i}' for i in range(600)]),
           var=pd.DataFrame(index=[f'gene{i}' for i in range(500)])).write_h5ad(out/'annotation.h5ad')
r_features=(ref/'annotation_features.txt').read_text().split();r_clusters=pd.read_csv(ref/'annotation_clusters.tsv',sep='\t')
r_record=dict(line.split(' ',1) for line in (ref/'annotation_record.txt').read_text().splitlines())
def annotation(name,extra):
    cmd=[exe,'run','--input-h5ad',str(out/'annotation.h5ad'),'--cell-filter','none','--rna-hvg','none','--rna-reduction','none',
         '--markers','none','--umap','no','--threads','1','--seed',r_record['seed'],'--doublets','doubletfinder','--doublet-action','flag',
         '--doublet-n-features','200','--doublet-n-comps','15','--doublet-pk','0.1','--out-dir',str(out/name)]+extra
    done=subprocess.run(cmd,capture_output=True,text=True);assert done.returncode==0,done.stderr
    record=json.loads((out/name/'run_record.json').read_text())['results']['doublets']['per_capture']['all']
    return (record,pd.read_csv(out/name/'tables/doublet_features.tsv',sep='\t').gene.tolist(),
            pd.read_csv(out/name/'tables/doublet_clusters.tsv',sep='\t'))
def same_partition(a,b): return len(set(zip(a,b)))==len(set(a))==len(set(b))
record,genes,clusters=annotation('annotation_r_rules',['--doublet-loess-cut','after','--doublet-pca-extra-work','7'])
assert genes==r_features
assert list(clusters.barcode)==list(r_clusters.barcode) and same_partition(clusters.cluster,r_clusters.cluster)
assert abs(record['homotypic_proportion']-float(r_record['homotypic']))<1e-9 and clusters.cluster.nunique()==int(r_record['clusters'])
released,released_genes,released_clusters=annotation('annotation_released',[])
assert released_genes==r_features and not same_partition(released_clusters.cluster,r_clusters.cluster)
assert abs(released['homotypic_proportion']-float(r_record['homotypic']))>1e-6
work_only,_,work_clusters=annotation('annotation_work',['--doublet-pca-extra-work','7'])
assert same_partition(work_clusters.cluster,r_clusters.cluster)   # the fit's cut rule changes nothing on these counts
# The annotation neighbours of FindNeighbors at its own defaults (annoy, 50 trees): annotation_clusters_annoy.tsv and
# annotation_record_annoy.txt are the same steps without a search argument (export_annotation_annoy_reference.R);
# 18 cells are then in another cluster than with the exact search. --doublet-cluster-knn annoy gives those
# clusters cell for cell and their share, and --doublet-compat doubletfinder sets it with the two rules above.
r_annoy=pd.read_csv(ref/'annotation_clusters_annoy.tsv',sep='\t')
r_annoy_record=dict(line.split(' ',1) for line in (ref/'annotation_record_annoy.txt').read_text().splitlines())
assert not same_partition(r_annoy.cluster,r_clusters.cluster) and int(r_annoy_record['cells_in_another_cluster_than_with_the_exact_search'])==18
annoy,annoy_genes,annoy_clusters=annotation('annotation_annoy',['--doublet-loess-cut','after','--doublet-pca-extra-work','7','--doublet-cluster-knn','annoy'])
assert annoy_genes==r_features and list(annoy_clusters.barcode)==list(r_annoy.barcode)
assert same_partition(annoy_clusters.cluster,r_annoy.cluster) and not same_partition(annoy_clusters.cluster,r_clusters.cluster)
assert abs(annoy['homotypic_proportion']-float(r_annoy_record['homotypic']))<1e-9
value,value_genes,value_clusters=annotation('annotation_value',['--doublet-compat','doubletfinder'])
assert value_genes==r_features and same_partition(value_clusters.cluster,r_annoy.cluster)
assert abs(value['homotypic_proportion']-float(r_annoy_record['homotypic']))<1e-9
print('doubletfinder annotation: with R\'s rules the genes, clusters and share (%.6f) are Seurat\'s; with Annoy neighbours as well (share %.6f); as released: genes in order %s, same clusters %s, share %.6f'
      %(record['homotypic_proportion'],annoy['homotypic_proportion'],released_genes==r_features,same_partition(released_clusters.cluster,r_clusters.cluster),released['homotypic_proportion']))
if len(sys.argv)>3:
    trace=out/'trace'
    subprocess.run([sys.argv[3],str(out/'counts.h5ad'),str(trace),'17'],check=True,
                   env=dict(os.environ,OMP_NUM_THREADS='1',DF_CHECK_FAST_PATH='1'))
    parents=[pd.read_csv(trace/f'sweep{i}_parents.tsv',sep='\t') for i in range(1,7)]
    for a,b in zip(parents[1:-1],parents[2:]):
        np.testing.assert_array_equal(a.a,b.a.iloc[:len(a)])
    final=pd.read_csv(trace/'final1_parents.tsv',sep='\t')
    np.testing.assert_array_equal(parents[0].a,final.a.iloc[:len(parents[0])])
    assert not np.array_equal(parents[0].a,parents[1].a.iloc[:len(parents[0])])
