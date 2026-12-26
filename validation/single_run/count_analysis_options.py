#!/usr/bin/env python3
"""Render an experiment for every requested analysis option; keep each plan and exit."""
import argparse,csv,io,json,subprocess
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);p.add_argument('--experiment',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--phase',choices=['before','after'],required=True)
p.add_argument('--run-route',choices=['spec','qualified'],help='Exercise run options through this route; phase retains the historical default')
a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
# One option per row. Preset prerequisites make each single-option case executable.
run={
 'leiden-rounds':'1','leiden-engine':'seurat5','peak-fragment-weight':'duplicate-count',
 'peak-compat':'signac','peak-pileup':'shifted-tag','peak-merge':'union','peak-mito-fragments':'include',
 'peak-min-length':'0','peak-max-gap':'0',
 'doublet-compat':'scrublet','doublet-gene-selection':'vscore','doublet-gene-filter':'normalized',
 'doublet-min-counts':'3','doublet-min-cells':'3','doublet-vscore-percentile':'85','doublet-n-features':'1000',
 'doublet-normalization-total':'1000000','doublet-log-transform':'no','doublet-mean-center':'yes',
 'doublet-normalize-variance':'yes','doublet-variance-ddof':'0','doublet-n-comps':'30','doublet-neighbors':'auto',
 'doublet-neighbor-rounding':'half-even','doublet-simulation-rounding':'floor','doublet-umi-subsampling':'1',
 'doublet-rate-stdev':'0.02','doublet-threshold-fallback':'none','doublet-batch-mode':'pooled','doublet-min-sample-cells':'100',
 'doublet-threshold':'minimum','doublet-stage':'pre-qc','doublet-action':'flag','doublet-rate':'0.1','doublet-sim-ratio':'2',
 'cluster-compat':'seurat5','cluster-weights':'unit','cluster-self-loops':'yes','cluster-singletons':'merge',
 'joint-compat':'seurat5','wnn-bandwidth':'snn-far','wnn-scores':'pairwise','wnn-k-counts-self':'yes','wnn-graph':'snn',
 'knn-method':'annoy','annoy-trees':'50','annoy-search-k':'0',
 'doublets':'doubletfinder','rna-compat':'seurat5','rna-hvg-fit':'interpolated',
 'rna-loess-arithmetic':'seurat5',
 'rna-pca-center':'no','rna-pca-start':'r','rna-pca-extra-work':'7'}
run.update({
 'peak-counting':'fragment','atac-compat':'signac','atac-lsi-extra-work':'20',
 'qc-compat':'signac','qc-fragment-count':'all','qc-tsse':'signac','qc-nucleosome-signal':'signac',
 'cluster-singleton-ties':'r','marker-compat':'seurat5','marker-continuity':'yes',
 'atac-marker-depth':'log1p','atac-marker-pct-round':'3',
 'protein-compat':'dsb','dsb-technical-scale':'yes','dsb-background':'mclust',
 'dsb-empty-droplets':'not-kept','protein-pca-start':'r','protein-pca-extra-work':'7'})
# The single options behind the compatibility values at the packages' own defaults.
run.update({
 'neighbor-dims':'10','qc-nucleosome-lines':'cells:5000','peak-calling':'all-fragments',
 'gene-activity-max-width':'500000','gene-activity-counting':'fragment','atac-features':'count-percentile',
 'protein-pca-scale':'yes','protein-pca-clip':'10',
 'marker-min-pct':'0.01','marker-logfc-threshold':'0.1','marker-max-pval':'0.01','marker-min-cells-group':'3',
 'marker-fold-change':'seurat5','marker-pct-round':'3','marker-precision':'rank-single','marker-ties':'below-largest','rna-pca-precision':'double'})
doubletfinder={'doublet-loess-arithmetic':'seurat5','doublet-scale-arithmetic':'seurat','doublet-gene-order':'input','doublet-cluster-knn':'annoy','doublet-loess-cut':'after','doublet-pca-extra-work':'7',
 'doublet-pn':'0.25','doublet-pk':'0.1','doublet-sweep-pn':'0.1,0.2',
 'doublet-sweep-pk':'0.1,0.2','doublet-sweep-cells':'1000','doublet-loess-span':'0.3',
 'doublet-scale-max':'10','doublet-pca-tolerance':'1e-5','doublet-homotypic':'yes',
 'doublet-homotypic-proportion':'0.2','doublet-cluster-k':'20','doublet-cluster-resolution':'0.8',
 'doublet-cluster-starts':'10','doublet-cluster-iterations':'10','doublet-expected-count':'10'}
run.update(doubletfinder)
# The single options behind the scanpy values; a second value of an option already listed is a row of scanpy_values.
run.update({
 'rna-target-sum':'median','rna-norm-arith':'scanpy','rna-gene-min-cells':'3','rna-hvg':'seurat','rna-hvg-min-mean':'0.0125',
 'rna-hvg-max-mean':'3','rna-hvg-min-disp':'0.5','rna-sum-stripes':'1','rna-pca-scale':'no','rna-pca-solver':'exact',
 'rna-embedding-precision':'single','pynndescent-trees':'auto','pynndescent-iters':'auto','pynndescent-threads':'1',
 'graph-fuzzy-arith':'umap-learn','markers':'t-test','marker-tie-correct':'no','marker-order':'numpy'})
scanpy_values=[('rna-compat','scanpy'),('cluster-compat','scanpy'),('marker-compat','scanpy'),('knn-method','scanpy'),
 ('marker-fold-change','scanpy'),('rna-hvg','seurat-v3')]
# The Leiden engines of the Python packages (second values of leiden-engine) and their single options.
scanpy_values+=[('leiden-engine','leidenalg'),('leiden-engine','igraph')]
leiden_python={'leiden-iterations':'2','leiden-generator':'python','leiden-numbering':'size','leiden-min-cluster-size':'5'}
run.update(leiden_python)
# The single options behind the SnapATAC2 values; second values of options already listed are rows of scanpy_values.
snapatac2={'atac-sequences':'primary','atac-sequence-order':'bytes','atac-import-min-fragments':'200','max-nucleosome-signal':'none',
 'atac-reduction-input':'tiles','atac-knn-k':'50','atac-knn-method':'snapatac2','atac-graph':'distances','atac-leiden-engine':'igraph',
 'atac-leiden-iterations':'2','atac-cluster-weights':'unit','atac-leiden-generator':'python','atac-leiden-numbering':'size',
 'atac-leiden-min-cluster-size':'5','peak-tag-ends':'both','peak-keep-dup':'all','peak-call-summits':'yes','peak-min-fold':'1',
 'peak-matrix-order':'merge','joint-n-comps':'30','joint-rna-n-hvg':'3000','joint-rna-target-sum':'10000','joint-knn-k':'50',
 'joint-knn-method':'snapatac2','joint-graph':'distances','joint-leiden-engine':'igraph','joint-leiden-iterations':'2',
 'joint-cluster-weights':'unit','joint-leiden-generator':'python','joint-leiden-numbering':'size','joint-leiden-min-cluster-size':'5'}
run.update(snapatac2)
scanpy_values+=[('qc-compat','snapatac2'),('atac-compat','snapatac2'),('peak-compat','snapatac2'),('joint-compat','snapatac2'),
 ('qc-tsse','snapatac2'),('atac-features','snapatac2'),('atac-reduction','spectral-arpack'),('peak-groups','atac-leiden'),
 ('peak-gsize','table'),('peak-merge','snapatac2'),('gene-activity','snapatac2'),('joint','multi-spectral')]
# SnapATAC2's doublet step and marker regions: the single options that are new, and second values of options listed.
# The peak-marker test is count's own key (atac_markers), which the rows of the marker regions set beside them.
snapatac2_later={'doublet-probability':'0.5','doublet-cell-order':'input','atac-marker-pvalue':'0.01','atac-marker-groups':'joint,atac'}
run.update(snapatac2_later)
scanpy_values+=[('doublet-compat','snapatac2'),('doublets','snapatac2'),('doublet-threshold','bayesian-mixture'),
 ('atac-marker-compat','snapatac2')]
perturb={'effect-compat':'seurat4','effect-atac-test':'wilcoxon','effect-min-pct':'0.1','effect-min-feature-cells':'3','effect-logfc':'0.25','effect-atac-min-pct':'0.05','effect-atac-min-feature-cells':'3','effect-cluster':'wnn_leiden','effect-modalities':'rna,atac'}
# The perturbation stage's options that carry Seurat's own defaults (each also set by a compatibility value).
perturb.update({'mixscape-compat':'seurat5','mixscape-de-test':'seurat5','signature-features':'variable','embedding':'computed',
 'effect-ties':'below-largest','effect-atac-logfc':'0.1','effect-atac-fold-change':'signac'})
extra={'regulatory':{'links':'yes','marker-missing':'finite','marker-min-cells':'3','seed':'13'},'association':{'modalities':'rna|atac','min-nonzero':'7','alpha':'0.1','seed':'17'}}
alias={'perturbation.effect-compat':'effect_compat','regulatory.links':'regulatory_links','regulatory.marker-missing':'regulatory_marker_missing','regulatory.marker-min-cells':'regulatory_marker_min_cells','association.modalities':'association_modalities'}
text=a.experiment.read_text(); lines=[];section=''
for line in text.splitlines():
 if line.startswith('['):section=line
 if section!='[analysis]':lines.append(line)
base='\n'.join(lines)+'\n\n[analysis]\n'
rows=[]
for stage,options in [('run',list(run.items())+[('doublet-compat','doubletfinder')]+scanpy_values),('perturbation',list(perturb.items())+[('effect-compat','seurat5')]),*[(k,list(v.items())) for k,v in extra.items()]]:
 for flag,value in options:
  # a folder per option; the value is part of the name for a compatibility value and for a second value of an option
  second=stage=='run' and (flag,value) in scanpy_values
  name=f'{stage}.{flag}'; folder=a.out/(name+'_'+value if flag.endswith('-compat') or second else name);folder.mkdir(); settings=[];native={}
  if stage=='run':
   if flag in ['rna-hvg-min-mean','rna-hvg-max-mean','rna-hvg-min-disp']:native['rna-hvg']='seurat'
   if flag=='rna-pca-solver':native['rna-pca-clip']='0'
   if flag=='rna-loess-arithmetic':native['rna-hvg-fit']='interpolated'
   if flag.startswith('pynndescent-'):native['knn-method']='scanpy'
   if flag=='marker-order':native['markers']='t-test'
   if flag in leiden_python:native['leiden-engine']='igraph'
   if flag=='leiden-min-cluster-size':native['leiden-numbering']='size'
   # what each SnapATAC2 option or value needs beside it
   tiles={'atac-reduction-input':'tiles','atac-reduction':'spectral'}
   if (flag,value) in [('peak-compat','snapatac2'),('joint-compat','snapatac2')]:native['atac-compat']='snapatac2'
   if (flag,value) in [('qc-tsse','snapatac2'),('peak-merge','snapatac2')] or flag=='peak-matrix-order':native['atac-sequence-order']='bytes'
   if flag=='peak-matrix-order':native['peak-merge']='snapatac2'
   if flag=='atac-reduction-input' or (flag,value) in [('atac-features','snapatac2'),('peak-groups','atac-leiden')]:native.update(tiles)
   if (flag,value)==('atac-features','snapatac2'):native['atac-feature-value']='500000'
   if flag in ['peak-tag-ends','peak-keep-dup','peak-call-summits','peak-min-fold']:native['peak-pileup']='shifted-tag'
   if flag.startswith('atac-leiden-') and flag!='atac-leiden-engine':native['atac-leiden-engine']='igraph'
   if flag=='atac-leiden-min-cluster-size':native['atac-leiden-numbering']='size'
   if flag=='atac-graph':native.update({'atac-leiden-engine':'igraph','atac-cluster-weights':'unit'})
   if flag.startswith('joint-') and flag!='joint-compat' or (flag,value)==('joint','multi-spectral'):
    native.update(tiles);native['joint']='multi-spectral'
   if flag.startswith('joint-leiden-') and flag!='joint-leiden-engine':native['joint-leiden-engine']='igraph'
   if flag=='joint-leiden-min-cluster-size':native['joint-leiden-numbering']='size'
   if flag=='joint-graph':native.update({'joint-leiden-engine':'igraph','joint-cluster-weights':'unit'})
   if flag.startswith('doublet-'):native['doublet-compat']='doubletfinder' if flag in doubletfinder else 'scrublet'
   # SnapATAC2's caller reads the tiles select_features chose (the ATAC value), its marker regions the joint clusters
   if flag in ['doublet-probability','doublet-cell-order'] or (flag,value) in [('doublet-compat','snapatac2'),('doublets','snapatac2'),('doublet-threshold','bayesian-mixture')]:
    native.update({'doublet-compat':'snapatac2','atac-compat':'snapatac2'})
   if flag.startswith('atac-marker-') and flag not in ['atac-marker-depth','atac-marker-pct-round']:
    native.update({'atac-compat':'snapatac2','joint-compat':'snapatac2'})
   if flag in ['atac-marker-pvalue','atac-marker-groups']:
    native['atac-marker-compat']='snapatac2'  # Select the marker method in both the spec and qualified routes.
   if flag.startswith('annoy-'):native['knn-method']='annoy'
   if flag in ['peak-min-length','peak-max-gap']:native['peak-compat']='signac'
   if flag=='cluster-singleton-ties':native['cluster-singletons']='merge'
   if flag=='qc-nucleosome-lines':native['qc-nucleosome-signal']='signac'
   if flag=='peak-calling':native.update({'peak-pileup':'shifted-tag','peak-mito-fragments':'include'})
   if flag=='protein-pca-clip':native['protein-pca-scale']='yes'
   native[flag]=value
   if (a.run_route or ('spec' if a.phase=='before' else 'qualified'))=='spec':
    spec=folder/'spec.json';spec.write_text(json.dumps({'schema_version':1,'command':'run','dialect':'native','native':native},indent=2)+'\n');settings=[('spec',str(spec))];route='spec'
   else:
    settings=[('run.'+k,v) for k,v in native.items()];route='qualified key'
    if flag in ['atac-marker-pvalue','atac-marker-groups']:settings.append(('atac_markers','rpkm-zscore'))
  else:
   key=alias.get(name,name);settings=[(key,value)];route='existing key' if name in alias else ('unavailable' if a.phase=='before' else 'qualified key')
  out=io.StringIO();writer=csv.writer(out,lineterminator='\n');writer.writerows(settings)
  exp=folder/'experiment.csv';exp.write_text(base+out.getvalue())
  command=[str(a.binary),'count','--experiment',str(exp),'--out-dir',str(folder/'count'),'--dry-run']
  result=subprocess.run(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True);(folder/'dry-run.log').write_text(result.stdout)
  argvpath=folder/f'count/rendered/analysis_{stage}.argv';argv=json.loads(argvpath.read_text()) if argvpath.exists() else []
  row={'stage':stage,'flag':flag,'value':value,'route':route,'exit':result.returncode,'argv':argv,'rendered':False}
  if result.returncode==0:
   if route=='spec':
    q=subprocess.run([str(a.binary),'analyze','resolve-spec','--spec',str(spec)],capture_output=True,text=True);(folder/'resolution.json').write_text(q.stdout)
    row['rendered']=q.returncode==0 and '--spec' in argv and str(spec) in argv and json.loads(q.stdout)['resolved_options'].get(flag)==value
   else:
    expected=value.replace('|',',') if name=='association.modalities' else value
    row['rendered']='--'+flag in argv and argv[argv.index('--'+flag)+1]==expected
  rows.append(row)
(a.out/'coverage.json').write_text(json.dumps(rows,indent=2)+'\n')
with (a.out/'coverage.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['stage','flag','value','route','exit','rendered']);w.writerows([[r[k] for k in ['stage','flag','value','route','exit','rendered']] for r in rows])
print(json.dumps({'rows':len(rows),'rendered':sum(r['rendered'] for r in rows),'failed':[r['stage']+'.'+r['flag'] for r in rows if not r['rendered']]},indent=2))

if a.phase == "after" and any(not r["rendered"] for r in rows):
 raise SystemExit(1)
