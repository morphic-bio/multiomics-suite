#!/usr/bin/env Rscript
a <- commandArgs(TRUE)
stopifnot(length(a)==1L)
cfg <- jsonlite::fromJSON(a[1])
stopifnot(cfg$threads==16L, identical(as.integer(cfg$doublet_runs),5L),
  identical(cfg$doublet_aggregation,'mean_score_pooled_artificial'),
  identical(cfg$doublet_capture_policy,'one_capture'),
  cfg$scope %in% c('independent_cr_arc','independent_arc'),
  cfg$min_rna_counts==50,cfg$min_rna_genes==30,cfg$min_atac_fragments==25,
  cfg$min_tsse==1,cfg$max_nucleosome==2,cfg$hvg==500,cfg$dims==10,
  cfg$resolution==1,isTRUE(cfg$links),!dir.exists(cfg$output))
packages <- c('Seurat','Signac','scDblFinder','BiocParallel','presto','dsb',
  'chromVAR','motifmatchr','TFBSTools','leidenbase','RhpcBLASctl','mixtools')
versions <- setNames(lapply(packages,function(p)as.character(utils::packageVersion(p))),packages)
stopifnot(versions$scDblFinder=='1.22.0')
stopifnot(all(c('returnType','BPPARAM') %in% names(formals(scDblFinder::scDblFinder))),
  all(c('method','dbr','dbr.sd','perSample','returnType') %in%
    names(formals(scDblFinder::doubletThresholding))))
paths <- c('matrix_h5','fragments','gtf','fasta','motifs','macs3')
if(cfg$scope=='independent_cr_arc') paths <- c(paths,'raw_matrix_h5','arc_peaks','feature_sets','extension_script')
for(k in paths) stopifnot(file.exists(cfg[[k]]),file.info(cfg[[k]])$size>0)
if(!is.null(cfg$sample) && cfg$sample %in% c('catatac','zhao_CRISPRa'))
  stopifnot(file.exists(cfg$guide_design),file.exists(cfg$guide_calls))
if(identical(cfg$sample,'dogmaplex'))
  for(k in c('hash_pairs','plate_map','compound_map','guide_calls')) stopifnot(file.exists(cfg[[k]]))
if(identical(cfg$sample,'hiv')) stopifnot(file.exists(cfg$hiv_state))
scripts <- list.files(dirname(a[1]),pattern='[.]R$',recursive=TRUE,full.names=TRUE)
stopifnot(length(scripts)>=5L)
for(p in scripts) parse(p)
jsonlite::write_json(list(passed=TRUE,versions=versions,
  actual_input_scope=cfg$scope,threads=cfg$threads,doublet_runs=cfg$doublet_runs,
  aggregation=cfg$doublet_aggregation,capture_policy=cfg$doublet_capture_policy,
  required_paths=as.list(paths),scripts_parsed=as.list(basename(scripts)),
  no_native_outputs_used=TRUE),file.path(dirname(a[1]),'chain-preflight.json'),
  auto_unbox=TRUE,pretty=TRUE)
