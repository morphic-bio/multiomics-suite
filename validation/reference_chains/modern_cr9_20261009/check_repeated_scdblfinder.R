#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(Seurat);library(SingleCellExperiment);
  library(scDblFinder);library(BiocParallel);library(jsonlite)})
a <- commandArgs(TRUE)
stopifnot(length(a)==3L)
source(a[1])
m <- Read10X_h5(a[2],use.names=FALSE)[['Gene Expression']]
cfg <- list(seed=0L,threads=16L,doublet_runs=5L,
  doublet_aggregation='mean_score_pooled_artificial',doublet_capture_policy='one_capture')
set.seed(987L);before <- .Random.seed
r <- run_scdblfinder_repeats(m,cfg,a[3])
stopifnot(identical(.Random.seed,before),r$record$n_runs_completed==5L)
tables <- lapply(1:5,function(i)as.data.frame(readRDS(file.path(a[3],paste0('run',i,'.rds')))))
z <- combine_scdblfinder_runs(tables,colnames(m))
cached_cells <- colnames(m)
attr(cached_cells,'transient_lookup_cache') <- 'ignore only attributes, never values'
stopifnot(identical(z,combine_scdblfinder_runs(tables,cached_cells)))
stopifnot(identical(r$score,rowMeans(z$real_scores)))
pooled <- readRDS(file.path(a[3],'threshold_input.rds'))
threshold <- doubletThresholding(pooled,method='optim',dbr=NULL,dbr.sd=NULL,
  dbr.per1k=0.008,stringency=0.5,perSample=FALSE,returnType='threshold')
stopifnot(identical(unname(threshold),r$record$threshold),
  identical(r$class,ifelse(r$score>threshold,'doublet','singlet')))
fails <- function(expr) inherits(tryCatch(force(expr),error=function(e)e),'error')
stopifnot(fails(combine_scdblfinder_runs(tables[1:4],colnames(m))))
bad <- tables;rownames(bad[[2]])[1:2] <- rev(rownames(bad[[2]])[1:2])
stopifnot(fails(combine_scdblfinder_runs(bad,colnames(m))))
bad <- tables;bad[[2]]$score[1] <- NaN
stopifnot(fails(combine_scdblfinder_runs(bad,colnames(m))))
bad_cfg <- cfg;bad_cfg$doublet_runs <- 1L
stopifnot(fails(run_scdblfinder_repeats(m,bad_cfg,paste0(a[3],'-invalid'))))
write_json(list(passed=TRUE,actual_R_calls=5L,seed_preserved=TRUE,
  mean_scores_exact=TRUE,threshold_replay_exact=TRUE,
  rejects_four_runs=TRUE,rejects_reordered_barcodes=TRUE,rejects_nonfinite=TRUE,
  ignores_only_transient_barcode_attributes=TRUE,
  rejects_single_run_configuration=TRUE,threshold=threshold,
  doublets=sum(r$class=='doublet')),file.path(a[3],'checks.json'),
  auto_unbox=TRUE,pretty=TRUE,digits=NA)
