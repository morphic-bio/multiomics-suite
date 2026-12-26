#!/usr/bin/env Rscript
args <- commandArgs(TRUE)
stopifnot(length(args) %in% c(5L,6L))
# Arguments: supplemental-library, caller-script, counts.h5ad, output, seed
.libPaths(c(args[1],.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(hdf5r);library(jsonlite)})
source(args[2])
f <- H5File$new(args[3],'r')
x <- f[['X']]
dims <- h5attr(x,'shape')
counts <- new('dgCMatrix',x=as.double(x[['data']][]),
  i=as.integer(x[['indices']][]),p=as.integer(x[['indptr']][]),
  Dim=as.integer(rev(dims)),Dimnames=list(f[['var/_index']][],f[['obs/_index']][]))
f$close_all()
cfg <- list(seed=as.integer(args[5]),threads=1L)
if(length(args)==6L) cfg$doubletfinder <- list(pca_tolerance=as.numeric(args[6]))
result <- run_doubletfinder(counts,cfg,args[4],trace=cfg$seed==0L)
writeLines(capture.output(sessionInfo()),file.path(args[4],'session.txt'))
