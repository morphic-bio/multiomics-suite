# Seurat parallelizes FindClusters over resolutions, not within one Leiden fit.
# Its parallel singleton reassignment can draw undeclared random numbers. Call
# the public serial dispatcher for our single resolution, then restore the
# caller's worker plan. Keep strict future RNG checks enabled everywhere.
find_clusters_single_resolution <- function(object, resolution, random.seed, ...) {
  stopifnot(length(resolution) == 1L, length(random.seed) == 1L)
  previous <- future::plan('sequential')
  on.exit(future::plan(previous), add=TRUE)
  set.seed(random.seed)
  Seurat::FindClusters(object, resolution=resolution, random.seed=random.seed, ...)
}

# Bounded marker helper bundled for the already-running v3 preparer.
# Original Seurat LR, partitioned by feature into fresh PSOCK workers. A worker
# receives only its sparse feature slice; it never inherits the full multimodal
# object. Public Seurat APIs only. Multiplicity is restored after concatenation.
atac_marker_slice <- function(path) {
  suppressPackageStartupMessages({library(Seurat);library(Matrix)})
  options(Seurat.object.assay.version='v3')
  future::plan('sequential')
  d <- readRDS(path)
  o <- Seurat::CreateSeuratObject(counts=d$counts,assay='ATAC',min.cells=0,min.features=0)
  o <- Seurat::SetAssayData(o,assay='ATAC',layer='data',new.data=d$data)
  o$group <- factor(d$groups,levels=d$levels)
  o$log_depth <- d$log_depth
  Seurat::Idents(o) <- o$group
  result <- lapply(d$levels,function(group) {
    x <- Seurat::FindMarkers(o,ident.1=group,assay='ATAC',test.use='LR',
      slot='counts',latent.vars='log_depth',min.pct=0.05,logfc.threshold=0,
      min.cells.feature=0,min.cells.group=3,only.pos=FALSE,verbose=FALSE)
    if(!nrow(x)) return(NULL)
    x$feature <- rownames(x);x$group <- group
    # FindMarkers uses all assay features for its Bonferroni denominator.
    # A slice is an execution partition, not a smaller hypothesis family.
    x$p_val_adj <- stats::p.adjust(x$p_val,method='bonferroni',n=d$total_features)
    x
  })
  list(pid=Sys.getpid(),table=do.call(rbind,result))
}

bounded_atac_markers <- function(object,workers,directory) {
  stopifnot(!dir.exists(directory),workers>=1L)
  dir.create(directory,recursive=TRUE)
  counts <- Seurat::GetAssayData(object,assay='ATAC',layer='counts')
  data <- Seurat::GetAssayData(object,assay='ATAC',layer='data')
  stopifnot(identical(dimnames(counts),dimnames(data)))
  groups <- as.character(object$wnn_leiden)
  levels <- levels(factor(groups))
  stopifnot(all(table(groups)>=3),all(length(groups)-table(groups)>=3))
  chunks <- split(seq_len(nrow(counts)),rep(seq_len(min(workers,nrow(counts))),length.out=nrow(counts)))
  paths <- vapply(seq_along(chunks),function(i) {
    p <- file.path(directory,paste0('input-',i,'.rds'))
    saveRDS(list(counts=counts[chunks[[i]],,drop=FALSE],data=data[chunks[[i]],,drop=FALSE],
      groups=groups,levels=levels,log_depth=object$log_depth,total_features=nrow(counts)),p,compress=FALSE)
    p
  },character(1))
  cluster <- parallel::makePSOCKcluster(workers,outfile=file.path(directory,'workers.log'))
  on.exit(parallel::stopCluster(cluster),add=TRUE)
  result <- parallel::parLapply(cluster,paths,atac_marker_slice)
  pids <- unique(vapply(result,function(x) x$pid,integer(1)))
  stopifnot(length(pids)==min(workers,length(paths)))
  combined <- do.call(rbind,lapply(result,function(x) x$table))
  if(is.null(combined)) stop('ATAC marker test returned no rows')
  combined$p_bh_group <- ave(combined$p_val,combined$group,FUN=function(x) stats::p.adjust(x,method='BH'))
  combined <- combined[order(match(combined$group,levels),combined$p_val,-abs(combined$avg_log2FC),combined$feature),,drop=FALSE]
  rownames(combined) <- NULL
  jsonlite::write_json(list(workers=workers,distinct_worker_pids=pids,
    total_features=nrow(counts),rows=nrow(combined),
    dispatch='Seurat FindMarkers LR on sparse feature slices in fresh PSOCK workers; serial inside each worker',
    multiplicity='Original all-feature Bonferroni and original per-group BH after concatenating all slices'),
    file.path(directory,'dispatch.json'),auto_unbox=TRUE,pretty=TRUE)
  combined
}
