# Five independent calls to the original R package through public APIs only.
# Aggregate real scores before one public thresholding call. No native scores,
# classes, artificial cells or training masks are inputs to this reference.
combine_scdblfinder_runs <- function(tables, cells, required_runs=5L) {
  # Fragment/barcode matching can attach a transient lookup cache attribute.
  # Validate string values and order, without comparing this implementation cache.
  cells <- as.vector(cells)
  stopifnot(length(tables)==required_runs, required_runs==5L,
    length(cells)>20L, !anyDuplicated(cells))
  required <- c('type','src','score','include.in.training')
  real <- lapply(tables,function(d) {
    stopifnot(all(required %in% names(d)),
      all(is.finite(d$score)), all(d$score>=0 & d$score<=1),
      !anyNA(d$include.in.training),
      all(as.character(d$type) %in% c('real','doublet')))
    r <- d[as.character(d$type)=='real',required,drop=FALSE]
    stopifnot(identical(as.vector(rownames(r)),cells), all(as.character(r$src)=='real'))
    r
  })
  scores <- vapply(real,function(x) as.numeric(x$score),numeric(length(cells)))
  masks <- vapply(real,function(x) as.logical(x$include.in.training),logical(length(cells)))
  averaged <- real[[1]]
  averaged$score <- rowMeans(scores)
  averaged$include.in.training <- rowSums(masks)>required_runs/2
  stopifnot(any(averaged$include.in.training))
  artificial <- lapply(seq_along(tables),function(i) {
    d <- tables[[i]]
    z <- d[as.character(d$type)=='doublet',required,drop=FALSE]
    stopifnot(nrow(z)>0, all(as.character(z$src)=='artificial'))
    rownames(z) <- paste0('run',i,':',rownames(z))
    z
  })
  pooled <- do.call(rbind,c(list(averaged),artificial))
  stopifnot(!anyDuplicated(rownames(pooled)))
  list(table=pooled, real_scores=scores, real_training=masks)
}

run_scdblfinder_repeats <- function(counts, cfg, output) {
  stopifnot(identical(as.integer(cfg$doublet_runs),5L),
    identical(cfg$doublet_aggregation,'mean_score_pooled_artificial'),
    identical(cfg$doublet_capture_policy,'one_capture'),
    cfg$threads==16L, !dir.exists(output),
    as.character(utils::packageVersion('scDblFinder'))=='1.22.0')
  dir.create(output,recursive=TRUE)
  old_kind <- RNGkind()
  old_seed <- if(exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE))
    get('.Random.seed',envir=.GlobalEnv) else NULL
  on.exit({
    do.call(RNGkind,as.list(old_kind))
    if(is.null(old_seed)) {
      if(exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE))
        rm('.Random.seed',envir=.GlobalEnv)
    } else assign('.Random.seed',old_seed,envir=.GlobalEnv)
  },add=TRUE)
  cells <- as.vector(colnames(counts))
  stopifnot(!is.null(cells), !anyDuplicated(cells),
    all(is.finite(counts@x)),all(counts@x>=0),
    all(Matrix::colSums(counts)>0))
  seeds <- as.integer((as.double(cfg$seed)+(0:4)*104729) %% 2147483647)
  stopifnot(length(unique(seeds))==5L)
  receipt <- list(schema='reference-scdblfinder-five-runs/1',completed=FALSE,
    n_runs_requested=5L,n_runs_completed=0L,package_version='1.22.0',
    capture_policy='one_capture',input_cells=length(cells),
    score_aggregation='arithmetic mean of five real-cell classifier scores',
    artificial_policy='pool all independently generated artificial-doublet scores',
    real_training_policy='included in the returned training mask in at least three of five runs',
    threshold_api='scDblFinder::doubletThresholding(method=optim)',
    threshold_parameters=list(dbr=NULL,dbr.sd=NULL,dbr.per1k=0.008,
      stringency=0.5,perSample=FALSE),
    default_policy='Retain original R package loading-rate and uncertainty defaults; native threshold implementation remains independent.',
    rng='Mersenne-Twister/Inversion/Rejection; independent R and BiocParallel seed per run',
    seeds=as.list(seeds),parallel=list(concurrent_runs=1L,BiocParallel_workers=16L,
      BLAS_threads=1L,OMP_threads=1L),runs=list())
  write_receipt <- function() jsonlite::write_json(receipt,file.path(output,'record.json'),
    auto_unbox=TRUE,pretty=TRUE,digits=NA,null='null')
  write_receipt()
  tables <- vector('list',5L)
  for(i in seq_len(5L)) {
    message('scDblFinder independent run ',i,'/5; seed=',seeds[i])
    RNGkind('Mersenne-Twister','Inversion','Rejection');set.seed(seeds[i])
    workers <- BiocParallel::MulticoreParam(workers=cfg$threads,RNGseed=seeds[i])
    start <- proc.time()
    # 1.22.0 has no xgb.nthreads formal. Do not pass a development-version
    # parameter through ... to a different public routine.
    d <- scDblFinder::scDblFinder(SingleCellExperiment::SingleCellExperiment(
      list(counts=counts)),returnType='table',BPPARAM=workers)
    elapsed <- proc.time()-start
    tables[[i]] <- as.data.frame(d)
    path <- file.path(output,paste0('run',i,'.rds'))
    saveRDS(d,path,compress=FALSE)
    r <- tables[[i]][as.character(d$type)=='real',,drop=FALSE]
    stopifnot(identical(as.vector(rownames(r)),cells))
    utils::write.table(data.frame(barcode=cells,score=r$score,
      class=as.character(r$class),include_in_training=r$include.in.training),
      file.path(output,paste0('run',i,'.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
    receipt$runs[[as.character(i)]] <- list(run=i,seed=seeds[i],status='complete',
      seconds=unname(elapsed[['elapsed']]),
      cpu_seconds=unname(sum(elapsed[c('user.self','sys.self','user.child','sys.child')])),
      real_cells=nrow(r),artificial_cells=sum(as.character(d$type)=='doublet'),
      single_run_doublets=sum(as.character(r$class)=='doublet'))
    receipt$n_runs_completed <- i
    write_receipt()
  }
  combined <- combine_scdblfinder_runs(tables,cells)
  d <- combined$table
  # Use the package's public optimizer, with its established rate/uncertainty
  # defaults on a table containing each real cell exactly once. Artificial
  # doublets are pooled; they must not multiply the real loading expectation.
  threshold <- scDblFinder::doubletThresholding(d,method='optim',
    dbr=NULL,dbr.sd=NULL,dbr.per1k=0.008,stringency=0.5,perSample=FALSE,
    returnType='threshold')
  stopifnot(length(threshold)==1L,is.finite(threshold),threshold>=0,threshold<=1)
  scores <- rowMeans(combined$real_scores)
  classes <- ifelse(scores>threshold,'doublet','singlet')
  saveRDS(d,file.path(output,'threshold_input.rds'),compress=FALSE)
  utils::write.table(data.frame(barcode=rownames(d),d),
    file.path(output,'threshold_input.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
  calls <- data.frame(barcode=cells,score=scores,class=classes,
    include_in_training=rowSums(combined$real_training)>=3L)
  utils::write.table(calls,file.path(output,'aggregate.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
  receipt$threshold <- unname(threshold)
  receipt$pooled_artificial_cells <- nrow(d)-length(cells)
  receipt$n_doublets <- sum(classes=='doublet')
  receipt$completed <- TRUE
  write_receipt()
  list(score=scores,class=classes,record=receipt)
}
