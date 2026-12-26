# DoubletFinder 2.0.6 (CC0) through its package functions. One run, not an
# average: the documented second call reuses pANN to adjust the expected count.
doubletfinder_defaults <- function() list(
  nfeatures=2000L, loess_span=0.3, scale_factor=10000, scale_max=10,
  dims=10L, pca_tolerance=1e-5, pN=0.25, pK="sweep", sweep_cells=10000L,
  rate_per_1000=0.008, homotypic=TRUE, cluster_k=20L,
  cluster_resolution=0.8, cluster_algorithm=1L,cluster_starts=10L,cluster_iterations=10L)

run_doubletfinder <- function(counts, cfg, output, trace=FALSE) {
  stopifnot(!dir.exists(output), requireNamespace('DoubletFinder',quietly=TRUE),
    as.character(utils::packageVersion('DoubletFinder'))=='2.0.6',
    utils::packageDescription('DoubletFinder')$License=='CC0',
    length(cfg$seed)==1L, is.finite(cfg$seed), cfg$seed>=0,
    !anyDuplicated(colnames(counts)), !anyDuplicated(rownames(counts)),
    all(is.finite(counts@x)), all(counts@x>=0), all(Matrix::colSums(counts)>0))
  p <- utils::modifyList(doubletfinder_defaults(),
    if(is.null(cfg$doubletfinder)) list() else cfg$doubletfinder)
  # Package sweep grid and maximum sample size are fixed by its public API.
  stopifnot(p$sweep_cells==10000L, ncol(counts)>p$dims+2L,
    p$pN>0, p$pN<1, p$rate_per_1000>0, p$cluster_algorithm==1L)
  dir.create(output,recursive=TRUE)
  began <- proc.time()[['elapsed']]
  old <- options(Seurat.object.assay.version='v3');on.exit(options(old),add=TRUE)
  future::plan('sequential')
  write_tsv <- function(x,name) utils::write.table(x,file.path(output,name),
    sep='\t',row.names=FALSE,quote=FALSE)
  write_matrix <- function(x,name) {
    f <- file(file.path(output,paste0(name,'.bin')),'wb')
    writeBin(as.double(x),f,size=8,endian='little');close(f)
    jsonlite::write_json(list(rows=nrow(x),cols=ncol(x)),
      file.path(output,paste0(name,'.shape.json')),auto_unbox=TRUE)
  }
  options(digits=17)
  RNGkind('Mersenne-Twister','Inversion','Rejection');set.seed(cfg$seed)
  obj <- Seurat::CreateSeuratObject(counts)
  obj <- Seurat::NormalizeData(obj,scale.factor=p$scale_factor,verbose=FALSE)
  obj <- Seurat::FindVariableFeatures(obj,selection.method='vst',nfeatures=p$nfeatures,
    loess.span=p$loess_span,verbose=FALSE)
  obj <- Seurat::ScaleData(obj,scale.max=p$scale_max,verbose=FALSE)
  obj <- Seurat::RunPCA(obj,npcs=p$dims,seed.use=cfg$seed,tol=p$pca_tolerance,verbose=FALSE)
  # The workflow needs annotations. Use Seurat's default Louvain resolution
  # and k, with exact Euclidean search to match the suite's neighbor rule.
  set.seed(cfg$seed)
  obj <- Seurat::FindNeighbors(obj,dims=seq_len(p$dims),k.param=p$cluster_k,
    nn.method='rann',nn.eps=0,prune.SNN=1/15,verbose=FALSE)
  # Seurat's singleton reassignment hardcodes set.seed(1). Forward this seeded
  # step as well, through local closures without changing the installed code.
  cluster_env <- new.env(parent=asNamespace('Seurat'))
  singleton <- get('GroupSingletons',asNamespace('Seurat'));environment(singleton)<-cluster_env
  cluster_env$GroupSingletons <- singleton
  cluster_env$set.seed <- function(seed,...) base::set.seed(cfg$seed,...)
  cluster_fun <- getS3method('FindClusters','default',envir=asNamespace('Seurat'))
  environment(cluster_fun) <- cluster_env
  cluster_labels <- cluster_fun(obj[['RNA_snn']],resolution=p$cluster_resolution,
    algorithm=p$cluster_algorithm,random.seed=cfg$seed,n.start=p$cluster_starts,
    n.iter=p$cluster_iterations,verbose=FALSE)[[1]]
  SeuratObject::Idents(obj) <- cluster_labels
  homotypic <- if(p$homotypic) DoubletFinder::modelHomotypic(SeuratObject::Idents(obj)) else 0
  n_exp <- round(p$rate_per_1000*ncol(counts)^2/1000)
  n_adjusted <- round(n_exp*(1-homotypic))
  stopifnot(n_exp<=ncol(counts))
  write_tsv(data.frame(barcode=colnames(obj),cluster=as.character(SeuratObject::Idents(obj))), 'clusters.tsv')
  write_tsv(data.frame(feature=SeuratObject::VariableFeatures(obj)), 'initial_features.tsv')
  if(trace) {
    write_tsv(data.frame(feature=rownames(obj[['RNA']][[]]),obj[['RNA']][[]]),'initial_hvg.tsv')
    write_tsv(data.frame(feature=rownames(SeuratObject::LayerData(obj,layer='scale.data'))), 'initial_scaled_features.tsv')
    write_matrix(SeuratObject::LayerData(obj,layer='scale.data'),'initial_scaled')
    write_matrix(SeuratObject::Embeddings(obj,'pca'),'initial_pcs')
    saveRDS(obj@commands,file.path(output,'initial_commands.rds'))
  }

  # Local closures preserve package bodies. The only production interception
  # forwards the chain seed to the package's internal RunPCA calls. The package
  # otherwise omits seed.use and silently uses Seurat's constant 42.
  env <- new.env(parent=asNamespace('DoubletFinder'))
  for(name in c('paramSweep','parallel_paramSweep','doubletFinder')) {
    f <- get(name,asNamespace('DoubletFinder'));environment(f)<-env;assign(name,f,env)
  }
  phase <- 'sweep'; iteration <- 0L; pending <- list()
  env$sample <- function(x,size,replace=FALSE,prob=NULL) {
    ans <- base::sample(x,size,replace,prob)
    if(trace) {
      if(!replace && length(x)>10000L && size==10000L)
        write_tsv(data.frame(index=ans-1L),'sweep_subset.tsv')
      else if(replace) pending[[length(pending)+1L]] <<- ans
    }
    ans
  }
  env$RunPCA <- function(object,...) {
    object <- Seurat::RunPCA(object,...,seed.use=cfg$seed,tol=p$pca_tolerance)
    if(trace) {
      iteration <<- iteration+1L
      prefix <- paste0(phase,iteration)
      write_tsv(data.frame(feature=rownames(object[['RNA']][[]]),object[['RNA']][[]]),paste0(prefix,'_hvg.tsv'))
      real <- colnames(object)[!grepl('^X[0-9]+$',colnames(object))]
      stopifnot(length(pending)==2L)
      write_tsv(data.frame(a=match(pending[[1]],real)-1L,b=match(pending[[2]],real)-1L),paste0(prefix,'_parents.tsv'))
      write_tsv(data.frame(feature=SeuratObject::VariableFeatures(object)),paste0(prefix,'_features.tsv'))
      scaled <- SeuratObject::LayerData(object,layer='scale.data')
      write_tsv(data.frame(feature=rownames(scaled)),paste0(prefix,'_scaled_features.tsv'))
      write_matrix(scaled,paste0(prefix,'_scaled'))
      write_matrix(SeuratObject::Embeddings(object,'pca'),paste0(prefix,'_pcs'))
      pending <<- list()
    }
    object
  }
  set.seed(cfg$seed)
  if(identical(p$pK,'sweep')) {
    sweep <- env$paramSweep(obj,PCs=seq_len(p$dims),sct=FALSE,num.cores=1)
    stats <- DoubletFinder::summarizeSweep(sweep,GT=FALSE)
    grDevices::pdf(file.path(output,'pk_selection.pdf'))
    bcmvn <- DoubletFinder::find.pK(stats);grDevices::dev.off()
    eligible <- which(is.finite(bcmvn$BCmetric))
    if(!length(eligible)) stop('DoubletFinder sweep has no finite BCmetric')
    best <- eligible[which.max(bcmvn$BCmetric[eligible])]
    pk <- as.numeric(as.character(bcmvn$pK[best]))
    write_tsv(stats,'sweep_statistics.tsv');write_tsv(bcmvn,'pk_selection.tsv')
    if(trace) {
      scores <- do.call(cbind,lapply(sweep,function(x)x$pANN))
      write_matrix(scores,'sweep_scores')
      write_tsv(data.frame(name=names(sweep)),'sweep_names.tsv')
      saveRDS(sweep,file.path(output,'sweep.rds'),compress=FALSE)
    }
  } else pk <- as.numeric(p$pK)
  phase <- 'final';iteration <- 0L;pending <- list();set.seed(cfg$seed)
  # Package 2.0.6's 1:nExp indexes one cell when nExp=0. Use nExp>=1 to
  # obtain pANN, then explicitly produce no calls for a zero expectation.
  result <- env$doubletFinder(obj,PCs=seq_len(p$dims),pN=p$pN,pK=pk,
    nExp=max(1L,n_adjusted),reuse.pANN=NULL,sct=FALSE)
  score_key <- tail(grep('^pANN_',colnames(result[[]]),value=TRUE),1)
  class_key <- tail(grep('^DF.classifications_',colnames(result[[]]),value=TRUE),1)
  score <- result[[score_key]][,1]
  cls <- if(n_adjusted==0) rep('singlet',length(score)) else tolower(result[[class_key]][,1])
  calls <- data.frame(barcode=colnames(result),score=score,class=cls)
  write_tsv(calls,'aggregate.tsv')
  receipt <- list(schema='reference-doubletfinder/1',completed=TRUE,seed=cfg$seed,
    package_version='2.0.6',package_commit='1b244d8f0d54b4b1cb4365639931bbb16f01e1cd',
    license='CC0',parameters=p,n_runs=1L,aggregation='none',
    input_cells=ncol(counts),pK=pk,homotypic=homotypic,n_expected=n_exp,
    n_expected_adjusted=n_adjusted,n_doublets=sum(cls=='doublet'),
    preprocessing='LogNormalize; vst; center and sample-SD scale, upper clip; PCA weighted by singular values',
    sweep_features='ScaleData command features retained by package; recorded in exact-check exports',
    adaptations=c('Internal PCA seed.use is the chain seed',
      'Seurat singleton reassignment seed is the chain seed',
      'Exact RANN neighbors for annotation clustering; Euclidean full distances for pANN',
      'First finite BCmetric maximum in grid order; no manual pK review',
      'Zero expected count produces zero calls'),
    workers=list(sweep=1L,BLAS=Sys.getenv('OPENBLAS_NUM_THREADS'),OMP=Sys.getenv('OMP_NUM_THREADS')),
    seconds=unname(proc.time()[['elapsed']]-began))
  jsonlite::write_json(receipt,file.path(output,'record.json'),pretty=TRUE,auto_unbox=TRUE,digits=NA)
  list(score=score,class=cls,record=receipt)
}
