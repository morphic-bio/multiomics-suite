#!/usr/bin/env Rscript
# Independent reference analysis. Uses public APIs, never package internals.
# Input is fresh Cell Ranger ARC output, or explicitly labelled shared-input smoke.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
suppressPackageStartupMessages({
  library(jsonlite); library(Matrix); library(Seurat); library(Signac); library(presto)
  library(SingleCellExperiment); library(scDblFinder); library(BiocParallel)
  library(GenomicRanges); library(Rsamtools); library(rtracklayer)
  library(chromVAR); library(motifmatchr); library(TFBSTools); library(hdf5r)
})
cfg <- fromJSON(args[1], simplifyVector=TRUE)
chain_dir <- dirname(sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)))
source(file.path(chain_dir,'doublet_method.R'))
source(file.path(chain_dir,'doubletfinder.R'))
doublet_method <- reference_doublet_method(cfg)
source(file.path(dirname(sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE))),
  'repeated_scdblfinder.R'))
source(file.path(dirname(sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE))),
  'single_resolution_clustering.R'))
if(!exists('bounded_atac_markers',mode='function'))
  source(file.path(dirname(sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE))),
    'bounded_atac_markers.R'))
out <- cfg$output
stopifnot(!dir.exists(out), cfg$scope %in% c('independent_arc', 'shared_input_smoke'))
dir.create(out, recursive=TRUE)
options(Seurat.object.assay.version='v3', future.globals.maxSize=32*1024^3,
  future.rng.onMisuse='error')
future::plan('sequential')
parallel_stages <- c('atac_markers_lr','fragment_qc','cluster_peak_calling','gene_activity',
  'rna_neighbors_leiden_umap','wnn_leiden_umap','atac_neighbors_leiden_umap',
  'gene_activity_normalize','rna_markers','gene_activity_markers')
stopifnot(cfg$threads >= 1L, requireNamespace('RhpcBLASctl',quietly=TRUE))
options(mc.cores=cfg$threads)
blas_stages <- c('rna_normalize_hvg_pca','protein_dsb','protein_pca_leiden_umap','atac_tfidf_lsi')
bioc_stages <- c('scDblFinder_pre_qc','motif_scan_chromvar')
register(SerialParam())
set.seed(cfg$seed)
record <- list(config=cfg, completed=FALSE, stages=list(),
  parallel=list(future_workers=cfg$threads, BiocParallel_workers=cfg$threads,
    future_stages=parallel_stages, blas_stages=blas_stages, BiocParallel_stages=bioc_stages,
    RhpcBLASctl=as.character(packageVersion('RhpcBLASctl')),
    leiden_dispatch=list(resolutions=1L, future_workers=1L,
      reason='One resolution is one Leiden task; seed singleton reassignment in the parent and restore the worker plan.'),
    budget_note='Worker counts are configured capacities; stage CPU seconds and telemetry measure actual utilization.',
    OPENBLAS_CORETYPE=Sys.getenv('OPENBLAS_CORETYPE'),
    OPENBLAS_NUM_THREADS=Sys.getenv('OPENBLAS_NUM_THREADS'), OMP_NUM_THREADS=Sys.getenv('OMP_NUM_THREADS')),
  leiden_seed=max(1L,cfg$seed),
  versions=setNames(lapply(c('Seurat','Signac','scDblFinder','chromVAR','motifmatchr',
    'TFBSTools','Matrix','leidenbase','uwot','presto'), function(p) as.character(packageVersion(p))),
    c('Seurat','Signac','scDblFinder','chromVAR','motifmatchr','TFBSTools','Matrix','leidenbase','uwot','presto')),
  R=R.version.string)
save_record <- function() write_json(record, file.path(out,'record.json'),
  auto_unbox=TRUE, pretty=TRUE, digits=NA, null='null')
write_json(list(scope=cfg$scope,config=cfg,software=record$versions,parallel=record$parallel),
  file.path(out,'plan.json'),auto_unbox=TRUE,pretty=TRUE,digits=NA)
timed <- function(name, expr) {
  start <- proc.time()[['elapsed']]
  code <- substitute(expr)
  caller <- parent.frame()
  if(name %in% parallel_stages) future::plan('multicore',workers=cfg$threads)
  else future::plan('sequential')
  blas_threads <- if(name %in% blas_stages) cfg$threads else 1L
  RhpcBLASctl::blas_set_num_threads(blas_threads)
  RhpcBLASctl::omp_set_num_threads(1L)
  register(if(name %in% bioc_stages) MulticoreParam(workers=cfg$threads,RNGseed=cfg$seed) else SerialParam())
  capacity <- list(core_budget=cfg$threads, future_workers=future::nbrOfWorkers(),
    BiocParallel_workers=BiocParallel::bpworkers(BiocParallel::bpparam()),
    BLAS_threads=RhpcBLASctl::blas_get_num_procs(),
    explicit_fork_workers=if(name %in% c('peak_gene_links','motif_markers')) cfg$threads else 0L,
    PSOCK_workers=if(name=='atac_markers_lr') cfg$threads else 0L,
    future_plan_used=name!='atac_markers_lr')
  on.exit({future::plan('sequential'); RhpcBLASctl::blas_set_num_threads(1L); register(SerialParam())},add=TRUE)
  record$stages[[name]] <<- list(status='running', parallel=capacity)
  cpu_start <- proc.time()
  message('START ',name,'; future=',capacity$future_workers,'; BiocParallel=',capacity$BiocParallel_workers,
    '; BLAS=',capacity$BLAS_threads,'; explicit_fork=',capacity$explicit_fork_workers,
    '; PSOCK=',capacity$PSOCK_workers)
  save_record()
  # Stage temporaries must not accumulate in .GlobalEnv: Signac performs a GC
  # per tested gene, so retaining obsolete multi-million-row GTF objects is costly.
  result <- tryCatch(eval(code,envir=new.env(parent=caller)), error=function(e) {
    record$stages[[name]] <<- list(status='failed', parallel=capacity, error=conditionMessage(e),
      seconds=proc.time()[['elapsed']]-start)
    save_record()
    stop(e)
  })
  record$stages[[name]] <<- list(status='complete', parallel=capacity,
    cpu_seconds=unname(sum((proc.time()-cpu_start)[c('user.self','sys.self','user.child','sys.child')])),
    seconds=proc.time()[['elapsed']]-start)
  save_record()
  message('COMPLETE ',name)
  result
}
tsv <- function(x, name) write.table(x, file.path(out,name), sep='\t', quote=FALSE, row.names=FALSE)
write_matrix <- function(x, name) {
  h <- H5File$new(file.path(out,paste0(name,'.h5')), 'w')
  h[['values']] <- as.matrix(x)
  h[['features']] <- rownames(x)
  h[['cells']] <- colnames(x)
  h$close_all()
}
read_mu <- function(path, modality) {
  f <- H5File$new(path,'r'); on.exit(f$close_all())
  a <- f[[paste0('mod/',modality)]]
  g <- if(a$exists('layers/counts')) a[['layers/counts']] else a[['X']]
  stopifnot(h5attr(g,'encoding-type') == 'csr_matrix')
  x <- sparseMatrix(i=g[['indices']][]+1L, p=as.integer(g[['indptr']][]),
    x=as.numeric(g[['data']][]), dims=rev(h5attr(g,'shape')))
  rownames(x) <- a[[paste0('var/',h5attr(a[['var']],'_index'))]][]
  colnames(x) <- a[[paste0('obs/',h5attr(a[['obs']],'_index'))]][]
  x
}
inputs <- timed('load_counts', {
  if(cfg$scope=='independent_arc') {
    m <- Read10X_h5(cfg$matrix_h5, use.names=FALSE)
    list(rna=m[['Gene Expression']], atac=m[['Peaks']])
  } else {
    m <- list(rna=read_mu(cfg$h5mu,'rna'), atac=read_mu(cfg$h5mu,'atac'))
    # Native MuData omits the GEM suffix; its exported fragments use -1.
    for(k in names(m)) colnames(m[[k]]) <- paste0(sub('-1$','',colnames(m[[k]])),'-1')
    m
  }
})
stopifnot(identical(colnames(inputs$rna),colnames(inputs$atac)), ncol(inputs$rna)>20)
record$input_cells <- ncol(inputs$rna)
writeLines(colnames(inputs$rna),file.path(out,'input_cells.txt'))
annotation <- timed('reference_annotation', {
  g <- import(cfg$gtf)
  if(!'gene_biotype' %in% colnames(mcols(g))) g$gene_biotype <- g$gene_type
  g
})
obj <- timed('assemble', {
  o <- CreateSeuratObject(inputs$rna, assay='RNA', min.cells=0, min.features=0)
  o[['ATAC']] <- CreateChromatinAssay(inputs$atac, sep=c(':','-'),
    fragments=cfg$fragments, annotation=annotation, min.cells=0, min.features=0)
  o
})
sce <- timed(if(doublet_method=='scdblfinder') 'scDblFinder_pre_qc' else 'DoubletFinder_pre_qc',
  run_reference_doublets(inputs$rna,cfg,file.path(out,'doublet_runs')))
obj$doublet_score <- sce$score
obj$doublet_class <- sce$class
record$doublet_protocol <- sce$record
save_record()
rm(sce, inputs); invisible(gc())
obj <- timed('fragment_qc', {
  DefaultAssay(obj) <- 'ATAC'
  obj <- NucleosomeSignal(obj, n=NULL, verbose=FALSE)
  obj <- TSSEnrichment(obj, fast=TRUE, verbose=FALSE)
  f <- CountFragments(cfg$fragments, cells=colnames(obj))
  obj$fragment_count <- f$frequency_count[match(colnames(obj),f$CB)]
  obj$fragment_count[is.na(obj$fragment_count)] <- 0
  obj
})
obj <- timed('filter_cells', {
  mito <- unique(annotation$gene_id[as.character(seqnames(annotation)) %in% c('chrM','MT')])
  x <- GetAssayData(obj, assay='RNA', layer='counts')
  obj$percent_mito <- 100*Matrix::colSums(x[intersect(mito,rownames(x)),,drop=FALSE])/pmax(Matrix::colSums(x),1)
  limit <- median(obj$percent_mito)+3*mad(obj$percent_mito, constant=1.4826)
  keep <- obj$nCount_RNA>=cfg$min_rna_counts & obj$nFeature_RNA>=cfg$min_rna_genes &
    obj$fragment_count>=cfg$min_atac_fragments & obj$TSS.enrichment>=cfg$min_tsse &
    obj$nucleosome_signal<=cfg$max_nucleosome & obj$percent_mito<=limit & obj$doublet_class=='singlet'
  keep[is.na(keep)] <- FALSE
  tsv(data.frame(barcode=colnames(obj), obj[[]], retained=keep), 'qc.tsv')
  record$mitochondrial_limit_percent <<- limit
  record$retained_cells <<- sum(keep)
  stopifnot(sum(keep)>20)
  subset(obj,cells=colnames(obj)[keep])
})
obj <- timed('rna_normalize_hvg_pca', {
  DefaultAssay(obj) <- 'RNA'
  obj <- NormalizeData(obj, scale.factor=10000, verbose=FALSE)
  obj <- FindVariableFeatures(obj, selection.method='vst', nfeatures=cfg$hvg, verbose=FALSE)
  obj <- ScaleData(obj, scale.max=10, verbose=FALSE)
  RunPCA(obj, npcs=cfg$dims, seed.use=cfg$seed, verbose=FALSE)
})
cluster <- function(o,reduction,dims,prefix) {
  o <- FindNeighbors(o,reduction=reduction,dims=dims,k.param=15,
    graph.name=c(paste0(prefix,'_nn'),paste0(prefix,'_snn')),verbose=FALSE)
  o <- find_clusters_single_resolution(o,graph.name=paste0(prefix,'_snn'),algorithm=4,
    resolution=cfg$resolution,random.seed=max(1L,cfg$seed),verbose=FALSE)
  o[[paste0(prefix,'_leiden')]] <- as.character(Idents(o))
  RunUMAP(o,reduction=reduction,dims=dims,n.neighbors=15,min.dist=0.5,
    n.epochs=500,seed.use=cfg$seed,reduction.name=paste0(prefix,'.umap'),verbose=FALSE)
}
obj <- timed('rna_neighbors_leiden_umap', cluster(obj,'pca',seq_len(cfg$dims),'rna'))
obj <- timed('cluster_peak_calling', {
  DefaultAssay(obj) <- 'ATAC'
  dir.create(file.path(out,'macs3'))
  dir.create(file.path(out,'split_fragments'))
  # Signac/MACS3 are allowed their published fragment/peak conventions.
  # Do not relabel these as identical to native paired-insertion summit peaks.
  peaks <- CallPeaks(obj,assay='ATAC',group.by='rna_leiden',macs2.path=cfg$macs3,
    effective.genome.size=2913022398, additional.args='--pvalue 1e-5',
    outdir=file.path(out,'macs3'),fragment.tempdir=file.path(out,'split_fragments'),
    cleanup=FALSE,verbose=FALSE)
  stopifnot(length(peaks)>cfg$dims)
  counts <- FeatureMatrix(Fragments(obj),features=peaks,cells=colnames(obj),verbose=FALSE)
  obj[['ATAC']] <- CreateChromatinAssay(counts, fragments=Fragments(obj),
    annotation=annotation,min.cells=0,min.features=0)
  tsv(data.frame(chrom=as.character(seqnames(peaks)),start=start(peaks)-1L,end=end(peaks)), 'peaks.bed.tsv')
  obj
})
activity <- timed('gene_activity', GeneActivity(obj,assay='ATAC',extend.upstream=2000,
  extend.downstream=0,biotypes='protein_coding',gene.id=TRUE,max.width=NULL,verbose=FALSE))
timed('write_gene_activity', saveRDS(activity,file.path(out,'gene_activity.rds'),compress=FALSE))
rm(activity); invisible(gc())
# Later analyses need gene coordinates, not every exon/CDS record. Release the
# large annotation before original Signac's repeated per-gene garbage collection.
gene_coords <- annotation[annotation$type=='gene']
stopifnot(length(gene_coords)>0, !anyDuplicated(gene_coords$gene_id))
Annotation(obj[['ATAC']]) <- gene_coords
rm(annotation); invisible(gc())
obj <- timed('atac_tfidf_lsi', {
  DefaultAssay(obj) <- 'ATAC'
  obj <- RunTFIDF(obj,method=1,scale.factor=10000,verbose=FALSE)
  obj <- FindTopFeatures(obj,min.cutoff='q5',verbose=FALSE)
  # Signac 1.15 does not consume seed.use; seed the public R RNG explicitly.
  set.seed(cfg$seed)
  obj <- RunSVD(obj,n=cfg$dims,verbose=FALSE)
  # The old image's auto-selected Cooperlake BLAS kernel on Granite Rapids
  # silently corrupted this decomposition. Check the actual fitted matrix,
  # rather than accepting finite but mathematically invalid embeddings.
  z <- Misc(obj[['lsi']])
  x <- GetAssayData(obj,assay='ATAC',layer='data')[VariableFeatures(obj[['ATAC']]),]
  errors <- c(u_orthogonality=max(abs(crossprod(z$u)-diag(ncol(z$u)))),
    v_orthogonality=max(abs(crossprod(z$v)-diag(ncol(z$v)))),
    relative_residual=norm(as.matrix(t(x)%*%z$v-sweep(z$u,2,z$d,'*')),'F')/sqrt(sum(x@x^2)))
  record$svd_validation <<- as.list(errors)
  stopifnot(all(is.finite(errors)),all(errors<1e-4))
  obj
})
lsi <- Embeddings(obj,'lsi')
depth_cor <- apply(lsi,2,function(x)cor(x,log1p(obj$nCount_ATAC)))
lsi_dims <- which(is.finite(depth_cor) & abs(depth_cor)<=0.5)
stopifnot(length(lsi_dims)>0)
record$lsi <- list(depth_correlation=depth_cor,retained_dimensions=lsi_dims)
obj <- timed('atac_neighbors_leiden_umap', cluster(obj,'lsi',lsi_dims,'atac'))
obj <- timed('wnn_leiden_umap', {
  obj <- FindMultiModalNeighbors(obj,reduction.list=list('pca','lsi'),
    dims.list=list(seq_len(cfg$dims),lsi_dims),k.nn=20,knn.range=200,verbose=FALSE)
  message('WNN neighbors complete; clustering one resolution')
  obj <- find_clusters_single_resolution(obj,graph.name='wsnn',algorithm=4,resolution=cfg$resolution,
    random.seed=max(1L,cfg$seed),verbose=FALSE)
  obj$wnn_leiden <- as.character(Idents(obj))
  RunUMAP(obj,nn.name='weighted.nn',min.dist=0.5,n.epochs=500,seed.use=cfg$seed,
    reduction.name='wnn.umap',verbose=FALSE)
})
marker_table <- function(assay,method,min_pct,latent=NULL,slot='data') {
  DefaultAssay(obj) <- assay
  Idents(obj) <- obj$wnn_leiden
  tables <- lapply(levels(Idents(obj)),function(group) {
    if(sum(Idents(obj)==group)<3 || sum(Idents(obj)!=group)<3) stop('insufficient marker group: ',group)
    x <- FindMarkers(obj,ident.1=group,assay=assay,test.use=method,
      slot=slot,latent.vars=latent,min.pct=min_pct,logfc.threshold=0,
      min.cells.feature=0,min.cells.group=3,only.pos=FALSE,verbose=FALSE)
    if(!nrow(x)) return(NULL)
    x$feature <- rownames(x); x$group <- group
    x$p_bh_group <- p.adjust(x$p_val,method='BH')
    x
  })
  do.call(rbind,tables)
}
timed('rna_markers', tsv(marker_table('RNA','wilcox',0),'rna_markers.tsv'))
obj$log_depth <- log1p(obj$nCount_ATAC)
timed('checkpoint_before_atac_markers', saveRDS(obj,file.path(out,'pre_atac_markers.rds'),compress=FALSE))
timed('atac_markers_lr', {
  record$atac_marker_dispatch <<- '16 bounded feature slices through the public Seurat LR API'
  tsv(bounded_atac_markers(obj,cfg$threads,file.path(out,'atac_marker_chunks')),'atac_markers.tsv')
})
motif_scores <- timed('motif_scan_chromvar', {
  DefaultAssay(obj) <- 'ATAC'
  counts <- GetAssayData(obj,layer='counts')
  nonzero <- Matrix::rowSums(counts)>0
  counts <- counts[nonzero,,drop=FALSE]
  peaks <- granges(obj)[nonzero]
  seqs <- getSeq(FaFile(cfg$fasta),peaks)
  gc <- rowSums(Biostrings::letterFrequency(seqs,letters=c('C','G'),as.prob=TRUE))
  bases <- colSums(Biostrings::letterFrequency(seqs,letters=c('A','C','G','T')))
  bg <- bases/sum(bases)
  pfm <- readJASPARMatrix(cfg$motifs,matrixClass='PFM')
  pwm <- toPWM(pfm,type='log2probratio',pseudocounts=0.8,bg=bg)
  matches <- motifMatches(matchMotifs(pwm,seqs,bg=bg,p.cutoff=5e-5,out='matches'))
  set.seed(cfg$seed)
  back <- getBackgroundPeaks(counts,bias=gc,niterations=50,bs=50,w=0.1)
  cv <- computeDeviations(counts,matches,background_peaks=back)
  scores <- deviationScores(cv)
  rownames(scores) <- names(pwm)
  write_matrix(scores,'chromvar_scores')
  write_matrix(deviations(cv),'chromvar_deviations')
  # Preserve unscorable/nonfinite motifs explicitly, not as false zero scores.
  finite <- is.finite(scores)
  record$motifs <<- list(total=nrow(scores),finite_values=sum(finite),missing_values=sum(!finite),
    policy='Original motifmatchr behavior; differs from native strict unattainable-pvalue policy')
  stopifnot(any(finite),any(abs(scores[finite])>0))
  saveRDS(cv,file.path(out,'chromvar.rds'),compress=FALSE)
  scores
})
timed('motif_markers', {
  # chromVAR can have cell-specific undefined z-scores at this depth. Preserve
  # them in the output and call original R stats on each feature's finite cells.
  # Zero imputation, dropping every partially missing motif, or borrowing native
  # scores would change the comparison. RNA markers still use Seurat/Presto.
  groups <- as.character(obj$wnn_leiden)
  tables <- lapply(sort(unique(groups)),function(group) {
    rows <- parallel::mclapply(seq_len(nrow(motif_scores)),function(i) {
      z <- motif_scores[i,]
      a <- z[groups==group & is.finite(z)]
      b <- z[groups!=group & is.finite(z)]
      p <- if(length(a)>=3 && length(b)>=3) suppressWarnings(
        stats::wilcox.test(a,b,alternative='two.sided',exact=FALSE)$p.value) else NA_real_
      data.frame(feature=rownames(motif_scores)[i],group=group,p_val=p,
        n_group=length(a),n_rest=length(b),test_valid=is.finite(p),
        status=if(is.finite(p))'ok' else 'insufficient_finite_values_or_zero_variance')
    },mc.cores=cfg$threads,mc.set.seed=FALSE)
    x <- do.call(rbind,rows)
    x$p_bh_group <- p.adjust(x$p_val,method='BH')
    x
  })
  tsv(do.call(rbind,tables),'motif_markers.tsv')
})
if(isTRUE(cfg$links)) obj <- timed('peak_gene_links', {
  DefaultAssay(obj) <- 'ATAC'
  obj <- RegionStats(obj,genome=FaFile(cfg$fasta),verbose=FALSE)
  expression <- GetAssayData(obj,assay='RNA',layer='data')
  genes <- intersect(rownames(expression)[Matrix::rowSums(expression>0)>10],gene_coords$gene_id)
  stopifnot(length(genes)>0)
  chunks <- split(genes,(seq_along(genes)-1L) %% cfg$threads)
  # Signac 1.15's internal future loop does not declare future.seed. Partition
  # through its public genes.use API, with sequential unmodified calls inside
  # independent L'Ecuyer streams supplied by original R parallel.
  RNGkind("L'Ecuyer-CMRG"); set.seed(cfg$seed)
  record$links <<- list(genes=length(genes),workers=length(chunks),
    RNG="L'Ecuyer-CMRG with mclapply mc.set.seed=TRUE",seed=cfg$seed,
    partition='round-robin in RNA feature order',gene_coordinates='GTF gene records',
    score_cutoff=0,pvalue_cutoff=1)
  save_record()
  message('LinkPeaks: ',length(genes),' genes in ',length(chunks),' independently seeded workers')
  linked <- parallel::mclapply(chunks,function(genes) {
    future::plan('sequential')
    o <- LinkPeaks(obj,peak.assay='ATAC',expression.assay='RNA',gene.id=TRUE,
      gene.coords=gene_coords,genes.use=genes,distance=500000,min.cells=10,
      n_sample=200,pvalue_cutoff=1,score_cutoff=0,verbose=FALSE)
    Links(o)
  },mc.cores=cfg$threads,mc.set.seed=TRUE)
  stopifnot(all(vapply(linked,function(x)inherits(x,'GRanges'),logical(1))))
  Links(obj[['ATAC']]) <- do.call(c,unname(linked))
  tsv(as.data.frame(Links(obj)), 'peak_gene_links.tsv')
  obj
})
timed('write_outputs', {
  tsv(data.frame(barcode=colnames(obj),obj[[]]),'cells.tsv')
  for(r in Reductions(obj)) tsv(data.frame(barcode=colnames(obj),Embeddings(obj,r)),paste0(r,'.tsv'))
  saveRDS(obj,file.path(out,'reference.rds'),compress=FALSE)
  capture.output(sessionInfo(),file=file.path(out,'session.txt'))
})
record$completed <- TRUE
save_record()
