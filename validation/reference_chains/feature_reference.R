# Public original-package APIs for features; sourced by multiassay_reference.R.
# Experimental design is shared input. Calls and fitted outputs are independent.
feature_key <- function(ids) gsub('_','-',ids,fixed=TRUE)
annotate_features <- function(obj,cfg,sets) {
  if(cfg$sample=='hiv') {
    state <- read.delim(cfg$hiv_state,check.names=FALSE)
    stopifnot(all(c('barcode','feature_id','count') %in% names(state)))
    for(id in unique(state$feature_id)) {
      x <- state[state$feature_id==id,]
      stopifnot(!anyDuplicated(x$barcode))
      values <- x$count[match(colnames(obj),x$barcode)];values[is.na(values)] <- 0
      obj[[id]] <- values
    }
    record$hiv_state <<- 'Imported approved published barcode/copy metadata; not de novo viral counting.'
  }
  if(length(sets$hash)) {
    demux <- function(ids) {
      o <- obj
      keys <- feature_key(ids)
      stopifnot(!anyDuplicated(keys))
      o[['hash']] <- CreateAssayObject(GetAssayData(obj,assay='HTO',layer='counts')[keys,,drop=FALSE])
      o <- NormalizeData(o,assay='hash',normalization.method='CLR',margin=2,verbose=FALSE)
      set.seed(cfg$seed)
      o <- MULTIseqDemux(o,assay='hash',autoThresh=TRUE,maxiter=10,
        qrange=seq(0.1,0.999,by=0.001),verbose=FALSE)
      stopifnot('MULTI_ID' %in% colnames(o[[]]))
      labels <- as.character(o$MULTI_ID)
      j <- match(labels,keys)
      labels[!is.na(j)] <- ids[j[!is.na(j)]]
      labels
    }
    if(cfg$sample=='dogmaplex') {
      pairs <- read.delim(cfg$hash_pairs,check.names=FALSE)
      obj$hash_a <- demux(unique(pairs$hash_a))
      obj$hash_b <- demux(unique(pairs$hash_b))
      key <- paste(obj$hash_a,obj$hash_b,sep='|')
      j <- match(key,paste(pairs$hash_a,pairs$hash_b,sep='|'))
      obj$hash_sample <- pairs$sample[j]
      plate <- read.delim(cfg$plate_map,check.names=FALSE)
      k <- match(key,paste(plate$hto_a,plate$hto_b,sep='|'))
      obj$plate_set <- plate$plate_set[k]
      obj$donor <- plate$donor[k]
      obj$dose <- plate$dose[k]
      record$hash <<- list(method='Original MULTIseqDemux independently on each experimental hash pool',
        mapped_cells=sum(!is.na(j)),design='Existing inferred plate map; production design confirmation outstanding',
        primary_cell_filter=FALSE)
    } else {
      obj$hash_sample <- demux(sets$hash)
      record$hash <<- list(method='Original MULTIseqDemux',
        assignments=as.list(table(obj$hash_sample)),primary_cell_filter=FALSE)
    }
    tsv(data.frame(barcode=colnames(obj),obj[[]]),'feature_identity.tsv')
  }
  if(length(sets$guide) || length(sets$celltag)) {
    calls <- read.csv(cfg$guide_calls,check.names=FALSE,stringsAsFactors=FALSE)
    stopifnot(all(c('cell_barcode','feature_call','num_features') %in% colnames(calls)),
      !anyDuplicated(calls$cell_barcode))
    names <- calls$feature_call[match(colnames(obj),calls$cell_barcode)]
    names[is.na(names)] <- ''
    obj$reference_feature_call <- names
    labels <- rep(NA_character_,ncol(obj))
    if(cfg$sample=='dogmaplex') {
      design <- read.delim(cfg$compound_map,check.names=FALSE)
      plates <- obj$plate_set
      design_key <- paste(design$plate_set,design$celltag)
      for(i in seq_along(names)) {
        if(!nzchar(names[i]) || is.na(plates[i])) next
        tags <- strsplit(names[i],'|',fixed=TRUE)[[1]]
        hit <- match(paste(plates[i],tags),design_key)
        target <- unique(design$compound[hit])
        if(length(target)==1L && !is.na(target)) labels[i] <- target
      }
    } else {
      design <- read.delim(cfg$guide_design,check.names=FALSE,colClasses='character')
      eligible <- if('eligible_for_tests' %in% colnames(design)) design$eligible_for_tests=='true' else rep(TRUE,nrow(design))
      nt <- design$non_targeting=='true'
      for(i in seq_along(names)) {
        if(!nzchar(names[i])) next
        ids <- strsplit(names[i],'|',fixed=TRUE)[[1]]
        j <- match(ids,design$guide_id)
        if(anyNA(j) || !all(eligible[j])) next
        targets <- unique(ifelse(nt[j],'NT',design$target[j]))
        if(length(targets)==1L) labels[i] <- targets
      }
    }
    obj$perturbation_target <- labels
    record$feature_calls <<- list(method='Original Cell Ranger protospacer calls',
      called_cells=sum(nzchar(names)),labelled_cells=sum(!is.na(obj$perturbation_target)),
      eligibility='Single verified target or controls only; unknown/mixed calls excluded only from perturbation analysis')
    tsv(data.frame(barcode=colnames(obj),obj[[]]),'feature_identity.tsv')
  }
  obj
}

normalize_protein <- function(obj,cfg,sets) {
  raw <- Read10X_h5(cfg$raw_matrix_h5,use.names=FALSE)[['Antibody Capture']][sets$protein,,drop=FALSE]
  totals <- log10(Matrix::colSums(raw))
  # Native pipeline also selects raw backgrounds outside its post-QC cell set.
  empty <- which(is.finite(totals) & totals>=1.5 & totals<=3 & !colnames(raw) %in% colnames(obj))
  isotypes <- sets$protein[grepl('igg|isotype',sets$protein,ignore.case=TRUE)]
  stopifnot(length(empty)>=2,length(isotypes)>0)
  background <- as.matrix(raw[,empty,drop=FALSE])
  background_sd <- apply(log(background+10),1,sd)
  eligible <- is.finite(background_sd) & background_sd>0
  isotypes <- intersect(isotypes,rownames(raw)[eligible])
  tsv(data.frame(feature=rownames(raw),background_log_sd=background_sd,
    eligible=eligible,raw_total=Matrix::rowSums(raw),
    cell_total=Matrix::rowSums(raw[,colnames(obj),drop=FALSE]),
    status=ifelse(eligible,'ok','zero_or_nonfinite_background_variance')),'protein_eligibility.tsv')
  stopifnot(sum(eligible)>30,length(isotypes)>0)
  normalized <- dsb::DSBNormalizeProtein(
    cell_protein_matrix=as.matrix(raw[eligible,colnames(obj),drop=FALSE]),
    empty_drop_matrix=background[eligible,,drop=FALSE],denoise.counts=TRUE,
    use.isotype.control=TRUE,isotype.control.name.vec=isotypes,quantile.clipping=FALSE)
  stopifnot(all(is.finite(normalized)))
  # Seurat sanitizes underscores in assay feature names. Preserve the original
  # IDs in the exported matrix and apply the same explicit mapping on assignment.
  # Undefined scores remain NA; raw ADT counts retain every input feature. Only
  # scorable features enter original DSB's noise fit and downstream PCA/markers.
  full <- matrix(NA_real_,nrow(raw),ncol(obj),dimnames=list(rownames(raw),colnames(obj)))
  full[eligible,] <- normalized
  write_matrix(full,'protein_dsb')
  obj[['ADT_DSB']] <- CreateAssayObject(GetAssayData(obj,assay='ADT',layer='counts')[feature_key(rownames(normalized)),,drop=FALSE])
  stopifnot(identical(feature_key(rownames(normalized)),rownames(obj[['ADT_DSB']])))
  rownames(normalized) <- rownames(obj[['ADT_DSB']])
  obj[['ADT_DSB']] <- SetAssayData(obj[['ADT_DSB']],layer='data',new.data=normalized)
  record$protein <<- list(method='dsb',empty_droplets=length(empty),isotypes=isotypes,
    input_features=nrow(raw),scored_features=sum(eligible),unscorable_features=sum(!eligible),
    excluded_features=I(rownames(raw)[!eligible]),
    missing_policy='NA scores for zero/nonfinite background log SD; retain raw counts; fit original DSB/PCA/markers on eligible features only',
    background_rule='Raw non-retained barcodes with log10 protein UMIs in [1.5,3]')
  obj
}

run_perturbation <- function(obj,cfg) {
  keep <- !is.na(obj$perturbation_target) & nzchar(obj$perturbation_target)
  if(cfg$sample=='dogmaplex') keep <- keep & !is.na(obj$donor)
  cells <- colnames(obj)[keep]
  targets <- obj$perturbation_target[keep]
  controls <- targets==cfg$control
  splits <- if(cfg$sample=='dogmaplex') obj$donor[keep] else rep('all',length(cells))
  counts <- table(factor(splits),factor(controls,levels=c(FALSE,TRUE)))[,2]
  outcome <- list(labelled_cells=length(cells),controls=sum(controls),
    controls_by_split=as.list(counts),neighbors=cfg$neighbors,
    signature_split=if(cfg$sample=='dogmaplex')'donor' else 'none',classification_split='pooled',
    status='insufficient_controls',fully_exercised=FALSE)
  if(!length(cells) || !length(counts) || any(counts<=cfg$neighbors) || all(controls)) {
    record$perturbation <<- outcome
    write_json(outcome,file.path(out,'perturbation_status.json'),pretty=TRUE,auto_unbox=TRUE)
    return(invisible(NULL))
  }
  o <- subset(obj,cells=cells)
  DefaultAssay(o) <- 'RNA'
  set.seed(cfg$seed)
  o <- CalcPerturbSig(o,assay='RNA',features=rownames(o[['RNA']]),slot='data',
    gd.class='perturbation_target',nt.cell.class=cfg$control,reduction='pca',ndims=cfg$dims,
    num.neighbors=cfg$neighbors,split.by=if(cfg$sample=='dogmaplex')'donor' else NULL,
    new.assay.name='PRTB',verbose=FALSE)
  o <- RunMixscape(o,assay='PRTB',slot='scale.data',labels='perturbation_target',
    nt.class.name=cfg$control,min.de.genes=5,min.cells=5,iter.num=10,de.assay='RNA',
    logfc.threshold=0.25,prtb.type=cfg$perturbation_type,verbose=FALSE)
  tsv(data.frame(barcode=colnames(o),o[[]]),'mixscape_cells.tsv')
  outcome$status <- 'classification_completed'
  outcome$classes <- as.list(table(o$mixscape_class.global))
  outcome$positive_classification <- any(o$mixscape_class.global==cfg$perturbation_type)
  outcome$lda <- list(status='insufficient_perturbed_cells')
  positive <- o$mixscape_class.global==cfg$perturbation_type
  size <- table(o$perturbation_target[positive])
  eligible <- names(size)[size>10]
  if(length(eligible) && sum(o$perturbation_target==cfg$control)>10) {
    lda_cells <- colnames(o)[(positive & o$perturbation_target %in% eligible) | o$perturbation_target==cfg$control]
    lda_result <- tryCatch({
      z <- subset(o,cells=lda_cells)
      # Public original Seurat components expose the LDA RNG explicitly.
      pcs <- PrepLDA(z,de.assay='RNA',pc.assay='PRTB',labels='perturbation_target',
        nt.label=cfg$control,npcs=10,verbose=FALSE)
      stopifnot(length(pcs)>0)
      reduction <- RunLDA(pcs,labels=z$perturbation_target,assay='PRTB',seed=cfg$seed,verbose=FALSE)
      stopifnot(all(is.finite(Embeddings(reduction))))
      tsv(data.frame(barcode=rownames(Embeddings(reduction)),Embeddings(reduction)),'mixscape_lda.tsv')
      list(status='complete',cells=length(lda_cells),targets=eligible,LDA_seed=cfg$seed,
        PCA_seed=42L,method='Original Seurat PrepLDA + RunLDA public APIs')
    },error=function(e)list(status='failed',error=conditionMessage(e)))
    outcome$lda <- lda_result
  }
  outcome$fully_exercised <- outcome$positive_classification && outcome$lda$status=='complete'
  outcome$interpretation <- 'NP-only shallow results exercise classification; they do not prove absence of biological effects or positive mixture/LDA coverage.'
  saveRDS(o,file.path(out,'mixscape.rds'),compress=FALSE)
  record$perturbation <<- outcome
  write_json(outcome,file.path(out,'perturbation_status.json'),pretty=TRUE,auto_unbox=TRUE)
  invisible(NULL)
}
