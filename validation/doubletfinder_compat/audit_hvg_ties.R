suppressPackageStartupMessages({library(Seurat);library(Matrix);library(hdf5r);library(jsonlite)})
# Manifest entries name an input h5ad, native trace directory, reference trace
# directory, and optional phases. Existing results remain untouched.
a <- commandArgs(TRUE)
stopifnot(length(a)==2L)
sets <- jsonlite::fromJSON(a[[1]],simplifyVector=FALSE)
out <- a[[2]]
stopifnot(!dir.exists(out))
dir.create(out,recursive=TRUE)
stopifnot(grepl('MIT',packageDescription('Seurat')$License))
read_counts<-function(path) {
 f<-H5File$new(path,'r');on.exit(f$close_all());x<-f[['X']]
 new('dgCMatrix',x=as.double(x[['data']][]),i=as.integer(x[['indices']][]),p=as.integer(x[['indptr']][]),Dim=as.integer(rev(h5attr(x,'shape'))),Dimnames=list(f[['var/_index']][],f[['obs/_index']][]))
}
options(Seurat.object.assay.version='v3',digits=17)
rank_score<-function(score,mean) {ids<-which(mean>0);ids[order(score[ids],decreasing=TRUE)]}
summary<-list();cutoffs<-list();rounding<-list()
for(ds in sets) {
 counts<-read_counts(ds$input)
 phases<-if(is.null(ds$phases)) 'initial' else unlist(ds$phases)
 for(phase in phases) {
  x<-counts
  if(phase!='initial') {
   parents<-read.delim(file.path(ds$ref,paste0(phase,'_parents.tsv')))
   real<-counts
   subset_path<-file.path(ds$ref,'sweep_subset.tsv')
   if(startsWith(phase,'sweep') && file.exists(subset_path))
     real<-counts[,read.delim(subset_path)$index+1L,drop=FALSE]
   x<-cbind(real,(real[,parents$a+1L,drop=FALSE]+real[,parents$b+1L,drop=FALSE])/2)
  }
  h<-Seurat::FindVariableFeatures(x,selection.method='vst',loess.span=.3,verbose=FALSE)
  nh<-read.delim(file.path(ds$native,paste0(phase,'_hvg.tsv')))
  stopifnot(identical(rownames(h),nh$feature))
  rs<-h$vst.variance.standardized;ns<-nh$standardized
  ri<-head(rank_score(rs,h$vst.mean),2000L);ni<-head(rank_score(ns,nh$mean),2000L)
  rfeatures<-read.delim(file.path(ds$ref,paste0(phase,'_features.tsv')))$feature
  nfeatures<-read.delim(file.path(ds$native,paste0(phase,'_features.tsv')))$feature
  stopifnot(identical(rownames(h)[ri],rfeatures),identical(rownames(h)[ni],nfeatures))
  rescored<-Seurat:::SparseRowVarStd(x,nh$mean,sqrt(nh$expected),sqrt(ncol(x)),FALSE)
  row<-list(dataset=ds$name,phase=phase,cells=ncol(x),R_sort_reproduces_native_order=TRUE,R_sort_reproduces_reference_order=TRUE,
   selected_set_symmetric_difference=length(setdiff(ri,ni))+length(setdiff(ni,ri)),
   means_nonidentical=sum(nh$mean!=h$vst.mean),
   variances_nonidentical=sum(nh$variance!=h$vst.variance),
   expected_max_relative_error=max(abs(nh$expected[h$vst.variance.expected>0]/h$vst.variance.expected[h$vst.variance.expected>0]-1)),
   native_score_vs_R_using_native_moments_max_error=max(abs(ns-rescored)),
   native_score_vs_R_using_native_moments_nonidentical=sum(ns!=rescored))
  summary[[length(summary)+1L]]<-row
  exchanged<-sort(union(setdiff(ri,ni),setdiff(ni,ri)))
  if(length(exchanged)) for(j in exchanged) {
   vals<-x[j,];nz<-vals[vals!=0]
   cutoffs[[length(cutoffs)+1L]]<-data.frame(dataset=ds$name,phase=phase,index0=j-1L,gene=rownames(h)[j],reference_selected=j%in%ri,native_selected=j%in%ni,
    reference_score=sprintf('%.17g',rs[j]),native_score=sprintf('%.17g',ns[j]),R_using_native_moments=sprintf('%.17g',rescored[j]),
    reference_expected=sprintf('%.17g',h$vst.variance.expected[j]),native_expected=sprintf('%.17g',nh$expected[j]),
    counts=paste(names(table(nz)),as.integer(table(nz)),sep=':',collapse=','))
  }
  for(d in c(12L,13L,14L,15L)) {
   rr<-head(rank_score(round(rs,d),h$vst.mean),2000L);nr<-head(rank_score(round(ns,d),nh$mean),2000L)
   rounding[[length(rounding)+1L]]<-data.frame(dataset=ds$name,phase=phase,digits=d,
    native_rounded_vs_unmodified_R=length(setdiff(nr,ri))+length(setdiff(ri,nr)),
    R_rounded_vs_unmodified_R=length(setdiff(rr,ri))+length(setdiff(ri,rr)),
    both_rounded_difference=length(setdiff(nr,rr))+length(setdiff(rr,nr)))
  }
  f<-file(file.path(out,paste0(ds$name,'_',phase,'_reference_scores.bin')),'wb');writeBin(rs,f,size=8,endian='little');close(f)
  cat(ds$name,phase,'R sort matches native; differing selected genes',row$selected_set_symmetric_difference,'score equation max error',row$native_score_vs_R_using_native_moments_max_error,'\n')
 }
}
write_json(summary,file.path(out,'summary.json'),pretty=TRUE,auto_unbox=TRUE,digits=NA)
write.table(if(length(cutoffs))do.call(rbind,cutoffs) else data.frame(),file.path(out,'cutoffs.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write.table(do.call(rbind,rounding),file.path(out,'rounding.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
# Exact ties preserve input order; adjacent unequal values remain unequal.
toy<-c(1,1+2*.Machine$double.eps,1,2,2,1-.Machine$double.eps)
stopifnot(identical(order(toy,decreasing=TRUE),c(4L,5L,2L,1L,3L,6L)))
write_json(list(version=as.character(packageVersion('Seurat')),license=packageDescription('Seurat')$License,
 sort_policy='descending unrounded score; exact ties retain input order',toy_order=order(toy,decreasing=TRUE),
 seed_used=FALSE,BLAS=Sys.getenv('OPENBLAS_NUM_THREADS'),OMP=Sys.getenv('OMP_NUM_THREADS')),file.path(out,'receipt.json'),pretty=TRUE,auto_unbox=TRUE)
