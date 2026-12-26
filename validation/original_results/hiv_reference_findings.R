# Public interfaces only. Extend a saved, read-only R reference with HIV findings.
args <- commandArgs(TRUE)
stopifnot(length(args)==5L)
object_path<-args[[1L]]; genes_path<-args[[2L]]; sets_path<-args[[3L]]
seed<-as.integer(args[[4L]]); out<-args[[5L]]
stopifnot(Sys.getenv('OPENBLAS_CORETYPE')=='Haswell', !dir.exists(out))
dir.create(out,recursive=TRUE)
suppressPackageStartupMessages({library(Seurat);library(Signac);library(jsonlite)})
future::plan('sequential')
o<-readRDS(object_path)
stopifnot(all(c('HIV_DNA','HIV_RNA') %in% names(o[[]])))
o$study_hiv_state<-ifelse(o$HIV_DNA>0 | o$HIV_RNA>0,'positive','negative')
Idents(o)<-'study_hiv_state'
map<-read.delim(genes_path,check.names=FALSE)
lines<-strsplit(readLines(sets_path),'\t',fixed=TRUE)
set_names<-vapply(lines,`[[`,character(1),1L)
sets<-lapply(lines,function(x) intersect(map$gene_id[map$symbol %in% x[-c(1L,2L)]],rownames(o[['RNA']])) )
stopifnot(all(lengths(sets)>0L))
DefaultAssay(o)<-'RNA'
set.seed(seed)
o<-AddModuleScore(o,features=sets,name='study_module',seed=seed)
module_columns<-paste0('study_module',seq_along(sets))
module<-o[[]][,c('study_hiv_state',module_columns),drop=FALSE]
names(module)[-1L]<-set_names
write.table(data.frame(barcode=rownames(module),module,check.names=FALSE),file.path(out,'module_scores.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
for(assay in c('RNA','ADT_DSB')) {
 stopifnot(assay %in% Assays(o))
 set.seed(seed)
 result<-FindMarkers(o,assay=assay,ident.1='positive',ident.2='negative',random.seed=seed)
 write.table(data.frame(feature=rownames(result),result,check.names=FALSE),file.path(out,paste0(assay,'_infected_markers.tsv')),sep='\t',row.names=FALSE,quote=FALSE)
}
protein<-GetAssayData(o,assay='ADT_DSB',layer='data')
write.table(data.frame(barcode=colnames(o),study_hiv_state=o$study_hiv_state,t(as.matrix(protein)),check.names=FALSE),file.path(out,'protein_dsb_scores.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
write_json(list(status='complete',input_object=object_path,seed=seed,cells=ncol(o),positive=sum(o$study_hiv_state=='positive'),
 OPENBLAS_CORETYPE=Sys.getenv('OPENBLAS_CORETYPE'),
 choices='FindMarkers defaults for RNA and ADT_DSB; AddModuleScore defaults with all six fixed gene sets in one call',
 packages=list(Seurat=as.character(packageVersion('Seurat')),Signac=as.character(packageVersion('Signac')))),file.path(out,'record.json'),auto_unbox=TRUE,pretty=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,'session.txt'))
