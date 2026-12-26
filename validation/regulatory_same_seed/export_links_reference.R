# Small Signac same-seed fixture and observer of its returned background sets.
# Only Signac (MIT) is traced. R/Matrix/density/sample remain public black boxes.
a<-commandArgs(TRUE);stopifnot(length(a)==1,!dir.exists(a[[1]]));dir.create(a[[1]],recursive=TRUE)
suppressPackageStartupMessages({library(Seurat);library(Signac);library(Matrix);library(GenomicRanges);library(jsonlite)})
stopifnot(grepl('MIT',packageDescription('Signac')$License,fixed=TRUE));options(Seurat.object.assay.version='v3')
nc<-37L;np<-720L;ng<-4L
set.seed(998);pc<-matrix(rpois(nc*np,lambda=rep(seq(1,5,length.out=np),each=nc)),np,nc,byrow=TRUE)
rna<-rbind(pc[1,]+pc[3,],pc[181,]+pc[200,],pc[361,]+pc[400,],pc[541,]+pc[700,])
colnames(pc)<-colnames(rna)<-paste0('cell',seq_len(nc));rownames(rna)<-paste0('gene',1:ng)
chr<-rep(c('chr1','chr10','chr2','chr3'),each=180)
starts<-rep(seq(1,179001,by=1000),4);ends<-starts+rep(c(79L,99L,119L),length.out=np)
# Window-overlap boundary and exactly min.cells detection are explicit cases.
starts[179]<-501001L;ends[179]<-503001L
pc[180,]<-0;pc[180,1:10]<-1
peaks<-GRanges(chr,IRanges(starts,ends));rownames(pc)<-paste(chr,starts,ends,sep='-')
obj<-CreateSeuratObject(counts=rna,assay='RNA');obj<-SetAssayData(obj,assay='RNA',layer='data',new.data=as(rna,'dgCMatrix'))
obj[['ATAC']]<-CreateChromatinAssay(counts=as(pc,'dgCMatrix'),ranges=peaks)
gc.fraction<-rep(c(35,37,41,43,45,47,49,51,53,55,57,59),length.out=np)/100
# RegionStats computes percent from the fractional GC count in this order.
# Preserve that fraction in the export rather than round-tripping percent.
meta<-data.frame(GC.percent=gc.fraction*100,count=rowSums(pc),sequence.length=width(peaks),row.names=rownames(pc))
obj[['ATAC']]<-AddMetaData(obj[['ATAC']],metadata=meta)
genes<-GRanges(c('chr2','chr1','chr3','chr10'),IRanges(c(2000,2000,2000,2000),width=301),strand=c('+','+','-','-'))
genes$gene_name<-genes$gene_id<-c('gene3','gene1','gene4','gene2')
trace('MatchRegionStats',where=asNamespace('Signac'),print=FALSE,exit=quote({
 frames<-sys.frames();gene<-NA_character_
 for(frame in frames)if(exists('gene.expression',frame,inherits=FALSE))gene<-colnames(get('gene.expression',frame,inherits=FALSE))[1]
 .GlobalEnv$draws[[length(.GlobalEnv$draws)+1L]]<-list(gene=gene,peak=rownames(query.feature)[1],background=returnValue())
}))
for(seed in c(1L,2L,3L,4L,5L)) {
 draws<-list();set.seed(seed)
 ans<-LinkPeaks(obj,peak.assay='ATAC',expression.assay='RNA',gene.coords=genes,pvalue_cutoff=1,verbose=FALSE)
 after<-runif(4);links<-as.data.frame(Links(ans[['ATAC']]))
 write_json(list(seed=seed,counts=pc,rna=rna,peaks=data.frame(name=rownames(pc),chrom=chr,start=starts-1L,end=ends),
   genes=data.frame(name=genes$gene_name,chrom=as.character(seqnames(genes)),start=start(genes)-1L,end=end(genes),strand=as.character(strand(genes))),
   rna_names=rownames(rna),gc=gc.fraction,gc_percent=meta$GC.percent,draws=draws,links=links,after=after),file.path(a[[1]],paste0('links-',seed,'.json')),digits=NA,auto_unbox=TRUE,na='string')
}
untrace('MatchRegionStats',where=asNamespace('Signac'));writeLines(capture.output(sessionInfo()),file.path(a[[1]],'session.txt'))
