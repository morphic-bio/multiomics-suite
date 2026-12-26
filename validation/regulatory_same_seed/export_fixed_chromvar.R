# Five seeds on identical cells, counts, matches, peaks and GC. Public calls
# only for non-MIT dependencies; no package implementation is inspected.
# Optional workers and one seed allow one timing-lock acquisition per seed.
a<-commandArgs(TRUE);stopifnot(length(a)%in%c(2,4))
run<-a[[1]];out<-a[[2]];workers<-if(length(a)==4)as.integer(a[[3]])else 1L
seeds<-if(length(a)==4)as.integer(a[[4]])else 1:5
stopifnot(workers>=1L,workers<=8L,all(seeds%in%1:5),file.exists(file.path(run,'export/MANIFEST.tsv')))
if(!dir.exists(out))dir.create(out,recursive=TRUE)
stopifnot(!any(file.exists(file.path(out,paste0('seed',seeds,'.h5')))))
suppressPackageStartupMessages({library(chromVAR);library(Signac);library(Matrix);library(hdf5r);library(Rsamtools);library(Biostrings);library(BiocParallel);library(jsonlite)})
register(if(workers==1L)SerialParam() else MulticoreParam(workers=workers,progressbar=FALSE))
cfg<-read_json(file.path(run,'config.json'),simplifyVector=TRUE)
read_sparse<-function(path){f<-H5File$new(path,'r');on.exit(f$close_all());d<-f[['shape']][];i<-f[['indices']][];p<-f[['indptr']][];x<-if(f$exists('data'))f[['data']][] else rep(1,length(i));list(x=sparseMatrix(i=i+1L,p=p,x=x,dims=d),rows=f[['row_names']][],cols=f[['col_names']][])}
counts<-read_sparse(file.path(run,'export/03_peaks/peak_matrix.h5'))
matches<-read_sparse(file.path(run,'export/07_motifs/motif_matches.h5'))
used<-rowSums(counts$x)>0
counts$x<-counts$x[used,,drop=FALSE];counts$rows<-counts$rows[used]
stopifnot(identical(counts$rows,matches$rows))
seqs<-getSeq(FaFile(cfg$fasta),StringToGRanges(counts$rows))
gc<-rowSums(letterFrequency(seqs,letters=c('C','G'),as.prob=TRUE))
if(!file.exists(file.path(out,'gc.bin')))writeBin(gc,file.path(out,'gc.bin'),endian='little')
for(seed in seeds) {
 set.seed(seed);back<-getBackgroundPeaks(counts$x,bias=gc)
 cv<-computeDeviations(counts$x,matches$x,background_peaks=back)
 f<-H5File$new(file.path(out,paste0('seed',seed,'.h5')),'w')
 f[['backgrounds']]<-back-1L;f[['deviations']]<-deviations(cv);f[['z']]<-deviationScores(cv);f$close_all()
 write_json(list(status='complete',seed=seed,workers=workers),file.path(out,paste0('complete-seed',seed,'.json')),auto_unbox=TRUE)
 cat('completed seed',seed,'with',workers,'score workers\n');flush.console()
}
if(all(file.exists(file.path(out,paste0('complete-seed',1:5,'.json')))))
 write_json(list(status='complete',cells=length(counts$cols),peaks=length(counts$rows),motifs=length(matches$cols),seeds=1:5,workers=workers),file.path(out,'record.json'),auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,paste0('session-seed',tail(seeds,1),'.txt')))
