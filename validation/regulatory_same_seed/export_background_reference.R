# chromVAR is MIT; the helper is called through its package interface. No
# implementation of R, Rcpp, RcppArmadillo or nabor is inspected.
a<-commandArgs(TRUE);stopifnot(length(a)==1,!dir.exists(a[[1]]));dir.create(a[[1]],recursive=TRUE)
suppressPackageStartupMessages({library(chromVAR);library(Matrix);library(jsonlite);library(BiocParallel)})
stopifnot(grepl('MIT',packageDescription('chromVAR')$License,fixed=TRUE))
register(SerialParam())
seeds<-c(0L,1L,2L,3L,4L,11L,17L,42L,12345L,2147483647L)
cases<-list()
for(n in c(3,5,16,17,100,201,257,1024)) for(mode in c('equal','smooth','uneven')) {
 bins<-min(7,n); m<-as.integer((seq_len(n)*3)%%bins);d<-tabulate(m+1,bins)
 b<-if(mode=='equal') matrix(1,bins,bins) else outer(seq_len(bins),seq_len(bins),function(x,y) exp(-(x-y)^2/(if(mode=='smooth') 2 else .12)))
 for(seed in seeds) {
  set.seed(seed);back<-chromVAR:::bg_sample_helper(m,b,d,7);after<-runif(4)
  cases[[length(cases)+1]]<-list(seed=seed,membership=m,density=d,probability=b,back=back-1L,after=after)
 }
}
write_json(cases,file.path(a[[1]],'alias.json'),digits=NA,auto_unbox=TRUE)
# A complete small motif calculation: nondegenerate GC/accessibility and
# duplicate backgrounds. Counts and matches are deterministic inputs.
n<-137L;cells<-19L
counts<-outer(seq_len(n),seq_len(cells),function(i,j) ((i*7+j*11+i*j)%%23)*(i%%7+1))
gc<-((seq_len(n)*13)%%71+15)/100
matches<-outer(seq_len(n),1:5,function(i,j) (i*j+i%%3)%%(j+3)==0)
for(seed in seeds) {
 set.seed(seed);back<-getBackgroundPeaks(counts,bias=gc,niterations=50,bs=50,w=.1);after<-runif(4)
 cv<-computeDeviations(counts, matches, background_peaks=back)
 write_json(list(seed=seed,counts=counts,gc=gc,matches=matches,back=back-1L,
    after=after,deviations=deviations(cv),z=deviationScores(cv)),file.path(a[[1]],paste0('small-',seed,'.json')),digits=NA,auto_unbox=TRUE,na='string')
}
writeLines(capture.output(sessionInfo()),file.path(a[[1]],'session.txt'))
