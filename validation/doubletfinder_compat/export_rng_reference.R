# Public-API fixtures only; no R implementation source is inspected.
a<-commandArgs(TRUE);stopifnot(length(a)==1L);out<-a[[1]]
stopifnot(!dir.exists(out));dir.create(out,recursive=TRUE)
RNGkind('Mersenne-Twister','Inversion','Rejection')
seeds<-c(0L,1L,2L,3L,4L,11L,17L,42L,12345L,2147483647L)
result<-list()
for(seed in seeds) {
 set.seed(seed);state<-.Random.seed;u<-runif(4096)
 set.seed(seed);normal<-rnorm(4096)
 writeBin(u,file.path(out,paste0(seed,'_uniform.bin')),size=8,endian='little')
 writeBin(normal,file.path(out,paste0(seed,'_normal.bin')),size=8,endian='little')
 ints<-list()
 for(n in c(1,2,3,16,17,384,3011,10000,12223,65535,65536,65537,2147483647)) {
  set.seed(seed);ints[[as.character(n)]]<-sample.int(n,1024,replace=TRUE)-1
 }
 subsets<-list()
 for(n in c(1,2,384,12223,10000001)) {
  set.seed(seed);subsets[[as.character(n)]]<-sample.int(n,min(n,10000),replace=FALSE)-1
 }
 set.seed(seed);invisible(rnorm(1999));after<-sample.int(10000,1024,replace=TRUE)-1
 result[[as.character(seed)]]<-list(seed=seed,state=state,uniform=u,normal=normal,integers=ints,subsets=subsets,after_normals=after)
}
jsonlite::write_json(result,file.path(out,'R_rng.json'),digits=NA,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,'R_session.txt'))
