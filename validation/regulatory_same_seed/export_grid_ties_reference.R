# Public nearest-neighbor behavior only; no nabor implementation is read.
a<-commandArgs(TRUE);stopifnot(length(a)==1)
suppressPackageStartupMessages({library(nabor);library(jsonlite)})
rows<-list()
for(bs in c(2L,3L,4L,50L)) {
 grid<-do.call(rbind,lapply(0:(bs-1L),function(x)cbind(rep(x,bs),0:(bs-1L))))
 query<-as.matrix(expand.grid(x=seq(.5,bs-1.5,by=1),y=seq(.5,bs-1.5,by=1)))
 picked<-as.vector(knn(grid,query=query,k=1)$nn.idx)-1L
 native<-floor(query[,1]+.5)*bs+floor(query[,2]+.5)
 rows[[length(rows)+1L]]<-list(bins=bs,queries=nrow(query),mismatches=sum(picked!=native),examples=head(data.frame(query,picked,native),12))
}
write_json(rows,a[[1]],auto_unbox=TRUE,pretty=TRUE,digits=NA)
