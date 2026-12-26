# Black-box reference: documented R sampling and density interfaces only.
a <- commandArgs(TRUE); stopifnot(length(a)==1, !dir.exists(a[[1]])); dir.create(a[[1]],recursive=TRUE)
RNGkind('Mersenne-Twister','Inversion','Rejection')
cases <- list()
for (n in c(1,2,3,4,5,16,17,63,64,65,199,200,201,257,1024,4096)) {
 weights <- list(equal=rep(1,n), unique=seq_len(n), ties=rep(1:3,length.out=n),
                 sparse=as.numeric(seq_len(n) %% 3==1), skew=exp(-seq_len(n)/7))
 for (kind in names(weights)) for (seed in c(0L,1L,2L,3L,4L,11L,17L,42L,12345L,2147483647L)) for(replace in c(FALSE,TRUE)) {
  w<-weights[[kind]]; size<-if(replace) 256 else min(sum(w>0),128)
  set.seed(seed); selected<-sample.int(n,size,replace=replace,prob=w)-1L; after<-runif(4)
  cases[[length(cases)+1]]<-list(n=n,kind=kind,seed=seed,replace=replace,weights=w,selected=selected,after=after)
 }
}
jsonlite::write_json(cases,file.path(a[[1]],'weighted.json'),auto_unbox=TRUE,digits=NA)
# Singleton-query density is what Signac MatchRegionStats requests for each pair.
dens<-lapply(c(-123.75,0,0.3,27.3,500,1234567),function(mu) {
 d<-density(mu,kernel='gaussian',bw=1)
 list(query=mu,x=d$x,y=d$y,points=mu+c(-4,-3,-2.75,-1,0,.123,1,2.75,3,4),
      weights=approx(d$x,d$y,xout=mu+c(-4,-3,-2.75,-1,0,.123,1,2.75,3,4),yleft=1e-4,yright=1e-4)$y)
})
jsonlite::write_json(dens,file.path(a[[1]],'density.json'),auto_unbox=TRUE,digits=NA)
writeLines(capture.output(sessionInfo()),file.path(a[[1]],'session.txt'))
