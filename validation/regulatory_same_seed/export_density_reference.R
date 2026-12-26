# Holdout queries through public density/approx APIs; numerical strings retain
# every bit needed to distinguish nearly tied sampling probabilities.
a<-commandArgs(TRUE);stopifnot(length(a)==1)
set.seed(9271)
queries<-c(runif(500,0,100),c(1,31,127,511,1001,1000001,100000001),
           (1:100)/137*100,60.28708133971292,63.63636363636363)
rows<-list()
for(q in queries) {
 values<-q+c(-4,-3,-2.3,-1,0,.01,1,2.3,3,4,runif(4,-3,3))
 d<-density(q,bw=1)
 y<-approx(d$x,d$y,xout=values,yleft=1e-4,yright=1e-4)$y
 rows[[length(rows)+1]]<-data.frame(query=sprintf('%.17g',q),value=sprintf('%.17g',values),expected=sprintf('%.17g',y))
}
write.table(do.call(rbind,rows),a[[1]],quote=FALSE,row.names=FALSE,sep='\t')
