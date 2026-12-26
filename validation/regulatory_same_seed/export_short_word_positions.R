# Public motifmatchr positions verify that extra hits fall wholly inside the word.
a<-commandArgs(TRUE);stopifnot(length(a)==3L)
suppressPackageStartupMessages({library(TFBSTools);library(motifmatchr);library(Biostrings);library(jsonlite)})
profiles<-read_json(a[[1]]);comparison<-read_json(a[[2]])$profiles
bg<-c(A=.25,C=.25,G=.25,T=.25);out<-list()
for(i in seq_along(profiles)) {
 profile<-profiles[[i]];case<-comparison[[i]];stopifnot(profile$id==case$id)
 if(!length(case$R_only))next
 counts<-do.call(rbind,lapply(profile$counts,unlist));rownames(counts)<-names(bg)
 pwm<-toPWM(PFMatrix(ID=profile$id,name=profile$name,profileMatrix=counts,bg=bg),type='log2probratio',pseudocounts=.8,bg=bg)
 words<-unlist(case$R_only);seqs<-DNAStringSet(paste0('NN',words,'NN'));names(seqs)<-words
 positions<-matchMotifs(pwm,seqs,bg=bg,p.cutoff=5e-5,out='positions')
 tab<-as.data.frame(positions);out[[profile$id]]<-tab
 stopifnot(all(c("start","end","group")%in%names(tab)),nrow(tab)>0L,setequal(tab$group,seq_along(words)))
 stopifnot(all(tab$start==3L),all(tab$end==ncol(counts)+2L))
}
write_json(out,a[[3]],pretty=TRUE,auto_unbox=TRUE,digits=NA)
