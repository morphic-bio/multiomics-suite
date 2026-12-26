# Public motifmatchr/TFBSTools calls only. No implementation source is inspected.
a<-commandArgs(TRUE);stopifnot(length(a)==2L)
suppressPackageStartupMessages({library(TFBSTools);library(motifmatchr);library(Biostrings);library(jsonlite)})
profiles<-read_json(a[[1]])
bg<-c(A=.25,C=.25,G=.25,T=.25);out<-list()
for(profile in profiles) {
 counts<-do.call(rbind,lapply(profile$counts,unlist));rownames(counts)<-names(bg)
 pwm<-toPWM(PFMatrix(ID=profile$id,name=profile$name,profileMatrix=counts,bg=bg),
            type='log2probratio',pseudocounts=.8,bg=bg)
 words<-do.call(paste0,expand.grid(rep(list(c('A','C','G','T')),ncol(counts)),stringsAsFactors=FALSE))
 # Ambiguous flanks isolate this one word and avoid the exact-length boundary.
 seqs<-DNAStringSet(paste0('NN',words,'NN'))
 result<-list(id=profile$id,length=ncol(counts),population=length(words),pwm=slot(pwm,'profileMatrix'))
 for(cutoff in c(1e-8,5e-5,1e-4)) {
  hit<-as.vector(as.matrix(motifMatches(matchMotifs(pwm,seqs,bg=bg,p.cutoff=cutoff))))
  result[[as.character(cutoff)]]<-words[hit]
 }
 out[[length(out)+1L]]<-result
}
write_json(out,a[[2]],auto_unbox=TRUE,pretty=TRUE,digits=NA)
