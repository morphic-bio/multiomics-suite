suppressPackageStartupMessages({library(GenomicRanges);library(jsonlite)})
args <- commandArgs(TRUE)
source(args[1])
g <- GRanges('chr1',IRanges(c(1,8),c(10,20)))
h <- GRanges('chr1',IRanges(50,70))
expected <- reduce(c(g,h))
stopifnot(identical(combine_peak_groups(list(a=g,b=h)),expected))
stopifnot(identical(combine_peak_groups(list(a=g,b=NULL,c=list(),d=GRanges(),e=h)),expected))
stopifnot(inherits(try(combine_peak_groups(list(NULL,list())),silent=TRUE),'try-error'))
stopifnot(inherits(try(combine_peak_groups(list(g,letters[1:2])),silent=TRUE),'try-error'))
paths <- list.files(args[2],pattern='_peaks.narrowPeak$',full.names=TRUE)
groups <- lapply(paths,function(p) {
 if(file.info(p)$size==0L) return(NULL)
 x <- read.delim(p,header=FALSE)
 GRanges(x[[1]],IRanges(x[[2]]+1L,x[[3]]))
})
names(groups) <- basename(paths)
observed <- combine_peak_groups(groups)
nonempty <- groups[lengths(groups)>0L]
stopifnot(identical(observed,reduce(do.call(c,unname(nonempty)))))
labels <- sub('_peaks.narrowPeak$','',basename(paths))
recovered <- recover_empty_peak_groups(args[2],labels,
 simpleError("unable to find an inherited method for function 'reduce' for signature 'x = list'"))
stopifnot(identical(combine_peak_groups(recovered),observed))
stopifnot(inherits(try(recover_empty_peak_groups(args[2],labels,simpleError('unrelated failure')),silent=TRUE),'try-error'))
write_json(list(passed=TRUE,synthetic_checks=4,actual_groups=length(groups),
 empty_groups=names(groups)[lengths(groups)==0L],merged_peaks=length(observed),
 actual_nonempty_union_identical=TRUE,macs_output_recovery_identical=TRUE,
 unexpected_errors_propagate=TRUE),args[3],auto_unbox=TRUE,pretty=TRUE)
