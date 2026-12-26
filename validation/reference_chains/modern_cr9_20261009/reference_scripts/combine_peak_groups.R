# Combine public Signac CallPeaks(combine.peaks=FALSE) results. Some shallow
# clusters return NULL/list() instead of an empty GRanges. Empty groups supply
# no intervals; they do not remove cells or change the peak-calling threshold.
combine_peak_groups <- function(groups) {
  stopifnot(is.list(groups))
  nonempty <- lengths(groups)>0L
  if(!any(nonempty)) stop('No peaks found in any cluster')
  valid <- vapply(groups[nonempty],function(x) inherits(x,'GRanges'),logical(1))
  if(!all(valid)) stop('Nonempty cluster peak result is not a GRanges')
  GenomicRanges::reduce(unlist(GenomicRanges::GRangesList(groups[nonempty]),use.names=FALSE))
}

# Signac can also fail while annotating NULL results before combine.peaks=FALSE
# returns. Recover only the known empty-result exception, from complete public
# MACS narrowPeak/XLS outputs for every requested cluster. No peak calls are
# synthesized and no MACS command, threshold, barcode or cell set is changed.
recover_empty_peak_groups <- function(directory, groups, error) {
  message <- conditionMessage(error)
  known <- grepl("unable to find an inherited method for function 'reduce'",message,fixed=TRUE) ||
    grepl('attempt to set an attribute on NULL',message,fixed=TRUE)
  if(!known) stop(error)
  stopifnot(length(groups)>0L,!anyDuplicated(groups),all(grepl('^[0-9]+$',groups)))
  paths <- file.path(directory,paste0(groups,'_peaks.narrowPeak'))
  reports <- file.path(directory,paste0(groups,'_peaks.xls'))
  stopifnot(all(file.exists(paths)),all(file.exists(reports)),any(file.info(paths)$size==0L))
  result <- lapply(seq_along(groups),function(i) {
    report <- read.delim(reports[i],comment.char='#',check.names=FALSE)
    stopifnot(all(c('chr','start','end') %in% names(report)))
    if(file.info(paths[i])$size==0L) {
      stopifnot(nrow(report)==0L)
      return(GenomicRanges::GRanges())
    }
    x <- read.delim(paths[i],header=FALSE,stringsAsFactors=FALSE)
    stopifnot(ncol(x)==10L,nrow(x)==nrow(report),all(nzchar(x[[1]])),
      all(is.finite(x[[2]])),all(is.finite(x[[3]])),all(x[[2]]>=0L),all(x[[3]]>x[[2]]),
      identical(as.character(x[[1]]),as.character(report$chr)),
      all(x[[2]]+1L==report$start),all(x[[3]]==report$end))
    GenomicRanges::GRanges(x[[1]],IRanges::IRanges(x[[2]]+1L,x[[3]]))
  })
  names(result) <- groups
  result
}
