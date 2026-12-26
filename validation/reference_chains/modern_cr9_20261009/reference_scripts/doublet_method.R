# Select an independently runnable doublet step; historical configurations keep
# the original five-run scDblFinder protocol unchanged.
reference_doublet_method <- function(cfg) {
  method <- if(is.null(cfg$doublet_method)) 'scdblfinder' else cfg$doublet_method
  stopifnot(method %in% c('scdblfinder','doubletfinder'))
  if(method=='scdblfinder') stopifnot(identical(as.integer(cfg$doublet_runs),5L),
    identical(cfg$doublet_aggregation,'mean_score_pooled_artificial'),
    identical(cfg$doublet_capture_policy,'one_capture'))
  method
}
run_reference_doublets <- function(counts,cfg,output) {
  method <- reference_doublet_method(cfg)
  if(method=='doubletfinder') run_doubletfinder(counts,cfg,output)
  else run_scdblfinder_repeats(counts,cfg,output)
}
