# Wrapper around the frozen fixed-input exporter. Profiling changes neither
# the input arguments nor the seed. Forked workers are not attributed by the
# master's Rprof summary, so this is diagnostic evidence, not a speed benchmark.
a <- commandArgs(TRUE)
stopifnot(length(a) == 4L)
out <- a[[2]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
exporter <- Sys.getenv('FIXED_CHROMVAR_EXPORTER')
stopifnot(nzchar(exporter), file.exists(exporter))
packages <- c('chromVAR', 'Signac', 'Seurat', 'SeuratObject', 'Matrix',
              'BiocParallel', 'hdf5r', 'Rsamtools', 'Biostrings', 'nabor')
versions <- setNames(lapply(packages, function(p) as.character(packageVersion(p))), packages)
jsonlite::write_json(list(R = as.character(getRversion()), packages = versions,
                         seed = as.integer(a[[4]]), workers = as.integer(a[[3]]),
                         master_only = TRUE), file.path(out, 'environment.json'),
                     auto_unbox = TRUE, pretty = TRUE)
profile <- file.path(out, 'Rprof.out')
Rprof(profile, interval = 0.02, memory.profiling = TRUE)
tryCatch(source(exporter, local = .GlobalEnv), finally = Rprof(NULL))
summary <- summaryRprof(profile, memory = 'both')
write.table(summary$by.total, file.path(out, 'profile-total.tsv'), sep = '\t',
            quote = FALSE, col.names = NA)
write.table(summary$by.self, file.path(out, 'profile-self.tsv'), sep = '\t',
            quote = FALSE, col.names = NA)
jsonlite::write_json(list(status = 'complete', interval = summary$sample.interval,
                         sampled_master_seconds = summary$sampling.time,
                         master_only = TRUE), file.path(out, 'profile-record.json'),
                     auto_unbox = TRUE, pretty = TRUE)
