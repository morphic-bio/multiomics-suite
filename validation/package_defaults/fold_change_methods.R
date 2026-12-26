# Which fold-change and marker methods does a peak assay (Signac's ChromatinAssay) get? Lists the S3 methods of
# FoldChange and FindMarkers with Seurat and Signac loaded and prints those defined in Signac's namespace (MIT).
suppressPackageStartupMessages({library(Seurat); library(Signac)})
stopifnot(grepl('^MIT', utils::packageDescription('Signac')$License))
for (g in c('FoldChange', 'FindMarkers')) { cat('\n== methods of', g, '\n'); print(utils::methods(g)) }
ns <- asNamespace('Signac')
for (n in grep('^(FoldChange|FindMarkers)', ls(ns, all.names = TRUE), value = TRUE)) {
  f <- get(n, ns); if (!is.function(f) || !identical(environmentName(environment(f)), 'Signac')) next
  cat('\n===== Signac', n, '=====\n'); print(f)
}
cat('\nclass of a chromatin assay: '); print(is(new('ChromatinAssay')))
cat('Signac', as.character(packageVersion('Signac')), 'Seurat', as.character(packageVersion('Seurat')), '\n')
