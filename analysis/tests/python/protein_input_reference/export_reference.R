# Invoke the unchanged reference chain's protein function through public APIs.
# Arguments: input fixture directory, reference chain directory, output directory.
args <- commandArgs(TRUE)
input <- args[1]; chain <- args[2]; output <- args[3]
dir.create(output, recursive=TRUE, showWarnings=FALSE)
suppressPackageStartupMessages({library(Seurat);library(Matrix)})
licenses <- lapply(c('Seurat','SeuratObject','dsb'), function(p) {
  d <- utils::packageDescription(p)
  stopifnot(grepl('MIT|CC0',d$License))
  list(package=p, version=d$Version, license=d$License)
})
jsonlite::write_json(licenses,file.path(output,'licenses.json'),auto_unbox=TRUE,pretty=TRUE)
source(file.path(chain,'feature_reference.R'))
cfg <- list(raw_matrix_h5=file.path(input,'raw.h5'))
sets <- list(protein=readLines(file.path(input,'proteins.txt')))
kept <- readLines(file.path(input,'kept.txt'))
raw <- Read10X_h5(cfg$raw_matrix_h5,use.names=FALSE)[['Antibody Capture']]
obj <- CreateSeuratObject(raw[sets$protein,kept,drop=FALSE],assay='ADT')
record <- list()
feature_key <- function(x) gsub('_','-',x,fixed=TRUE)
tsv <- function(x,name) write.table(x,file.path(output,name),sep='\t',quote=FALSE,row.names=FALSE)
write_matrix <- function(x,name) write.table(t(x),file.path(output,paste0(name,'.tsv')),
  sep='\t',quote=FALSE,col.names=NA)
set.seed(1)
obj <- normalize_protein(obj,cfg,sets)
totals <- log10(Matrix::colSums(raw[sets$protein,,drop=FALSE]))
background <- colnames(raw)[is.finite(totals) & totals>=1.5 & totals<=3 & !colnames(raw) %in% kept]
writeLines(background,file.path(output,'background.txt'))
jsonlite::write_json(record,file.path(output,'record.json'),auto_unbox=TRUE,pretty=TRUE,digits=NA)
