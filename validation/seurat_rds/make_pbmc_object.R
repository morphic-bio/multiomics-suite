#!/usr/bin/env Rscript
# A Seurat object of real size, built the usual way from a 10x multiome filtered feature-barcode matrix (.h5):
# a version 5 RNA assay taken through normalisation, scaling, PCA, neighbours and clustering, and a ChromatinAssay
# taken through TF-IDF and SVD.  Saved with saveRDS() next to what R reports for it (expected_view.R).
#   Rscript make_pbmc_object.R FILTERED_FEATURE_BC_MATRIX.h5 OUT_DIR
suppressMessages({library(Matrix); library(SeuratObject); library(Seurat); library(Signac); library(GenomicRanges); library(jsonlite)})
args <- commandArgs(TRUE); h5 <- args[1]; out <- args[2]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "expected_view.R"))
set.seed(1)
m <- Read10X_h5(h5)
obj <- CreateSeuratObject(m[["Gene Expression"]], assay = "RNA", project = "pbmc10k")
obj[["ATAC"]] <- CreateChromatinAssay(counts = m[["Peaks"]], sep = c(":", "-"))
obj <- NormalizeData(obj, verbose = FALSE); obj <- FindVariableFeatures(obj, verbose = FALSE); obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, npcs = 30, verbose = FALSE); obj <- FindNeighbors(obj, dims = 1:30, verbose = FALSE); obj <- FindClusters(obj, resolution = 0.5, verbose = FALSE)
DefaultAssay(obj) <- "ATAC"; obj <- RunTFIDF(obj, verbose = FALSE); obj <- FindTopFeatures(obj, min.cutoff = "q5", verbose = FALSE); obj <- RunSVD(obj, n = 20, verbose = FALSE)
DefaultAssay(obj) <- "RNA"
t0 <- Sys.time(); expected("pbmc10k", obj); cat("expected view and saveRDS:", round(as.numeric(Sys.time() - t0, units = "secs"), 1), "s\n")
t0 <- Sys.time(); x <- readRDS(file.path(out, "pbmc10k.rds")); cat("readRDS:", round(as.numeric(Sys.time() - t0, units = "secs"), 1), "s\n")
cat("file:", round(file.size(file.path(out, "pbmc10k.rds")) / 2^20), "MiB; object in R:", format(object.size(x), units = "MiB"), "\n")
