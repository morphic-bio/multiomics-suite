#!/usr/bin/env Rscript
# The layout of the objects inside a Seurat object, as R itself reports it (slotNames, class, attributes, str).
# This is the source for the slot names the reader uses.  No package source is consulted.
suppressMessages({library(Matrix); library(SeuratObject); library(Signac); library(GenomicRanges)})
set.seed(1)
counts <- Matrix(rpois(12 * 8, 1), 12, 8, sparse = TRUE, dimnames = list(paste0("g", 1:12), paste0("c", 1:8)))
peaks <- Matrix(rpois(6 * 8, 1), 6, 8, sparse = TRUE, dimnames = list(paste0("chr1-", seq(100, 600, 100), "-", seq(150, 650, 100)), paste0("c", 1:8)))
obj <- CreateSeuratObject(CreateAssay5Object(counts = counts), assay = "RNA")
LayerData(obj, assay = "RNA", layer = "data") <- as(log1p(counts), "CsparseMatrix")   # a second layer, as NormalizeData leaves one
obj[["ATAC"]] <- CreateChromatinAssay(counts = peaks, sep = c("-", "-"))
obj[["OLD"]] <- CreateAssayObject(counts = counts)
emb <- matrix(rnorm(16), 8, 2, dimnames = list(colnames(obj), c("PC_1", "PC_2")))
obj[["pca"]] <- CreateDimReducObject(embeddings = emb, key = "PC_", assay = "RNA")
show <- function(label, x) { cat("\n==", label, "| class:", paste(class(x), collapse = ","), "| typeof:", typeof(x), "\n"); if (isS4(x)) cat("   slots:", paste(slotNames(x), collapse = ", "), "\n") else cat("   attributes:", paste(names(attributes(x)), collapse = ", "), "\n") }
cat("SeuratObject", as.character(packageVersion("SeuratObject")), " Signac", as.character(packageVersion("Signac")), " Matrix", as.character(packageVersion("Matrix")), "\n")
show("Seurat", obj); cat("   assays:", paste(names(obj@assays), collapse = ", "), " active.assay:", obj@active.assay, " version class:", class(obj@version), "\n")
show("meta.data", obj@meta.data); show("active.ident", obj@active.ident); cat("   names(active.ident)[1:2]:", names(obj@active.ident)[1:2], "\n")
a5 <- obj@assays$RNA; show("Assay5", a5); cat("   layers:", paste(names(a5@layers), collapse = ", "), "| layer class:", class(a5@layers$counts), "| layer dimnames:", is.null(dimnames(a5@layers$counts)[[1]]), is.null(dimnames(a5@layers$counts)[[2]]), "\n")
show("Assay5@cells (LogMap)", a5@cells); cat("   LogMap .Data: typeof", typeof(a5@cells@.Data), "dim", dim(a5@cells), "dimnames:", paste(lapply(dimnames(a5@cells), function(z) paste(head(z, 2), collapse = "/")), collapse = " ; "), "\n")
show("Assay5@features (LogMap)", a5@features); cat("   dimnames:", paste(lapply(dimnames(a5@features), function(z) paste(head(z, 2), collapse = "/")), collapse = " ; "), "\n"); show("Assay5@meta.data", a5@meta.data)
ca <- obj@assays$ATAC; show("ChromatinAssay", ca); show("ChromatinAssay@counts", ca@counts); show("ChromatinAssay@data", ca@data); cat("   scale.data dim:", dim(ca@scale.data), "class", class(ca@scale.data), "\n")
show("ChromatinAssay@ranges (GRanges)", ca@ranges); show("  @seqnames (Rle)", ca@ranges@seqnames); show("    @values", ca@ranges@seqnames@values); cat("     lengths typeof:", typeof(ca@ranges@seqnames@lengths), "\n")
show("  @ranges (IRanges)", ca@ranges@ranges); cat("     start/width typeof:", typeof(ca@ranges@ranges@start), typeof(ca@ranges@ranges@width), "\n"); show("  @strand (Rle)", ca@ranges@strand)
show("ChromatinAssay@meta.features", ca@meta.features); show("Assay (v3)", obj@assays$OLD); show("DimReduc", obj@reductions$pca); cat("   cell.embeddings: typeof", typeof(obj@reductions$pca@cell.embeddings), "dim", dim(obj@reductions$pca@cell.embeddings), " assay.used:", obj@reductions$pca@assay.used, "\n")
cat("\nS4 slots are stored as attributes of the object: names(attributes(counts dgCMatrix)) =", paste(names(attributes(ca@counts)), collapse = ", "), "\n")
cat("class attribute of an S4 object carries the package:", attr(class(ca), "package"), "\n")
