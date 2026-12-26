#!/usr/bin/env Rscript
# Seurat objects that cover the layouts the reader handles, each saved with saveRDS() next to what R itself reports
# for it (expected_view.R).  check_objects.py converts each .rds with multiomics-analyze and compares.
#   Rscript make_objects.R OUT_DIR
suppressMessages({library(Matrix); library(SeuratObject); library(Seurat); library(Signac); library(GenomicRanges); library(jsonlite)})
args <- commandArgs(TRUE); out <- args[1]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
set.seed(20261125)

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "expected_view.R"))

counts <- function(nf, nc, prefix, cells, lambda = 0.6) Matrix(rpois(nf * nc, lambda), nf, nc, sparse = TRUE, dimnames = list(paste0(prefix, seq_len(nf)), cells))
peak_names <- function(n, sep1 = "-") { chrom <- sample(c("chr1", "chr2", "chrX", "GL000194.1"), n, TRUE); start <- sort(sample(1e6, n)); paste0(chrom, sep1, start, "-", start + sample(200:900, n, TRUE)) }
cells <- paste0("AAAC", sprintf("%04d", 1:60), "-1")

# 1. A multiome object: version 5 RNA assay with counts and normalised data, a ChromatinAssay, a version 3 ADT assay,
#    metadata columns of every simple type with and without missing values, identities, two reductions.
rna <- counts(40, 60, "GENE", cells); atac <- counts(30, 60, "p", cells); rownames(atac) <- peak_names(30); adt <- counts(5, 60, "CD", cells, 4)
obj <- CreateSeuratObject(CreateAssay5Object(counts = rna), assay = "RNA", project = "probe")
obj <- NormalizeData(obj, verbose = FALSE)
obj[["ATAC"]] <- CreateChromatinAssay(counts = atac, sep = c("-", "-"))
obj[["ADT"]] <- CreateAssayObject(counts = adt); obj <- NormalizeData(obj, assay = "ADT", normalization.method = "CLR", verbose = FALSE)
VariableFeatures(obj[["ADT"]]) <- rownames(adt)[c(4, 2)]
obj$celltype <- factor(sample(c("B", "T", "NK"), 60, TRUE), levels = c("T", "B", "NK", "unused")); obj$celltype[7] <- NA
obj$flag <- rep(c(TRUE, FALSE, FALSE), 20); obj$flag_na <- obj$flag; obj$flag_na[3] <- NA
obj$n_int <- 1:60; obj$n_int_na <- obj$n_int; obj$n_int_na[5] <- NA
obj$score <- rnorm(60); obj$score[9] <- NA; obj$score[10] <- NaN; obj$score[11] <- Inf
obj$sample <- rep(c("s1", "s2"), 30); obj$sample_na <- obj$sample; obj$sample_na[2] <- NA
obj$cluster <- factor(sample(0:4, 60, TRUE))                      # levels made from numbers
Idents(obj) <- "celltype"
pca <- matrix(rnorm(60 * 3), 60, 3, dimnames = list(cells, paste0("PC_", 1:3))); obj[["pca"]] <- CreateDimReducObject(pca, key = "PC_", assay = "RNA")
lsi <- matrix(rnorm(60 * 2), 60, 2, dimnames = list(rev(cells), paste0("LSI_", 1:2))); obj[["lsi"]] <- CreateDimReducObject(lsi, key = "LSI_", assay = "ATAC")
expected("multiome", obj)

# 2. A version 5 assay split into layers: cells interleaved between layers, and layers with different features.
batch <- rep(c("a", "b", "c"), 20); s <- CreateSeuratObject(CreateAssay5Object(counts = rna), assay = "RNA"); s$batch <- batch
s[["RNA"]] <- split(s[["RNA"]], f = s$batch); s <- NormalizeData(s, verbose = FALSE)
m1 <- rna[1:25, seq(1, 60, 2)]; m2 <- rna[10:40, seq(2, 60, 2)]
s[["PART"]] <- CreateAssay5Object(counts = list(x = m1, y = m2))
expected("split_layers", s)

# 3. An assay that holds only some of the cells, with a reduction on those cells.
some <- cells[seq(3, 60, 4)]; t <- CreateSeuratObject(CreateAssay5Object(counts = rna), assay = "RNA")
t[["ADT"]] <- CreateAssay5Object(counts = adt[, some])
e <- matrix(rnorm(length(some) * 2), length(some), 2, dimnames = list(some, paste0("APCA_", 1:2))); t[["apca"]] <- CreateDimReducObject(e, key = "APCA_", assay = "ADT")
expected("subset_assay", t)

# 4. Version 3 assays only, peaks as an ordinary assay with chrom:start-end names, variable features, xz compression.
old <- options(Seurat.object.assay.version = "v3"); v3 <- CreateSeuratObject(rna, assay = "RNA"); options(old)
v3 <- NormalizeData(v3, verbose = FALSE); v3 <- FindVariableFeatures(v3, nfeatures = 10, verbose = FALSE)
pk <- atac; rownames(pk) <- sub("-", ":", peak_names(30)); v3[["peaks"]] <- CreateAssayObject(counts = pk)
expected("v3_assays", v3, compress = "xz")

# 5. Dense layers in a version 5 assay (scaled data is dense), and counts given as an ordinary matrix.
d <- CreateSeuratObject(CreateAssay5Object(counts = as.matrix(rna)), assay = "RNA"); d <- NormalizeData(d, verbose = FALSE)
d <- ScaleData(d, features = rownames(rna)[1:10], verbose = FALSE)
expected("dense_layers", d, compress = "bzip2")

# 6. An assay made from normalised data alone (no counts), serialization version 2, uncompressed.
old <- options(Seurat.object.assay.version = "v3"); n <- CreateSeuratObject(CreateAssayObject(data = log1p(rna)), assay = "RNA"); options(old)
dir <- file.path(out, "data_only.expected"); expected("data_only", n, compress = FALSE)
base::saveRDS(n, file.path(out, "data_only.rds"), version = 2, compress = FALSE)

# 7. Cell and feature names made from numbers (R keeps such text unconverted until it is used).
m <- rna; colnames(m) <- as.character(1:60); rownames(m) <- as.character(1001:1040)
q <- CreateSeuratObject(CreateAssay5Object(counts = m), assay = "RNA"); q$grp <- factor(as.character(rep(c(10, 2, 33), 20)))
q$res <- factor(rep(c(0.5, 0.8, 1.2), 20)); q$whole <- factor(rep(c(100000, 3, 12), 20)); q$frac_text <- as.character(seq(0.25, 15, by = 0.25))
expected("number_names", q, may_be_left_out = c("res", "frac_text"))   # text of numbers that are not whole
# 8. A ChromatinAssay whose feature names are not chrom-start-end or chrom:start-end: the regions come from its ranges.
pk <- atac; rownames(pk) <- gsub("-", "_", sub("GL000194.1", "chr3", rownames(pk)))
r <- CreateSeuratObject(CreateAssay5Object(counts = rna), assay = "RNA")
r[["ATAC"]] <- CreateChromatinAssay(counts = pk, sep = c("_", "_"))
expected("underscore_peaks", r)

# 9. An SCTAssay next to the assay it was made from: corrected counts, their log, variable features. Its scaled
#    residuals and its models are not read.
depth <- runif(150, 0.5, 2); level <- rgamma(300, 2, 1)
big <- Matrix(rnbinom(300 * 150, mu = rep(level, 150) * rep(depth, each = 300), size = 2), 300, 150, sparse = TRUE, dimnames = list(paste0("GENE", 1:300), paste0("cell", 1:150)))
sct <- CreateSeuratObject(CreateAssay5Object(counts = big), assay = "RNA")
sct <- suppressWarnings(SCTransform(sct, variable.features.n = 50, verbose = FALSE))
expected("sct_assay", sct)
cat("done\n")
