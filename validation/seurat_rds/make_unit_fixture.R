#!/usr/bin/env Rscript
# Writes analysis/tests/unit/seurat_rds_fixture.hpp: small .rds files as bytes, each with what R reports for the
# object, so that the unit tests need no R.
#   values     a list of R values of the kinds the reader handles, saved four ways (gzip, xz, bzip2, none), with
#              the text of dump_object.R
#   seurat     a Seurat object (split version 5 assay, ChromatinAssay, version 3 assay, metadata of every simple
#              type, identities, a reduction), with a text view made from the packages' accessors
#   partial    three objects whose version 5 assay holds a layer for some of its cells only (each passes
#              validObject()), with the counts R reports where the reader reads them
#   Rscript make_unit_fixture.R path/to/seurat_rds_fixture.hpp
suppressMessages({library(Matrix); library(SeuratObject); library(Signac); library(GenomicRanges)})
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(here, "dump_object.R"))
target <- commandArgs(TRUE)[1]; tmp <- tempfile(); dir.create(tmp)

bytes <- function(name, raw) {
  hex <- sprintf("0x%02x", as.integer(raw)); rows <- split(hex, ceiling(seq_along(hex) / 24))
  c(sprintf("const unsigned char %s[] = {", name), paste0("  ", vapply(rows, paste, "", collapse = ","), ","), "};", sprintf("const unsigned long %s_size = %d;", name, length(raw)))
}
text <- function(name, lines) c(sprintf("const char* const %s =", name), paste0("  R\"RDSFIX(", paste(lines, collapse = "\n"), "\n)RDSFIX\";"))
# base::saveRDS by name: with GenomicRanges attached, saveRDS is a generic of BiocGenerics that first walks the object
saved <- function(x, ...) { f <- file.path(tmp, "x.rds"); base::saveRDS(x, f, ...); readBin(f, "raw", file.size(f)) }

# ---- values
lat <- "caf\xe9"; Encoding(lat) <- "latin1"
e <- new.env(hash = FALSE, parent = emptyenv()); delayedAssign("lazy", unknown, eval.env = emptyenv(), assign.env = e)
values <- list(NULL, c(1L, NA, -5L), c(1.5, NA, NaN, Inf, -Inf, 0), c(TRUE, NA, FALSE), c("a", NA, "", "é中"), lat,
               list(1, "x", NULL), as.symbol("a"), pairlist(a = 1L, 2), factor(c("b", "a", NA, "b")), 1:10, 5:1, as.character(1:12),
               as.character(c(1, 2, 100000, 123456, 1e15, 1200000, -100000, NA)), sort(c(3, 1, 2)), seq(0.5, 10.5, by = 1),
               structure(1:6, dim = 2:3, dimnames = list(c("r1", "r2"), c("a", "b", "c"))), data.frame(x = 1:3, y = c("a", "b", "c")),
               data.frame(x = c(1.5, 2), row.names = c("c1", "c2")), as.raw(1:3), 1+2i, quote(f(x, y = 2)), expression(a + b, c),
               compiler::cmpfun(function(x, ...) { g <- function(y) y^2; for (i in 1:3) x <- x + g(i); switch(x, a = 1, b = 2); quote(z[1]$k) }),
               compiler::cmpfun(eval(bquote(function() .(structure(pairlist(a = 1L), foo = "bar"))))),
               function(x) x + 1, base::sum, globalenv(), emptyenv(), asNamespace("stats"), e,
               Matrix(c(0, 1, 0, 2, 0, 3), 2, 3, sparse = TRUE, dimnames = list(c("g1", "g2"), c("c1", "c2", "c3"))),
               numeric(0), character(0), list(), as.character(c(0.5, 1.25)), "last")
values_dump <- dump_object(values)
values_dump[grepl("^\\./36\t", values_dump)] <- "./36\tSTR\t2\t(not held)"   # text of numbers that are not whole: not reproduced by the reader

# ---- a Seurat object
cells <- paste0("cell", 1:6)
rna <- Matrix(c(0, 2, 0, 1, 5, 0,  3, 0, 0, 0, 1, 1,  0, 0, 4, 0, 0, 2,  1, 1, 0, 0, 0, 0,  0, 7, 0, 3, 0, 0), 5, 6, byrow = TRUE, sparse = TRUE, dimnames = list(paste0("GENE", 1:5), cells))
atac <- Matrix(c(1, 0, 0, 2, 0, 0,  0, 1, 1, 0, 0, 3,  0, 0, 0, 0, 2, 0,  4, 0, 1, 0, 0, 1), 4, 6, byrow = TRUE, sparse = TRUE,
               dimnames = list(c("chr1-100-250", "chr1-900-1400", "chr2-50-300", "chrX-7000-7600"), cells))
adt <- Matrix(c(10, 0, 3, 4, 0, 8,  0, 20, 1, 0, 6, 0), 2, 6, byrow = TRUE, sparse = TRUE, dimnames = list(c("CD3", "CD19"), cells))
m1 <- rna[1:4, c(1, 3, 5)]; m2 <- rna[2:5, c(6, 2, 4)]                  # two layers: cells interleaved, features differ
obj <- CreateSeuratObject(CreateAssay5Object(counts = list(a = m1, b = m2), data = list(a = log1p(m1), b = log1p(m2))), assay = "RNA", project = "fixture")
obj[["ATAC"]] <- CreateChromatinAssay(counts = atac, sep = c("-", "-"))
obj[["ADT"]] <- CreateAssayObject(counts = adt); VariableFeatures(obj[["ADT"]]) <- "CD19"
obj$celltype <- factor(c("B", "T", NA, "T", "B", "NK"), levels = c("T", "B", "NK", "unused"))
obj$flag <- c(TRUE, FALSE, TRUE, TRUE, FALSE, FALSE); obj$flag_na <- c(TRUE, NA, FALSE, TRUE, FALSE, FALSE)
obj$n <- 11:16; obj$n_na <- c(1L, 2L, NA, 4L, 5L, 6L); obj$score <- c(0.25, NA, -1.5, 1e-3, 3, 0.1)
obj$sample <- c("s1", "s2", "s1", "s2", "s1", "s2"); obj$sample_na <- c("s2", NA, "s1", "s2", "s1", "s2")
Idents(obj) <- "celltype"
emb <- matrix(c(0.5, -1, 2, 0.125, 3, -0.75,  1, 2, 3, 4, 5, 6), 6, 2, dimnames = list(rev(cells), c("PC_1", "PC_2")))
obj[["pca"]] <- CreateDimReducObject(emb, key = "PC_", assay = "RNA")

f32 <- function(v) readBin(writeBin(as.numeric(v), raw(), size = 4), "numeric", size = 4, n = length(v))
num <- function(v) ifelse(is.na(v), "NA", sprintf("%.17g", v))
view <- character(0); add <- function(...) view <<- c(view, paste0(...))
all_cells <- colnames(obj); add("cells ", paste(all_cells, collapse = " "))
md <- obj[[]]; md$active_ident <- Idents(obj)[all_cells]
for (n in names(md)) {
  v <- md[[n]]; na <- anyNA(v)
  if (is.factor(v)) add("obs ", n, " categorical ", paste(ifelse(is.na(v), "NA", as.character(v)), collapse = " "), " | ", paste(levels(v), collapse = " "))
  else if (is.character(v) && na) add("obs ", n, " categorical ", paste(ifelse(is.na(v), "NA", v), collapse = " "), " | ", paste(sort(unique(v[!is.na(v)]), method = "radix"), collapse = " "))
  else if (is.character(v)) add("obs ", n, " string ", paste(v, collapse = " "))
  else if (is.logical(v) && !na) add("obs ", n, " bool ", paste(v, collapse = " "))
  else if (is.integer(v) && !na) add("obs ", n, " int64 ", paste(v, collapse = " "))
  else add("obs ", n, " float64 ", paste(num(as.numeric(v)), collapse = " "))
}
for (a in Assays(obj)) {
  assay <- obj[[a]]; joined <- if (inherits(assay, "Assay5")) JoinLayers(assay) else assay; cs <- colnames(assay); fs <- rownames(assay)
  add("modality ", if (a == "ADT") "protein" else tolower(a)); add("  cells ", paste(cs, collapse = " ")); add("  features ", paste(fs, collapse = " "))
  for (layer in c("counts", "data")) { m <- as.matrix(LayerData(joined, layer = layer)[fs, cs]); for (cell in cs) add("  ", if (layer == "counts") "counts" else "X", " ", cell, " ", paste(sprintf("%.9g", f32(m[, cell])), collapse = " ")) }
  if (inherits(assay, "ChromatinAssay")) { g <- granges(assay); add("  regions ", paste(as.character(seqnames(g)), start(g), end(g), sep = ":", collapse = " ")) }
  if (!inherits(assay, "Assay5") && length(VariableFeatures(assay))) add("  variable ", paste(sort(VariableFeatures(assay), method = "radix"), collapse = " "))
}
for (r in Reductions(obj)) { em <- Embeddings(obj, r); for (cell in all_cells) add("obsm X_", r, " ", cell, " ", paste(num(em[cell, ]), collapse = " ")) }

# ---- version 5 assays whose layers cover only some of their cells
pc <- paste0("cell", 1:4)
pm <- Matrix(c(1, 0, 2, 0,  0, 3, 0, 1,  2, 2, 0, 0), 3, 4, byrow = TRUE, sparse = TRUE, dimnames = list(paste0("GENE", 1:3), pc))
p1 <- CreateAssay5Object(counts = pm); LayerData(p1, layer = "data") <- log1p(pm[, 1:2])              # normalised values for two of four cells
p2 <- CreateAssay5Object(counts = list(a = pm[, 1:2], b = pm[, 3:4])); LayerData(p2, layer = "data.a") <- log1p(pm[, 1:2])   # a split assay, one layer normalised
p3 <- CreateAssay5Object(data = log1p(pm)); LayerData(p3, layer = "counts") <- pm[, 1:2]              # counts for two of four cells
partial <- lapply(list(p1, p2, p3), function(a) { o <- CreateSeuratObject(a, assay = "RNA", project = "partial"); stopifnot(validObject(o), ncol(o) == 4); o })
counts_view <- function(o) {
  j <- JoinLayers(o[["RNA"]]); m <- as.matrix(LayerData(j, layer = "counts")[rownames(o), colnames(o)])
  c(paste("cells", paste(colnames(o), collapse = " ")), vapply(colnames(o), function(cell) paste("counts", cell, paste(sprintf("%.9g", m[, cell]), collapse = " ")), ""))
}
stopifnot(ncol(LayerData(partial[[1]][["RNA"]], "data")) == 2, identical(Layers(partial[[2]][["RNA"]]), c("counts.a", "counts.b", "data.a")),
          ncol(LayerData(partial[[3]][["RNA"]], "counts")) == 2)

out <- c("// Small .rds files and what R reports for the objects in them, for test_rds.cpp.",
         "// Written by validation/seurat_rds/make_unit_fixture.R; do not edit.",
         sprintf("// %s, SeuratObject %s, Signac %s, Matrix %s", R.version.string, packageVersion("SeuratObject"), packageVersion("Signac"), packageVersion("Matrix")),
         "#pragma once", "", "namespace seurat_rds_fixture {",
         bytes("values_gzip", saved(values)), bytes("values_xz", saved(values, compress = "xz")), bytes("values_bzip2", saved(values, compress = "bzip2")),
         bytes("values_plain", saved(values, compress = FALSE)), bytes("values_v2", saved(values, version = 2)),
         "// msa::rds_dump of the values, as validation/seurat_rds/dump_object.R writes it from R", text("values_dump", values_dump),
         bytes("seurat_gzip", saved(obj)),
         "// The Seurat object as its accessors report it (colnames, obj[[]], Idents, LayerData of the joined layers, granges, Embeddings)", text("seurat_view", view),
         "// Version 5 assays that hold a layer for some of their cells only: normalised values for two of four cells; a split",
         "// assay with one of its two layers normalised; counts for two of four cells. Each object passes validObject().",
         bytes("partial_data_gzip", saved(partial[[1]])), text("partial_data_counts", counts_view(partial[[1]])),
         bytes("split_one_normalised_gzip", saved(partial[[2]])), text("split_one_normalised_counts", counts_view(partial[[2]])),
         bytes("partial_counts_gzip", saved(partial[[3]])),
         "}  // namespace seurat_rds_fixture")
writeLines(out, target)
cat("wrote", target, ":", length(values_dump), "dump lines,", length(view), "view lines\n")
