# What R itself reports for a Seurat object, through the packages' public accessors (colnames, obj[[]], Idents,
# LayerData, JoinLayers, granges, Embeddings, VariableFeatures), written next to the object saved with saveRDS().
# Sourced by make_objects.R and make_pbmc_object.R; check_objects.py compares the reader's output with it.
# `out` (the output directory) must be set by the script that sources this file.
num_text <- function(v) ifelse(is.na(v) & !is.nan(v), NA_character_, ifelse(is.nan(v), "NaN", sprintf("%.17g", v)))
column <- function(v) {
  if (is.factor(v)) list(kind = "factor", values = as.character(v), levels = I(levels(v)))
  else if (is.logical(v)) list(kind = "logical", values = v)
  else if (is.integer(v)) list(kind = "integer", values = v)
  else if (is.double(v)) list(kind = "double", values = num_text(v))
  else if (is.character(v)) list(kind = "character", values = v)
  else list(kind = "other")
}
frame <- function(df) { l <- lapply(df, column); names(l) <- names(df); l }
write_matrix <- function(m, prefix) {   # features x cells, compressed by cell, exactly as held
  m <- as(as(m, "CsparseMatrix"), "generalMatrix"); m <- as(m, "dMatrix")
  writeBin(m@p, paste0(prefix, ".p.bin"), endian = "little"); writeBin(m@i, paste0(prefix, ".i.bin"), endian = "little")
  writeBin(m@x, paste0(prefix, ".x.bin"), endian = "little"); dim(m)
}
modality <- function(a) if (a == "ADT") "protein" else tolower(a)

# What R reports for an object.  `joined` is the object after JoinLayers() where it has split layers.
# may_be_left_out: metadata columns the reader may leave out, saying so (text R had not yet made from numbers).
expected <- function(name, obj, compress = TRUE, may_be_left_out = character(0)) {
  dir <- file.path(out, paste0(name, ".expected")); dir.create(dir, showWarnings = FALSE)
  e <- list(cells = I(colnames(obj)), obs = frame(obj[[]]), ident = column(Idents(obj)), ident_names = I(names(Idents(obj))),
            project = Project(obj), active_assay = DefaultAssay(obj), assays = list(), reductions = list(), may_be_left_out = I(may_be_left_out))
  for (a in Assays(obj)) {
    assay <- obj[[a]]; joined <- if (inherits(assay, "Assay5")) JoinLayers(assay) else assay
    cells <- colnames(assay); features <- rownames(assay); info <- list(modality = modality(a), cells = I(cells), features = I(features), class = class(assay)[1])
    for (layer in c("counts", "data")) {
      m <- if (layer %in% Layers(joined)) LayerData(joined, layer = layer) else NULL
      if (!is.null(m) && all(dim(m) > 0)) { m <- m[features, cells, drop = FALSE]; info[[layer]] <- I(write_matrix(m, file.path(dir, paste0(a, ".", layer)))) }
    }
    info$var <- frame(assay[[]])
    if (inherits(assay, "ChromatinAssay")) { g <- granges(assay); info$regions <- list(chrom = I(as.character(seqnames(g))), start = I(start(g)), end = I(end(g))) }
    else if (all(grepl("^[^:-]+[:-][0-9]+-[0-9]+$", features))) { g <- StringToGRanges(features, sep = c(if (grepl(":", features[1])) ":" else "-", "-")); info$regions <- list(chrom = I(as.character(seqnames(g))), start = I(start(g)), end = I(end(g))) }
    if (!inherits(assay, "Assay5") && length(VariableFeatures(assay))) info$variable <- I(VariableFeatures(assay))
    e$assays[[a]] <- info
  }
  for (r in Reductions(obj)) {
    emb <- Embeddings(obj, r); writeBin(as.vector(emb), file.path(dir, paste0(r, ".bin")), endian = "little")
    e$reductions[[r]] <- list(cells = I(rownames(emb)), dim = I(dim(emb)), assay = DefaultAssay(obj[[r]]))
  }
  writeLines(toJSON(e, auto_unbox = TRUE, null = "null", na = "null"), file.path(dir, "expected.json"))
  base::saveRDS(obj, file.path(out, paste0(name, ".rds")), compress = compress)
  cat(sprintf("%-16s %5d cells, assays: %s\n", name, ncol(obj), paste(Assays(obj), collapse = ", ")))
}
