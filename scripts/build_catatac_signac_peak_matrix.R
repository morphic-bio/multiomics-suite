#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(Matrix)
  library(Signac)
})

default_fragments <- "/data/catatac_gse288996/full_bench/arc201_clean_out/arc201_dmso_rep1/outs/atac_fragments.tsv.gz"
default_peaks <- "/data/catatac_gse288996/full_bench/signac_recall_estimate/signac_recall_peaks.narrowPeak"
default_cells <- "/data/catatac_gse288996/full_bench/catatac_trimodal_full_ambientfdr_20260614T123323Z/star_run/outs/crispr_analysis/ambient_fdr/guide_qvalues_barcodes.tsv"
default_out <- "/data/catatac_gse288996/biological_parity/dmso1_20260616/paper_signac_peak_mex"

usage <- function(status = 0) {
  cat(
"Usage:
  build_catatac_signac_peak_matrix.R [options]

Build a paper-side CAT-ATAC DMSO1 peak-by-cell MEX by counting CR-ARC
fragments into the Signac/MACS2 recalled peak set on the finalized knee-cell
universe. This is downstream matrix materialization, not a primary rerun.

Options:
  --fragments PATH    CR-ARC atac_fragments.tsv.gz
  --peaks PATH        Signac/MACS2 recalled peaks BED/narrowPeak
  --cells PATH        Finalized CAT-ATAC cell barcodes, one per line
  --out-mex DIR       Output MEX directory
  --process-n N       Signac FeatureMatrix process_n [all peaks]
  --force true|false  Rebuild if output exists [false]
  --help              Show help
", sep = "")
  quit(status = status)
}

parse_args <- function(argv) {
  opts <- list(
    fragments = default_fragments,
    peaks = default_peaks,
    cells = default_cells,
    out_mex = default_out,
    process_n = 0L,
    force = FALSE
  )
  i <- 1
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (key %in% c("-h", "--help")) usage(0)
    if (!startsWith(key, "--") || i == length(argv)) {
      stop("Malformed argument list near: ", key, call. = FALSE)
    }
    name <- gsub("-", "_", sub("^--", "", key))
    value <- argv[[i + 1]]
    if (name == "process_n") {
      value <- as.integer(value)
    } else if (name == "force") {
      value <- tolower(value) %in% c("1", "true", "yes", "y")
    }
    opts[[name]] <- value
    i <- i + 2
  }
  opts
}

open_text <- function(path, mode = "rt") {
  if (grepl("\\.gz$", path)) gzfile(path, open = mode) else file(path, open = mode)
}

read_first_col <- function(path) {
  con <- open_text(path)
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  lines <- lines[nzchar(lines)]
  vapply(strsplit(lines, "\t", fixed = TRUE), `[[`, character(1), 1)
}

write_gzip_lines <- function(path, lines) {
  con <- gzfile(path, open = "wt")
  on.exit(close(con), add = TRUE)
  writeLines(lines, con = con)
}

json_string <- function(x) {
  paste0('"', gsub('"', '\\"', x, fixed = TRUE), '"')
}

opts <- parse_args(commandArgs(trailingOnly = TRUE))
dir.create(opts$out_mex, recursive = TRUE, showWarnings = FALSE)

matrix_out <- file.path(opts$out_mex, "matrix.mtx.gz")
features_out <- file.path(opts$out_mex, "features.tsv.gz")
barcodes_out <- file.path(opts$out_mex, "barcodes.tsv.gz")
metadata_out <- file.path(opts$out_mex, "metadata.json")

if (!opts$force && file.exists(matrix_out) && file.exists(features_out) && file.exists(barcodes_out)) {
  cat("Existing MEX found; use --force true to rebuild:\n  ", opts$out_mex, "\n", sep = "")
  quit(status = 0)
}

t0 <- Sys.time()
cells <- read_first_col(opts$cells)
peaks_dt <- fread(opts$peaks, header = FALSE, sep = "\t")
if (ncol(peaks_dt) < 3) {
  stop("Peak BED/narrowPeak must have at least three columns: ", opts$peaks, call. = FALSE)
}

peak_names <- paste0(peaks_dt[[1]], ":", peaks_dt[[2]], "-", peaks_dt[[3]])
peaks <- GRanges(
  seqnames = peaks_dt[[1]],
  ranges = IRanges(start = as.integer(peaks_dt[[2]]) + 1L, end = as.integer(peaks_dt[[3]]))
)
names(peaks) <- peak_names

cat(sprintf("cells: %d\n", length(cells)))
cat(sprintf("peaks: %d\n", length(peaks)))
if (is.na(opts$process_n) || opts$process_n <= 0L) {
  opts$process_n <- length(peaks)
}
cat(sprintf("process_n: %d\n", opts$process_n))
cat(sprintf(
  "Signac %s | Matrix %s\n",
  as.character(packageVersion("Signac")),
  as.character(packageVersion("Matrix"))
))
flush.console()

frags <- CreateFragmentObject(path = opts$fragments, cells = cells, validate.fragments = FALSE)
mat <- FeatureMatrix(
  fragments = frags,
  features = peaks,
  keep_all_features = TRUE,
  cells = cells,
  process_n = opts$process_n,
  verbose = TRUE
)

tmp_mtx <- file.path(opts$out_mex, "matrix.mtx")
if (file.exists(tmp_mtx)) {
  unlink(tmp_mtx)
}
if (file.exists(matrix_out)) {
  unlink(matrix_out)
}
writeMM(mat, file = tmp_mtx)
system2("gzip", args = c("-f", tmp_mtx), stdout = TRUE, stderr = TRUE)

features_lines <- paste(
  peak_names,
  peak_names,
  "Peaks",
  peaks_dt[[1]],
  peaks_dt[[2]],
  peaks_dt[[3]],
  sep = "\t"
)
write_gzip_lines(features_out, features_lines)
write_gzip_lines(barcodes_out, colnames(mat))

elapsed <- as.numeric(Sys.time() - t0, units = "secs")
metadata <- c(
  "{",
  paste0("  \"fragments\": ", json_string(opts$fragments), ","),
  paste0("  \"peaks\": ", json_string(opts$peaks), ","),
  paste0("  \"cells\": ", json_string(opts$cells), ","),
  paste0("  \"out_mex\": ", json_string(opts$out_mex), ","),
  paste0("  \"num_cells\": ", ncol(mat), ","),
  paste0("  \"num_peaks\": ", nrow(mat), ","),
  paste0("  \"nnz\": ", length(mat@x), ","),
  paste0("  \"process_n\": ", opts$process_n, ","),
  paste0("  \"elapsed_seconds\": ", sprintf("%.3f", elapsed), ","),
  paste0("  \"signac_version\": ", json_string(as.character(packageVersion("Signac"))), ","),
  paste0("  \"matrix_version\": ", json_string(as.character(packageVersion("Matrix")))),
  "}"
)
writeLines(metadata, metadata_out)

cat(sprintf("wrote MEX: %s\n", opts$out_mex))
cat(sprintf("elapsed: %.1f sec\n", elapsed))
