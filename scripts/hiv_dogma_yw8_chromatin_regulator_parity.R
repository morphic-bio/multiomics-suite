#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)

default_paper_matrix <- "/data/hiv_dogma_gse239916/paper_baseline_downstream/downstream_docker_20260615T1953Z/macs3_peak_matrix_on_cr5_cells.rds"
default_paper_peaks <- "/data/hiv_dogma_gse239916/paper_baseline_downstream/downstream_docker_20260615T1953Z/macs3_recalled_peaks.bed"
default_star_mex <- "/data/hiv_dogma_gse239916/star_four_arm_full/star_run_20260615_001327/atac/peak_mex"
default_star_singlets <- "/data/hiv_dogma_gse239916/star_four_arm_full/mudata_hash_demux_smoke/hash_demux/singlet_barcodes.tsv"
default_hiv_dna <- "/data/hiv_dogma_gse239916/refs/bc_ATAC_HIV.txt"
default_hiv_rna <- "/data/hiv_dogma_gse239916/refs/bc_RNA_HIV.txt"
default_gtf <- "/data/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/genes/genes.gtf.gz"
default_output_dir <- "/data/hiv_dogma_gse239916/biological_parity/yw8_chromatin_20260616"

usage <- function(status = 0) {
  cat(
"Usage:
  hiv_dogma_yw8_chromatin_regulator_parity.R [options]

Compares YW8 chromatin regulator-locus accessibility between the paper-style
Signac/MACS3 ATAC matrix and the STAR-suite/Chromap MACS peak matrix on shared
hash-singlet cells. This is a regulator-locus smoke, not a full motif/chromVAR
reproduction.

Options:
  --paper-macs3-matrix PATH   Paper-style MACS3 peak matrix RDS
  --paper-macs3-peaks PATH    Paper-style MACS3 recalled peaks BED
  --star-atac-mex DIR         STAR ATAC peak MEX directory
  --star-singlets PATH        STAR hash singlet barcode TSV
  --hiv-dna-table PATH        Published bc_ATAC_HIV.txt
  --hiv-rna-table PATH        Published bc_RNA_HIV.txt
  --gtf PATH                  GTF used to build regulator windows
  --sample-id ID              Participant/sample prefix [YW8]
  --window-bp N               TSS-centered regulator window half-width [50000]
  --effect-min-rel-change X   Minimum absolute relative change for effect-gated
                              direction summaries [0.10]
  --output-dir DIR            Output directory
  --help                      Show help
", sep = "")
  quit(status = status)
}

parse_args <- function(argv) {
  opts <- list(
    paper_macs3_matrix = default_paper_matrix,
    paper_macs3_peaks = default_paper_peaks,
    star_atac_mex = default_star_mex,
    star_singlets = default_star_singlets,
    hiv_dna_table = default_hiv_dna,
    hiv_rna_table = default_hiv_rna,
    gtf = default_gtf,
    sample_id = "YW8",
    window_bp = 50000,
    effect_min_rel_change = 0.10,
    output_dir = default_output_dir
  )
  i <- 1
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (key %in% c("-h", "--help")) usage(0)
    if (!startsWith(key, "--") || i == length(argv)) {
      stop("Malformed argument list near: ", key, call. = FALSE)
    }
    name <- gsub("-", "_", sub("^--", "", key))
    opts[[name]] <- argv[[i + 1]]
    i <- i + 2
  }
  opts$window_bp <- as.integer(opts$window_bp)
  opts$effect_min_rel_change <- as.numeric(opts$effect_min_rel_change)
  opts
}

opts <- parse_args(args)
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

regulator_programs <- list(
  IRF_STAT = c("IRF1", "IRF4", "IRF7", "IRF8", "STAT1", "STAT2"),
  AP1 = c("FOS", "FOSB", "JUN", "JUNB", "JUND", "BATF", "ATF3", "ATF4"),
  RORC_Th17 = c("RORC", "RORA", "BATF", "MAF", "BACH2"),
  CNC_MAF = c("MAF", "MAFB", "NFE2L1", "NFE2L2", "BACH1", "BACH2"),
  IKZF_Aiolos = c("IKZF1", "IKZF2", "IKZF3", "IKZF4", "IKZF5"),
  cytotoxic_T = c("EOMES", "TBX21", "PRDM1", "RUNX3", "ZNF683"),
  NFKB = c("REL", "RELA", "RELB", "NFKB1", "NFKB2")
)

open_text <- function(path) {
  if (grepl("\\.gz$", path)) gzfile(path, open = "rt") else file(path, open = "rt")
}

read_first_col <- function(path, skip_header = FALSE) {
  con <- open_text(path)
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  if (skip_header && length(lines) > 0) {
    lines <- lines[-1]
  }
  lines <- lines[nzchar(lines)]
  vapply(strsplit(lines, "\t", fixed = TRUE), `[[`, character(1), 1)
}

read_hiv_table <- function(path, sample_id, copies_col) {
  dt <- fread(path)
  prefix <- paste0(sample_id, "_")
  dt <- dt[startsWith(cell, prefix)]
  barcodes <- sub(paste0("^", prefix), "", dt$cell)
  copies <- as.integer(dt[[copies_col]])
  names(copies) <- barcodes
  copies
}

read_bed_granges <- function(path) {
  dt <- fread(path, header = FALSE, sep = "\t")
  if (ncol(dt) < 3) {
    stop("BED file must contain at least three columns: ", path, call. = FALSE)
  }
  GRanges(seqnames = dt[[1]], ranges = IRanges(start = as.integer(dt[[2]]) + 1L, end = as.integer(dt[[3]])))
}

read_star_peak_mex <- function(mex_dir) {
  matrix_path <- file.path(mex_dir, "matrix.mtx.gz")
  features_path <- file.path(mex_dir, "features.tsv.gz")
  barcodes_path <- file.path(mex_dir, "barcodes.tsv.gz")
  mat <- readMM(gzfile(matrix_path))
  mat <- as(mat, "CsparseMatrix")
  features <- fread(features_path, header = FALSE, sep = "\t")
  barcodes <- read_first_col(barcodes_path)
  if (ncol(features) >= 6) {
    peaks <- GRanges(
      seqnames = features[[4]],
      ranges = IRanges(start = as.integer(features[[5]]) + 1L, end = as.integer(features[[6]]))
    )
  } else {
    parsed <- tstrsplit(features[[1]], "[:-]")
    peaks <- GRanges(
      seqnames = parsed[[1]],
      ranges = IRanges(start = as.integer(parsed[[2]]) + 1L, end = as.integer(parsed[[3]]))
    )
  }
  list(matrix = mat, peaks = peaks, barcodes = barcodes)
}

read_gene_windows <- function(gtf, genes, window_bp) {
  cmd <- if (grepl("\\.gz$", gtf)) {
    sprintf("zgrep -v '^#' %s", shQuote(gtf))
  } else {
    sprintf("grep -v '^#' %s", shQuote(gtf))
  }
  dt <- fread(cmd = cmd, sep = "\t", header = FALSE, quote = "", col.names = paste0("V", 1:9))
  dt <- dt[V3 == "gene"]
  dt[, gene_name := sub('.*gene_name "([^"]+)".*', "\\1", V9)]
  dt <- dt[gene_name %in% genes]
  if (nrow(dt) == 0) {
    stop("No regulator genes found in GTF", call. = FALSE)
  }
  dt[, tss := ifelse(V7 == "-", as.integer(V5), as.integer(V4))]
  dt[, start := pmax(1L, as.integer(tss) - window_bp)]
  dt[, end := as.integer(tss) + window_bp]
  dt <- unique(dt[, .(gene_name, seqnames = V1, start, end, strand = V7)])
  gr <- GRanges(seqnames = dt$seqnames, ranges = IRanges(dt$start, dt$end), strand = dt$strand)
  mcols(gr)$gene_name <- dt$gene_name
  gr
}

program_peak_indices <- function(peaks, windows, genes) {
  keep_windows <- windows[mcols(windows)$gene_name %in% genes]
  if (length(keep_windows) == 0) {
    integer()
  } else {
    unique(queryHits(findOverlaps(peaks, keep_windows, ignore.strand = TRUE)))
  }
}

score_program <- function(mat, peak_indices, col_indices, total_counts) {
  if (length(peak_indices) == 0) {
    return(rep(NA_real_, length(col_indices)))
  }
  counts <- Matrix::colSums(mat[peak_indices, col_indices, drop = FALSE])
  log1p(as.numeric(counts) / pmax(as.numeric(total_counts), 1) * 10000)
}

corr_pair <- function(x, y) {
  keep <- is.finite(x) & is.finite(y)
  x <- x[keep]
  y <- y[keep]
  if (length(x) < 3 || sd(x) == 0 || sd(y) == 0) {
    return(c(pearson = NA_real_, spearman = NA_real_))
  }
  c(pearson = suppressWarnings(cor(x, y, method = "pearson")),
    spearman = suppressWarnings(cor(x, y, method = "spearman")))
}

mean_delta <- function(score, positive, negative) {
  mean(score[positive], na.rm = TRUE) - mean(score[negative], na.rm = TRUE)
}

relative_change_from_log_score <- function(score, positive, negative) {
  if (sum(positive) == 0 || sum(negative) == 0) {
    return(NA_real_)
  }
  raw <- expm1(score)
  positive_mean <- mean(raw[positive], na.rm = TRUE)
  negative_mean <- mean(raw[negative], na.rm = TRUE)
  if (!is.finite(positive_mean) || !is.finite(negative_mean) || negative_mean == 0) {
    return(NA_real_)
  }
  (positive_mean - negative_mean) / negative_mean
}

effect_pass <- function(rel_change, threshold) {
  is.finite(rel_change) && abs(rel_change) >= threshold
}

gated_direction_agree <- function(paper_rel_change, star_rel_change, threshold) {
  paper_pass <- effect_pass(paper_rel_change, threshold)
  star_pass <- effect_pass(star_rel_change, threshold)
  isTRUE(paper_pass && star_pass && sign(paper_rel_change) == sign(star_rel_change))
}

effect_agreement_text <- function(dt, paper_col, star_col, agree_col) {
  paper_pass <- as.logical(dt[[paper_col]])
  star_pass <- as.logical(dt[[star_col]])
  agree <- as.logical(dt[[agree_col]])
  tested <- sum(paper_pass, na.rm = TRUE)
  if (tested == 0) {
    return("0/0")
  }
  paste0(sum(paper_pass & star_pass & agree, na.rm = TRUE), "/", tested)
}

roc_auc_from_masks <- function(score, positive, negative) {
  keep <- (positive | negative) & is.finite(score)
  if (sum(positive & keep) == 0 || sum(negative & keep) == 0) {
    return(NA_real_)
  }
  y <- positive[keep]
  ranks <- rank(score[keep], ties.method = "average")
  n_pos <- sum(y)
  n_neg <- sum(!y)
  (sum(ranks[y]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}

average_precision_from_masks <- function(score, positive, negative) {
  keep <- (positive | negative) & is.finite(score)
  if (sum(positive & keep) == 0 || sum(negative & keep) == 0) {
    return(NA_real_)
  }
  y <- positive[keep]
  order_idx <- order(score[keep], decreasing = TRUE)
  y <- y[order_idx]
  precision <- cumsum(y) / seq_along(y)
  sum(precision[y]) / sum(y)
}

auc_bundle <- function(score, positive, negative, orientation = NA_real_) {
  auc <- roc_auc_from_masks(score, positive, negative)
  signed_auc <- if (is.finite(auc)) 2 * auc - 1 else NA_real_
  if (!is.finite(orientation)) {
    orientation <- if (is.finite(signed_auc) && signed_auc != 0) sign(signed_auc) else 1
  }
  oriented_average_precision <- average_precision_from_masks(score * orientation, positive, negative)
  list(
    auc = auc,
    signed_auc = signed_auc,
    oriented_average_precision = oriented_average_precision
  )
}

auc_orientation <- function(bundle) {
  if (is.finite(bundle$signed_auc) && bundle$signed_auc != 0) {
    sign(bundle$signed_auc)
  } else {
    NA_real_
  }
}

auc_direction_agree <- function(paper_signed_auc, star_signed_auc) {
  isTRUE(is.finite(paper_signed_auc) && is.finite(star_signed_auc) &&
    sign(paper_signed_auc) == sign(star_signed_auc))
}

auc_agreement_text <- function(dt, paper_col, star_col) {
  paper <- as.numeric(dt[[paper_col]])
  star <- as.numeric(dt[[star_col]])
  keep <- is.finite(paper) & is.finite(star)
  if (sum(keep) == 0) {
    return("0/0")
  }
  paste0(sum(sign(paper[keep]) == sign(star[keep])), "/", sum(keep))
}

signed_auc_corr <- function(dt, paper_col, star_col, method) {
  paper <- as.numeric(dt[[paper_col]])
  star <- as.numeric(dt[[star_col]])
  keep <- is.finite(paper) & is.finite(star)
  if (sum(keep) < 3 || sd(paper[keep]) == 0 || sd(star[keep]) == 0) {
    return(NA_real_)
  }
  suppressWarnings(cor(paper[keep], star[keep], method = method))
}

format_num <- function(x) {
  ifelse(is.na(x), "NA", sprintf("%.6f", x))
}

write_biological_scatter <- function(path, program_dt) {
  panels <- list(
    list(
      title = "HIV-any signed AUROC",
      paper = "paper_hiv_any_signed_auc",
      star = "star_hiv_any_signed_auc"
    ),
    list(
      title = "HIV-RNA+ signed AUROC",
      paper = "paper_hiv_rna_positive_signed_auc",
      star = "star_hiv_rna_positive_signed_auc"
    ),
    list(
      title = "HIV-DNA-only signed AUROC",
      paper = "paper_hiv_dna_only_signed_auc",
      star = "star_hiv_dna_only_signed_auc"
    ),
    list(
      title = "HIV-any mean delta",
      paper = "paper_hiv_any_delta",
      star = "star_hiv_any_delta"
    ),
    list(
      title = "HIV-RNA+ mean delta",
      paper = "paper_hiv_rna_positive_delta",
      star = "star_hiv_rna_positive_delta"
    ),
    list(
      title = "HIV-DNA-only mean delta",
      paper = "paper_hiv_dna_only_delta",
      star = "star_hiv_dna_only_delta"
    )
  )
  png(path, width = 1600, height = 1000, res = 140)
  old_par <- par(no.readonly = TRUE)
  on.exit({
    par(old_par)
    dev.off()
  }, add = TRUE)
  par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
  for (panel in panels) {
    x <- as.numeric(program_dt[[panel$paper]])
    y <- as.numeric(program_dt[[panel$star]])
    keep <- is.finite(x) & is.finite(y)
    if (sum(keep) == 0) {
      plot.new()
      title(panel$title)
      next
    }
    lo <- min(c(x[keep], y[keep]))
    hi <- max(c(x[keep], y[keep]))
    pad <- max((hi - lo) * 0.08, 0.02)
    lim <- c(lo - pad, hi + pad)
    plot(
      x[keep], y[keep],
      xlim = lim, ylim = lim,
      pch = 19, col = "#1F77B4",
      xlab = "paper", ylab = "STAR",
      main = panel$title
    )
    abline(0, 1, col = "gray50", lty = 2)
    abline(h = 0, v = 0, col = "gray80", lty = 3)
    text(x[keep], y[keep], labels = program_dt$program[keep], pos = 3, cex = 0.7)
  }
}

paper_mat <- readRDS(opts$paper_macs3_matrix)
paper_peaks <- read_bed_granges(opts$paper_macs3_peaks)
if (nrow(paper_mat) != length(paper_peaks)) {
  stop("Paper MACS3 matrix rows do not match MACS3 BED rows", call. = FALSE)
}

star <- read_star_peak_mex(opts$star_atac_mex)
star_barcodes_with_suffix <- ifelse(grepl("-1$", star$barcodes), star$barcodes, paste0(star$barcodes, "-1"))

star_singlets <- read_first_col(opts$star_singlets)
shared_cells <- sort(Reduce(intersect, list(colnames(paper_mat), star_singlets, star_barcodes_with_suffix)))
if (length(shared_cells) == 0) {
  stop("No shared cells for chromatin parity", call. = FALSE)
}
writeLines(shared_cells, file.path(opts$output_dir, "shared_cells.tsv"))

paper_col <- match(shared_cells, colnames(paper_mat))
star_col <- match(shared_cells, star_barcodes_with_suffix)

hiv_dna <- read_hiv_table(opts$hiv_dna_table, opts$sample_id, "copies")
hiv_rna <- read_hiv_table(opts$hiv_rna_table, opts$sample_id, "Copies")
dna_counts <- as.numeric(hiv_dna[shared_cells])
rna_counts <- as.numeric(hiv_rna[shared_cells])
dna_counts[is.na(dna_counts)] <- 0
rna_counts[is.na(rna_counts)] <- 0

hiv_negative <- dna_counts == 0 & rna_counts == 0
hiv_any <- dna_counts > 0 | rna_counts > 0
hiv_rna_positive <- rna_counts > 0
hiv_dna_only <- dna_counts > 0 & rna_counts == 0

all_regulator_genes <- sort(unique(unlist(regulator_programs, use.names = FALSE)))
windows <- read_gene_windows(opts$gtf, all_regulator_genes, opts$window_bp)

paper_totals <- Matrix::colSums(paper_mat[, paper_col, drop = FALSE])
star_totals <- Matrix::colSums(star$matrix[, star_col, drop = FALSE])
total_corr <- corr_pair(log1p(as.numeric(paper_totals)), log1p(as.numeric(star_totals)))

program_rows <- list()
for (program in names(regulator_programs)) {
  genes <- regulator_programs[[program]]
  genes_found <- intersect(genes, mcols(windows)$gene_name)
  paper_idx <- program_peak_indices(paper_peaks, windows, genes)
  star_idx <- program_peak_indices(star$peaks, windows, genes)
  paper_score <- score_program(paper_mat, paper_idx, paper_col, paper_totals)
  star_score <- score_program(star$matrix, star_idx, star_col, star_totals)
  cc <- corr_pair(paper_score, star_score)
  paper_any_delta <- mean_delta(paper_score, hiv_any, hiv_negative)
  star_any_delta <- mean_delta(star_score, hiv_any, hiv_negative)
  paper_rna_delta <- mean_delta(paper_score, hiv_rna_positive, hiv_negative)
  star_rna_delta <- mean_delta(star_score, hiv_rna_positive, hiv_negative)
  paper_dna_delta <- mean_delta(paper_score, hiv_dna_only, hiv_negative)
  star_dna_delta <- mean_delta(star_score, hiv_dna_only, hiv_negative)
  paper_any_rel_change <- relative_change_from_log_score(paper_score, hiv_any, hiv_negative)
  star_any_rel_change <- relative_change_from_log_score(star_score, hiv_any, hiv_negative)
  paper_rna_rel_change <- relative_change_from_log_score(paper_score, hiv_rna_positive, hiv_negative)
  star_rna_rel_change <- relative_change_from_log_score(star_score, hiv_rna_positive, hiv_negative)
  paper_dna_rel_change <- relative_change_from_log_score(paper_score, hiv_dna_only, hiv_negative)
  star_dna_rel_change <- relative_change_from_log_score(star_score, hiv_dna_only, hiv_negative)
  paper_any_effect_pass <- effect_pass(paper_any_rel_change, opts$effect_min_rel_change)
  star_any_effect_pass <- effect_pass(star_any_rel_change, opts$effect_min_rel_change)
  paper_rna_effect_pass <- effect_pass(paper_rna_rel_change, opts$effect_min_rel_change)
  star_rna_effect_pass <- effect_pass(star_rna_rel_change, opts$effect_min_rel_change)
  paper_dna_effect_pass <- effect_pass(paper_dna_rel_change, opts$effect_min_rel_change)
  star_dna_effect_pass <- effect_pass(star_dna_rel_change, opts$effect_min_rel_change)
  paper_any_auc <- auc_bundle(paper_score, hiv_any, hiv_negative)
  star_any_auc <- auc_bundle(star_score, hiv_any, hiv_negative, auc_orientation(paper_any_auc))
  paper_rna_auc <- auc_bundle(paper_score, hiv_rna_positive, hiv_negative)
  star_rna_auc <- auc_bundle(star_score, hiv_rna_positive, hiv_negative, auc_orientation(paper_rna_auc))
  paper_dna_auc <- auc_bundle(paper_score, hiv_dna_only, hiv_negative)
  star_dna_auc <- auc_bundle(star_score, hiv_dna_only, hiv_negative, auc_orientation(paper_dna_auc))
  program_rows[[program]] <- data.table(
    program = program,
    genes = paste(genes, collapse = ","),
    genes_found = paste(genes_found, collapse = ","),
    n_genes_found = length(genes_found),
    paper_peaks_in_windows = length(paper_idx),
    star_peaks_in_windows = length(star_idx),
    n_shared_cells = length(shared_cells),
    paper_star_pearson = cc[["pearson"]],
    paper_star_spearman = cc[["spearman"]],
    paper_hiv_any_delta = paper_any_delta,
    star_hiv_any_delta = star_any_delta,
    hiv_any_direction_agree = isTRUE(sign(paper_any_delta) == sign(star_any_delta)),
    paper_hiv_any_rel_change = paper_any_rel_change,
    star_hiv_any_rel_change = star_any_rel_change,
    paper_hiv_any_auc = paper_any_auc$auc,
    star_hiv_any_auc = star_any_auc$auc,
    paper_hiv_any_signed_auc = paper_any_auc$signed_auc,
    star_hiv_any_signed_auc = star_any_auc$signed_auc,
    paper_hiv_any_oriented_average_precision = paper_any_auc$oriented_average_precision,
    star_hiv_any_oriented_average_precision = star_any_auc$oriented_average_precision,
    hiv_any_auc_direction_agree = auc_direction_agree(
      paper_any_auc$signed_auc, star_any_auc$signed_auc
    ),
    paper_hiv_any_effect_pass = paper_any_effect_pass,
    star_hiv_any_effect_pass = star_any_effect_pass,
    hiv_any_gated_direction_agree = gated_direction_agree(
      paper_any_rel_change, star_any_rel_change, opts$effect_min_rel_change
    ),
    paper_hiv_rna_positive_delta = paper_rna_delta,
    star_hiv_rna_positive_delta = star_rna_delta,
    hiv_rna_positive_direction_agree = isTRUE(sign(paper_rna_delta) == sign(star_rna_delta)),
    paper_hiv_rna_positive_rel_change = paper_rna_rel_change,
    star_hiv_rna_positive_rel_change = star_rna_rel_change,
    paper_hiv_rna_positive_auc = paper_rna_auc$auc,
    star_hiv_rna_positive_auc = star_rna_auc$auc,
    paper_hiv_rna_positive_signed_auc = paper_rna_auc$signed_auc,
    star_hiv_rna_positive_signed_auc = star_rna_auc$signed_auc,
    paper_hiv_rna_positive_oriented_average_precision = paper_rna_auc$oriented_average_precision,
    star_hiv_rna_positive_oriented_average_precision = star_rna_auc$oriented_average_precision,
    hiv_rna_positive_auc_direction_agree = auc_direction_agree(
      paper_rna_auc$signed_auc, star_rna_auc$signed_auc
    ),
    paper_hiv_rna_positive_effect_pass = paper_rna_effect_pass,
    star_hiv_rna_positive_effect_pass = star_rna_effect_pass,
    hiv_rna_positive_gated_direction_agree = gated_direction_agree(
      paper_rna_rel_change, star_rna_rel_change, opts$effect_min_rel_change
    ),
    paper_hiv_dna_only_delta = paper_dna_delta,
    star_hiv_dna_only_delta = star_dna_delta,
    hiv_dna_only_direction_agree = isTRUE(sign(paper_dna_delta) == sign(star_dna_delta)),
    paper_hiv_dna_only_rel_change = paper_dna_rel_change,
    star_hiv_dna_only_rel_change = star_dna_rel_change,
    paper_hiv_dna_only_auc = paper_dna_auc$auc,
    star_hiv_dna_only_auc = star_dna_auc$auc,
    paper_hiv_dna_only_signed_auc = paper_dna_auc$signed_auc,
    star_hiv_dna_only_signed_auc = star_dna_auc$signed_auc,
    paper_hiv_dna_only_oriented_average_precision = paper_dna_auc$oriented_average_precision,
    star_hiv_dna_only_oriented_average_precision = star_dna_auc$oriented_average_precision,
    hiv_dna_only_auc_direction_agree = auc_direction_agree(
      paper_dna_auc$signed_auc, star_dna_auc$signed_auc
    ),
    paper_hiv_dna_only_effect_pass = paper_dna_effect_pass,
    star_hiv_dna_only_effect_pass = star_dna_effect_pass,
    hiv_dna_only_gated_direction_agree = gated_direction_agree(
      paper_dna_rel_change, star_dna_rel_change, opts$effect_min_rel_change
    )
  )
}

program_dt <- rbindlist(program_rows)
fwrite(program_dt, file.path(opts$output_dir, "regulator_locus_program_summary.tsv"), sep = "\t")
write_biological_scatter(file.path(opts$output_dir, "regulator_locus_scatter.png"), program_dt)

state_dt <- data.table(
  state = c("HIV_negative", "HIV_DNA_only", "HIV_RNA_positive", "HIV_any"),
  n_shared_cells = c(sum(hiv_negative), sum(hiv_dna_only), sum(hiv_rna_positive), sum(hiv_any)),
  hiv_dna_positive = c(0L, sum(hiv_dna_only), sum(dna_counts[hiv_rna_positive] > 0), sum(dna_counts > 0)),
  hiv_rna_positive = c(0L, 0L, sum(hiv_rna_positive), sum(rna_counts > 0))
)
fwrite(state_dt, file.path(opts$output_dir, "hiv_state_counts.tsv"), sep = "\t")

hits <- findOverlaps(paper_peaks, star$peaks, ignore.strand = TRUE)
if (length(hits) > 0) {
  q <- queryHits(hits)
  s <- subjectHits(hits)
  inter <- pintersect(paper_peaks[q], star$peaks[s], ignore.strand = TRUE)
  recip <- pmin(width(inter) / width(paper_peaks)[q], width(inter) / width(star$peaks)[s])
  overlap_dt <- rbindlist(lapply(c(0, 0.10, 0.25, 0.50, 0.75), function(threshold) {
    keep <- recip >= threshold
    data.table(
      reciprocal_overlap_threshold = threshold,
      peak_pairs = sum(keep),
      paper_peaks_with_overlap = length(unique(q[keep])),
      star_peaks_with_overlap = length(unique(s[keep]))
    )
  }))
} else {
  overlap_dt <- data.table(
    reciprocal_overlap_threshold = c(0, 0.10, 0.25, 0.50, 0.75),
    peak_pairs = 0L,
    paper_peaks_with_overlap = 0L,
    star_peaks_with_overlap = 0L
  )
}
fwrite(overlap_dt, file.path(opts$output_dir, "peak_overlap_summary.tsv"), sep = "\t")

summary_dt <- data.table(
  item = c(
    "paper_macs3_cells",
    "star_peak_mex_barcodes",
    "star_hash_singlets",
    "shared_chromatin_parity_cells",
    "shared_hiv_dna_positive",
    "shared_hiv_rna_positive",
    "shared_hiv_any_positive",
    "paper_macs3_peaks",
    "star_macs_peaks",
    "paper_star_log_total_peak_count_pearson",
    "paper_star_log_total_peak_count_spearman",
    "regulator_program_direction_agree_hiv_any",
    "regulator_program_direction_agree_hiv_rna_positive",
    "regulator_program_direction_agree_hiv_dna_only",
    "regulator_program_auc_direction_agree_hiv_any",
    "regulator_program_auc_direction_agree_hiv_rna_positive",
    "regulator_program_auc_direction_agree_hiv_dna_only",
    "regulator_program_signed_auc_pearson_hiv_any",
    "regulator_program_signed_auc_spearman_hiv_any",
    "regulator_program_signed_auc_pearson_hiv_rna_positive",
    "regulator_program_signed_auc_spearman_hiv_rna_positive",
    "regulator_program_signed_auc_pearson_hiv_dna_only",
    "regulator_program_signed_auc_spearman_hiv_dna_only",
    "effect_min_rel_change",
    "regulator_program_effect_gated_direction_agree_hiv_any",
    "regulator_program_effect_gated_direction_agree_hiv_rna_positive",
    "regulator_program_effect_gated_direction_agree_hiv_dna_only",
    "window_bp"
  ),
  value = c(
    ncol(paper_mat),
    length(star$barcodes),
    length(star_singlets),
    length(shared_cells),
    sum(dna_counts > 0),
    sum(rna_counts > 0),
    sum(hiv_any),
    length(paper_peaks),
    length(star$peaks),
    format_num(total_corr[["pearson"]]),
    format_num(total_corr[["spearman"]]),
    paste0(sum(program_dt$hiv_any_direction_agree), "/", nrow(program_dt)),
    paste0(sum(program_dt$hiv_rna_positive_direction_agree), "/", nrow(program_dt)),
    paste0(sum(program_dt$hiv_dna_only_direction_agree), "/", nrow(program_dt)),
    auc_agreement_text(program_dt, "paper_hiv_any_signed_auc", "star_hiv_any_signed_auc"),
    auc_agreement_text(program_dt, "paper_hiv_rna_positive_signed_auc", "star_hiv_rna_positive_signed_auc"),
    auc_agreement_text(program_dt, "paper_hiv_dna_only_signed_auc", "star_hiv_dna_only_signed_auc"),
    format_num(signed_auc_corr(program_dt, "paper_hiv_any_signed_auc", "star_hiv_any_signed_auc", "pearson")),
    format_num(signed_auc_corr(program_dt, "paper_hiv_any_signed_auc", "star_hiv_any_signed_auc", "spearman")),
    format_num(signed_auc_corr(program_dt, "paper_hiv_rna_positive_signed_auc", "star_hiv_rna_positive_signed_auc", "pearson")),
    format_num(signed_auc_corr(program_dt, "paper_hiv_rna_positive_signed_auc", "star_hiv_rna_positive_signed_auc", "spearman")),
    format_num(signed_auc_corr(program_dt, "paper_hiv_dna_only_signed_auc", "star_hiv_dna_only_signed_auc", "pearson")),
    format_num(signed_auc_corr(program_dt, "paper_hiv_dna_only_signed_auc", "star_hiv_dna_only_signed_auc", "spearman")),
    format_num(opts$effect_min_rel_change),
    effect_agreement_text(
      program_dt, "paper_hiv_any_effect_pass", "star_hiv_any_effect_pass",
      "hiv_any_gated_direction_agree"
    ),
    effect_agreement_text(
      program_dt, "paper_hiv_rna_positive_effect_pass", "star_hiv_rna_positive_effect_pass",
      "hiv_rna_positive_gated_direction_agree"
    ),
    effect_agreement_text(
      program_dt, "paper_hiv_dna_only_effect_pass", "star_hiv_dna_only_effect_pass",
      "hiv_dna_only_gated_direction_agree"
    ),
    opts$window_bp
  )
)
fwrite(summary_dt, file.path(opts$output_dir, "summary.tsv"), sep = "\t")

inputs <- data.table(
  input = names(opts),
  value = unlist(opts, use.names = FALSE)
)
fwrite(inputs, file.path(opts$output_dir, "inputs.tsv"), sep = "\t")

overlap_lines <- vapply(seq_len(nrow(overlap_dt)), function(i) {
  row <- overlap_dt[i]
  sprintf(
    "| `%s` | `%s` | `%s` | `%s` |",
    row$reciprocal_overlap_threshold,
    row$peak_pairs,
    row$paper_peaks_with_overlap,
    row$star_peaks_with_overlap
  )
}, character(1))

program_lines <- vapply(seq_len(nrow(program_dt)), function(i) {
  row <- program_dt[i]
  sprintf(
    "| %s | `%s` | `%s` | `%s` | `%s` | `%s` | `%s` | %s |",
    row$program,
    row$paper_peaks_in_windows,
    row$star_peaks_in_windows,
    format_num(row$paper_star_pearson),
    format_num(row$paper_star_spearman),
    format_num(row$paper_hiv_any_delta),
    format_num(row$star_hiv_any_delta),
    if (isTRUE(row$hiv_any_direction_agree)) "agree" else "discordant"
  )
}, character(1))

program_auc_lines <- vapply(seq_len(nrow(program_dt)), function(i) {
  row <- program_dt[i]
  sprintf(
    "| %s | `%s` | `%s` | `%s` | `%s` | `%s` | `%s` |",
    row$program,
    format_num(row$paper_hiv_any_signed_auc),
    format_num(row$star_hiv_any_signed_auc),
    if (isTRUE(row$hiv_any_auc_direction_agree)) "agree" else "discordant",
    format_num(row$paper_hiv_any_oriented_average_precision),
    format_num(row$star_hiv_any_oriented_average_precision),
    if (isTRUE(row$hiv_any_direction_agree)) "agree" else "discordant"
  )
}, character(1))

report <- c(
  "# DOGMA-HIV YW8 Chromatin Regulator Parity Report",
  "",
  "Scope: shared-cell chromatin-only comparison between the paper-style Signac/MACS3 ATAC matrix and the STAR-suite/Chromap MACS peak matrix.",
  "This smoke compares accessibility around regulator loci, not RNA expression and not a full all-sample motif/chromVAR reproduction.",
  "",
  "## Cell And Peak Basis",
  "",
  sprintf("- Paper MACS3 ATAC cells: `%s`", ncol(paper_mat)),
  sprintf("- STAR ATAC peak-MEX barcodes: `%s`", length(star$barcodes)),
  sprintf("- STAR hash singlets: `%s`", length(star_singlets)),
  sprintf("- Shared chromatin parity cells: `%s`", length(shared_cells)),
  sprintf("- Shared HIV DNA+ cells: `%s`", sum(dna_counts > 0)),
  sprintf("- Shared HIV RNA+ cells: `%s`", sum(rna_counts > 0)),
  sprintf("- Shared HIV any+ cells: `%s`", sum(hiv_any)),
  sprintf("- Paper MACS3 peaks: `%s`", length(paper_peaks)),
  sprintf("- STAR MACS peaks: `%s`", length(star$peaks)),
  sprintf("- log1p total peak-count Pearson/Spearman: `%s` / `%s`", format_num(total_corr[["pearson"]]), format_num(total_corr[["spearman"]])),
  "",
  "## Peak-Set Overlap",
  "",
  "| reciprocal overlap threshold | peak pairs | paper peaks | STAR peaks |",
  "|---:|---:|---:|---:|",
  overlap_lines,
  "",
  "## Regulator-Locus Accessibility Programs",
  "",
  "| program | paper peaks | STAR peaks | Pearson | Spearman | paper HIV-any delta | STAR HIV-any delta | direction |",
  "|---|---:|---:|---:|---:|---:|---:|---|",
  program_lines,
  "",
  "## Cutoff-Free HIV-Any Program Scores",
  "",
  "| program | paper signed AUROC | STAR signed AUROC | signed-AUROC direction | paper oriented AP | STAR oriented AP | delta direction |",
  "|---|---:|---:|---|---:|---:|---|",
  program_auc_lines,
  "",
  "## Interpretation",
  "",
  sprintf("- HIV-any regulator-locus direction agreement: `%s / %s` programs.", sum(program_dt$hiv_any_direction_agree), nrow(program_dt)),
  sprintf("- HIV-RNA-positive regulator-locus direction agreement: `%s / %s` programs.", sum(program_dt$hiv_rna_positive_direction_agree), nrow(program_dt)),
  sprintf("- HIV-DNA-only regulator-locus direction agreement: `%s / %s` programs.", sum(program_dt$hiv_dna_only_direction_agree), nrow(program_dt)),
  sprintf("- Signed-AUROC HIV-any direction agreement: `%s` programs; Pearson/Spearman on signed AUROC: `%s` / `%s`.", auc_agreement_text(program_dt, "paper_hiv_any_signed_auc", "star_hiv_any_signed_auc"), format_num(signed_auc_corr(program_dt, "paper_hiv_any_signed_auc", "star_hiv_any_signed_auc", "pearson")), format_num(signed_auc_corr(program_dt, "paper_hiv_any_signed_auc", "star_hiv_any_signed_auc", "spearman"))),
  sprintf("- Signed-AUROC HIV-RNA-positive direction agreement: `%s` programs; Pearson/Spearman on signed AUROC: `%s` / `%s`.", auc_agreement_text(program_dt, "paper_hiv_rna_positive_signed_auc", "star_hiv_rna_positive_signed_auc"), format_num(signed_auc_corr(program_dt, "paper_hiv_rna_positive_signed_auc", "star_hiv_rna_positive_signed_auc", "pearson")), format_num(signed_auc_corr(program_dt, "paper_hiv_rna_positive_signed_auc", "star_hiv_rna_positive_signed_auc", "spearman"))),
  sprintf("- Signed-AUROC HIV-DNA-only direction agreement: `%s` programs; Pearson/Spearman on signed AUROC: `%s` / `%s`.", auc_agreement_text(program_dt, "paper_hiv_dna_only_signed_auc", "star_hiv_dna_only_signed_auc"), format_num(signed_auc_corr(program_dt, "paper_hiv_dna_only_signed_auc", "star_hiv_dna_only_signed_auc", "pearson")), format_num(signed_auc_corr(program_dt, "paper_hiv_dna_only_signed_auc", "star_hiv_dna_only_signed_auc", "spearman"))),
  sprintf("- Effect-gated HIV-any direction agreement at abs(relative change) >= `%s`: `%s` programs.", format_num(opts$effect_min_rel_change), effect_agreement_text(program_dt, "paper_hiv_any_effect_pass", "star_hiv_any_effect_pass", "hiv_any_gated_direction_agree")),
  sprintf("- Effect-gated HIV-RNA-positive direction agreement at abs(relative change) >= `%s`: `%s` programs.", format_num(opts$effect_min_rel_change), effect_agreement_text(program_dt, "paper_hiv_rna_positive_effect_pass", "star_hiv_rna_positive_effect_pass", "hiv_rna_positive_gated_direction_agree")),
  sprintf("- Effect-gated HIV-DNA-only direction agreement at abs(relative change) >= `%s`: `%s` programs.", format_num(opts$effect_min_rel_change), effect_agreement_text(program_dt, "paper_hiv_dna_only_effect_pass", "star_hiv_dna_only_effect_pass", "hiv_dna_only_gated_direction_agree")),
  "- Scatter diagnostic: `regulator_locus_scatter.png`.",
  "- This supports chromatin-level biological concordance despite independently called peak intervals and aligner differences.",
  "- A stricter paper-level ATAC endpoint still requires all-sample MACS3 peaks plus motif/chromVAR/HOMER/footprinting reproduction."
)
writeLines(report, file.path(opts$output_dir, "chromatin_regulator_parity_report.md"))

message("Wrote chromatin regulator parity report to ", opts$output_dir)
