#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

usage <- function(status = 0) {
  cat(
"Usage:
  hiv_dogma_paper_downstream_macs3.R --cr5-mex DIR --arc-fragments PATH --arc-peaks PATH --output-dir DIR [options]

Builds the DOGMA-HIV paper-style downstream baseline after Cell Ranger 5:
HTO singlet/QC cells from the CR5 GEX+ADT/HTO MEX, ARC fragments projected onto
that cell basis, Signac CallPeaks through MACS3, and a recalled peak matrix.
HIV DNA/RNA assignment tables are intentionally not imported by this script.

Required:
  --cr5-mex DIR              Cell Ranger filtered_feature_bc_matrix directory
  --arc-fragments PATH       Cell Ranger ARC atac_fragments.tsv.gz
  --arc-peaks PATH           Cell Ranger ARC atac_peaks.bed
  --output-dir DIR           Output directory for RDS/TSV/timing artifacts

Options:
  --arc-metrics PATH         ARC per_barcode_metrics.csv to attach when available
  --macs3-bin PATH           MACS3 executable used by Signac CallPeaks [macs3]
  --sample-id ID             Sample/project label [YW8]
  --hto-regex REGEX          Hashtag feature name/id regex [^hashtag[0-9]+(_TotalA)?$]
  --celltype-tsv PATH        Optional barcode-to-cell-type table for MACS3 grouping
  --celltype-barcode-col COL Barcode column in --celltype-tsv [barcode]
  --group-by-column COL      Metadata column for CallPeaks grouping [macs_group]
  --validate-fragments BOOL  Validate fragments while creating Fragment object [TRUE]
  --atac-min-fragments N     Available ARC fragment-count gate, exclusive [500]
  --atac-max-fragments N     Available ARC fragment-count gate, exclusive [100000]
  --skip-callpeaks           Stop after ARC-peak FeatureMatrix/assembly
  --skip-dsb                 Do not attempt DSB protein normalization
  --help                     Show this help
", sep = "")
  quit(status = status)
}

parse_args <- function(argv) {
  out <- list(
    cr5_mex = NULL,
    arc_fragments = NULL,
    arc_peaks = NULL,
    arc_metrics = NULL,
    output_dir = NULL,
    macs3_bin = "macs3",
    sample_id = "YW8",
    hto_regex = "^hashtag[0-9]+(_TotalA)?$",
    celltype_tsv = NULL,
    celltype_barcode_col = "barcode",
    group_by_column = "macs_group",
    validate_fragments = TRUE,
    atac_min_fragments = 500,
    atac_max_fragments = 100000,
    skip_callpeaks = FALSE,
    skip_dsb = FALSE
  )
  i <- 1
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (key %in% c("-h", "--help")) usage(0)
    if (key %in% c("--skip-callpeaks", "--skip-dsb")) {
      out[[gsub("-", "_", sub("^--", "", key))]] <- TRUE
      i <- i + 1
      next
    }
    if (!startsWith(key, "--") || i == length(argv)) {
      stop("Malformed argument list near: ", key, call. = FALSE)
    }
    name <- gsub("-", "_", sub("^--", "", key))
    out[[name]] <- argv[[i + 1]]
    i <- i + 2
  }
  if (!is.logical(out$validate_fragments)) {
    out$validate_fragments <- tolower(out$validate_fragments) %in% c("1", "true", "t", "yes", "y")
  }
  out$atac_min_fragments <- as.numeric(out$atac_min_fragments)
  out$atac_max_fragments <- as.numeric(out$atac_max_fragments)
  out
}

opts <- parse_args(args)
required <- c("cr5_mex", "arc_fragments", "arc_peaks", "output_dir")
missing_required <- required[vapply(required, function(x) is.null(opts[[x]]), logical(1))]
if (length(missing_required) > 0) {
  stop("Missing required option(s): ", paste(paste0("--", gsub("_", "-", missing_required)), collapse = ", "), call. = FALSE)
}

require_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Required R package is not installed: ", pkg, call. = FALSE)
  }
}

for (pkg in c("Seurat", "Signac", "GenomicRanges", "Matrix")) {
  require_pkg(pkg)
}

if (!opts$skip_callpeaks && Sys.which(opts$macs3_bin) == "") {
  stop("MACS3 executable not found: ", opts$macs3_bin, call. = FALSE)
}

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
timings <- data.frame(stage = character(), start_utc = character(), end_utc = character(), elapsed_sec = numeric())
run_stats <- new.env(parent = emptyenv())

stamp <- function(x) format(x, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")

time_stage <- function(stage, expr) {
  start <- Sys.time()
  value <- force(expr)
  end <- Sys.time()
  timings <<- rbind(
    timings,
    data.frame(stage = stage, start_utc = stamp(start), end_utc = stamp(end),
               elapsed_sec = as.numeric(difftime(end, start, units = "secs")))
  )
  value
}

write_timing <- function() {
  utils::write.table(
    timings,
    file = file.path(opts$output_dir, "timings.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

on.exit({
  write_timing()
  sink(file.path(opts$output_dir, "sessionInfo.txt"))
  print(sessionInfo())
  sink()
}, add = TRUE)

read_peak_bed <- function(path) {
  peaks <- utils::read.table(path, sep = "\t", header = FALSE, comment.char = "#", stringsAsFactors = FALSE)
  if (ncol(peaks) < 3) {
    stop("Peak BED must contain at least three columns: ", path, call. = FALSE)
  }
  peaks <- peaks[, 1:3]
  colnames(peaks) <- c("seqnames", "start", "end")
  peaks$start <- as.integer(peaks$start) + 1L
  peaks$end <- as.integer(peaks$end)
  GenomicRanges::makeGRangesFromDataFrame(peaks, keep.extra.columns = FALSE)
}

write_bed <- function(gr, path) {
  df <- data.frame(
    seqnames = as.character(GenomicRanges::seqnames(gr)),
    start = GenomicRanges::start(gr) - 1L,
    end = GenomicRanges::end(gr)
  )
  utils::write.table(df, file = path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}

write_barcodes <- function(path, barcodes) {
  writeLines(barcodes, con = path)
}

select_hash_classification <- function(metadata) {
  preferred_global <- c(
    "MULTI_classification.global",
    "MULTI_classification",
    "HTO_classification.global",
    "HTO_classification"
  )
  for (column in preferred_global) {
    if (column %in% colnames(metadata)) {
      values <- as.character(metadata[[column]])
      nonempty <- values[!(is.na(values) | values == "")]
      if (any(nonempty == "Singlet") &&
          all(nonempty %in% c("Singlet", "Doublet", "Negative"))) {
        return(list(column = column, mode = "global"))
      }
    }
  }

  candidates <- unique(c(
    "MULTI_ID",
    "HTO_ID",
    "HTO_maxID",
    "hash.ID",
    grep("classification|MULTI|HTO|hash", colnames(metadata), value = TRUE, ignore.case = TRUE)
  ))
  for (column in candidates) {
    if (column %in% colnames(metadata)) {
      values <- as.character(metadata[[column]])
      if (any(values %in% c("Doublet", "Negative"), na.rm = TRUE) &&
          any(!(is.na(values) | values %in% c("", "Doublet", "Negative")), na.rm = TRUE)) {
        return(list(column = column, mode = "id"))
      }
    }
  }

  stop("Could not identify a hashtag singlet/doublet/negative column after MULTIseqDemux", call. = FALSE)
}

write_versions <- function(path) {
  pkgs <- c("Seurat", "Signac", "GenomicRanges", "Matrix", "dsb", "MACSr")
  installed <- utils::installed.packages()
  keep <- intersect(pkgs, rownames(installed))
  versions <- data.frame(package = keep, version = installed[keep, "Version"], row.names = NULL)
  utils::write.table(versions, file = path, sep = "\t", quote = FALSE, row.names = FALSE)
}

write_versions(file.path(opts$output_dir, "package_versions.tsv"))

obj <- time_stage("read_cr5_mex_and_build_rna_adt_hto", {
  counts <- Seurat::Read10X(data.dir = opts$cr5_mex, gene.column = 2, unique.features = TRUE)
  if (!is.list(counts) || !"Gene Expression" %in% names(counts)) {
    stop("Expected a Cell Ranger multi-library MEX with a 'Gene Expression' matrix", call. = FALSE)
  }
  if (!"Antibody Capture" %in% names(counts)) {
    stop("Expected an 'Antibody Capture' matrix containing ADT and HTO rows", call. = FALSE)
  }

  rna_counts <- counts[["Gene Expression"]]
  ab_counts <- counts[["Antibody Capture"]]
  hto_rows <- grep(opts$hto_regex, rownames(ab_counts), perl = TRUE, ignore.case = TRUE)
  if (length(hto_rows) == 0) {
    stop("No HTO rows matched --hto-regex in Antibody Capture matrix", call. = FALSE)
  }
  adt_rows <- setdiff(seq_len(nrow(ab_counts)), hto_rows)

  x <- Seurat::CreateSeuratObject(counts = rna_counts, assay = "RNA", project = opts$sample_id)
  x[["ADT"]] <- Seurat::CreateAssayObject(counts = ab_counts[adt_rows, , drop = FALSE])
  x[["hashtag"]] <- Seurat::CreateAssayObject(counts = ab_counts[hto_rows, , drop = FALSE])
  x[["percent.mt"]] <- Seurat::PercentageFeatureSet(x, pattern = "^MT-", assay = "RNA")
  x
})

obj <- time_stage("multi_seq_demux_and_rna_qc", {
  Seurat::DefaultAssay(obj) <- "hashtag"
  obj <- Seurat::NormalizeData(obj, normalization.method = "CLR", margin = 2, verbose = FALSE)
  obj <- Seurat::MULTIseqDemux(
    obj,
    assay = "hashtag",
    autoThresh = TRUE,
    maxiter = 10,
    qrange = seq(0.1, 0.999, by = 0.001),
    verbose = FALSE
  )

  metadata <- obj[[]]
  hash_cols <- grep("^(MULTI|hash|HTO)", colnames(metadata), value = TRUE, ignore.case = TRUE)
  utils::write.table(
    cbind(barcode = rownames(metadata), metadata[, hash_cols, drop = FALSE]),
    file = file.path(opts$output_dir, "hto_assignments.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  hash_class <- select_hash_classification(metadata)
  classifications <- as.character(metadata[[hash_class$column]])
  if (hash_class$mode == "global") {
    keep_singlet <- rownames(metadata)[classifications %in% "Singlet"]
    keep_doublet <- rownames(metadata)[classifications %in% "Doublet"]
    keep_negative <- rownames(metadata)[classifications %in% "Negative"]
  } else {
    keep_singlet <- rownames(metadata)[!(is.na(classifications) | classifications %in% c("", "Doublet", "Negative"))]
    keep_doublet <- rownames(metadata)[classifications %in% "Doublet"]
    keep_negative <- rownames(metadata)[classifications %in% "Negative"]
  }
  if (length(keep_singlet) == 0) {
    stop("MULTIseqDemux produced zero singlets using column ", hash_class$column, call. = FALSE)
  }

  writeLines(hash_class$column, con = file.path(opts$output_dir, "hto_classification_column.txt"))
  write_barcodes(file.path(opts$output_dir, "singlet_barcodes.tsv"), keep_singlet)
  write_barcodes(file.path(opts$output_dir, "doublet_barcodes.tsv"), keep_doublet)
  write_barcodes(file.path(opts$output_dir, "negative_barcodes.tsv"), keep_negative)
  run_stats$hto_classification_column <- hash_class$column
  run_stats$n_singlet <- length(keep_singlet)
  run_stats$n_doublet <- length(keep_doublet)
  run_stats$n_negative <- length(keep_negative)

  obj <- subset(obj, cells = keep_singlet)
  metadata <- obj[[]]
  keep_qc <- with(
    metadata,
    nFeature_RNA > 200 & percent.mt < 27 & nCount_RNA < 10000 & nCount_RNA > 500
  )
  obj <- subset(obj, cells = rownames(metadata)[keep_qc])
  write_barcodes(file.path(opts$output_dir, "cr5_cells_after_hto_rna_qc.tsv"), colnames(obj))
  run_stats$cells_after_hto_rna_qc <- ncol(obj)
  obj
})

obj <- time_stage("optional_dsb_normalization", {
  if (opts$skip_dsb) {
    writeLines("skipped_by_user", file.path(opts$output_dir, "dsb_status.txt"))
  } else if (!requireNamespace("dsb", quietly = TRUE)) {
    writeLines("skipped_missing_dsb_package", file.path(opts$output_dir, "dsb_status.txt"))
  } else {
    writeLines("not_run_no_empty_droplet_matrix_supplied", file.path(opts$output_dir, "dsb_status.txt"))
  }
  obj
})

if (!is.null(opts$celltype_tsv)) {
  obj <- time_stage("attach_celltype_metadata", {
    celltypes <- utils::read.table(opts$celltype_tsv, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    if (!opts$celltype_barcode_col %in% colnames(celltypes)) {
      stop("Missing barcode column in --celltype-tsv: ", opts$celltype_barcode_col, call. = FALSE)
    }
    if (!opts$group_by_column %in% colnames(celltypes)) {
      stop("Missing grouping column in --celltype-tsv: ", opts$group_by_column, call. = FALSE)
    }
    rownames(celltypes) <- celltypes[[opts$celltype_barcode_col]]
    obj <- Seurat::AddMetaData(obj, metadata = celltypes[colnames(obj), opts$group_by_column, drop = FALSE])
    obj
  })
} else {
  obj[[opts$group_by_column]] <- opts$sample_id
}

if (!is.null(opts$arc_metrics)) {
  obj <- time_stage("attach_arc_barcode_metrics_and_atac_qc", {
    metrics <- utils::read.csv(opts$arc_metrics, stringsAsFactors = FALSE, check.names = FALSE)
    barcode_column <- NULL
    for (candidate in c("barcode", "gex_barcode")) {
      if (candidate %in% colnames(metrics)) {
        rownames(metrics) <- metrics[[candidate]]
        if (length(intersect(colnames(obj), rownames(metrics))) > 0) {
          barcode_column <- candidate
          break
        }
      }
    }
    if (is.null(barcode_column)) {
      stop("ARC metrics did not contain a barcode column matching the CR5 cell barcodes", call. = FALSE)
    }

    common <- intersect(colnames(obj), rownames(metrics))
    if (length(common) == 0) {
      stop("No cells overlap between CR5 HTO/RNA-QC cells and ARC per-barcode metrics", call. = FALSE)
    }
    if (length(common) < ncol(obj)) {
      write_barcodes(file.path(opts$output_dir, "cr5_cells_missing_arc_metrics.tsv"), setdiff(colnames(obj), common))
      obj <- subset(obj, cells = common)
    }

    metrics_for_cells <- metrics[colnames(obj), setdiff(colnames(metrics), barcode_column), drop = FALSE]
    obj <- Seurat::AddMetaData(obj, metadata = metrics_for_cells)

    if ("atac_fragments" %in% colnames(obj[[]])) {
      metadata <- obj[[]]
      fragments <- as.numeric(metadata$atac_fragments)
      keep_atac <- !is.na(fragments) &
        fragments > opts$atac_min_fragments &
        fragments < opts$atac_max_fragments
      write_barcodes(file.path(opts$output_dir, "cr5_cells_failed_available_atac_qc.tsv"), rownames(metadata)[!keep_atac])
      obj <- subset(obj, cells = rownames(metadata)[keep_atac])
      writeLines(
        sprintf(
          "applied_atac_fragments_gt_%s_lt_%s; exact paper TSS.enrichment/nucleosome_signal gates unavailable in ARC per_barcode_metrics.csv",
          opts$atac_min_fragments,
          opts$atac_max_fragments
        ),
        con = file.path(opts$output_dir, "atac_qc_status.txt")
      )
    } else {
      writeLines(
        "skipped_missing_atac_fragments_column; exact paper TSS.enrichment/nucleosome_signal gates unavailable in ARC per_barcode_metrics.csv",
        con = file.path(opts$output_dir, "atac_qc_status.txt")
      )
    }
    write_barcodes(file.path(opts$output_dir, "cr5_cells_after_hto_rna_atac_qc.tsv"), colnames(obj))
    run_stats$arc_metrics_barcode_column <- barcode_column
    run_stats$cells_after_hto_rna_atac_qc <- ncol(obj)
    obj
  })
} else {
  writeLines("skipped_no_arc_metrics", con = file.path(opts$output_dir, "atac_qc_status.txt"))
  write_barcodes(file.path(opts$output_dir, "cr5_cells_after_hto_rna_atac_qc.tsv"), colnames(obj))
  run_stats$cells_after_hto_rna_atac_qc <- ncol(obj)
}

obj <- time_stage("arc_peak_featurematrix_on_cr5_cells", {
  arc_peaks <- read_peak_bed(opts$arc_peaks)
  write_bed(arc_peaks, file.path(opts$output_dir, "arc_peaks_input.bed"))
  fragments <- Signac::CreateFragmentObject(
    path = opts$arc_fragments,
    cells = colnames(obj),
    validate.fragments = opts$validate_fragments
  )
  arc_matrix <- Signac::FeatureMatrix(fragments = fragments, features = arc_peaks, cells = colnames(obj))
  saveRDS(arc_matrix, file = file.path(opts$output_dir, "arc_peak_matrix_on_cr5_cells.rds"))
  obj[["ATAC_arc_peaks"]] <- Signac::CreateChromatinAssay(
    counts = arc_matrix,
    fragments = fragments,
    genome = "hg38"
  )
  obj
})

if (!opts$skip_callpeaks) {
  obj <- time_stage("signac_callpeaks_macs3", {
    Seurat::DefaultAssay(obj) <- "ATAC_arc_peaks"
    macs3_outdir <- file.path(opts$output_dir, "macs3peaks")
    dir.create(macs3_outdir, recursive = TRUE, showWarnings = FALSE)
    call_args <- list(
      object = obj,
      group.by = opts$group_by_column,
      macs2.path = opts$macs3_bin,
      outdir = macs3_outdir
    )
    macs_peaks <- do.call(Signac::CallPeaks, call_args)
    saveRDS(macs_peaks, file = file.path(opts$output_dir, "macs3_recalled_peaks.rds"))
    write_bed(macs_peaks, file.path(opts$output_dir, "macs3_recalled_peaks.bed"))
    attr(obj, "macs3_recalled_peaks") <- macs_peaks
    obj
  })

  obj <- time_stage("macs3_peak_featurematrix_on_cr5_cells", {
    macs_peaks <- attr(obj, "macs3_recalled_peaks")
    fragments <- Signac::Fragments(obj[["ATAC_arc_peaks"]])[[1]]
    macs_matrix <- Signac::FeatureMatrix(fragments = fragments, features = macs_peaks, cells = colnames(obj))
    saveRDS(macs_matrix, file = file.path(opts$output_dir, "macs3_peak_matrix_on_cr5_cells.rds"))
    obj[["ATAC_macs3_peaks"]] <- Signac::CreateChromatinAssay(
      counts = macs_matrix,
      fragments = fragments,
      genome = "hg38"
    )
    obj
  })
}

summary <- data.frame(
  item = c(
    "sample_id",
    "hto_classification_column",
    "hto_singlets",
    "hto_doublets",
    "hto_negatives",
    "cells_after_hto_rna_qc",
    "cells_after_hto_rna_atac_qc",
    "adt_features",
    "hto_features",
    "arc_metrics_barcode_column",
    "atac_min_fragments",
    "atac_max_fragments",
    "skip_callpeaks",
    "macs3_bin",
    "hiv_assignments_imported"
  ),
  value = c(
    opts$sample_id,
    as.character(if (is.null(run_stats$hto_classification_column)) "" else run_stats$hto_classification_column),
    as.character(if (is.null(run_stats$n_singlet)) NA else run_stats$n_singlet),
    as.character(if (is.null(run_stats$n_doublet)) NA else run_stats$n_doublet),
    as.character(if (is.null(run_stats$n_negative)) NA else run_stats$n_negative),
    as.character(if (is.null(run_stats$cells_after_hto_rna_qc)) NA else run_stats$cells_after_hto_rna_qc),
    as.character(if (is.null(run_stats$cells_after_hto_rna_atac_qc)) ncol(obj) else run_stats$cells_after_hto_rna_atac_qc),
    as.character(nrow(obj[["ADT"]])),
    as.character(nrow(obj[["hashtag"]])),
    as.character(if (is.null(run_stats$arc_metrics_barcode_column)) "" else run_stats$arc_metrics_barcode_column),
    as.character(opts$atac_min_fragments),
    as.character(opts$atac_max_fragments),
    as.character(opts$skip_callpeaks),
    opts$macs3_bin,
    "false"
  )
)
utils::write.table(summary, file = file.path(opts$output_dir, "summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(obj, file = file.path(opts$output_dir, "paper_baseline_without_hiv.rds"))
write_timing()
