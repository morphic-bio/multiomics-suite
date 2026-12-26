args <- commandArgs(TRUE)
root <- args[1]
chain <- args[2]
suppressPackageStartupMessages({library(Matrix);library(Seurat);library(GenomicRanges)})
stopifnot(utils::packageDescription('Seurat')$License=='MIT + file LICENSE',
          utils::packageDescription('SeuratObject')$License=='MIT + file LICENSE',
          utils::packageDescription('DoubletFinder')$License=='CC0')
source(file.path(chain,'doublet_method.R'))
source(file.path(chain,'doubletfinder.R'))
source(file.path(chain,'capture_doublets.R'))
cfg <- jsonlite::fromJSON(file.path(root,'config.json'))
design <- read.delim(cfg$cell_metadata,check.names=FALSE)
genes <- read.delim(file.path(root,'genes.tsv'),check.names=FALSE)
counts <- as(readMM(file.path(root,'counts.mtx')),'CsparseMatrix')
dimnames(counts) <- list(genes$gene_id,design$barcode)
doublet_out <- file.path(root,'reference_doublets')
if(dir.exists(doublet_out)) {
  result <- read.delim(file.path(doublet_out,'aggregate.tsv'))
} else result <- run_reference_doublets(counts,cfg,doublet_out)
obj <- CreateSeuratObject(counts)
obj$capture <- design$capture
obj$doublet_score <- result$score
obj$doublet_class <- result$class
# Fragment criteria are fixed passing values for this RNA-focused fixture.
obj$fragment_count <- rep(100,ncol(obj));obj$TSS.enrichment <- rep(2,ncol(obj))
obj$nucleosome_signal <- rep(.5,ncol(obj))
annotation <- GRanges(seqnames=c('chrM',rep('chr1',nrow(genes)-1)),ranges=IRanges(seq_len(nrow(genes))*200,width=100))
annotation$gene_id <- genes$gene_id
record <- list(); kept_cells_file <- ''
tsv <- function(x,name) write.table(x,file.path(root,name),sep='\t',quote=FALSE,row.names=FALSE)
timed <- function(name, expr) eval(substitute(expr),new.env(parent=parent.frame()))
# Evaluate the actual filter_cells assignment from the supplied chain unchanged.
expressions <- parse(file.path(chain,'multiassay_reference.R'))
filter <- Filter(function(e) is.call(e) && identical(e[[1]],as.name('<-')) &&
  length(e)==3 && is.call(e[[3]]) && identical(e[[3]][[1]],as.name('timed')) &&
  identical(e[[3]][[2]],'filter_cells'),as.list(expressions))
stopifnot(length(filter)==1)
eval(filter[[1]])
tsv(data.frame(barcode=design$barcode,capture=design$capture,
  limit=sprintf('%.17g',record$mitochondrial_limit_percent)),'limits.tsv')
writeLines(colnames(obj),file.path(root,'kept.txt'))
jsonlite::write_json(record,file.path(root,'filter_record.json'),pretty=TRUE,auto_unbox=TRUE,digits=NA)
