#!/usr/bin/env Rscript
# What Seurat's Mixscape and its LDA return for the constructed data of make_counts.py, called as the reference chain
# calls them, for analysis/tests/python/test_mixscape_compat.py.
# usage: export_seurat_reference.R DIR SEED   (DIR holds counts.tsv, labels.tsv, embedding.tsv)
# Public calls of Seurat: CreateSeuratObject, NormalizeData, CreateDimReducObject, CalcPerturbSig(num.neighbors = 20),
# RunMixscape(min.de.genes = 5, min.cells = 5, iter.num = 10, logfc.threshold = 0.25, prtb.type = "KD"), PrepLDA and
# RunLDA on the perturbed cells of the targets with more than 10 of them and the controls; and Seurat's own
# TopDEGenesMixscape for the gene sets PrepLDA computes. The mixture fit inside RunMixscape is mixtools' normalmixEM.
a <- commandArgs(TRUE); dir <- a[1]; seed <- as.integer(a[2])
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
options(Seurat.object.assay.version = 'v3'); future::plan('sequential')
num <- function(v) sprintf('%.17g', v)
n_genes <- 150L
labels <- read.table(file.path(dir, 'labels.tsv'), sep = '\t', col.names = c('cell', 'target')); n <- nrow(labels)
t <- read.table(file.path(dir, 'counts.tsv'), sep = '\t', col.names = c('cell', 'gene', 'count'))
counts <- sparseMatrix(i = t$gene + 1L, j = t$cell + 1L, x = as.numeric(t$count), dims = c(n_genes, n),
                       dimnames = list(paste0('gene', seq_len(n_genes) - 1L), labels$cell))
emb <- as.matrix(read.table(file.path(dir, 'embedding.tsv'), sep = '\t')); rownames(emb) <- labels$cell; colnames(emb) <- paste0('PC_', seq_len(ncol(emb)))
o <- CreateSeuratObject(counts, assay = 'RNA', min.cells = 0, min.features = 0)
o <- NormalizeData(o, scale.factor = 10000, verbose = FALSE)
o$perturbation_target <- labels$target
o[['pca']] <- CreateDimReducObject(embeddings = emb, key = 'PC_', assay = 'RNA')
set.seed(seed)
o <- CalcPerturbSig(o, assay = 'RNA', features = rownames(o[['RNA']]), slot = 'data', gd.class = 'perturbation_target', nt.cell.class = 'NT',
                    reduction = 'pca', ndims = ncol(emb), num.neighbors = 20, new.assay.name = 'PRTB', verbose = FALSE)
o <- RunMixscape(o, assay = 'PRTB', slot = 'scale.data', labels = 'perturbation_target', nt.class.name = 'NT', min.de.genes = 5, min.cells = 5,
                 iter.num = 10, de.assay = 'RNA', logfc.threshold = 0.25, prtb.type = 'KD', verbose = FALSE)
write.table(data.frame(barcode = colnames(o), target = o$perturbation_target, class = o$mixscape_class, global = o$mixscape_class.global,
                       probability = num(o$mixscape_class_p_kd)), file.path(dir, 'seurat_mixscape.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
positive <- o$mixscape_class.global == 'KD'; size <- table(o$perturbation_target[positive]); eligible <- names(size)[size > 10]
z <- subset(o, cells = colnames(o)[(positive & o$perturbation_target %in% eligible) | o$perturbation_target == 'NT'])
pcs <- PrepLDA(z, de.assay = 'RNA', pc.assay = 'PRTB', labels = 'perturbation_target', nt.label = 'NT', npcs = 10, verbose = FALSE)
red <- RunLDA(pcs, labels = z$perturbation_target, assay = 'PRTB', seed = seed, verbose = FALSE); e <- Embeddings(red)
write.table(data.frame(barcode = rownames(e), apply(e, 2, num)), file.path(dir, 'seurat_lda.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
Idents(z) <- 'perturbation_target'; DefaultAssay(z) <- 'PRTB'; nt <- WhichCells(z, idents = 'NT'); top <- get('TopDEGenesMixscape', asNamespace('Seurat'))
stopifnot(identical(environmentName(environment(top)), 'Seurat'))
genes <- do.call(rbind, lapply(eligible, function(g) { s <- top(object = z, ident.1 = WhichCells(z, idents = g), ident.2 = nt, de.assay = 'RNA', logfc.threshold = 0.25,
  labels = 'perturbation_target', verbose = FALSE); data.frame(target = g, gene = s) }))
write.table(genes, file.path(dir, 'seurat_lda_genes.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
writeLines(c(paste('seed', seed), paste('classes_with_components', paste(names(pcs), collapse = ',')), paste('Seurat', packageVersion('Seurat')),
             paste('mixtools', packageVersion('mixtools')), paste('irlba', packageVersion('irlba')), R.version.string), file.path(dir, 'versions.txt'))
print(table(o$perturbation_target, o$mixscape_class.global)); print(table(genes$target))
