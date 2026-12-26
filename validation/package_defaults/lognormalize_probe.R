# In which order does Seurat's NormalizeData (LogNormalize) apply the division by the cell total and the
# multiplication by the scale factor? Established by behaviour: the data layer of a constructed matrix, compared bit
# for bit with the two candidate expressions. Seurat 5.3.0 (MIT), public calls only.
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
options(Seurat.object.assay.version = 'v3')
set.seed(4)
x <- Matrix(matrix(rpois(40 * 300, 0.7), 40, 300), sparse = TRUE)
x[1, ] <- x[1, ] + 1                                   # every cell has counts
rownames(x) <- paste0('g', 1:40); colnames(x) <- paste0('c', 1:300)
o <- NormalizeData(CreateSeuratObject(x, min.cells = 0, min.features = 0), scale.factor = 10000, verbose = FALSE)
d <- as.matrix(GetAssayData(o, layer = 'data')); cnt <- as.matrix(x); tot <- colSums(cnt)
a <- log1p(sweep(cnt, 2, tot, '/') * 10000)              # count / total * scale
b <- log1p(sweep(cnt, 2, 10000 / tot, '*'))              # count * (scale / total)
nz <- cnt > 0
cat('entries', sum(nz), '\n')
cat('identical to log1p(count / total * scale):', sum(d[nz] == a[nz]), '\n')
cat('identical to log1p(count * (scale / total)):', sum(d[nz] == b[nz]), '\n')
cat('entries where the two expressions differ:', sum(a[nz] != b[nz]), '\n')
cat('Seurat', as.character(packageVersion('Seurat')), '\n')
