# Independent unmoderated, shared-design fits on the upstream normalized data.
args <- commandArgs(trailingOnly=TRUE)
x <- as.matrix(read.table(file.path(args[1], "design.tsv")))
y <- as.matrix(read.table(file.path(args[1], "expression.tsv")))
joint <- args[2] == "covariate"
k <- ncol(x) - 3L
results <- lapply(c(1L, 3L), function(j) {
    include <- if (joint) seq_len(ncol(x)) else c(seq_len(k), k + j)
    design <- x[,include,drop=FALSE]
    pos <- match(k + j, include)
    qr <- stats::lm.fit(design, y)
    stopifnot(qr$rank == ncol(design))
    b <- qr$coefficients[pos,]
    se <- sqrt(colSums(qr$residuals^2)/qr$df.residual * chol2inv(qr.R(qr$qr))[pos,pos])
    p <- 2 * pt(-abs(b/se), qr$df.residual)
    f <- limma::lmFit(t(y), design)
    stopifnot(max(abs(f$coefficients[,pos] - b)) < 1e-10,
              max(abs(f$sigma * f$stdev.unscaled[,pos] - se)) < 1e-10)
    cbind(b, se, p)
})
options(digits=17)
write.table(do.call(rbind,results), file.path(args[1], "ols.tsv"), row.names=FALSE, col.names=FALSE)
