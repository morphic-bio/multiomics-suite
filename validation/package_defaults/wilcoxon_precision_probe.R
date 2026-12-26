# Which values does the Wilcoxon function Seurat calls (presto::wilcoxauc, used through its documented interface only)
# treat as tied? Forty cells, the first fifteen in one group. R's own wilcox.test on the doubles for comparison.
#   a, b      values 1 + i * 1e-10: forty distinct doubles, one single-precision number
#   c         the first twenty of those, and the same plus 0.5
#   straddle  1 + 5.9e-8 in the group and 1 + 6.1e-8 outside: 2e-9 apart, and two single-precision numbers
#             (1 and 1 + 2^-23; the midpoint is 1 + 5.96e-8)
#   below     1 in the group and 1 + 5.9e-8 outside: 5.9e-8 apart, and one single-precision number
#   above     1 + 6.1e-8 in the group and 1 + 1.7e-7 outside: 1.1e-7 apart, one single-precision number (1 + 2^-23)
#   top       forty distinct values with the two largest made equal (one tied pair at the top)
#   bottom    forty distinct values with the two smallest made equal (one tied pair at the bottom)
# usage: wilcoxon_precision_probe.R   (output kept as wilcoxon_precision_probe.out.txt)
suppressPackageStartupMessages(library(Matrix))
v <- 1 + seq_len(40) * 1e-10
inside <- c(rep(TRUE, 15), rep(FALSE, 25))
y <- factor(ifelse(inside, 'in', 'out'), levels = c('in', 'out'))
set.seed(1); d <- sample(seq(2, 9, length.out = 40))
top <- d; top[order(d)[39:40]] <- 9; bottom <- d; bottom[order(d)[1:2]] <- 2
x <- rbind(a = v, b = rev(v), c = c(v[1:20], v[1:20] + 0.5),
           straddle = ifelse(inside, 1 + 5.9e-8, 1 + 6.1e-8), below = ifelse(inside, 1, 1 + 5.9e-8), above = ifelse(inside, 1 + 6.1e-8, 1 + 1.7e-7),
           top = top, bottom = bottom)
colnames(x) <- paste0('c', 1:40)
p <- presto::wilcoxauc(Matrix(x, sparse = TRUE), y); p <- p[p$group == 'in', ]
test <- function(z) suppressWarnings(stats::wilcox.test(z[inside], z[!inside], exact = FALSE, correct = TRUE)$p.value)
single <- function(z) readBin(writeBin(z, raw(), size = 4), 'numeric', n = length(z), size = 4)      # the nearest single-precision numbers
options(digits = 15, width = 200)
print(data.frame(feature = rownames(x), distinct_doubles = apply(x, 1, function(z) length(unique(z))), distinct_singles = apply(x, 1, function(z) length(unique(single(z)))),
                 presto = p$pval[match(rownames(x), p$feature)], wilcox_test_on_doubles = apply(x, 1, test), wilcox_test_on_singles = apply(x, 1, function(z) test(single(z)))), row.names = FALSE)
cat('presto', as.character(packageVersion('presto')), R.version.string, '\n')
