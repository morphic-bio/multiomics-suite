#!/usr/bin/env Rscript
# R objects of many kinds saved with saveRDS(), each next to the text dump_object.R writes for it.  check_dumps.sh
# reads each file with multiomics-analyze inspect --tree and compares the two texts line by line.
#   Rscript make_dump_cases.R OUT_DIR
# Cases: values of every kind the reader handles, under each compression and both format versions; text made from
# whole numbers under several settings of R's scipen option (300,000 numbers each); compiled functions; and every
# object of ten package namespaces (about 7,000 objects, 5,400 of them compiled functions; class definitions and
# environments among the rest), each followed
# by a marker string, so that a reader that falls out of step with the file cannot pass.
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(here, "dump_object.R"))
dir <- commandArgs(TRUE)[1]; dir.create(dir, showWarnings = FALSE, recursive = TRUE)
put <- function(name, x, ..., not_held = character(0)) {
  base::saveRDS(x, file.path(dir, paste0(name, ".rds")), ...)
  d <- dump_object(x)
  for (path in not_held) { k <- which(startsWith(d, paste0(path, "\t"))); f <- strsplit(d[k], "\t")[[1]]; d[k] <- paste(c(f[1:3], "(not held)"), collapse = "\t") }
  writeLines(d, file.path(dir, paste0(name, ".dump")))
}
suppressMessages({library(Matrix); library(SeuratObject); library(Signac)})
lat <- "caf\xe9"; Encoding(lat) <- "latin1"
e <- new.env(hash = FALSE, parent = emptyenv()); delayedAssign("lazy", unknown, eval.env = emptyenv(), assign.env = e)
basic <- list(NULL, 1L, c(1L, NA, -5L), c(1.5, NA, NaN, Inf, -Inf, 0), TRUE, c(TRUE, NA, FALSE), "ab", c("a", NA, "", "é中"), lat,
              list(1, "x", NULL), as.symbol("a"), pairlist(a = 1L, 2), factor(c("b", "a", NA, "b")), 1:10, 5:1, as.character(1:12), as.character(c(3L, NA, 7L)),
              as.character(c(1, 2, 100000, 123456, 1e15, 1200000, -100000, NA, 1e5 + 1)), sort(c(3, 1, 2)), seq(0.5, 10.5, by = 1),
              structure(1:6, dim = 2:3, dimnames = list(c("r1", "r2"), c("a", "b", "c"))), data.frame(x = 1:3, y = c("a", "b", "c")),
              data.frame(x = c(1.5, 2), row.names = c("c1", "c2")), Sys.Date(), as.raw(1:3), 1+2i, quote(f(x, y = 2)), expression(a + b, c),
              function(x) x + 1, stats::sd, base::sum, base::`if`, globalenv(), emptyenv(), baseenv(), asNamespace("stats"), new.env(), e,
              Matrix(c(0, 1, 0, 2, 0, 3), 2, 3, sparse = TRUE, dimnames = list(c("g1", "g2"), c("c1", "c2", "c3"))), numeric(0), character(0), list(),
              packageVersion("Matrix"), y ~ x + z, integer(0), structure(list(a = 1, b = "z"), class = "myclass"))
put("basic", basic); put("basic_v2", basic, version = 2); put("basic_xz", basic, compress = "xz"); put("basic_bzip2", basic, compress = "bzip2"); put("basic_plain", basic, compress = FALSE)
# Text of numbers that are not whole is not reproduced: the reader must say so and stay in step.
put("fraction_text", list(as.character(c(0.5, 1.25)), "after"), not_held = "./1")
set.seed(3)
w <- c(as.numeric(sample(1e9, 1e5)), round(runif(1e5) * 10^sample(0:14, 1e5, TRUE)), 10^(0:17), -10^(0:14), (1:999) * 1000, 12 * 10^(0:13), 999999999999999, 123456789012345, 0, -7, NA, 2^(0:49),
       signif(round(runif(5e4) * 1e15), sample(1:15, 5e4, TRUE)), signif(round(runif(5e4) * 1e12), sample(1:6, 5e4, TRUE)) * 1e3)
for (sp in c(0, 2, -3, 7, 100, -9)) { old <- options(scipen = sp); put(sprintf("whole_numbers_scipen_%d", sp), list(as.character(w), as.character(as.integer(w[!is.na(w) & abs(w) < 2e9])), "after")); options(old) }
f1 <- compiler::cmpfun(eval(bquote(function() .(structure(pairlist(a = 1), foo = "bar")))))
f2 <- compiler::cmpfun(function(x, ...) { g <- function(y) y^2; for (i in 1:3) x <- x + g(i); switch(x, a = 1, b = 2); tryCatch(stop("e"), error = function(e) NULL); quote(z[1]$k) })
put("compiled", list(f1, f2, "after"))
for (ns in c("stats", "base", "utils", "methods", "Matrix", "SeuratObject", "Signac", "compiler", "tools", "graphics")) put(paste0("namespace_", ns), list(as.list(asNamespace(ns), all.names = TRUE), "after"))
cat("written\n")
