#!/usr/bin/env Rscript
# Bytes that R writes for small objects, to establish the layout of the pieces of the serialization format that
# neither "R Internals" (section "Serialization Formats") nor the MIT-licensed rdata package covers, and to confirm
# the ones they do.  Uses public R functions only: serialize(), and the objects built below.
#   Rscript probe_serialization.R > probe_serialization.txt
options(keep.source = FALSE)
show <- function(label, x, skip_header = TRUE) {
  b <- serialize(x, NULL, xdr = TRUE)
  h <- if (skip_header) 2 + 12 + 4 + readBin(b[15:18], "integer", endian = "big") else 0   # "X\n", 3 ints, encoding
  body <- b[(h + 1):length(b)]
  hex <- paste(sprintf("%02x", as.integer(body)), collapse = "")
  words <- substring(hex, seq(1, nchar(hex), 8), pmin(seq(8, nchar(hex) + 7, 8), nchar(hex)))
  cat(sprintf("%-34s %s\n", label, paste(utils::head(words, 60), collapse = " ")))
}
cat("R", as.character(getRversion()), "\n")
b <- serialize(NULL, NULL, xdr = TRUE)
cat(sprintf("%-34s %s | %s\n", "header + NULL", rawToChar(b[1:2]) |> sub(pattern = "\n", replacement = "\\\\n"), paste(sprintf("%02x", as.integer(b[3:length(b)])), collapse = " ")))
show("NULL", NULL); show("1L", 1L); show("c(1L, NA)", c(1L, NA)); show("1.5", 1.5); show("NA_real_", NA_real_); show("TRUE", TRUE)
show("'ab'", "ab"); show("NA_character_", NA_character_); show("list(1L)", list(1L)); show("symbol a", as.symbol("a"))
show("list(sym a, sym a)", list(as.symbol("a"), as.symbol("a")))
show("pairlist(a = 1L)", pairlist(a = 1L)); show("structure(1L, class='k')", structure(1L, class = "k"))
show("globalenv()", globalenv()); show("baseenv()", baseenv()); show("emptyenv()", emptyenv())
show("asNamespace('base')", asNamespace("base")); show("asNamespace('stats')", asNamespace("stats"))
show("as.environment('package:stats')", as.environment("package:stats"))
e <- new.env(hash = FALSE, parent = emptyenv()); show("new.env (empty, no hash)", e); show("list(e, e)", list(e, e))
show("quote(f(x))", quote(f(x))); show("1:10 (compact sequence)", 1:10); show("as.character(1:3)", as.character(1:3))
x <- c(3, 1, 2); y <- sort(x); show("sort(c(3, 1, 2))", y)
show("factor(c('b','a'))", factor(c("b", "a")))
setClass("ProbeS4", representation(a = "integer")); show("S4 object", new("ProbeS4", a = 7L))
show("function(x) x (not compiled)", function(x) x)
show("stats::sd (closure, compiled)", stats::sd)
show("base::sum (builtin)", base::sum); show("quote(expr = )  (missing arg)", quote(expr = ))
m <- Matrix::sparseMatrix(i = c(1, 2), j = c(1, 2), x = c(5, 6), dims = c(2, 2)); cat("dgCMatrix slots:", paste(methods::slotNames(m), collapse = ", "), "\n")
# Which objects enter the table that reference markers index: the marker for the second `a` counts what came before.
ns <- asNamespace("stats"); a <- as.symbol("a")
show("list(ns, ns, a, a)", list(ns, ns, a, a))
show("list(pkgenv, pkgenv, a, a)", suppressWarnings(list(as.environment("package:stats"), as.environment("package:stats"), a, a)))
show("list(globalenv, basens, a, a)", list(globalenv(), asNamespace("base"), a, a))
show("as.raw(1:3)", as.raw(1:3)); show("c(TRUE, NA)", c(TRUE, NA)); show("complex 1+2i", 1+2i); show("'\u00e9' (UTF-8)", "\u00e9")
show("expression(x)", expression(x)); show("data.frame(v = 1:2) (compact row names)", data.frame(v = 1:2))
show("named list(a = 1L)", list(a = 1L))
show("dgCMatrix 2x2", m)
p <- new("externalptr"); show("externalptr", p)
# A promise that has not been evaluated: its value is written as marker 252, with nothing after it.
e <- new.env(hash = FALSE, parent = emptyenv()); delayedAssign("a", b, eval.env = emptyenv(), assign.env = e); show("env holding an unevaluated promise", e)
e2 <- new.env(hash = FALSE, parent = emptyenv()); delayedAssign("a", 7L, eval.env = emptyenv(), assign.env = e2); invisible(get("a", e2)); show("env, the promise evaluated", e2)
# A Latin-1 string: the encoding is marked in the gp field of the string's flags.
lat <- "\xe9"; Encoding(lat) <- "latin1"; show("Latin-1 string", lat)
# A pairlist with attributes among the constants of a compiled function (marker 239).
f <- compiler::cmpfun(eval(bquote(function() .(structure(pairlist(a = 1L), foo = "bar"))))); show("compiled function, pairlist constant with attributes", f)
