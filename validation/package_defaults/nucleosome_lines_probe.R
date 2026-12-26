# Which lines of a fragment file does Signac read when it is given a number of lines (NucleosomeSignal(n = ...),
# through ExtractFragments and the compiled reader that CountFragments(max_lines = ...) also calls)?
# Established by behaviour through the public function CountFragments on constructed files: Signac 1.15.0 (MIT).
# usage: nucleosome_lines_probe.R OUT_DIR   (output kept as nucleosome_lines_probe.out.txt; the unit case
# fragment_lines_as_signac_reads_them holds the counts printed below)
suppressPackageStartupMessages(library(Signac))
stopifnot(as.character(packageVersion('Signac')) == '1.15.0', grepl('^MIT', utils::packageDescription('Signac')$License))
out <- commandArgs(TRUE)[1]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_frags <- function(lines, name) { p <- file.path(out, name); con <- gzfile(p, 'w'); writeLines(lines, con); close(con); p }
show <- function(label, x) { cat('\n##', label, '\n'); print(x[order(x$CB), ], row.names = FALSE) }
frag <- function(chrom, start, len, cb, n = 1) paste(chrom, start, start + len, cb, n, sep = '\t')
# ten rows: barcodes a, b (asked for) and z (not asked for); lengths around the two limits
rows <- c(frag('chr1', 100, 100, 'a'), frag('chr1', 200, 146, 'z'), frag('chr1', 300, 147, 'a'), frag('chr1', 400, 148, 'b'),
  frag('chr1', 500, 293, 'a', 3), frag('chr1', 600, 294, 'b'), frag('chr1', 700, 295, 'z'), frag('chr2', 100, 146, 'b'),
  frag('chr2', 200, 200, 'a'), frag('chr2', 300, 50, 'b', 2))
f1 <- write_frags(rows, 'plain.tsv.gz')
cat('rows of the file:\n'); cat(paste0(seq_along(rows), ': ', rows), sep = '\n')
show('every line, cells a and b', CountFragments(f1, cells = c('a', 'b'), verbose = FALSE))
show('every line, no cell list', CountFragments(f1, verbose = FALSE))
for (k in 1:11) show(paste('max_lines =', k, ', cells a and b'), CountFragments(f1, cells = c('a', 'b'), max_lines = k, verbose = FALSE))
for (k in c(1, 2, 3)) show(paste('max_lines =', k, ', no cell list'), CountFragments(f1, max_lines = k, verbose = FALSE))
# the same rows after two comment lines
f2 <- write_frags(c('# id=probe', '# description=two header lines', rows), 'header.tsv.gz')
r <- tryCatch({ for (k in 1:5) show(paste('two header lines, max_lines =', k, ', cells a and b'), CountFragments(f2, cells = c('a', 'b'), max_lines = k, verbose = FALSE)); 'ok' }, error = function(e) conditionMessage(e))
cat('\nheader file:', r, '\n')
# a number that is not whole, as NucleosomeSignal can pass after round(): ExtractFragments rounds n before the call
cat('\nround(2.5) =', round(2.5), ' round(3.5) =', round(3.5), '\n')
cat('\nSignac', as.character(packageVersion('Signac')), '\n')
