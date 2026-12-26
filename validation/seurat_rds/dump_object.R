# The text that msa::rds_dump writes for an object, written from R: one line per value with its path, type, length,
# SHA-256 of the content and the first values.  Public R functions only (typeof, attributes, .subset2,
# .row_names_info, writeBin, tools::sha256sum).  Needs R >= 4.5 for sha256sum(bytes = ).
dump_object <- function(x, show = 8L) {
  out <- character(0); n_out <- 0L
  emit <- function(line) { n_out <<- n_out + 1L; if (n_out > length(out)) length(out) <<- max(1024L, 2L * length(out)); out[n_out] <<- line }
  sha <- function(bytes) unname(tools::sha256sum(bytes = bytes))
  real_text <- function(v) ifelse(is.na(v) & !is.nan(v), "NA", ifelse(is.nan(v), "NaN", ifelse(is.infinite(v), ifelse(v > 0, "Inf", "-Inf"), sprintf("%.17g", v))))
  hex <- function(s) vapply(s, function(z) if (is.na(z)) "NA" else paste0("x", paste(sprintf("%02x", as.integer(charToRaw(z))), collapse = "")), "", USE.NAMES = FALSE)
  other <- c(closure = "closure", environment = "environment", language = "language", builtin = "builtin", special = "builtin",
             externalptr = "externalptr", raw = "raw", complex = "complex", bytecode = "bytecode", promise = "promise", `...` = "dots")
  walk <- function(x, path) {
    t <- typeof(x); with_attributes <- TRUE; items <- FALSE
    if (t == "NULL") emit(paste0(path, "\tNULL"))
    else if (t %in% c("logical", "integer")) {
      v <- as.integer(unclass(x)); first <- utils::head(v, show)
      emit(paste0(path, "\t", if (t == "logical") "LGL" else "INT", "\t", length(v), "\t", sha(writeBin(v, raw(), endian = "little")),
                  if (length(first)) paste0("\t", paste(ifelse(is.na(first), "NA", as.character(first)), collapse = " ")) else ""))
    } else if (t == "double") {
      v <- as.double(unclass(x)); first <- utils::head(v, show)
      emit(paste0(path, "\tREAL\t", length(v), "\t", sha(writeBin(v, raw(), endian = "little")), if (length(first)) paste0("\t", paste(real_text(first), collapse = " ")) else ""))
    } else if (t == "character") {
      v <- enc2utf8(as.character(unclass(x))); first <- utils::head(v, show)
      joined <- paste(ifelse(is.na(v), "\001NA\001", v), collapse = "\n")
      emit(paste0(path, "\tSTR\t", length(v), "\t", sha(charToRaw(joined)), if (length(first)) paste0("\t", paste(hex(first), collapse = " ")) else ""))
    } else if (t %in% c("list", "expression", "pairlist")) { emit(paste0(path, "\tLIST\t", length(unclass(x)))); items <- TRUE }
    else if (t %in% c("S4", "object")) emit(paste0(path, "\tS4"))
    else if (t == "symbol") emit(paste0(path, "\tSYM\t", as.character(x)))
    else if (t %in% names(other)) { emit(paste0(path, "\tOTHER\t", other[[t]])); with_attributes <- FALSE }
    else stop("dump_object: type ", t, " at ", path)
    if (with_attributes) {
      a <- attributes(x)
      if (t == "pairlist") a <- a["names"[!is.null(a$names) && any(nzchar(a$names))]]   # the reader keeps a pairlist's tags only
      if (!is.null(a[["row.names"]])) a[["row.names"]] <- .row_names_info(x, 0L)   # as stored, not expanded
      for (name in sort(as.character(names(a)), method = "radix")) walk(a[[name]], paste0(path, "@", name))
    }
    if (items) { u <- unclass(x); if (t == "pairlist") u <- as.list(u); for (i in seq_along(u)) walk(.subset2(u, i), paste0(path, "/", i)) }
  }
  walk(x, ".")
  out[seq_len(n_out)]
}
