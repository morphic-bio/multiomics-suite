# Seurat `.rds` input: provenance, scope and limits

Record of 2026-11-25 for `rds.cpp` (`include/msa/rds.hpp`) and `seurat_rds.cpp`
(`include/msa/seurat_rds.hpp`).

## What it is

`read_rds` reads the object in a file written by R's `saveRDS()` into a tree of plain values.
`read_seurat_rds` reads a Seurat object that way and returns it as the `MuData` the analysis layer
works on. Neither links, includes or calls R, and neither needs R at run time.

R is licensed under the GPL, and so is the Matrix package. The suite is MIT. So the reader was not
written from R's source.

## Where each part comes from

**Written from MIT code.** The layout of the serialization stream follows the parser of the Python
package `rdata` 0.11.2 (Rdata developers; MIT; `rdata/parser/_parser.py` and `_xdr.py`; notice in
`licenses/rdata-MIT.txt`). No code was copied: the package builds Python objects, this reader is a
streaming C++ reader with its own value type. Taken from it:

- the header (`X\n`, three integers, and in format 3 the native encoding);
- the flags word of an item (type in bits 0 to 7, object, attributes and tag bits, the `gp` field)
  and the reference marker with its index in bits 8 to 31;
- the type numbers and the stream-only markers;
- the order of the parts of each item: attributes, tag, CAR and CDR for pairlist-like items;
  content then attributes for the others; lengths and payloads of the vectors; symbols;
  environments (locked flag, enclosure, frame, hash table, attributes); external pointers;
- alternative representations (class, state, attributes) and the expansion of `compact_intseq`,
  `compact_realseq`, `deferred_string` and `wrap_*`;
- byte code: the count of shared constants, code, constants, and the type word in front of every
  part of a language object among the constants (`BCREPDEF`, `BCREPREF`, `ATTRLANG`);
- the marks of a string's encoding in the `gp` field.

**From R's documentation.** "R Internals", section "Serialization Formats", for the same header
and item layout, the big-endian (XDR) encoding, the long-vector length (-1 followed by two
integers) and the type numbers ("SEXPTYPEs"). `?options` (`scipen`) and `?as.character` for how a
number becomes text. `?saveRDS` for the compressions.

**Established by running R** (4.5.1), through public functions only. `validation/seurat_rds/`
holds the scripts and their output.

| Fact | How it was established |
|---|---|
| A namespace is written as marker 249 and a package environment as 248, each followed by a zero, a count and that many strings; the base namespace is marker 250 with nothing after it. `rdata` reads none of the three. | `probe_serialization.R`: the bytes of `asNamespace("stats")`, `as.environment("package:stats")` and `asNamespace("base")`. |
| A namespace and a package environment each enter the table that reference markers index; the global, base and empty environments and the base namespace do not. | The same script: `serialize()` of `list(ns, ns, a, a)` and its variants; the index in the reference to the second `a` counts what came before. |
| Marker 252 stands for the value of a promise that has not been evaluated, and nothing follows it. | The bytes of an environment holding `delayedAssign("a", b)`, before and after the value is taken. |
| A pairlist with attributes among the constants of a compiled function (marker 239) is written as a language object with attributes is (240): attributes, tag, then the two parts. `rdata` does not read this marker. | The bytes of `compiler::cmpfun()` of a function holding such a pairlist. |
| NA in a double vector is the NaN whose low word is 1954; NA in an integer or logical vector is the smallest integer; an NA string has length -1. | The bytes of `NA_real_`, `c(1L, NA)`, `c(TRUE, NA)`, `NA_character_`. |
| The writer's version is major x 65536 + minor x 256 + patch. | The header R 4.5.1 writes. |
| A whole number of at most 15 significant digits becomes the text R gives it: fixed notation unless that is more than `scipen` characters wider than scientific notation. | The documented rule, against `as.character()` of 300,000 whole numbers under `scipen` 0, 2, -3, 7, 100 and -9, as doubles and as integers (`make_dump_cases.R`). |
| The slots of Seurat, Assay5, Assay, ChromatinAssay, LogMap, DimReduc, dgCMatrix and data.frame objects, and that slots are attributes in the file. | `inspect_layouts.R`: `slotNames()`, `attributes()`, `class()`, `typeof()` on objects built with the packages' constructors (SeuratObject 5.1.0, Signac 1.17.1, Matrix 1.7.3). |
| A dgCMatrix of features x cells is compressed by cell: `p`, `i` and `x` are the row pointers, column indices and values of the cells x features matrix. | The Matrix documentation of the class, and the comparison below. |
| A layer of an Assay5 holds the cells and features its two maps mark, in the order of the maps' rows; the layers of a split assay join into one matrix over the assay's cells, with zeros for a feature a layer lacks. | Against `LayerData()` of `JoinLayers()` on assays split with interleaved cells and on layers with different features (`make_objects.R`). |
| Signac names the features of a ChromatinAssay chrom-start-end whatever separators the input had, and the numbers are the start and end of its ranges. | Against `granges()` for assays made from `chrom-start-end`, `chrom:start-end` and `chrom_start_end` names. |

No source of R, of the Matrix package, or of any other GPL package was read, copied or translated,
and nothing was written from memory of such source. The sources of SeuratObject, Seurat and Signac
(MIT) were not consulted either: their objects were examined through R.

## What is read from a Seurat object

| In the object | In the MuData |
|---|---|
| Each assay (`Assay5`, `Assay`, `ChromatinAssay`, `SCTAssay`) | One modality, named as the assay in lower case; `ADT` becomes `protein` |
| Raw counts (`counts`; the `counts.*` layers of a split assay, joined) | `layers['counts']` |
| Normalised values (`data`, joined likewise) | `X` |
| Cell and feature names | `obs` and `var` index of the modality |
| Feature metadata (`meta.data` of an Assay5, `meta.features`) | `var` columns |
| `var.features` of an `Assay` | `var['highly_variable']` |
| Feature names of the form chrom-start-end or chrom:start-end | `var` columns `chrom`, `chromStart`, `chromEnd`, the numbers as in the names |
| `meta.data` | The MuData's `obs` |
| Active identities | `obs['active_ident']` |
| Cell embeddings of each reduction | `obsm['X_<name>']`; in the assay's modality when the reduction covers only that assay's cells |
| Everything read and left out, the Seurat and R versions | `uns['seurat_rds']` |

Metadata columns keep their type: a factor is a categorical with its levels in their order, a
logical is boolean, an integer is a 64-bit integer, a double is a double, text is text. The table
types of the analysis layer have no missing value for booleans, integers and text, so a logical or
integer column with NA is read as floating point with NaN and a text column with NA as a
categorical; `uns['seurat_rds']['notes']` names each such column. The categories of such a text
column are its distinct values, sorted. They are not the levels of a factor, and
`uns['seurat_rds']['metadata_text_as_categorical']` lists these columns so that a reader which
orders groups as R does (levels for a factor, first appearance for text) can tell the two apart.

A version 5 assay may hold a layer for some of its cells only, and such an object is valid in R
(counts for every cell and normalised values for a few; a split assay with one sample
normalised). A modality has one matrix over all its cells, and a cell that no layer holds has no
values to put there: zeros would say that it was measured. So:

- normalised values (`data`, `data.*`) that cover only some of the assay's cells are not read.
  The counts are, `X` stays unset, the layers are listed under `layers_not_read`, and a note
  gives the numbers of cells;
- counts that cover only some of the assay's cells are refused, with the numbers of cells. Every
  later step counts on them.

Read past and not kept: scaled data, graphs, neighbour objects, images, commands, tool results,
`misc`, feature loadings, and the motif, fragment, annotation, link and range slots of a
ChromatinAssay.

## What it was checked on

All on 2026-11-25, with R 4.5.1 writing the files.

- **Any R object.** `rds_dump` lists every value of a file with a SHA-256 of its content, and
  `dump_object.R` writes the same text from R. The two are identical for 23 files
  (`check_dumps.sh`): values of every kind under gzip, xz, bzip2, no compression and format 2; and
  every object of ten package namespaces (base, stats, utils, methods, Matrix, SeuratObject,
  Signac, compiler, tools, graphics: about 7,000 objects, 5,400 of them compiled functions), each
  followed by a marker string. The reader also refuses a file with bytes left after the object.
- **Seurat objects against R's accessors** (`check_objects.py`): nine constructed objects (among
  them split layers, version 3 assays, dense layers, an assay on some of the cells and an
  `SCTAssay` written by `SCTransform` of sctransform 0.4.2) and a PBMC 10x multiome object of
  11,898 cells, 36,601 genes and 143,887 peaks taken through normalisation, scaling, PCA,
  neighbours, clustering, TF-IDF and SVD (1.4 GB on disk). For each:
  cells, every metadata column with its type and missing values, identities, and per assay its
  cells, features, counts, normalised values, feature metadata, region coordinates and variable
  features, and the embeddings. All equal; matrices value for value in single precision.
- **The whole PBMC object**, every value including the slots the Seurat reader skips: identical to
  R's dump (461 values).
- **Unit tests** (`tests/unit/test_rds.cpp`, 9 tests) hold small files and R's view of them, so
  they need no R. Among them are three objects whose layers hold only some of the cells
  (normalised values for two of four cells; a split assay with one of two layers normalised;
  counts for two of four cells), each valid in R, added on 2026-11-26.

## Limits

- **Other formats.** Read: the XDR format, serialization versions 2 and 3, written with gzip (the
  default), bzip2, xz or uncompressed. Refused with a message: files of `save()` (`.RData`), the
  ascii and native-binary formats, and zstd compression. bzip2 and xz need their libraries at build
  time; without them such a file is refused by name.
- **Not read, and refused where met:** weak references (type 23), the stream markers 245 to 247,
  and a reference marker with index 0. No file examined here held any of them, so their layout
  was not established.
- **Text R had not yet made from numbers.** R keeps `as.character(x)` of a numeric vector
  unconverted until it is used, and writes the numbers to the file. Whole numbers are converted
  here as R does. Other numbers are not: a rule written from the documentation (15 significant
  digits) gave R's text for all but 14,382 of 1,020,658 test numbers, which is not good enough to
  use. Such a value is marked as not held; the Seurat reader leaves out a metadata column of that
  kind and says so, and stops if cell or feature names are of that kind. Files of format 2 are
  not affected (R writes the text itself there).
- **Layers that hold only some cells.** Not preserved: normalised values of that kind are left
  out with a note, and counts of that kind are refused (see "What is read"). MuData has no way to
  say "not measured" for a cell of a matrix.
- **Alternative representations of other packages** are read past and not interpreted.
- **Matrices not in memory** (BPCells and other on-disk layers) and sparse classes other than
  dgCMatrix are refused with the class name. An ordinary dense matrix is read.
- **Memory.** Every layer of a version 5 assay is read before the unused ones are dropped, because
  a list's names follow its elements in the file. The scaled data of a version 5 assay is therefore
  held for a moment. Slots of version 3 assays are skipped without being held.
- **Old objects.** An object that is not of class `Seurat` is refused. For class `seurat` (the
  objects of Seurat 2) the message points to `UpdateSeuratObject()`; no such object was tried.
- **Other versions.** Checked with SeuratObject 5.1.0, Seurat 5.3.0, Signac 1.17.1 and Matrix
  1.7.3. Objects written by other versions were not tried.
- **Strings** marked Latin-1 are converted to UTF-8. Strings in another native encoding are kept
  as their bytes.
