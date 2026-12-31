# Analysis layer: methods and defaults (Phases 0-6)

Definitions of every metric and the default of every step in `multiomics-analyze run`. Each
step has one default and `none`; flags name algorithms. Every value below is also written to
`run_record.json` and `.uns['analysis']` of the output MuData, with the seed of each stochastic
step. Seeds are derived from `--seed` and the step name (`derive_seed`), so adding a step does
not change the others.

## High-MOI association options

The default device is CPU and the default tail calibration is `none`.
Both SCEPTRE commands accept numeric observation columns with `--covariates`,
categorical columns with `--factor-covariates` and the log-depth choice with
`--log-depth`. A categorical column omits the first level in lexical order.
The input contains fixed guide calls. Multiple guides for one targeting
element form their union.

With `--tail-calibration non-targeting` each non-targeting guide is a separate
control. The control panel crosses those guides with the distinct requested
features present in the input. Guides with a shared label receive individual
control IDs. The order is lexical by guide ID, with zero-based rank modulo
`--calibration-folds` (default 5). At least two nonempty folds are required.
RapidGLM chooses a tail quantile, scale multiplier and shape addition
by minimizing the mean squared log ratio of observed to expected counts,
adding 0.5 to both counts at 0.01, 0.001 and 0.0001. Each held-out fold uses
the setting learned on the other folds. A separate fit on all controls
determines the setting applied before family-specific BH adjustment.
The command requires a high-MOI two-sided independent CRT with union guides
and identity streams. An empty training fold or a grid with no usable tail
fails the command. Calibration cannot be combined with checkpointing.

The table adds `native_p_value` and `tail_status`. The native value is
counted when approximation is disabled. With the default strict approximation
it retains the original staged P value. Failed tail fits use the counted
fallback by default. An observation beyond the end of a bounded fit gets its P
value from an adjusted shape or, where that tail is still bounded, from an
exponential continuation; `tail_status` is then `pareto_extended` or
`exponential`. The test record contains the training
grid losses, chosen rules, held-out counts, and pooled BH counts before and
after. The tables are `tail_grid.tsv`, `tail_controls.tsv` and
`tail_counts.tsv`. The report shows the before and held-out counts.

Build with `-DMSA_WITH_CUDA=ON` and CUDA 12 to enable `--device cuda`.
Select a single visible GPU using `CUDA_VISIBLE_DEVICES`. Use
`--approximation no --sequential-screen no --early-stop-p 0 --confirm-draws 0`.
The device draws independent two-sided high-MOI CRT samples with Philox,
including direct draws for common targets. Manual draw overrides and
checkpointing are unavailable on this path. The test record under
`results.cuda` names the device, attempted fits, CPU retries, effect fits,
device draws and on-device tail counts. Calibration returns scores to the host for
fitting and can have zero on-device counts. An unusable GPU or a screen
with zero device draws fails the command. The exception is a family or list in
which every pair fails pair QC, so that there is nothing to draw. It is recorded
as not evaluable, on every path, and the missing draws are not an error. In a run
with named families the other families go on.

For adaptive empirical discovery lists, add `--adaptive-empirical yes`,
`--prior-m` (planning family size), `--prior-r` (planning discovery count)
and `--confirmation-seed` distinct from the pilot `--seed`. Supply present
features only and use the default significant effect fits. RapidGLM selects
the budgets, screens each pair and confirms promoted pairs independently.
The BH denominator retains every pair passing pair QC. Non-promoted pilots
have a statistic and draw count, no confirmed P value and an adjustment
placeholder of one. The parent record counts valid pilots and separately
reports confirmations. The adaptive tables retain the plan and route.

For optional calibration of an adaptive list, combine the adaptive
options with `--tail-calibration non-targeting`. Supply binary guide calls,
identity streams, a tested family, two-sided CRT, and a separate confirmation
seed. The control panel crosses listed responses with the non-targeting
guides. The confirmation stream trains and checks the rule with 499 and
199,999 counted draws and a 0.02 screen. The pilot never trains the rule.
Discovery fits use the first 199,999 confirmation scores. Failed tail fits
use the full counted confirmation. Every eligible held-out control remains
in its own pooled family. Only a failed tail fit needs a recount, and a
pilot can select its depth without excluding it.

The fixed-depth checks are in `tail_controls.tsv` and `tail_counts.tsv`.
`adaptive.held.tsv` records both fixed and adaptive probabilities and BH
adjustments. In the run record, `fixed_held_out_bh` refers to the fixed
check and `held_out_bh` to the final adaptive check. A passing control
warrants investigation before interpreting discoveries.

With named tests, use a family prefix for each planning option. For
example, under [analysis] set association_rna.adaptive-empirical,
association_rna.prior-m, association_rna.prior-r and
association_rna.confirmation-seed to apply the plan to RNA only.
The corresponding CLI prefix is --rna-. The sites and peaks families
keep their own settings. The shared seed selects the pilot stream.

## Inputs

`--protein-features FILE` optionally selects an ordered list of protein names or
stable IDs, one per line, within the protein feature type or input protein
modality. Empty lines and lines beginning with `#` are ignored. Missing,
ambiguous and repeated features are errors. The same selection applies to cell
counts and raw background counts before computing protein library sizes. With
packaged captures and per-sample raw matrices, the panel is also applied before
the packaged/raw count consistency check. With
no list, selection by `--protein-feature-type` is unchanged. This permits an
explicit protein panel when a deposit labels hashtags as antibodies; compatibility
cannot infer that panel from the feature type.

`--dsb-input-background no|yes` defaults to `no`; `--protein-compat dsb` sets
`yes`, and an explicit value overrides the preset. With `--dsb-empty-droplets
not-kept`, when every available protein barcode belongs to the input cell set,
`yes` takes background candidates from those input barcodes. After both QC and
doublet removal, it selects the non-kept barcodes with finite log10 selected
protein UMIs in the inclusive `--dsb-empty-log10` range (default `[1.5,3]`), in
original protein-matrix order. This is the reference chain's input convention,
not a default of the dsb package. The selected barcodes and count are recorded
under `results.protein`. The existing CLR fallback still applies if fewer than
two candidates remain. This rule does not alter inputs containing raw non-cell
barcodes or the per-sample raw-matrix path. The suite's own defaults are unchanged.

The `protein_input_compat` fixture compares these barcodes and normalized values
against files exported by the unchanged reference-chain protein function using
dsb 2.0.1 and Seurat 5.3.0. It also checks physical versus explicit feature
selection, embedded counts, the inclusive upper bound, explicit opt-out, and
the no-op when raw empty droplets are present.

- RNA: 10x feature-barcode matrix (h5 or MEX). The feature type `Gene Expression` is RNA;
  `Antibody Capture` is protein.
- Fragments: 10x/Chromap fragment TSV (bgzipped; the tabix index is used to read chromosomes in
  parallel) or the STAR Suite binary sidecar (`atac_fragments.bin` + `.chroms.tsv`). Only
  fragments of the analysed cells are kept, in a per-chromosome store of 12-byte records sorted
  by start. Coordinates are BED-style `[start, end)`. **Tn5 insertion sites are `start` and
  `end - 1`.** A fragment barcode and a cell name that differ only by a `-1` suffix are the same
  cell, in either direction and for both formats; an equal name comes first.
- Cells: `--cells`, else the barcodes of the (filtered) RNA matrix. Cell calling is upstream
  (STAR Suite EmptyDrops_CR, or Cell Ranger). A list may name cells with a `-1` suffix that the matrix or
  object lacks, or the reverse; an RNA matrix takes the names of the list, an object keeps its own.
- Several samples: `--samples` takes a samplesheet (columns `sample`, and any of `rna_h5`,
  `rna_mex`, `fragments`, `cells`, `barcode_translate`). Cells are named `<sample>_<barcode>`,
  fragment stores are merged, RNA matrices must share one reference, and `sample` becomes the batch
  key (Harmony, per-sample doublet scoring).
- Several packaged captures: a samplesheet with an `h5mu` column pools the MuData objects that
  `multiomics package` writes, one per capture, with `fragments`, `barcode_translate` and
  `protein_raw_mex` per row. RNA, protein, the global obs columns (conditions, guide targets,
  hashtag samples) and the other modalities come from each object and are stacked in sheet order;
  cells are named `<sample>_<barcode>` and a `capture` obs column holds the sample. ATAC comes
  from each row's fragments, so QC, tiles and peaks are computed once on the pooled cells; each
  object's own peak counts are not pooled. RNA and protein must have the same features in every
  object. An obs column or modality that some object lacks, and a carried modality whose features
  differ, are left out and named in the run record (`results.pooled_captures`). Obs columns of one
  type are joined in that type (categoricals over the union of labels); numeric types that differ
  become 64-bit floats, and any other mix becomes text. The sample is the batch key and the unit
  of the per-sample steps. A cell's guides are never dropped: the `guide` modality and every
  `guide_*` obs column (the full guide list among them) must be in every object when any has
  them, or the run stops. A sheet without `h5mu` values is read as described above.
- AnnData/MuData input: `--input-h5mu` (modalities `rna`, `atac` peak counts, `protein`; names set
  by `--rna-mod` etc.) or `--input-h5ad` (features split by `var['feature_types']`). The `counts`
  layer is used when present, else `X`. Cells are those present in every used modality. Other
  modalities (e.g. `guide`, `state`) and the global obs columns are carried to the output. With
  `--fragments` as well, ATAC QC and peaks are recomputed and the input peak counts are carried as
  `atac_input_peaks`. An Ensembl-id RNA index is replaced by the `gene_symbols` column.
- Seurat object input: `--input-rds` reads a Seurat object saved with `saveRDS()`. The file is read
  by the suite itself; R is not needed. The raw counts of its assays become the modalities and the
  run continues as with `--input-h5mu`: see "Seurat objects" below.

### Seurat objects (`--input-rds`, `convert`, `inspect`)

`multiomics-analyze` reads the object in an `.rds` file directly (`src/rds.cpp`,
`src/seurat_rds.cpp`). Where the reader comes from, what it was checked against and its limits are
in `src/rds.PROVENANCE.md`.

| Command | What it does |
|---|---|
| `run --input-rds X.rds` | Analyses the object's raw counts. `--rds-assays` chooses assays; `--rds-modality-names ASSAY=modality,...` renames them |
| `convert --input X.rds --out Y.h5mu` | Writes the object as MuData: counts, normalised values, metadata, embeddings. `--counts-only` leaves the normalised values out |
| `convert --input X.rds --out Y.h5ad --modality M` | Writes one assay as AnnData, with the object's cell metadata |
| `inspect X.rds` | Prints what would be read, as JSON |
| `inspect X.rds --tree` | Lists every value of any `.rds` file, with a checksum of each (`validation/seurat_rds/dump_object.R` writes the same list from R) |

The mapping:

- **Modalities.** Each assay is one modality, named as the assay in lower case (`RNA` to `rna`,
  `ATAC` to `atac`); `ADT` becomes `protein`. These are the names `run` looks for. An assay with
  another name (`peaks`, `SCT`) is selected with `--atac-mod peaks` or renamed with
  `--rds-modality-names`. Assays `run` does not use are carried to the output, as for `--input-h5mu`.
- **Counts and normalised values.** `counts` goes to `layers['counts']` and `data` to `X`. The
  layers of a split version 5 assay (`counts.a`, `counts.b`, ...) are joined into one matrix over
  the assay's cells, as `JoinLayers()` gives it. `run` reads the counts only. Scaled data is not
  read.
- **Peaks.** Features named chrom-start-end or chrom:start-end get the `var` columns `chrom`,
  `chromStart`, `chromEnd`, the numbers as they stand in the names. This is the rule `run` already
  applies to peak counts given without fragments.
- **Cell metadata** is the global `obs`, column types kept (factors as categoricals with their
  levels in order). Columns with missing values in a type the tables cannot hold are converted and
  named in the record. The active identities are `obs['active_ident']`.
- **Embeddings** of the reductions are `obsm['X_<name>']` in `convert`; `run` computes its own.
- **The record.** `results.input_rds` in the run record, and `uns['seurat_rds']` in a converted
  file, list each assay with its class, the layers read and not read, and every column left out or
  converted.

Checked on 2026-11-25 (details in the provenance file): the reader's view of an object equals R's
for nine Seurat objects, among them a PBMC multiome object of 11,898 cells (1.4 GB), which is read
in 10 s (R's `readRDS` takes 11 s on the same file). `run --input-rds` on that object and
`run --input-h5mu` on its conversion give the same `analysis.h5mu` outside the run record
(`validation/seurat_rds/compare_runs.py`).

Not read: objects whose matrices are on disk (BPCells), sparse classes other than `dgCMatrix`,
graphs, images, and objects of Seurat 2. Each is refused or left out with a message that names it.

## Compatibility values: the packages' own defaults

A compatibility value of the run stage (`--qc-compat`, `--doublet-compat`, `--rna-compat`,
`--peak-compat`, `--atac-compat`, `--cluster-compat`, `--joint-compat`, `--protein-compat`,
`--marker-compat`) names a package and sets every option of its stage to what that package
does when its functions are called without arguments: the function defaults of Seurat 5.3.0,
Signac 1.15.0, dsb 2.0.1 and DoubletFinder 2.0.6. The rules are:

- A value sets numbers as well as rules: the number of variable genes, components and
  neighbours, the resolution, the thresholds of the peak call and of the marker tables.
- Where a function has no default, the value is that of Signac's vignette for joint RNA and
  ATAC data: the LSI components 2 to n for the ATAC neighbours and the joint step, every
  computed component of RNA and protein in the joint step.
- Two choices are kept whatever the package's default: clustering is Leiden
  (`FindClusters(algorithm = 4)`; Seurat's default is Louvain), and the run's one seed
  (`--seed`) is used wherever a package takes a seed.
- An option given explicitly overrides a value. The run record then says, among the items a
  value does not reproduce, which option departs from the package's default.
- Without a compatibility value nothing changes: this command's own defaults are those of
  earlier builds.

The sections on each value below describe the rules a value sets and how each was established.
Their comparisons that predate this rule were made with other numbers (those of the archived
run specifications, such as 500 variable genes and 10 components, `k.param = 15`, resolution 1,
peak calls per cluster at p < 1e-5, `NucleosomeSignal(n = NULL)`, `FindMarkers` with thresholds
of 0); those numbers are explicit options now, and each section names them.

| value | the calls it stands for | sets |
|---|---|---|
| `--qc-compat signac` | `CountFragments`, `TSSEnrichment(fast = TRUE)`, `NucleosomeSignal` (`n = ncol(object) * 5000`); per-capture mitochondrial limits of the R chain | `--qc-fragment-count all --qc-tsse signac --qc-nucleosome-signal signac --qc-nucleosome-lines cells:5000 --qc-sample-key auto-capture` |
| `--doublet-compat doubletfinder` | `paramSweep`, `summarizeSweep`, `find.pK`, `doubletFinder`; annotation clusters from `FindNeighbors` and `FindClusters` at their defaults, one call per capture in the R chain | the DoubletFinder caller with `--doublet-loess-cut after --doublet-pca-extra-work 7 --doublet-cluster-knn annoy --doublet-scale-arithmetic seurat --doublet-loess-arithmetic seurat5 --doublet-cell-order input --doublet-gene-order input --doublet-sample-key auto-capture` |
| `--rna-compat seurat5` | `NormalizeData`, `FindVariableFeatures`, `ScaleData`, `RunPCA` | `--rna-norm shifted-log --rna-target-sum 10000 --rna-hvg vst --rna-n-hvg 2000 --rna-pca-clip 10 --rna-reduction pca --rna-n-pcs 50 --rna-hvg-fit interpolated --rna-loess-arithmetic seurat5 --rna-pca-center no --rna-pca-start r --rna-pca-extra-work 7 --rna-pca-precision double` |
| `--peak-compat signac` | `CallPeaks` (no `group.by`), `FeatureMatrix`, `GeneActivity` | `--peak-calling all-fragments --peak-gsize 2700000000 --peak-qvalue 0.05 --peak-pileup shifted-tag --peak-merge union --peak-mito-fragments include --peak-min-length 0 --peak-max-gap 0 --peak-counting fragment --gene-activity gene-body-promoter --gene-activity-upstream 2000 --gene-activity-max-width 500000 --gene-activity-counting fragment --gene-types protein_coding` |
| `--atac-compat signac` | `RunTFIDF`, `FindTopFeatures` (`min.cutoff = "q5"`), `RunSVD` (`n = 50`) | `--atac-norm log-tfidf --atac-scale-factor 10000 --atac-features count-percentile --atac-feature-value 0.05 --atac-reduction lsi --atac-n-comps 50 --atac-lsi-drop-first 1 --atac-lsi-start r --atac-lsi-precision double`, `--atac-lsi-extra-work` twice `--atac-n-comps` |
| `--cluster-compat seurat5` | `FindNeighbors` (`k.param = 20`, `dims = 1:10`), `FindClusters` (`resolution = 0.8`; `algorithm = 4`) | `--knn-k 19 --neighbor-dims 10 --resolution 0.8 --graph snn --cluster leiden --cluster-weights unit --cluster-self-loops yes --cluster-singletons merge --cluster-singleton-ties r --knn-method annoy --annoy-trees 50 --annoy-search-k 0 --leiden-engine seurat5` |
| `--joint-compat seurat5` | `FindMultiModalNeighbors` (`k.nn = 20`, `knn.range = 200`) | `--wnn-k 20 --wnn-k-range 200 --wnn-bandwidth snn-far --wnn-scores pairwise --wnn-k-counts-self yes --wnn-graph snn --knn-method annoy --annoy-trees 50 --annoy-search-k 0` |
| `--protein-compat dsb` | `DSBNormalizeProtein(denoise.counts = TRUE, use.isotype.control = TRUE)`, then `ScaleData` and `RunPCA` | `--dsb-technical-scale yes --dsb-background mclust --dsb-empty-droplets not-kept --protein-pca-scale yes --protein-pca-clip 10 --protein-n-pcs 50 --protein-pca-start r --protein-pca-extra-work 7` |
| `--marker-compat seurat5` | `FindAllMarkers` on each assay (`test.use = "wilcox"`, `logfc.threshold = 0.1`, `min.pct = 0.01`, `min.cells.group = 3`, `return.thresh = 0.01`) | `--markers wilcoxon --atac-markers wilcoxon --marker-continuity yes --marker-min-pct 0.01 --atac-marker-min-pct 0.01 --marker-logfc-threshold 0.1 --marker-min-cells-group 3 --marker-max-pval 0.01 --marker-fold-change seurat5 --marker-precision rank-single --marker-ties below-largest --marker-pct-round 3 --atac-marker-pct-round 3 --marker-top 0 --atac-marker-depth log1p` |

Several of these are also this command's defaults (2,000 variable genes, 50 components, a scale
factor of 10,000, `k.nn` 20); a value sets them all the same, so that a specification that
carries other numbers has to state them beside the value to depart from the package.

The single options that exist for this rule, with what the package does:

- **`--qc-nucleosome-lines all|N|cells:M`** (default `all`). `NucleosomeSignal` reads the first
  `n` lines of the fragment file and its default is `n = ncol(object) * 5000`. What the reader
  does with `n` was established on constructed files
  (`validation/package_defaults/nucleosome_lines_probe.R`): exactly the first `n` data lines
  are read, whatever their barcode; comment lines are not counted; a cell's signal comes from
  its lines among them, and a cell without a line among them has 0/0 and fails the threshold.
  `cells:M` is M times the number of cells of this command before the filter. The option
  needs `--qc-nucleosome-signal signac` and one fragment input (a fragments TSV, or a sidecar,
  whose records are in the order of the exported file). On PBMC 3k the limit is 15,055,000 of
  53,969,811 lines, on CAT-ATAC 61,115,000 of 135,776,912 and on HIV 40,615,000 of
  87,181,032.
- **`--doublet-cluster-knn exact|annoy`** (default `exact`). The neighbour search of the
  annotation clusters behind the homotypic share; `annoy` is Annoy with 50 trees, the search
  of `FindNeighbors` at its defaults.
- **`--rna-pca-precision single|double`** (default `single`). `ScaleData` and `RunPCA` work
  on double-precision values. With `double` the shifted-log values are scaled, clipped and
  decomposed before they are rounded to the single precision in which the object holds them.
  On PBMC with single precision about a third of the stored coordinates of the first ten
  components differed from Seurat's in the last place, and one seed of five then had another
  neighbour list at a tie; with `double` none of those coordinates differs.
- **`--peak-calling all-fragments`.** `CallPeaks` without `group.by` runs MACS once on the
  fragment file itself (`macs3 callpeak -t <fragment file> -g 2.7e+09 -f BED --nomodel
  --extsize 200 --shift -100`), so every line is a tag, also lines of barcodes that are not
  cells, and no intervals are joined. The fragment input is handed to the peak caller as a BED
  file of tags; a sidecar is written out as one first. The rows of the peak matrix are in the
  order of MACS's output (sequence names in byte order), which is the order in which Signac
  holds the peaks and the order `--atac-lsi-start r` draws for. It needs `--peak-pileup
  shifted-tag`, `--peak-mito-fragments include` and one fragment input.
- **`--gene-activity-max-width none|N`** (default `none`) and **`--gene-activity-counting`**
  (default `paired-insertion`). `GeneActivity` leaves out genes whose record is 500,000 bases
  or longer (`max.width`), extends the others 2,000 bases upstream (`extend.upstream`) and
  counts with `FeatureMatrix`, which adds 1 for every region a fragment overlaps
  (`fragment`). `--peak-compat signac` carries these because `GeneActivity` is the same
  package's function on the same fragment file and counts with the same function as the peak
  matrix.
- **`--atac-features count-percentile`** (default `count-quantile`). `FindTopFeatures(min.cutoff
  = "q5")` keeps a peak when the share of peaks with a count at or below its own is above
  0.05 (the empirical distribution function of the counts). `count-quantile` keeps the peaks
  whose count is at least the 0.05 quantile and none without counts. The two give the same
  peaks unless the quantile falls in a run of equal counts; `count-percentile` keeps peaks
  without counts when more than that share of the peaks have none.
- **`--neighbor-dims all|N`** (default `all`). `FindNeighbors(dims = 1:10)`: the neighbours,
  graph, clusters and UMAP of RNA and of protein read the first N components. The ATAC
  neighbours read the kept LSI components, and the joint step every computed component
  (`dims.list` has no default: RNA 1:50, LSI 2:50, protein 1:50 at the values).
- **`--protein-pca-scale no|yes`, `--protein-pca-clip X`** (defaults `no`, 0). `ScaleData`
  divides each protein by its standard deviation (n - 1) after centring and sets values above
  `scale.max = 10` to it; `RunPCA` decomposes the result without centring again. `RunPCA`'s
  `npcs = 50` is bounded by the number of proteins less one.
- **`--marker-min-pct`, `--marker-logfc-threshold`, `--marker-min-cells-group`,
  `--marker-max-pval`, `--marker-pct-round`** (defaults 0, 0, 0, `none`, `none`): which rows a
  marker table lists. `FindAllMarkers` returns the features detected in at least 1% of the
  group or of the other cells (fractions rounded to three decimals first), with an absolute
  `avg_log2FC` of at least 0.1 and a P value below 0.01, for groups with at least three cells
  on each side. P values and `padj` are computed for every feature before a row is left out.
  For the peak table the detection minimum is `--atac-marker-min-pct`.
- **`--marker-fold-change suite|seurat5`** (default `suite`). Seurat's `avg_log2FC` is the log2
  ratio of (sum(expm1(x)) + 1) / n over the normalized values of an assay normalized by
  `LogNormalize` or by no command of Seurat's (RNA, gene activity, dsb values), and of
  (sum(x) + 1) / n for another normalization (CLR). For a peak assay it is Signac's: the log2
  ratio of mean(x) + 1/10000 over the TF-IDF values
  (`validation/package_defaults/fold_change_methods.R`).
- **`--marker-precision single|double|rank-single`** (default `single`). Seurat's data layers
  hold doubles, and its fold change sums them. The Wilcoxon function it calls ranks them as
  single-precision numbers: on constructed values, cells whose values differ only beyond
  single precision are tied, and values 2e-9 apart on two sides of a single-precision rounding
  boundary are not (`validation/package_defaults/wilcoxon_precision_probe.R`). `rank-single`
  computes the values in double precision, ranks each rounded to the nearest single-precision
  number and sums the doubles; `double` ranks the doubles. On PBMC with the chain's clusters as
  groups, the largest difference of log10 P from the chain's peak table was 4.0e-4 with
  `double` (961 of 193,775 rows beyond 1e-6) and 8e-8 with `rank-single`; with the tie rule
  of the next item as well it is 5e-13.
- **`--marker-ties all|below-largest`** (default `all`). The runs of equal values that enter
  the tie term of the rank-sum variance. `all`: every run, the P value of R's
  `wilcox.test(exact = FALSE, correct = TRUE)`. `below-largest`: every run but that of the
  cells that share the largest value among the compared cells, when that value is above zero.
  The P values `FindMarkers` returns for its Wilcoxon test have this form: on constructed
  values they differ from `wilcox.test` exactly where several cells share the largest value,
  and leaving that run out gives them (`validation/package_defaults/wilcoxon_precision_probe.R`;
  57 of the 408 constructed peak tests of the `marker_compat` suite, which then agree to 1e-11
  relative where they agreed to 1e-5). For a feature whose largest value is zero or below every
  term is kept; what the function returns there was not characterised. The effect tests of the
  perturbation stage have the same rule under their own option.

The earlier numbers as explicit options. With these beside the values a run has the settings
of the comparisons made before this rule: `--rna-n-hvg`, `--rna-n-pcs` and `--atac-n-comps` as
the specification gave them, `--knn-k 14 --resolution 1 --neighbor-dims all --peak-calling
cluster --peak-pvalue 1e-5 --peak-gsize hs --atac-lsi-drop-first rule --atac-features
count-quantile --qc-nucleosome-lines all --gene-activity-max-width none
--gene-activity-counting paired-insertion --atac-markers lr --atac-marker-min-pct 0.05
--marker-min-pct 0 --marker-logfc-threshold 0 --marker-min-cells-group 0 --marker-max-pval
none --marker-fold-change suite --marker-pct-round none --marker-precision single --marker-ties
all --rna-pca-precision single --doublet-cluster-knn exact`, and for protein `--protein-n-pcs
30 --protein-pca-scale no`. Checked against runs of the build before this rule with the same
settings: PBMC 3k seed 3 from the cells before QC (39 of 39 tables and peak files byte for
byte, every data array of the output object value for value) and CAT-ATAC seed 1 on the
chain's kept cells (31 of 31 files, every data array); both equal the earlier reference chain
through the joint clusters, as before.

Against the R chain run at the packages' defaults with the same seed (Seurat 5.3.0, Signac
1.15.0, DoubletFinder 2.0.6, dsb 2.0.1, MACS3 3.0.3; R with one BLAS kernel pinned), every
value given, one thread:

**PBMC 3k (10x public data set), seeds 1 to 5.** The peak call does not depend on the seed or
on the cells: 74,861 rows, with the intervals, summits, scores and every printed statistic of
the chain's MACS3 file (53,969,811 tags, 37,355,829 after duplicates at one position, tag
size 142).

| quantity | on the chain's kept cells | from the cells before QC |
|---|---|---|
| DoubletFinder pK | not run | equal in 5 of 5 |
| doublet scores | | 23 to 33 cells with another score (largest difference 0.025 to 0.10) |
| annotation clusters; homotypic share | | ARI 0.90 to 0.98; share within 2e-5 in two seeds, 0.001 to 0.010 apart in three |
| doublet calls | | equal in 4 of 5; 2 cells in seed 4 |
| nucleosome signal of each cell (the first 15,055,000 lines) | | equal for all 3,011 cells in 5 of 5 |
| cells kept (2,887 or 2,888) | given | equal in 4 of 5; one cell on each side in seed 4 |
| variable genes, the set | equal in 5 of 5 | equal in 4 of 5 |
| variable genes, the order | 223 to 310 of 2,000 positions | the same |
| RNA embedding | components 1 to 44 within 1e-5; largest difference 2e-3 to 7e-2 (components 45 to 50) | the same in four seeds |
| RNA neighbours, graph and clusters (first ten components) | equal in 5 of 5 | equal in 4 of 5; seed 4 ARI 0.835 |
| peak matrix | equal in 5 of 5 | equal in 5 of 5 |
| peaks kept for the LSI (71,179 to 71,788), TF-IDF, LSI (49 components) | equal in 5 of 5 | equal in 4 of 5 |
| ATAC neighbours, graph and clusters | equal in 5 of 5 | equal in 4 of 5; seed 4 ARI 0.923 |
| modality weights, largest difference | 0.042 to 0.21 | 0.042 to 0.52 |
| joint clusters, ARI | 0.999, 0.998, 0.994, 0.998, 0.997 | 0.999, 0.998, 0.994, 0.988, 0.997 |
| gene activity (19,081 genes) | equal in 5 of 5 | equal in 5 of 5 |

The first quantity that differs on the chain's cells is the order of the variable genes among
near-tied genes, then the trailing RNA components, then the modality weights of the joint
step. For comparison, the chain's clusters between two of its seeds have ARI 0.892 (0.817 to
0.961) for RNA, 0.886 (0.841 to 0.941) for ATAC and 0.985 (0.980 to 0.990) for the joint
clusters, and the chain run again with the same seed on another BLAS kernel has identical
single-modality stages in seeds 1, 2, 3 and 5, two other doublet calls in seed 4 (RNA ARI
0.895, ATAC 0.923, joint 0.988) and joint clusters that are never identical (ARI 0.988 to
0.998).

Markers with the chain's joint clusters as groups, the chain's cells, seeds 1 to 5:

| table | rows, suite and chain | largest difference of log10 P | fold change, largest relative difference | detection fractions |
|---|---|---|---|---|
| RNA | 44,127 to 44,462; the same rows in 5 of 5 | 2.2e-6 | 5e-6 | equal |
| gene activity | 54,851 to 56,349; the same rows in 5 of 5 | 2.2e-6 | 5e-6 | equal |
| peaks | 193,593 to 196,140; the same rows in 5 of 5 | 4.8e-13 | 4.3e-14 | equal (1e-16) |

The RNA and gene-activity tables print P and the fold change with six significant digits,
which is 2.2e-6 in log10 and 5e-6 relative; the peak table prints 17. Without the tie rule
(`--marker-ties all`) the largest difference of log10 P in the peak table is 8.4e-8, and with
`--marker-precision double` as well it is 4.0e-4 in seed 1, 961 of 193,775 rows beyond 1e-6.
(One gene symbol has two gene records in the annotation; its four gene-activity rows carry the
same P and fold change on both sides under two gene identifiers.)

**CAT-ATAC (public; RNA, ATAC and protein), seeds 1 and 2.** The peak call has 165,790 rows,
equal to the chain's in every printed statistic, and the nucleosome signal (the first
61,115,000 lines) is equal for all 12,223 cells.

| quantity | on the chain's kept cells | from the cells before QC |
|---|---|---|
| DoubletFinder pK | not run | equal in 2 of 2 |
| doublet scores; calls | | 4,657 and 1,880 cells with another score (largest difference 0.003 and 0.012); 7 and 5 cells called by one only |
| variable genes | seed 1: the set equal, 333 positions differ; seed 2: 4 of 2,000 genes at the cut-off differ | 5 genes in each seed |
| RNA neighbours, graph and clusters | seed 1 equal; seed 2 ARI 0.707 | ARI 0.729 and 0.622 |
| peak matrix; peaks kept for the LSI, TF-IDF, LSI; ATAC neighbours, graph and clusters | equal in 2 of 2 | peak matrix equal; ATAC clusters ARI 0.664 and 0.698 |
| joint clusters, ARI | 0.893 and 0.891 | 0.831 and 0.804 |
| gene activity (19,081 genes) | equal in 2 of 2 | equal in 2 of 2 |

Two seeds of the chain have ARI 0.598 (RNA), 0.637 (ATAC) and 0.732 (joint) with each other on
this data set. On the chain's cells the single-modality stages are the chain's in seed 1; in
seed 2 the standardized variances agree with R's to 2.5e-13 and four genes at the cut-off of
2,000 are chosen otherwise, which moves the RNA embedding from its first component. From the
cells before QC the doublet step is the first that differs, and everything after it is at the
level of two seeds of the chain.

**HIV (public; RNA, ATAC and 165 proteins), seeds 1 and 2.** The peak call has 60,051 rows,
equal in every printed statistic, and the nucleosome signal (the first 40,615,000 lines) is
equal for all 8,123 cells.

| quantity | on the chain's kept cells | from the cells before QC |
|---|---|---|
| DoubletFinder pK and scores | not run | equal in 2 of 2 |
| annotation clusters, homotypic share, calls | | seed 2 equal; seed 1 ARI 0.860, share 0.105296 against 0.107113, one cell called by one only |
| variable genes | the set equal in 2 of 2; 155 and 121 positions differ | seed 2 the same; seed 1 one gene |
| RNA neighbours, graph and clusters | equal in 2 of 2 | seed 2 equal; seed 1 ARI 0.881 |
| protein: dsb values, scaled decomposition (50 components), neighbours and clusters | equal in 2 of 2 (values within 4e-6 and coordinates within 1.4e-6, single-precision storage) | seed 2 equal; seed 1 ARI 0.925 |
| peak matrix; peaks kept for the LSI, TF-IDF, LSI; ATAC neighbours, graph and clusters | equal in 2 of 2 | seed 2 equal; seed 1 ATAC ARI 0.519 |
| joint clusters, ARI | 0.778 and 0.821 | 0.858 and 0.821 |
| gene activity (19,081 genes) | equal in 2 of 2 | equal in 2 of 2 |

Two seeds of the chain have ARI 0.702 (RNA), 0.437 (ATAC) and 0.787 (joint) with each other on
this data set, so one other doublet call (seed 1) is followed by other clusters in every
modality. The joint clusters are not the chain's in any run: the trailing RNA components
differ (1e-3 and 4e-3 in component 47) and the modality weights with them (up to 0.066).

Markers with the chain's joint clusters as groups, the chain's cells, seed 1 of each:

| table | rows, suite and chain | largest difference of log10 P | fold change, largest relative difference |
|---|---|---|---|
| CAT-ATAC RNA | 51,703, the same rows | 2.1e-6 | 5e-6 |
| CAT-ATAC gene activity | 55,263, the same rows | 2.2e-6 | 5e-6 |
| CAT-ATAC peaks | 185,520, the same rows | 1.1e-12 | 5.8e-14 |
| HIV RNA | 33,056, the same rows | 2.2e-6 | 5e-6 |
| HIV gene activity | 23,561, the same rows | 2.1e-6 | 5e-6 |
| HIV peaks | 53,765, the same rows | 2.4e-12 | 5.0e-14 |
| HIV protein | 871, the same rows | 2.0e-6 | 4.7e-6 |

The detection fractions are equal in every table. The protein table prints six digits, like
the RNA table. Its fold change sums expm1 of the dsb values, which reach 84 on this data set,
so the cells outside a group are summed by themselves (the sums of the other groups added
up): taken as the total less the group's sum they are lost beside one large value in the
group, which gave another fold change in 4 of the 871 rows before that was changed. The chain
has no protein marker table for CAT-ATAC.

Per-seed tables of every stage are in `validation/package_defaults/` (`ladder_*.md`).

The values `snapatac2` of `--qc-compat`, `--atac-compat`, `--peak-compat` and `--joint-compat`
stand for the ATAC chain of SnapATAC2 2.8.0 at its functions' defaults; what they set and the
comparisons with SnapATAC2 are in the section "The ATAC chain as SnapATAC2 runs it".
The values `scanpy` of `--rna-compat`, `--cluster-compat` and `--marker-compat` stand for the RNA
chain of scanpy 1.11.5; their rule (the steps of the package's tutorial, each at the function's
own defaults), what they set and the comparisons with scanpy are in the section "The RNA chain
as scanpy runs it".

Not reproduced by the values:

- The order of variable genes whose standardized variances are nearly tied (220 to 310 of
  2,000 positions on PBMC; the set of genes is equal). The start vector of the decomposition
  follows the gene order, and the trailing components, which are short of convergence at the
  tolerance of 1e-5, then differ (2e-3 to 7e-2 in components 45 to 50 on PBMC; the first ten,
  which the RNA neighbours read, do not). The joint step reads all 50, so the modality
  weights and the joint graph differ and the joint clusters are not identical. The R chain
  shows the same between two BLAS kernels for one seed. Where near-tied genes stand at the
  cut-off of 2,000 the set differs as well (4 genes in CAT-ATAC seed 2 on the chain's cells),
  and the RNA stages after it are then not the chain's.
- DoubletFinder from the cells before QC: the artificial doublets and the decomposition follow
  the gene order, so some scores differ and the annotation clusters are not always the
  chain's; the calls differ in a few cells in some runs (none in four of five PBMC seeds and
  in HIV seed 2; 1 to 7 cells in the others). The stages after the calls then run on other
  cells.
- UMAP: `RunUMAP`'s defaults (`n.neighbors = 30`, `min.dist = 0.3`) are not set by a value.
- `p_val_adj`: Seurat's is `p_val` times the number of features; `padj` is this command's
  Benjamini-Hochberg value. Row order of the marker tables is this command's.
- The Wilcoxon P value of a feature whose largest value is zero or below (possible for
  protein values), where the tie rule of `--marker-ties below-largest` is not applied.
- Several fragment inputs (a samplesheet): `--peak-calling all-fragments` and
  `--qc-nucleosome-lines` are defined for one fragment file, as the package calls are; the run
  stops with a message.

## ATAC QC metrics

| Metric | Definition |
|---|---|
| `atac_n_fragment` | unique fragments on non-mitochondrial chromosomes |
| `atac_frac_dup` | 1 - unique fragments / sum of the duplicate-count column |
| `atac_frac_mito` | mitochondrial unique fragments / all unique fragments |
| `atac_tsse` | see below |
| `atac_nucleosome_signal` | fragments of 147-294 bp / fragments shorter than 147 bp (non-mitochondrial; Signac's definition; 0 when there are none shorter) |
| `atac_frip` | fraction of the cell's fragments (all chromosomes in the table) whose interval overlaps a peak (SnapATAC2's default) |
| `atac_frac_insertions_in_peaks` | fraction of insertion sites inside peaks |
| fragment-size histogram | per dataset, 0-1000 bp, `tables/fragment_size_histogram.tsv` |
| per-chromosome summary | cells x chromosomes fragment counts, `.obsm['fragments_per_chromosome']` |

**TSS enrichment (TSSe).** Transcription start sites are the unique (chromosome, position,
strand) of all `transcript` records of the GTF (start - 1 on +, end - 1 on -), excluding chrM.
For each cell, every insertion site within +/-2,000 bp of a TSS is tallied at its strand-aware
offset from that TSS (a site near two TSSs counts for both). Then

    TSSe = (insertions at offsets -5..+5 / 11) / ((insertions in the outer 100 bp of each flank) / 200 + 0.1)

This is SnapATAC2's definition (an 11-bp centre over the mean flank density, with pseudocount
0.1), chosen so that values are on a familiar scale. The library-level TSSe and the aggregate
TSS profile are recorded as well.

### QC metrics as Signac computes them (`--qc-compat signac`)

Three of the columns above are the metrics a cell filter reads, and Signac (1.15.0) defines each
of them differently. `--qc-compat signac` sets three single options for them, and a fourth for the lines of the
fragment file that `NucleosomeSignal` reads (`--qc-nucleosome-lines cells:5000`, its default
`n = ncol(object) * 5000`; see "Compatibility values: the packages' own defaults"). The
default is `none`; each can be given by itself and overrides the value. The thresholds (`--min-atac-fragments`,
`--min-tsse`, `--max-nucleosome-signal`) keep their values and are compared as before (a cell
fails below a minimum or above a maximum). With an option given, the column holds the chosen
metric, so `tables/cells_before_qc.tsv` and the output object carry the values the filter read.

| option | default | with `--qc-compat signac` |
|---|---|---|
| `--qc-fragment-count` | `nuclear` | `all` |
| `--qc-tsse` | `suite` | `signac` |
| `--qc-nucleosome-signal` | `suite` | `signac` |
| `--qc-nucleosome-lines` | `all` | `cells:5000` |

- `--qc-fragment-count all`: `atac_n_fragment` counts every fragment of the cell, the
  mitochondrial ones included, which is the `frequency_count` of Signac's `CountFragments`.
  `nuclear` leaves the mitochondrial chromosome out. `atac_frac_mito` is the same under both.
- `--qc-nucleosome-signal signac`: Signac's `NucleosomeSignal`. Fragments with a length above
  147 and below 294 bp over fragments shorter than 147 bp, on every chromosome, the
  mitochondrial one included. Fragments of exactly 147 or 294 bp are in neither count. A cell
  without shorter fragments has no finite value (0/0, or a division by zero) and fails the
  threshold, as a missing value does in R. Under `suite` the lengths 147 and 294 count as
  mononucleosomal, the mitochondrial chromosome is left out, and such a cell has the value 0.
- `--qc-tsse signac`: Signac's `TSSEnrichment(fast = TRUE)`. There is one TSS per protein-coding
  gene, the start of its gene record on the forward strand and its end on the reverse strand
  (1-based position T), and none on chrM, Mt or MT. Signac reads the fragments that overlap a
  window of 1,001 bp centred on T and two windows of 100 bp from T-1000 to T-901 and from T+901
  to T+1000, takes the start and the end coordinate of each fragment as written in the file,
  and keeps a coordinate x for a window that begins at 1-based position w when 0 < x - (w + 1)
  <= width. For a fragment [start, end) this is: the centre count gains 1 when T-498 <= start <=
  T+499 and 1 when T-498 <= end <= T+502; the flank count gains 1 when start is in T-998..T-902
  or T+903..T+999 and 1 when end is in T-998..T-899 or T+903..T+1002. A coordinate counts once
  for every TSS whose window holds it, so genes with near TSSs count the same fragment end
  several times. Then

      TSS enrichment = (centre / (flank / 200)) / 1001

  and a cell with a flank count of 0 is divided by the mean of flank / 200 over all cells of the
  run instead. There is no pseudocount. `atac_tss_center_insertions` and
  `atac_tss_flank_insertions` are the two counts. The library-level TSSe and the TSS profile in
  the record and in `tables/tss_profile.tsv` keep the definition above. Under `suite` the TSSs
  are the unique transcript starts, the centre is 11 bp, the flanks are the outer 100 bp of
  +/-2,000 bp, and there is a pseudocount.

The comparison that follows was made with every line read on both sides
(`--qc-nucleosome-lines all` beside the value). Against the reference chain's runs of 13 October (Signac 1.15.0: `NucleosomeSignal(n = NULL)`,
`TSSEnrichment(fast = TRUE)`, `CountFragments`; thresholds 25 fragments, TSS enrichment 1,
nucleosome signal 2), from the cells before QC:

| | cells before QC | fragment count equal | TSS enrichment, largest relative difference | nucleosome signal, largest relative difference | cells a threshold decides otherwise | cells kept by one only |
|---|---|---|---|---|---|---|
| PBMC, seeds 1 to 5, defaults (suite `bab77e5`) | 3,011 | 90 cells | another definition (r 0.34) | another definition (r 0.88) | 3, 13 and 4 | 13 to 16 |
| PBMC, seeds 1 to 5, `--qc-compat signac` | 3,011 | all | 4.7e-8 | 4.7e-8 | 0, 0 and 0 | 0 in four seeds, 3 in seed 4 |
| HIV, seeds 1 and 2, `--qc-compat signac` | 8,123 | all | 4.8e-8 | 4.7e-8 | 0, 0 and 0 | 0 |

The values are compared as the cell table prints them (eight significant digits). The two cells
of each data set without a finite nucleosome signal in R have none here. The three cells of PBMC
seed 4 are doublet calls of the DoubletFinder caller, not QC decisions. With the cells equal,
PBMC seeds 3 and 5 are the chain's from the cells before QC through the joint clusters (with the
other compatibility values of this document); seeds 1 and 2 differ from the RNA embedding on, as
on the chain's own cells.

On constructed fragments with a start or an end on every edge of the windows, fragments of one
and two bases at the upper edges, lengths of 146 to 148 and 293 to 295 bp, two genes with one
TSS, a gene on chrM and cells without short fragments, without fragments and without flank
counts, the three columns are Signac's for every cell (test `qc_compat`).

Not reproduced, and written to the run record with the value (`qc_compat_not_reproduced`): the
fragment store holds the fragments of the cells of the command on the chromosomes of
`--chrom-sizes`, up to 65,535 bp long, where Signac reads every row of the file; TSSs come from
the gene records of `--gtf` (Signac takes the extent of all records of a gene, which is the gene
record in a GTF that has one); the value of a cell without flank counts depends on the other
cells of the run, as it depends on the cells of the object in Signac; `TSS.percentile` and
`nucleosome_percentile` are not computed.

Record: `params.resolved.qc_compat`, `qc_fragment_count`, `qc_tsse`, `qc_nucleosome_signal`,
`qc_compat_reference` and `qc_compat_not_reproduced`, written when one of the options is given;
`results.atac_qc.definitions` then describes the columns as written, and
`results.atac_qc.n_gene_tss` is the number of TSSs of `--qc-tsse signac`.

## Cell filter (default `thresholds`)

RNA counts >= 1,000; genes >= 200; mitochondrial RNA <= per-sample median + 3 MAD;
ATAC unique fragments >= 1,000;
TSSe >= 5 (SnapATAC2's default); nucleosome signal <= 2 (Signac's multiome vignette). Only
lower bounds on depth: high-depth doublets are left to the selected doublet detector.

Mitochondrial percentages use all input cells before any QC removal. MAD is
`1.4826 * median(abs(percent - median(percent)))`, matching the scaled MAD used in the
27 September decision estimates. Cells strictly above the threshold are removed. A zero MAD
leaves the threshold at the median; there is no small-sample or zero-MAD fallback. Sample groups
come from the samplesheet, then input `obs['sample']`, then the explicit batch key, otherwise
all cells form one sample. `--qc-sample-key obs:COLUMN` overrides this grouping independently
of Harmony. Missing sample labels are errors.

`--qc-compat signac` also selects `--qc-sample-key auto-capture`, the grouping of
the pooled R reference chain. `auto-capture` uses `obs['capture']` when that column
contains more than one distinct capture; otherwise it uses the existing `auto`
order above. Empty or missing categorical capture labels are errors. This is a
chain convention: Signac itself does not prescribe a mitochondrial threshold.
The limit is calculated independently for each capture on all its input cells,
including cells that fail another threshold or are later called doublets. All
other QC thresholds remain global. `--qc-sample-key auto` restores the earlier
group selection; `obs:COLUMN` selects a column explicitly. Neither the suite's
default `auto` nor the single-capture calculations change.

`cell_filter.mitochondrial` in the run record and MuData records the method, sample source,
median, raw and scaled MAD, threshold, cells above threshold and cells newly removed after
the RNA depth/gene filters. `tables/cells_before_qc.tsv` retains every input cell's metrics and
QC decision. Fixed mitochondrial cutoffs are only accepted with an explicit compatibility
dialect (`--dialect seurat|snapatac2 --max-rna-pct-mito PERCENT`); selecting a dialect alone
does not invent a tutorial cutoff. `--cell-filter none` bypasses QC filtering.

## Feature matrices

Counting strategy (all matrices): **paired-insertion** by default (a fragment adds 1 to every
distinct feature containing either of its insertion sites; a fragment whose two sites fall in one
feature counts once). `insertion` (+1 per site) and `fragment` (+1 per overlapped feature) are
flags.

- **Memory:** per-chromosome blocks are assembled into one matrix while each block is freed as it is
  copied, and the fragment store (12 bytes per fragment) is released once the tile, peak and
  gene-activity matrices are built.
- **Tiles:** 500-bp bins over every chromosome of the table except chrM/chrY, last bin clipped
  to the chromosome end; names `chr:start-end`. `--tile-matrix auto` computes the matrix when
  the estimated number of non-zeros (1.7 x fragments) is at most 1e9, so memory stays bounded
  at scale.
- **Gene activity:** protein-coding genes (`--gene-types`), gene body plus 2 kb upstream of the
  TSS (strand-aware), clipped to the chromosome; `X` is the shifted log of counts per 10,000.
- **Peaks:** see below; counted with paired-insertion unless `--peak-counting` is given
  (`--peak-compat signac` sets `fragment`, what Signac's `FeatureMatrix` counts).

## Peaks: cluster-aware narrow MACS peaks (RapidMACS)

1. Groups: RNA clusters when RNA is present (`--peak-groups auto`); without RNA, a first-pass
   clustering of the tile matrix (top 500,000 tiles by SnapATAC2's rule, log-tfidf, LSI 30 with
   depth-correlated components dropped, Harmony when there are batches, kNN 15, Leiden), as ArchR and
   SnapATAC2 do; a supplied barcode-to-group table (`file:PATH`); or all cells
   (`--peak-calling all-cells`).
2. Per group, RapidMACS v1.3.1 uses the MACS3 3.0.3 FRAG summit rule
   (`byte_parity_summits = true`). It reads the group's fragments streamed from the
   store in chromosome/start order, with the suite's in-process defaults: p < 1e-5, minimum
   length 200, maximum gap 30, effective genome size 2,913,022,398 (`hs`). Mitochondrial
   fragments are excluded (`--peak-mito-fragments exclude`). Whole fragments pile up
   (`--peak-pileup fragment`); the other pile-up is described under `--peak-compat signac` below.
3. Fragment weight (`--peak-fragment-weight once|duplicate-count`, default `once`). A fragment
   of the store is one fragment of one cell, with the number of read pairs that gave it (its
   duplicate count, column 5 of a fragment file).
   - `once`: every fragment is handed to the caller with a count of 1. It adds 1 to the pile-up
     and to the background, whatever its duplicate count. This is `macs3 callpeak -f FRAG
     --max-count 1`, and the peaks are those of the same fragments with column 5 set to 1.
   - `duplicate-count`: a fragment is handed over with its duplicate count, which is how MACS3
     reads FRAG input without `--max-count`. A fragment sequenced n times then weighs as n
     fragments, in the pile-up and in the background, so the peaks depend on how deeply the
     library was sequenced relative to its complexity. This was the only behaviour before the
     option existed.
   - Under either value the same fragment in two cells is two fragments.
   - The count is set where the fragments are streamed. RapidMACS has its own cap
     (`frag_pileup_max_count`), which is not used. From RapidMACS v1.0.2,
     the cap gives the same result: on one HIV cluster (5,908,082 fragments) the library's cap
     of 1 on the counts as stored and `once` give the same 19,481 peaks and summits, those of
     `macs3 callpeak -f FRAG --max-count 1`. Before v1.0.2 the fragment ends kept for placing
     summits were repeated by the uncapped count, and 2,904 of those summits differed.
   - Only peak calling reads the option. The tile, peak and gene-activity matrices, the fraction
     of fragments in peaks and TSS enrichment count a fragment once under either value;
     `atac_n_reads` and `atac_frac_dup` are computed from the duplicate counts under either
     value.
   - Record: `params.resolved.peak_fragment_weight`, `results.peaks.fragment_weight` and, per
     group, `n_fragments`, `pileup_count_sum` (the counts handed to the caller: `n_fragments`
     under `once`) and `duplicate_count_sum` (the duplicate counts of those fragments).
4. Merge: each summit is extended +/-250 bp (501-bp peaks, clipped to the chromosome). Peaks are
   ranked by group-normalized significance (-log10 p divided by the sum over the group's peaks,
   x 1e6, as ArchR does) and kept greedily unless they overlap an already kept peak (iterative
   overlap removal). `--peak-rank pvalue` ranks by raw -log10 p (SnapATAC2's `merge_peaks`).
   This is `--peak-merge fixed-width`. `--peak-merge union` joins the called intervals instead
   (below).
5. Scheduling: groups run largest first; each group gets threads in proportion to its share of
   the remaining fragments, within `--threads`.

Counting into a supplied peak set (`--peaks BED`, e.g. a reference or consortium set) skips
calling.

### Peak calling as Signac's `CallPeaks` does it (`--peak-compat signac`)

Signac's `CallPeaks` (1.15.0), given groups of cells, writes for each group the rows of the
fragment file that belong to the group's cells (all five columns, every chromosome, in file
order) to a BED file, runs `macs callpeak -t <group>.bed -g <size> -f BED --nomodel --extsize 200
--shift -100` on it, and joins the groups' peaks with GenomicRanges `reduce`. The peak matrix of
a Signac analysis is then `FeatureMatrix` on the joined peaks, which adds 1 for every peak a
fragment overlaps. `--peak-compat signac` sets six single options to do the same (default `none`). It also sets
what `CallPeaks`, `FeatureMatrix` and `GeneActivity` do at their defaults: one call on the
whole fragment file without groups (`--peak-calling all-fragments`), MACS's own threshold and
`CallPeaks`' genome size (`--peak-qvalue 0.05 --peak-gsize 2700000000`), and the gene-activity
options (see "Compatibility values: the packages' own defaults"). With `--peak-calling
cluster` beside the value the calls are made on the groups of this command, which is what this
section describes and what its comparisons used (with `--peak-pvalue 1e-5 --peak-gsize hs`). Each of the six can also be given by itself, and a given
option overrides the value the compatibility setting would choose.

| option | default | with `--peak-compat signac` |
|---|---|---|
| `--peak-pileup` | `fragment` | `shifted-tag` |
| `--peak-merge` | `fixed-width` | `union` |
| `--peak-mito-fragments` | `exclude` | `include` |
| `--peak-min-length` | 200 | 0: MACS's default, the extension size (200) |
| `--peak-max-gap` | 30 | 0: MACS's default, the tag size it detects |
| `--peak-counting` | `paired-insertion` | `fragment` |

What the Signac command does differently from the default:

- `--peak-pileup shifted-tag`: one end of each fragment. MACS reads a BED row without a strand
  column as a single-end read on the forward strand, so the tag of a fragment is its start
  coordinate. The tag is shifted 100 bp upstream and extended to 200 bp: a fragment adds 1 from
  start-100 to start+100. Its end coordinate (the other insertion site) and the bases between
  the two ends do not enter the pile-up. Under `fragment`, a fragment adds 1 from its start to
  its end.
- Tags at one position are counted once. MACS's default duplicate rule (`--keep-dup 1`) keeps
  one tag per position and strand. Column 5 of the BED rows (the duplicate count) is not read,
  so a fragment gives one tag whatever its count, and fragments that start at the same position
  give one tag together, whether they come from one cell or from different cells. On one RNA
  cluster of the HIV data set (1,127 cells), 5,955,396 fragments gave 3,723,463 tags after the
  rule (37% removed). Under `fragment` with `--peak-fragment-weight once`, the same fragment in
  two cells is two fragments. `--peak-fragment-weight duplicate-count` cannot be combined with
  `shifted-tag`.
- Lengths. MACS's defaults in this mode are a minimum peak length equal to the extension size
  (200) and a maximum gap between significant stretches equal to the tag size. MACS takes the
  tag size from the first ten rows of the file, here the mean length of the group's first ten
  fragments (169 bp on the cluster above; 65 to 215 bp over the 23 groups of the two data sets
  below). `--peak-min-length` and `--peak-max-gap` give fixed values.
- `--peak-mito-fragments include`: every chromosome of the fragment file is used, the
  mitochondrial one included. Its tags count in the genome-wide background, and peaks on it are
  kept.
- `--peak-merge union`: called intervals of any groups that overlap or touch become one interval
  from the smallest start to the largest end. Peak widths are whatever results; no summit is used
  and no peak is removed. In the peak table `source_group` lists the groups with a call in the
  interval and `neglog10_pvalue` is the largest of their values.
- `--peak-counting fragment`: the peak matrix. `FeatureMatrix` adds 1 to a cell's count for
  every peak that shares at least one base with the fragment [start, end): a peak that holds one
  of the two ends, and also a peak that lies wholly between them. The default
  (`paired-insertion`) adds 1 to each peak that holds one of the two ends (start and end - 1),
  so the two differ exactly by the peaks that a fragment spans without ending in them. Gene
  activity is counted by fragment ends under either value.

The threshold and the effective genome size: `CallPeaks` called without `additional.args` and
`effective.genome.size` uses MACS's q < 0.05 and 2.7e9, and the value sets `--peak-qvalue 0.05
--peak-gsize 2700000000` (this command's defaults are p < 1e-5 and 2,913,022,398; an explicit
`--peak-pvalue` beside the value replaces the q threshold). With `--peak-calling cluster` the
groups are those of `--peak-groups`. `CallPeaks` does not remove peaks on
non-standard chromosomes or in blacklisted regions (Signac's vignettes do that afterwards), and
neither does this option.

How it is run: the group's fragments are written from the store as BED rows to `peaks/tmp`
(chromosomes in the order of `--chrom-sizes`, then start, then length), RapidMACS's single-end
BED path is called on the file with `--nomodel --shift -100 --extsize 200 --keep-dup 1`, and
the file is removed. Each group runs on one thread.

Agreement with Signac 1.15.0 running MACS3 3.0.3 (`CallPeaks` with `additional.args = "--pvalue
1e-5"` and `effective.genome.size = 2913022398`), the same cells and groups given through
`--peak-groups file:`: on an HIV sample (11 RNA clusters, 197,786 called peaks) and on PBMC (12
clusters, 224,791), every per-group narrowPeak file and every per-group summits file is
byte-identical to MACS3's (23 of 23 of each), and the merged peaks are the same intervals as
Signac's (30,568 and 53,607). With the values of `CallPeaks` without arguments (`--peak-qvalue
0.05 --peak-gsize 2700000000`) on the cluster above, all 30,677 narrowPeak rows and summits
rows equal MACS3's (apart from the group's name in the peak names; that run has one group).
The test `peak_compat_signac` checks the narrowPeak files of a constructed set byte for byte.

This holds from RapidMACS v1.0.2. MACS3 leaves a chromosome strand that
holds a single tag out of the tag total that scales the genome-wide background, and RapidMACS
v1.0.1 counted every tag (8 to 21 tags per group). With v1.0.1, 935 and 995 of the rows above
(2,347 of the 30,677) differed in the last printed digit of the fold enrichment, -log10 P or
-log10 q, and the fifth column of the summits file was -log10 q where MACS3 run with
`--pvalue` writes -log10 P. No interval, summit position, name or integer score differed.

What remains different from a Signac run on the same groups:

- The store holds the fragments of the cells of this command on the chromosomes of
  `--chrom-sizes`; fragments on other chromosomes and fragments longer than 65,535 bp are not
  in it.
- The tag size is taken from the first ten fragments in the order of the store. It is the tag
  size MACS detects when the fragment file has the chromosome order of `--chrom-sizes` and is
  sorted by start and end.
- Merged intervals are clipped to the chromosome length and listed in the order of
  `--chrom-sizes`.
- Without groups, `CallPeaks` hands MACS the whole fragment file, with the fragments of
  barcodes that are not cells of the object. `--peak-calling all-cells` uses the fragments of
  the cells of this command.

The peak matrix against Signac's (`FeatureMatrix` on the chain's peaks and cells, exported from
the reference chain's runs of 13 October; the chain's cells and RNA clusters given through
`--cells` and `--peak-groups file:`, seeds 1 to 5 on PBMC and 1 and 2 on the HIV sample): with
`--peak-compat signac` every entry is equal in 5 of 5 and 2 of 2 runs
(16.6 to 16.9 million counts over 51,692 to 54,704 peaks on PBMC), the peaks
`--atac-features count-quantile` keeps are those of `FindTopFeatures(min.cutoff = "q5")`, and
every TF-IDF value is Signac's rounded to single precision. With `--peak-counting
paired-insertion` on the same peaks 31,653 to 32,669 entries are lower (0.2% of the counts) and
the number of peaks that pass the 5% quantile differs by 97 to 181 (the matched-seed ladder of
13 October, suite `bab77e5`). On constructed fragments that span whole peaks and
that end at a peak's first or last base the matrix is `FeatureMatrix`'s (test
`peak_compat_signac`).

Record: `params.resolved.peak_compat`, `peak_pileup`, `peak_merge`, `peak_mito_fragments`,
`peak_min_length`, `peak_max_gap`, `peak_counting` and, with `signac`, `peak_compat_reference`
and `peak_compat_not_reproduced`; `results.peak_matrix.counting` (with `signac` also
`counting_definition`); `results.peaks.compat`, `pileup`, `merge_method`,
`mitochondrial_fragments_excluded` and, with `shifted-tag`, `pileup_definition`, `tag_shift`,
`tag_extsize`, `min_length`, `max_gap` and per group `n_tags`, `n_tags_after_duplicate_rule`,
`tag_size`, `min_length` and `max_gap` as used. `n_tags_after_duplicate_rule` is the total that
scales the background, the number MACS3 reports as "tags after filtering in treatment": one tag
per position, without the tag of a chromosome strand that holds a single tag (such a tag stays
in the pile-up). It equals MACS3's number in all 23 groups above; with RapidMACS v1.0.1 it
included those tags (8 to 21 per group).

## Normalization

- **RNA (default `shifted-log`):** `log1p(counts / cell_total x 10,000)` over all genes (the same
  arithmetic as scanpy `normalize_total(target_sum=1e4)` + `log1p`). `pearson`: analytic Pearson
  residuals of the HVGs (theta = 100, clipped at +/-sqrt(n_cells)) feed PCA; `X` stays the shifted
  log.
- **ATAC (default `log-tfidf`):** with `tf = x / cell_total` and `idf = n_cells / feature_total`:

  | Variant | Formula | Equivalent |
  |---|---|---|
  | `log-tfidf` (default) | `log1p(tf x idf x 10,000)` | Signac `RunTFIDF(method = 1)`; muon `tfidf(log_tfidf=True, log_tf=False, log_idf=False)` |
  | `tf-logidf` | `tf x log1p(idf)` | Signac method 2 |
  | `logtf-logidf` | `log1p(tf x 10,000) x log1p(idf)` | Signac method 3; muon's default |
  | `idf` | `x x idf` | Signac method 4 |

- **Protein (default `dsb` when a raw matrix with empty droplets is given, else `clr`):** dsb
  implemented from Mule, Martins & Tsang (Nat Commun 2022): `log(x + 10)` standardized per
  protein by the mean and sd of the empty droplets; then, per cell, a two-component Gaussian
  mixture over its proteins gives the background mean; the technical component is the first
  principal component of [background mean, isotype controls]; each protein is regressed on it
  and the component removed. Empty droplets: raw barcodes not called as cells with log10 protein
  counts in [1.5, 3] (`--dsb-empty-log10`). Isotypes: names containing IgG or isotype. `clr`:
  Seurat's per-cell centred log-ratio, `log1p(x / exp(sum(log1p(x)) / n_features))`.
  `--protein-compat dsb` sets the two rules of the dsb package that differ (next section).

### Protein normalization and PCA as dsb and Seurat run them (`--protein-compat dsb`)

The reference chain normalizes protein counts with dsb 2.0.1 (`DSBNormalizeProtein(denoise.counts
= TRUE, use.isotype.control = TRUE)`) and decomposes the centred values of the proteins that are
not isotype controls with Seurat 5.3.0's `RunPCA(seed.use = seed)`. The first step of dsb (the
values standardized against the empty droplets) is the same in the suite. Five rules differ, and
`--protein-compat dsb` sets a single option for each (default `none`; each option can be given
by itself and overrides the value). The value also sets what `ScaleData` and `RunPCA` do at
their defaults (`--protein-pca-scale yes --protein-pca-clip 10 --protein-n-pcs 50`; see
"Compatibility values: the packages' own defaults"). The comparisons of this section were made
on centred values and 30 components (`--protein-pca-scale no --protein-n-pcs 30` beside the
value):

| option | default | with `--protein-compat dsb` |
|---|---|---|
| `--dsb-technical-scale` | `no` | `yes` |
| `--dsb-background` | `suite` | `mclust` |
| `--dsb-empty-droplets` | `not-called` | `not-kept` |
| `--protein-pca-start` | `suite` | `r` |
| `--protein-pca-extra-work` | `auto` | 7 |
| `--protein-pca-scale` | `no` | `yes` |
| `--protein-pca-clip` | 0 (none) | 10 |
| `--protein-n-pcs` | 30 | 50 (bounded by the proteins less one) |

- `--dsb-technical-scale yes`: dsb's technical component is the first principal component of
  the isotype controls and the per-cell background mean with every column centred and divided by
  its standard deviation (`prcomp(scale = TRUE)`). With `no` the columns are centred only. The
  background mean has a small spread (sd 0.07 on the HIV sample, against 1.1 to 1.4 for the nine
  isotype controls), so unscaled its loading is 0.01 and scaled 0.53, and the two components
  have a correlation of 0.78 there.
- `--dsb-background mclust`: the per-cell background mean. dsb takes `Mclust(x, G =
  2)$parameters$mean[1]` of the mclust package for the cell's values x. `mixture2_first_mean`
  returns that number. Its rules were established by calling mclust's documented functions
  (`Mclust`, `me`, `mstep`, `estep`, `emControl`) on cells of the HIV sample and comparing, not
  from the package's source: the EM starts from the classification that puts the lowest floor(n
  / 2) values in the first component; an iteration is an M-step followed by an E-step; it stops
  when the log likelihood changes by less than 1e-5 relative to 1 + |log likelihood|; the
  reported parameters are those of the last M-step, or of one more M-step when the weights of
  the last E-step move the mixing proportions by more than the square root of the machine
  epsilon (sum of squares over the two components); the fit is made with equal and with unequal
  variances and the one with the higher BIC is taken; the mean is that of the first component.
  With `suite` the background mean is the lower mean of the suite's own two-component fit
  (unequal variances, another start and stopping rule), which differs from mclust's by 2e-4 in
  the median and up to 0.04.
- `--dsb-empty-droplets not-kept`: which raw barcodes are background. By default the empty
  droplets are the raw barcodes that are not cells of the input and have a protein library size
  in `--dsb-empty-log10`. The reference chain takes every barcode in that range that is not a
  cell after its QC, so an input cell that the filter or the doublet step removes is background
  when its protein library size is in the range (743 of 73,378 barcodes on the HIV sample, seed
  1). With `not-kept` such cells are added to the empty droplets when they are removed. This is
  the chain's choice of background, not a rule of the dsb package. It applies to one raw matrix
  (`--protein-raw-mex`); with a samplesheet of captures the background stays `not-called`.
- `--protein-pca-start r` and `--protein-pca-extra-work 7`: as for RNA (`--rna-pca-start`,
  `--rna-pca-extra-work`), the decomposition starts from the vector R draws in `RunPCA(seed.use
  = --seed)`, one normal per protein of the decomposition in their order, and works in the
  components plus 7 dimensions, as R's irlba does. By default the start is drawn from a seed
  derived from `--seed` by the suite's generator.

The regression that removes the component from each protein was already dsb's (the values minus
the slope times the centred component). The sign of the component does not enter the values;
the suite orients it to rise with the background mean.

Against the reference chain on the HIV sample (dsb 2.0.1, mclust 6.1.2, Seurat 5.3.0; 165
proteins, nine isotype controls, 73,378 empty droplets), same seed, the chain's kept cells given
through `--cells`, all compatibility values:

| | normalized values: largest difference, lowest per-protein r | protein embedding (30 components): largest coordinate difference | cells with another protein neighbour list | protein graph: edges in one only | protein clusters |
|---|---|---|---|---|---|
| seed 1, defaults (suite `bab77e5`) | 16.7, 0.904 | lowest canonical correlation 0.9275 | 6,075 of 6,859 | 96,453 | ARI 0.685 |
| seed 2, defaults (suite `bab77e5`) | 17.4, 0.892 | lowest canonical correlation 0.9252 | 6,059 of 6,853 | 96,731 | ARI 0.622 |
| seed 1, `--protein-compat dsb` | 3.0e-6, 1.000 | 1.9e-6 | 0 | 0 | the chain's partition |
| seed 2, `--protein-compat dsb` | 3.2e-6, 1.000 | 1.9e-6 | 0 | 0 | the chain's partition |

The object holds the normalized values in single precision, which is the size of the remaining
difference in the values; the technical component of every cell is dsb's to 3e-9 (one cell of
each run takes the model with equal variances). With the protein steps equal, the modality
weights (to 3e-7), the joint graph and the joint clusters are the chain's in both seeds when the
chain's RNA clusters are given as peak groups. With only its kept cells given, seed 2 is the
chain's at every stage from the cells through the joint clusters, and its marker tables then
have the chain's rows and P values; in seed 1 the RNA neighbour lists differ for 606 cells on an
RNA embedding that is equal to 1e-6, and the stages that read the RNA clusters differ.

From the cells before QC (8,123 cells, DoubletFinder caller, `--qc-compat signac`, all values):
the filter and the doublet step remove 1,264 and 1,270 cells, 743 and 748 of them join the empty
droplets (73,378 and 73,383, the chain's numbers), and the protein values, embedding, neighbour
lists and clusters are the chain's in both seeds. Seed 2 is then the chain's at every stage from
the cells before QC through the joint clusters and the marker tables; seed 1 differs where the
RNA neighbour lists do.

On constructed counts (60 proteins, four isotype controls, 300 cells, 1,500 empty droplets; test
`protein_compat`) the values are dsb's to 2e-6, the technical component to 1e-9, and the ten
components of the embedding are `RunPCA`'s to 4e-6, including the last, which `RunPCA` itself
leaves 7e-4 from the full decomposition. With dsb's scaling and the suite's own background mean
the values are 0.06 from dsb's; by default 1.4.

Not reproduced, and written to the run record with the value (`protein_compat_not_reproduced`):
the background of a samplesheet of captures, which stays the barcodes that are not input cells;
proteins whose background has no spread, which the chain leaves out
before dsb (none on the HIV sample); a cell whose values admit no mixture fit, which takes the
suite's own fit and is counted in the record (none on the HIV sample); the iterations of R's
irlba beyond the start vector and the working dimension; and the sign of each component.

Record: `params.resolved.protein_compat`, `dsb_technical_scale`, `dsb_background`,
`protein_pca_start`, `protein_pca_extra_work`, `protein_compat_reference` and
`protein_compat_not_reproduced`, written when one of the options is given, with
`dsb_empty_droplets`; `results.protein.normalization.technical_component_columns`,
`background_mean` and the two counts of cells; `results.protein.empty_droplets_from_removed_cells`
and the rule as applied; `results.protein.pca.start_vector` and `extra_work`.

## Feature selection

- **RNA (`vst`):** on raw counts; per gene mean and variance; loess (degree 2, span 0.3, tricube
  weights, evaluated directly at every gene) of log10 variance on log10 mean over genes with
  non-zero variance; counts clipped at mean + sqrt(n_cells) x expected sd; the standardized
  variance ranks genes; top 2,000. This is the Seurat v3 "vst" procedure (scanpy's
  `flavor='seurat_v3'`).
  **What differs from Seurat, and where.** Seurat's `FindVariableFeatures` calls R's `loess` with
  its default surface, which does not evaluate the regression at every gene: it evaluates it at
  the cuts of a k-d tree over log10 mean (about 30 points for 27,000 genes) and interpolates
  between them. Means and variances are the same in the two tools. The expected variance is the
  same to 0.1% for genes below 0.3 counts per cell and to 1.1% below one count per cell, where
  neighbouring cuts are close. Above one count per cell few genes lie between two cuts and it
  differs: by 1 to 3% (median; up to 7%) between 1 and 3 counts per cell and by 7 to 9% above
  3 (the direct value is the higher one on the PBMC cells of the reference chain and the lower
  one on the CAT-ATAC cells). So the genes whose rank changes are the high-mean genes. Of the top
  500, 492 are shared on PBMC and 488 on CAT-ATAC; the 8 and 12 genes that cross the cut-off
  because their own score changed all have a mean above one count per cell, and the genes they
  displace are the ones that stood next to the cut-off, of any mean. `--rna-hvg-fit
  interpolated` (below) evaluates the fit as R does and returns Seurat's genes.
- **RNA, `--rna-hvg-fit interpolated`:** the same regression evaluated as R's `loess` evaluates
  it by default (`surface = "interpolate"`, `cell = 0.2`), with the sums of Seurat's
  `FindVariableFeatures`. The range of log10 mean, widened by 0.5% at each end, is cut at the
  median, and each part again, until no part holds more than `floor(n x span x 0.2)` genes; a cut
  is never placed inside a run of genes with the same mean (it goes to the nearer end of the run,
  and after the run when both ends are equally far). The local quadratic regression gives a value
  and a slope at each cut and at the two ends, and a cubic Hermite polynomial between
  neighbouring cuts gives the expected variance of each gene. The variance sums the squared
  deviations of the non-zero counts and adds `mean^2 x (cells without counts)`; the standardized
  variance sums `min(sqrt(n), (count - mean) / sd)^2` over the cells in their order and adds the
  term of the cells without counts; genes without counts are left out; equal standardized
  variances keep the input order. These are Seurat 5.3.0's rules (MIT; read). R's `loess` was
  used as a black box: the function was written from the published description of the method
  and checked against the fitted values and the tree R returns (`validation/rna_compat/`).
  One implementation serves this option and the DoubletFinder caller (`hvg_vst_seurat`).
- **ATAC (`count-quantile`):** peaks whose total count is at least the 5% quantile of peak totals
  (Signac `FindTopFeatures(min.cutoff = 'q5')`). Flags: `min-count`, `top-n` (SnapATAC2's rule:
  drop the top and bottom 0.5% by count, keep the n most accessible), `all`.

## Doublets (predicted doublets removed across modalities)

**Default: `--doublets iterative-xgb` with five averaged runs (`--doublet-runs 5`).** It is
the default of `run`, and so of `multiomics count`, which runs the analysis stage with these
defaults. `--doublets scrublet` selects the earlier default and gives its calls; `supplied`
and `none` are unchanged. Why this default: a single run's calls depend on the seed, and
with five averaged runs the calls overlap between seeds above 0.90 on every input measured,
without lower precision or recall than a single run (table below).

- The method scores RNA counts. An input without an RNA modality is not scored by another
  method: the run stops after loading the inputs and names `--doublets scrublet` (ATAC
  scores, flags only) and `--doublets none`. `--doublet-modality atac` and
  `--doublet-threshold gmm|minimum` belong to Scrublet and need `--doublets scrublet`.
- It needs the XGBoost build option (`MSA_WITH_XGBOOST`, on by default). A build without it
  does not fall back to another method: `run` stops before reading any input and names
  `--doublets scrublet`.
- A capture with fewer than 100 cells is not scored. Its cells are kept, with class
  `unscored` and a NaN score, and none is removed. The record gives `n_unscored_cells`,
  `n_unscored_captures` and each such capture under `per_capture`, and the log says so.
- A called cell with no RNA counts is not scored, and the run continues. The cell is kept,
  with class `unscored` and a NaN score, and is not removed as a doublet. It takes no part
  in scoring the other cells, in any of the averaged runs: it is not a training cell, not a
  parent of an artificial doublet and not in the threshold rule. The other cells get the
  scores and calls of a run on the same input without that cell, at the same expected
  doublet rate. The automatic rate still follows the number of cells called in the capture,
  which includes cells with no RNA counts. A capture left with fewer than 100 cells that
  have counts is not scored, as above. The record gives `n_unscored_zero_count_cells`, in
  total and for each capture; `n_unscored_cells` includes these cells; the log has one line
  for them.
- Counts must be finite, non-negative integers; otherwise the run stops. It also stops when
  a cell has counts but none in the genes selected for scoring (`cell has zero depth among
  selected doublet genes`).

`iterative-xgb` is an independent implementation of the published
scDblFinder strategy (Germain et al., F1000Research 2022), with native XGBoost 1.7.6.
No scDblFinder source or R/Python runtime is linked. The exact specification and
development revisions are in
[`NATIVE_GEX_DOUBLETS_20260927.md`](../docs/contracts/NATIVE_GEX_DOUBLETS_20260927.md).

- GEX is scored per capture before QC by default; removal follows the usual QC
  filters. `--doublet-stage post-qc` supports matched comparisons. Capture labels
  come from `--doublet-sample-key obs:COLUMN`, otherwise the sample sheet, input
  `obs['sample']`, the batch key, or one capture. Use capture/well IDs, not donor
  hashes within a pooled capture. This grouping is independent of Harmony.
- The top 1,352 genes by counts define the normalization, simulation and predictor
  feature space. Artificial doublets are random distinct-parent count sums (75%)
  or Poisson half-sums (25%), with parents in the central 90% of selected-gene
  depth. Default simulation count is max(1,500, number of real cells).
- Joint centered, unscaled PCA (20 PCs) feeds exact nearest neighbours at multiple
  scales. Predictors include all simulated-neighbour fractions, the largest-k
  inverse-distance fraction, nearest distance, expression complexity, PCs and an independently
  specified coexpression-surprise score.
- Initialize training exclusions using the arithmetic mean of largest-k artificial
  fraction and the coexpression score's empirical CDF among real cells. Constant
  real coexpression falls back to the neighbour fraction. No reference calls or
  hashtags enter this calculation.
- Four passes of logistic boosted trees exclude predicted real doublets and
  low-scoring artificial doublets from subsequent training. Three-fold log-loss
  validation selects boosting rounds up to a 100-round cap. A native extension scores included cells
  with the fold model that held out their labels; excluded cells use the full
  model. This is not an exact emulation of the R package.
- The automatic threshold minimizes artificial false negatives, false positives
  among the remaining real training cells and deviation from the expected
  heterotypic rate interval. All real cells still count toward the rate term. Loading
  expectation uses cells before QC; uncertainty is 40% of that rate. The record
  gives all objective terms, selected features, seeds, folds' loss curves and
  training exclusions. `--doublet-threshold NUMBER` overrides the final decision.
- `--doublet-runs N` (default 5, at most 25) repeats the whole procedure N times per
  capture and averages each cell's score. Run 1 uses the capture's seed, so it is the
  single run; run k > 1 uses a seed derived from the capture's seed and k. The
  threshold rule is then applied once: to the averaged scores of the real cells, the
  artificial-doublet scores of every run, and the real cells that more than half of
  the runs kept in their last training set. The result is identical when repeated
  with the same seed and thread count. The record gives the number of runs, each
  run's seed, passes, threshold and call count, and the calls made from the averaged
  scores. `--doublet-runs 1` is the single-run method: its scores and calls are those
  of earlier versions, byte for byte.
- Why five runs. A single run's calls depend on the seed. On the matched inputs of the
  [seed-stability study](../validation/analysis_layer/DOUBLETS_SEED_STABILITY_20260927.md)
  (eight DOGMA-plex captures, an HIV sample and K562; three base seeds, so three pairs),
  the default is the smallest number of runs measured whose calls overlap between base
  seeds above 0.90 on every input, without lower precision or recall against the
  hashtag-inferred labels:

  | Runs | Captures, pooled | HIV | K562 | Precision, recall: captures | Precision, recall: HIV |
  |---:|---:|---:|---:|---:|---:|
  | 1 | 0.829 | 0.850 | 0.879 | 72.7%, 74.2% | 36.0%, 71.8% |
  | 3 | 0.895 | 0.891 | 0.923 | 73.7%, 74.6% | 37.1%, 72.8% |
  | 5 | 0.918 | 0.913 | 0.941 | 73.9%, 74.6% | 37.3%, 72.5% |

  The first three columns are the Jaccard overlap of the called sets, averaged over the
  pairs of base seeds. Three runs come to just under 0.90 on the captures and on HIV; five
  runs pass 0.90 on every input and on each of the eight captures (0.90 to 0.93). The
  scores' rank correlation between base seeds rises from 0.88, 0.75 and 0.89 with one run
  to 0.94, 0.87 and 0.95 with three and 0.96, 0.91 and 0.97 with five. Overlap with
  the saved scDblFinder seed-1 calls moves little (captures 0.73, 0.75 and 0.75 for one,
  three and five runs; HIV 0.71, 0.72 and 0.72): two scDblFinder seeds overlap each other
  at 0.82 and 0.75 in the study above. These are the inputs the method was developed
  on, not an independent cohort. Script:
  [`doublet_run_averaging.py`](../validation/analysis_layer/scripts/doublet_run_averaging.py);
  numbers: [`doublet_run_averaging.json`](../validation/analysis_layer/evidence/doublet_run_averaging.json).
- Captures with fewer than 100 cells, and cells with no RNA counts, remain explicitly
  `unscored`, with NaN scores. No scores are labelled calibrated biological
  probabilities. Old doublet annotations are replaced.
  `tables/cells_doublet_scoring.tsv` preserves every
  scored input cell; retained calls propagate through QC to all modalities.

For diagnostic operation on a single capture, use `op iterative-xgb --input F.h5ad
--out calls.tsv --diagnostics-prefix PREFIX`; the optional files contain predictors
and simulated parents/scores. With several runs (`--doublet-runs`, default 5 here too) they
describe the first run. `--cross-fit-scores no` and `--bootstrap no` are diagnostic ablations.
As in `run`, a cell with no counts is not scored and the other cells are scored without it:
its row has score `nan` and `False`, it is absent from the optional files, and the record
gives `n_unscored_zero_count_cells`. An input with fewer than 100 cells that have counts
stops, as an input with fewer than 100 cells does.
The bounded
comparison, second-seed checks and remaining dataset-specific differences are recorded in
[revision-5 validation](../validation/analysis_layer/NATIVE_DOUBLETS_FIXES_20260927.md).

Existing GEX classifications can be preserved with `--doublets supplied --doublet-calls FILE`.
The TSV accepts the production scDblFinder wrapper's `Barcode`, `Classification`, `Score`
columns (or `barcode`, `class`, `score`). Each post-QC barcode must occur exactly once;
labels must be `singlet` or `doublet`, scores finite in [0,1]. Labels determine removal:
scores are retained without re-thresholding or claiming they are calibrated probabilities.
Matching is exact, including any sample prefix. Extra rows from cells removed earlier are
counted in the run record, and the table's MD5 is always recorded. The `flag` action retains
all cells. Removal subsets all aligned modalities together. This input mode requires no R
runtime and does not rerun either scDblFinder or Scrublet.

### Capture selection in the R compatibility chain

The existing DoubletFinder implementation already scores separate captures in
sorted label order and writes scores and classes back to the original cell order.
`--doublet-compat doubletfinder` now selects `--doublet-sample-key auto-capture`:
use `obs['capture']` if it has multiple captures, otherwise the existing `auto`
selection (samplesheet, `obs['sample']`, batch key, or one capture). Missing capture
labels are errors. Explicit `--doublet-sample-key auto` or `obs:COLUMN` overrides
this choice. `--doublet-batch-mode pooled` still explicitly requests one call.

No second segmentation or seed algorithm is introduced. With multiple scoring
groups, each seed is `derive_seed(seed, "doubletfinder_" + capture) & 0x7fffffff`:
FNV-1a over the step name followed by the suite's splitmix64 mixing with the run
seed. A single scoring group uses the run seed unchanged. For run seed 1, the
existing rule yields DASA1 153713598, DASA2 594610681, DMSO1 59088371 and
DMSO2 1183152416, the R chain's capture seed table. The original cell and feature
order within each capture is retained, including score ties. The expected count,
annotation clustering, homotypic adjustment, sweep and pANN computation remain
the existing caller's. The default pre-QC call scores all input cells; QC precedes
doublet removal. The two grouping options are independent of each other and of
Harmony. Run records name the effective column, per-capture seeds and limits.

The constructed two-capture and downsample regression fixtures compare against
files written by the R chain's capture wrapper and its unchanged `filter_cells`
expression. The reference uses annotation `chrM`/`MT` gene IDs for mitochondrial
counts; the suite's existing `MT-`/`mt-` feature-name rule is unchanged. The fixture
annotation and symbols identify the same mitochondrial gene. These checks cover
capture grouping, calls, kept cells and limits; they do not establish equivalence
of those gene-identification rules on arbitrary annotations.

`--doublets scrublet` (the default before `iterative-xgb`) is implemented from Wolock et al.
(Cell Systems 2019); run within each sample when there is a batch
key. Simulated doublets: 2 x n_cells sums of the raw counts of random cell pairs. Score: from the
number of simulated doublets among each cell's k = round(0.5 sqrt(n) x (1 + n_sim / n)) nearest
neighbours, with Scrublet's formula (which uses the expected doublet rate below).

- RNA embedding: HVGs (vst, top 2,000, among genes with >= 3 counts in >= 3 cells; Scrublet itself
  uses V-scores), counts normalized to 10^6 per cell, z-scored by the observed cells, PCA (30
  components) fitted on observed cells, simulated doublets projected.
- ATAC embedding (with `--doublets scrublet`: `--doublet-modality atac`, or automatic without RNA; flagged, not removed, because
  peaks are already called): the selected peaks of observed and simulated cells are binarized and
  embedded together by the spectral method (15 components), as SnapATAC2 does.
- **Expected doublet rate (default `auto`):** 0.8% per 1,000 cells called in the sample before QC,
  clamped to 1-30% (10x Chromium's multiplet guideline; 9.5% for T1's 11,909 cells, 13-21% for a
  superloaded DOGMA-plex lane). Doublets form when droplets are loaded, so the count before QC is
  used, not the count passing QC (in DOGMA-plex lanes QC removes about 28% of cells, which would
  understate the rate by the same factor). It enters Scrublet's score and the plausibility check
  below.
- **Threshold (default `auto`):** a two-component Gaussian mixture (unequal variances, EM) is fitted
  to the simulated-doublet scores.
  1. If the components are separated (Ashman's D = sqrt(2)|m1 - m2| / sqrt(s1^2 + s2^2) >= 2), a
     cell is a doublet when the posterior of the high-score component is >= 0.5 (SnapATAC2's
     decision, doublet probability > 0.5).
  2. Otherwise Scrublet's rule is used: the minimum between the two modes of the simulated-score
     histogram (Otsu if it has no two modes).
  3. If the threshold implies an overall doublet rate (fraction called / fraction of simulated
     doublets above the threshold, Scrublet's estimate) above twice the expected rate, no doublets
     are called and a warning is recorded: the doublets are not separable (e.g. a homotypic cell line).
  `--doublet-threshold gmm|minimum|NUMBER` selects one rule. Ashman's D, both thresholds and
  their implied rates are recorded; the mixture posterior is reported per cell as
  `doublet_probability`.
- Why: T1 (all 11,909 ARC cells) showed the minimum rule fails on ATAC scores that are not bimodal
  (1 call); the mixture fixes that. CAT-ATAC DMSO1 (K562, one cell line) showed the unguarded mixture
  fails on homotypic data: it called 27% of cells, barely enriched for guide multiplets (odds ratio
  1.24); steps 1-3 prevent that. The evaluation across T1, K562, pbmc5k and colon is in
  `validation/analysis_layer/STATUS.md`.

### Scrublet package compatibility (RNA)

`--doublet-compat scrublet` selects the C++ implementation of Scrublet 0.2.3's
constructor and `scrub_doublets()` defaults. Explicit single options override the
preset. The default caller remains `iterative-xgb` with five runs. Without the new
options, `--doublets scrublet` uses the previous implementation described above.

The package first normalizes all genes to the mean observed library size and
selects genes above its V-score percentile, also requiring at least three
normalized counts in three cells. It adds raw counts from independent uniform
parent pairs, with replacement and self-pairs allowed. Selected genes are then
normalized to one million using full, original library totals. Observed means
and population variances scale both observed and simulated cells. PCA is fitted
only on observed cells. Both the Bayesian doublet score and its propagated
standard error follow the package. A call requires a score strictly above the
minimum between the two modes of the smoothed simulated-score histogram.

| Single option | Previous RNA setting | `scrublet` preset / package 0.2.3 |
|---|---|---|
| `--doublet-gene-filter` | `raw` | `normalized` |
| `--doublet-min-counts`, `--doublet-min-cells` | 3, 3 | 3, 3 |
| `--doublet-gene-selection` | `vst` | `vscore` |
| `--doublet-n-features` | 2000 | 2000, inactive with V-scores |
| `--doublet-vscore-percentile` | inactive | 85 |
| `--doublet-normalization-total` | 1000000 | 1000000 |
| `--doublet-log-transform` | `no` | `no` (optional log10(1+x)) |
| `--doublet-mean-center`, `--doublet-normalize-variance` | `yes`, `yes` | `yes`, `yes` |
| `--doublet-variance-ddof` | 1 | 0 |
| `--doublet-n-comps` | 30 | 30 |
| `--doublet-neighbors` | `auto`: round(0.5 sqrt(n)) | same formula |
| `--doublet-neighbor-rounding` | `half-away` | `half-even`, also for adjusted k |
| `--doublet-sim-ratio` | 2 | 2 |
| `--doublet-simulation-rounding` | `nearest` | `floor` |
| `--doublet-umi-subsampling` | 1 | 1 |
| `--doublet-rate` | `auto` from capture size | 0.1 |
| `--doublet-rate-stdev` | error not reported | 0.02 |
| `--doublet-threshold` | `auto` (mixture, minimum, plausibility guard) | `minimum` |
| `--doublet-threshold-fallback` | `otsu` | `none` |
| `--doublet-batch-mode` | `separate` | `pooled` (one package call) |
| `--doublet-min-sample-cells` | 100 | 0 (package has no skip rule) |
| `--doublet-stage` | `post-qc` | `pre-qc` (score supplied cells) |
| `--doublet-action` | `remove` | `flag` (package returns calls) |

The configured path uses double precision for normalized counts and scaling;
the old path retains its single-precision sparse intermediates. Parent sampling,
raw-count addition, full-library denominators and the score formula already
match the package's mathematical rules and have no alternate mode. The configured
path always reports the error estimate. It does not add a probability claim to
the minimum-rule score. When no threshold is found, scores and errors remain
available, `doublet_call_available` is false and `doublet_class` is `unclassified`;
these cells are retained. `--doublet-threshold-fallback otsu` explicitly enables
a suite extension.

The run record includes the resolved values and differences: native random
draws differ from NumPy, exact Euclidean neighbors replace Annoy's approximate
neighbors, ties may have different order, and IRLBA replaces ARPACK. Equal seeds
therefore do not imply equal parent pairs. The validation hook can instead accept
package parent pairs and export preprocessing, PCA, scores and errors. Parent
pair injection is confined to the test executable. ATAC-only scoring retains its
native spectral embedding and flag-only behavior; this RNA preset does not
reproduce an ATAC package method.

Scanpy 1.11.5's `sc.pp.scrublet` is a different preprocessing chain. Its expected
rate is 0.05. It removes genes detected in fewer than three cells and cells with
fewer than three detected genes, normalizes to the median library size, and uses
dispersion-based variable-gene selection on log1p data. It simulates from selected
raw genes and normalizes selected observed and simulated matrices to one million;
the optional log1p transformation precedes this final normalization. Its neighbor
backend is Scanpy's automatic choice (`use_approx_neighbors=None`), with explicit
approximate mode using PyNNDescent. It also supports per-batch calls. These changes
in filtering, selection, normalization order and neighbor handling require a
separate implementation, so there is no Scanpy compatibility value.

### DoubletFinder package compatibility (RNA)

`--doublets doubletfinder` selects the C++ DoubletFinder caller.
`--doublet-compat doubletfinder` selects the same method and defaults; an explicit
single option overrides a preset. It scores RNA before QC, separately per
capture, and removes predicted doublets after QC. `--doublet-action flag` retains
all cells. The default caller remains iterative-xgb with five internal runs.

The reference procedure uses DoubletFinder 2.0.6 (CC0) with Seurat 5.3.0. One run
draws artificial cells, sweeps neighborhood proportions, computes pANN and ranks
cells by pANN to call the expected number. Five independent seeds are validation
repeats, not an average within a call. scDblFinder remains a separate R reference
method and is not used by this implementation.

| Option | Default / reference setting |
|---|---|
| `--doublet-n-features` | 2000, vst on observed counts; quadratic interpolated loess |
| `--doublet-loess-span` | 0.3 |
| `--doublet-loess-arithmetic` | `native` for the released caller; compatibility selects `seurat5`, preserving initial gene and distance-partition order, classical QR/SVD and Hermite operations |
| `--doublet-normalization-total` | 10000, log1p(count / cell total × scale factor) |
| `--doublet-mean-center`, `--doublet-normalize-variance` | yes, yes; sample SD |
| `--doublet-scale-max` | 10, upper clipping only |
| `--doublet-scale-arithmetic` | `dense` for the released caller; compatibility selects `seurat`: nonzero sums in original cell order and analytic zero contributions |
| `--doublet-cell-order` | `input`, `barcodes`, or a file containing every initial input cell once; used for draws and distance/score ties |
| `--doublet-gene-order` | `input`, or a file containing every initial input gene once; used before VST ranking and for exact gene-score ties |
| `--doublet-n-comps` | 10; PCs weighted by singular values |
| `--doublet-pca-tolerance` | 1e-5, matching the R reference; separate 1e-10 precision controls on both sides |
| `--doublet-loess-cut` | `before`: the cut of the variable-gene fit the caller was released with; `after`: R's loess (see below) |
| `--doublet-pca-extra-work` | `auto`: the working subspace of the PCA has the larger of 7 and `--doublet-n-comps` dimensions beyond the components; R's irlba has 7 (see below) |
| `--doublet-pn` | 0.25 of merged real/artificial cells |
| `--doublet-pk` | `sweep`, or a supplied neighborhood fraction |
| `--doublet-sweep-pn` | 0.05, 0.10, 0.15, 0.20, 0.25, 0.30 |
| `--doublet-sweep-pk` | 0.0005, 0.001, 0.005, then 0.01 through 0.30 in steps of 0.01 |
| `--doublet-sweep-cells` | 10000; uniform subset without replacement above this |
| `--doublet-rate` | `auto`: 0.008 per 1000 upstream-called cells; no Scrublet rate clamp |
| `--doublet-expected-count` | `auto`, or an integer before homotypic adjustment |
| `--doublet-homotypic` | yes; multiply expected count by 1 − sum of squared cluster frequencies |
| `--doublet-homotypic-proportion` | `auto`, or a supplied fraction |
| `--doublet-cluster-k`, `--doublet-cluster-resolution` | 20, 0.8; exact Euclidean SNN, prune 1/15, Seurat Louvain |
| `--doublet-cluster-starts`, `--doublet-cluster-iterations` | 10, 10 |
| `--doublet-stage`, `--doublet-action` | pre-qc, remove |
| `--doublet-sample-key`, `--doublet-batch-mode` | auto, separate; pooled is an explicit override |
| `--seed` | R-compatible nonnegative integer, at most 2147483647; separately derived capture seeds are reduced to 31 bits |

Artificial counts are the arithmetic mean of two raw-count parents, independently
sampled with replacement. Normalization uses each artificial cell's resulting
library total. Scaling and PCA are fitted on the merged cells, using the original
observed-cell variable-feature list. The package recomputes another variable list
on merged counts but passes the original `ScaleData` command's features to both
scaling and PCA. Production skips this unused recomputation; validation exports
retain it for comparison. Scaled matrices remain double precision. The compatibility
value selects Seurat 5.3.0's MIT `FastSparseRowScale` accumulation: sum nonzero
values in cell order, and add the zero contribution after the nonzero squared
deviations. The released dense arithmetic remains an explicit option.

The DoubletFinder compatibility fit retains the initial gene sequence while
partitioning neighbors by squared distance. It equilibrates the weighted
quadratic columns and uses classical QR followed by the small SVD, then the
Hermite interpolation in that operation order. Its narrow numerical primitives
come from scikit-misc 0.5.2 (BSD-3-Clause with the additional AT&T permissive
LOESS notice); the one-dimensional tree/caller is native. Source symbols are
isolated. The objects use the existing BLAS/libc linkage and require no Python or R runtime or additional Fortran runtime.
The existing OpenBLAS dependency retains its own transitive runtime libraries. The build uses a Fortran compiler for these temporary
correctness primitives; the required pre-candidate inventory/removal includes
them. `--doublet-loess-arithmetic native` retains the released fit, and other
uses of the existing fitter retain their arithmetic. Last-place fit/rank
residuals are reported; equality of call sets is verified separately.

The small SVD's negligible-element test uses the rounded sum/subtraction with
a fixed 1e-15 relative stopping rule. This rule was established independently
from R 4.5.0's numerical-interface behavior on diagonal, nearly diagonal and
random small matrices, including stopping boundaries at several scales; no
R implementation source was read. Comparing the offdiagonal magnitude directly
changes that boundary. This is an algorithm setting; no comparison allowance
or rounding of fit values is applied.

Development checks on PBMC, HIV and CAT-ATAC, seeds 1–5, give identical
DoubletFinder calls, adjusted expected counts, 2,000-feature ranks and final
neighbor fractions in all 15 cases (Seurat 5.3.0, DoubletFinder 2.0.6, R 4.5.0;
one thread, Haswell). HIV and CAT-ATAC initial VST means, raw variances,
expected variances and standardized scores are binary exact across all 36,601
genes. The five detailed traces have byte-identical artificial parents and
scaled values after aligning gene identifiers; PCA coordinates differ by at
most 1.3e-11 after column-sign alignment. This does not claim binary PCA
identity or completed downstream agreement tables. The frozen pre-correction
results remain separate evidence of sensitivity to the disputed cell sets.

Initial cell and gene order are captured before filtering. Order files contain
input identifiers, never package scores, calls or a selected feature list.
Every input identifier must occur exactly once; duplicates, omissions and unknown
identifiers are errors. Filtering restricts each preserved order without sorting
it again. Each capture is scored in that order and its scores/calls are mapped
back to the loaded object's rows. Tables record the scoring cell/gene order and
initial positions; the per-capture record includes SHA-256 hashes of newline
separated scoring identifiers. `input` preserves the loaded object's order;
`barcodes` sorts cell identifiers by byte order. Changing an ordering parameter
can change parent draws and tied calls. PCA still uses the ranked variable-feature
list from the original `ScaleData` command, not the stored assay matrix row order.
Constant scaled genes are omitted from PCA, as in Seurat's `PrepDR`; a rare
variable gene can become absent in a sweep subset.

The reference's internal PCA resets its global random stream. Black-box checks
on the exported parents match a reset followed by one starting-vector normal
draw per retained PCA gene. The native caller uses an R-compatible
Mersenne-Twister / Inversion / Rejection stream for parent draws, subset sampling,
PCA starting vectors and singleton assignments. Seed initialization and draw
consumption are checked against public R APIs, without R implementation source.
Later pN sweeps share parent-draw prefixes; the stream resets again before final
simulation. Normal quantiles use Boost.Math and agree numerically with R's qnorm;
their final floating-point bits can differ. Uniform and sampled integer draws
match exactly in the recorded checks. Other native callers retain their RNGs.

pANN is the fraction of artificial cells among k exact Euclidean neighbors in
PC space, where k is the half-even-rounded merged cell count times pK. The first
sorted point is omitted as in the package; distance ties follow input index.
Neighbor scratch buffers are reused per worker. The required prefix is selected
by exact partitioning and then sorted by `(distance, input index)`; this gives
the same ordered neighbors as the earlier heap-based partial sort. Sparse
artificial-count storage is reserved before copying observed counts. These
storage and sorting changes do not alter random draws or numerical parameters.
The sweep uses a Gaussian binned density estimate, the package bimodality
coefficient, and mean BC divided by its sample variance across pN. The first
finite maximum in grid order selects pK. This is an automated choice where the
package workflow recommends reviewing the maxima. Invalid or degenerate sweeps
stop with an error; they do not silently choose another caller.

Expected counts and homotypic adjustment use half-even rounding. Calls are the
highest pANN values, with input-order score ties. An expected count of zero gives
zero calls. This explicitly guards the R package's `1:nExp` zero-count indexing
edge case in both reference and native paths.

R's IRLBA iteration path and exceptional random restarts are not reproduced.
The fit/cut/ranking residuals below describe `--doublet-loess-arithmetic native`,
the released fitter retained for explicit selection. Compatibility now selects
the classical operation order described above, including Seurat sparse scaling.
The independently implemented loess fit agrees numerically but does not reproduce
R's floating-point path. The fit is the function the run stage uses under
`--rna-hvg-fit interpolated` (`hvg_vst_seurat`), with one rule kept as the caller was
released: when the median of a cell of the interpolation tree lies in a run of genes with
the same mean and the two ends of the run are equally far, the caller cuts before the run and
R (and the run stage) after it. On the cells before QC the two rules give the same tree for
PBMC and different trees for CAT-ATAC, HIV and the CRISPRa data, where the expected variance
of genes near the affected cuts then differs from R's by up to about 5e-5 (relative). The
caller's rule is unchanged so that its calls are unchanged; `--doublet-loess-cut after` gives
R's rule. VST scores are ranked without rounding; exactly equal
scores retain input gene order, matching Seurat's ranking rule. A near tie can
become unequal (or vice versa) before sorting because of floating-point differences
in the expected variance and standardized variance. These differences can select a
different gene at the 2,000-feature cutoff. The deterministic checks retain these
as failures; importing reference features is a diagnostic hook, not production
behavior or a passed feature-selection check.
The [tie audit](../validation/doubletfinder_compat/TIE_AUDIT.md) checks the ranking
rule separately from generation of the scores being ranked.
The reference adapter forwards the chain seed to internal PCA calls and singleton
reassignment; the package and Seurat otherwise use fixed seeds there. Native
Louvain uses Seurat's MIT C++ optimizer, including its seeded restart stream;
singleton ties use the R-compatible sampler with the reference's reset policy.
Approximate PCA convergence can change a
neighbor at a close distance boundary, so deterministic precision controls are
reported separately from the R-default independent-seed comparison.
The default sweep grid preserves R `seq` arithmetic, including floating-point
values at half-integer neighborhood boundaries; decimal literals are not substituted.

**Historical annotation diagnosis with the released fit/scaling arithmetic.** The homotypic share
comes from the caller's own clustering of the observed cells (exact neighbours, Seurat's
Louvain at resolution 0.8). The stage writes those clusters to `tables/doublet_clusters.tsv`
(barcode, capture, cluster; empty when the share is given) and the variable genes of the step
in their order to `tables/doublet_features.tsv` (capture, rank, gene), so that the share can be
traced. Two single options set the caller's rules to R's. `--doublet-compat doubletfinder` sets
both, and with them `--doublet-cluster-knn annoy` (the neighbour search of `FindNeighbors` at
its defaults, for the annotation clusters); `--doublets doubletfinder` without the value leaves
the three at the rules the caller was released with (`before`, `auto`, `exact`):

- `--doublet-loess-cut after`: the cut rule of R's loess in the variable-gene fit (the rule of
  the run stage, described above).
- `--doublet-pca-extra-work 7`: the working dimension of R's irlba in the caller's PCA (the
  components plus 7; the caller's own is the components plus the larger of 7 and their
  number, 20 dimensions for 10 components).

On CAT-ATAC from the cells before QC (12,223 cells) the caller's share differs from the
reference chain's (seed 1: 0.10716 against 0.10790; seed 2: 0.10683 against 0.10092). The
chain's steps were run again with their intermediates written out, and once more given the
caller's gene list, and compared rung by rung with the caller's own (its diagnostic
executable):

| quantity | as released | with the option named |
|---|---|---|
| mean and variance of each gene | bit for bit R's (36,601 genes) | |
| expected variance of the fit: largest relative difference from R | 5.4e-6 (6,877 genes between two cuts of the tree, means 0.060 to 0.57) | `--doublet-loess-cut after`: 1.3e-13 |
| the 2,000 variable genes: in both lists; positions that differ | 1,999; 381 | `--doublet-loess-cut after`: 1,999; 379 |
| PCA given the same 2,000 genes in the same order: largest difference from R, seeds 1 and 2 | 1.5e-4 and 2.5e-4 (the tenth component) | `--doublet-pca-extra-work 7`: 2.4e-12 and 1.4e-12 |
| annotation clusters given the same genes: ARI with R, seeds 1 and 2 | 0.832 and 0.857 | `--doublet-pca-extra-work 7`: 1 and 1 (the same partition) |
| homotypic share given the same genes, seeds 1 and 2 | 0.10716 and 0.10683 against R's 0.10449 and 0.10517 | `--doublet-pca-extra-work 7`: R's to ten digits |

The first quantity that differs is the expected variance of the fit, and it is a rule: the
cut of one cell of the tree. With R's rule the fit is R's to 1.3e-13. What then remains in the
gene list is the order of genes with tied standardized variances: of the 379 positions that
differ, 378 hold a gene whose value is within 1e-12 (relative) of its neighbour's in R's list,
and 329 are bit-equal to a neighbour there. The gene at the cut-off is one of two genes with
the same counts in different cells: R's two values are bit-equal and it takes the earlier
gene, the caller's differ in the last digit and it takes the later. This is the residual of
the variable-gene order described for the run stage; R's own order changes with its numerical
kernel, and it is not reproduced. Because the start vector of the PCA gives each gene the draw
of its position, the two gene lists give embeddings that differ by up to 0.21 of a coordinate,
other annotation clusters (ARI 0.89 and 0.70 with the chain's) and another share.

The second rule matters once the genes are the same: given the caller's gene list, Seurat's
own steps return the caller's PCA, clusters and share exactly when the caller's PCA works in
R's dimension, and other clusters (ARI 0.83 and 0.86) when it does not, the embeddings being
1.5e-4 apart in the last component. With both options the caller is therefore Seurat's
annotation step for the gene list it is given; on CAT-ATAC its share still differs from the
chain's because the gene list does. On constructed counts without tied genes (test
`doubletfinder_compat`) the genes, the clusters and the share are Seurat's with the options,
and the released rules give another partition.

In full runs from the cells before QC the gene order differs at tied genes in every sample
examined, and the two options then change the doublet step without making it the chain's
(same seed, every compatibility value, with and without the two options):

| | cells called by one tool only, as released | with the two options | homotypic share: as released / with the options / chain |
|---|---|---|---|
| CAT-ATAC, seeds 1 and 2 | 5 and 7 | 4 and 5 | 0.10716 / 0.10449 / 0.10790 and 0.10683 / 0.10517 / 0.10092 |
| HIV, seed 1 | 0 | 4 | 0.09868 / 0.09022 / 0.09868 |
| HIV, seed 2 | 0 | 0 | 0.10114 / 0.10114 / 0.10114 |
| PBMC, seeds 1 to 5 | 0, 0, 0, 3, 0 | 0, 0, 0, 3, 0 | unchanged by the options (seed 4: 0.10251 / 0.10251 / 0.11290) |

On HIV seed 1 the caller as released has the chain's clusters and share although 74 positions
of its gene order differ, and with R's working dimension it has other clusters. A
decomposition that stops at its tolerance in R's working dimension returns a last component
that depends on the start vector, and the start vector follows the gene order; in the wider
subspace the caller's last component is nearer the converged one, and it can be nearer R's than
the one R's rule gives from another gene order. The options are R's rules, and they reproduce
R where the gene list is R's; where it is not, they are not a step towards the chain's result.
The compatibility value sets them because they are what the R functions do; what is then not
reproduced from the cells before QC is the gene order, and the run record says so.

The method is RNA only. ATAC-only inputs require an existing ATAC-capable caller.
Existing iterative-xgb and legacy Scrublet paths are unchanged. Every resolved
parameter, selected pK, sweep statistic, expected count, homotypic fraction and
unreplicated behavior is recorded. Numerical records use the suite's existing
JSON precision; the validation probe exports full-precision statistics separately.

## Batch correction (Harmony algorithm; with a batch key)

Batch key: `sample` (default with a multi-sample samplesheet), an input obs column (`obs:COL`) or a
barcode table (`file:PATH`). Harmony is applied to each modality's embedding (RNA PCA, ATAC LSI,
protein PCA, and the first-pass tile LSI) before the kNN graphs, clustering, UMAP and WNN, so every
downstream result uses the corrected embedding; uncorrected embeddings are kept (`X_pca`, and
`X_pca_harmony` for the corrected one). Implemented from Korsunsky et al. (Nat Methods 2019): cosine-normalized PCs; soft k-means with
diversity penalty (K = min(n/30, 100), theta = 2, sigma = 0.1, blocks of 5% of cells in random
order); mixture-of-experts ridge correction per cluster (lambda = 1, intercept unpenalized);
iterate to relative objective change < 1e-4 (at most 10 rounds). The design matrix (intercept
plus one-hot batch) is sparse, so each cluster's ridge system is built from per-batch sums and the
correction of a cell is its soft assignment times its batch's coefficients: the same arithmetic as
the dense formulation at O(N K d) instead of O(N K B d) per round. The GPL Harmony packages are
not used.

## Reduction

- **RNA PCA:** HVG shifted-log values, z-scored and clipped at +/-10 (Seurat `ScaleData` and
  scanpy `scale(max_value=10)` convention), re-centred, 50 components by IRLBA (seeded); embedding
  = U x D. The matrix is never densified: centring and scaling are implicit, an upper clip
  replaces stored values above mean + 10 sd, and zeros would need clipping only for a gene whose
  mean exceeds 10 sd (then a dense path is used). `--rna-pca-clip 0` turns clipping off.
  Centring again after the clip (`--rna-pca-center yes`, the default) is what scanpy does: its
  `pca` centres the matrix it is given. Seurat does not: `RunPCA` with its default `approx =
  TRUE` hands the clipped matrix of `ScaleData` to the decomposition as it is, so a gene with
  clipped values keeps a small negative mean (`--rna-pca-center no`; see the next section).
  (Changed 2026-09-26 from no clipping after the T1 comparison; see
  `validation/analysis_layer/STATUS.md`.)
- **ATAC LSI (default):** truncated SVD (IRLBA, 50 components) of the TF-IDF matrix of the
  selected peaks, not centred; components whose Pearson |r| with log(cell peak counts) is >= 0.5
  are dropped (on T1 this is component 1, r = 0.98); kept components are standardized to mean 0,
  sd 1 (as Signac `RunSVD`). The decomposition works in a subspace of the components plus the
  larger of 7 and the number of components (`--atac-lsi-extra-work auto`) and starts from a vector
  drawn from `--seed` by the suite's generator (`--atac-lsi-start suite`); `--atac-compat signac`
  sets Signac's working dimension and R's start vector (see below).
- **Spectral (flag):** SnapATAC2's formulation: counts weighted by IDF `ln(n / cells_with_feature)`,
  rows L2-normalized, cosine similarity S without self-similarity; leading eigenvectors of
  `D^-1/2 (S - I) D^-1/2` computed matrix-free by randomized subspace iteration (seeded), weighted
  by sqrt(eigenvalue).
- **Protein PCA:** centred normalized values of non-isotype proteins, up to 30 components.

### RNA variable genes and PCA as Seurat 5 runs them (`--rna-compat seurat5`)

A compatibility value sets five single options to what Seurat 5.3.0 does in
`FindVariableFeatures(selection.method = "vst")`, `ScaleData(scale.max = 10)` and `RunPCA`
(default `none`). Each single option can be given by itself, and a given option overrides the
value the compatibility setting would choose. The value also sets `--rna-norm shifted-log`,
`--rna-target-sum 10000` (`scale.factor`), `--rna-hvg vst`, `--rna-n-hvg 2000` (`nfeatures`),
`--rna-pca-clip 10` (`scale.max`), `--rna-reduction pca` and `--rna-n-pcs 50` (`npcs`): these
are this command's defaults too, and a specification with other numbers has to state them
beside the value. What Seurat does was read from its
source (MIT). R's `loess` and the irlba package it calls were used as black boxes: their
documented arguments and what they return.

| option | default | with `--rna-compat seurat5` |
|---|---|---|
| `--rna-hvg-fit` | `direct` | `interpolated` |
| `--rna-pca-center` | `yes` | `no` |
| `--rna-pca-start` | `suite` | `r` |
| `--rna-pca-extra-work` | `auto` | 7 |
| `--rna-pca-precision` | `single` | `double` |

- **`--rna-pca-precision double`:** `ScaleData` and `RunPCA` work on the double-precision
  values of the data layer. With `double` the shifted-log values are scaled, clipped and
  decomposed before they are rounded to single precision; the object still holds the values
  and the embedding in single precision.
- **`--rna-hvg-fit interpolated`:** see Feature selection. Seurat's genes, in Seurat's order
  except among genes whose standardized variances agree to the last digits.
- **`--rna-pca-center no`:** `ScaleData` subtracts each gene's mean, divides by its standard
  deviation (n - 1) and replaces values above `scale.max` by it; `RunPCA(approx = TRUE)`
  decomposes that matrix without centring it again, and the embedding is U x D. After the clip a
  gene with clipped values has a negative mean: on the PBMC cells of the reference chain 1,413
  values of 212 of the 500 genes are at the limit and the largest gene mean is 0.024 in absolute
  value. Centring again moves a coordinate by up to 0.027 there (0.25 on the CAT-ATAC cells),
  where the first component has a standard deviation of 6.2. (`RunPCA(approx = FALSE)` is another
  procedure: it calls `prcomp`, which centres.)
- **`--rna-pca-start r`:** `RunPCA` calls `set.seed(seed.use)` and the iterative decomposition
  then draws its first vector from R's generator: one normal per gene of its matrix, whose genes
  stand in the order of the variable genes (decreasing standardized variance). The option draws
  that vector for `seed.use = --seed` with the R-compatible stream of the DoubletFinder caller
  (Mersenne-Twister, inversion) and assigns it gene by gene. `--seed` must be below 2^31.
  Seurat's own default is `seed.use = 42`.
- **`--rna-pca-extra-work 7`:** the iterative decomposition works in a subspace of `--rna-n-pcs`
  plus this many dimensions. The vendored library takes the larger of 7 and the number of
  components (`auto`); R's irlba takes 7 (its documented default `work = nv + 7`).

The start vector and the working dimension matter together. Both tools stop the decomposition
at a tolerance of 1e-5, which leaves the last component short of convergence: on the PBMC cells
`RunPCA` is 3.9e-4 from R's own `svd` of the same matrix in a coordinate of the last component
(below 1e-8 in the first eight components), and seeds 1 and 2 differ from seed 0 by 1.3e-3
and 1.0e-3 there. From another start, or from R's start in a larger working subspace, the suite's
last component is as far from Seurat's as that (6.5e-4 to 9.4e-4 for seed 0). From R's start in
R's working dimension the suite takes the same number of restarts as R's irlba for each of
eleven seeds (5 to 7) and its last component is within 2.6e-5 to 6.3e-4 of Seurat's (2.6e-5 for
seed 0; 4.9e-6 on CAT-ATAC). The rest is not reproduced: the two implementations follow the same
method and differ in how an iteration is carried out. For scale, the two code paths of R's
irlba itself (`fastpath` on, the default, and off) differ from each other by 2.4e-4 to 1.6e-3
in that component on the same matrix and start.

Checked against Seurat 5.3.0 on the cells the reference chain kept (same counts, same cells;
500 genes and 10 components as the chain runs, and 2,000 genes):

| | PBMC (2,811 cells) | CAT-ATAC (10,705) | HIV (6,614) |
|---|---|---|---|
| variable genes shared, of 500: default | 492 | 488 | 500 |
| with `--rna-hvg-fit interpolated` | 500 | 500 | 500 |
| of these at Seurat's position | 494 | 420 | 500 |
| variable genes shared, of 2,000 | 2,000 | 1,999 | 2,000 |
| of these at Seurat's position | 1,737 | 1,658 | 1,906 |
| standardized variance, largest relative difference | 3.3e-13 | 2.1e-13 | 2.3e-13 |

Means and variances are equal to Seurat's bit for bit. Every position that differs is between
genes whose standardized variances in Seurat agree to 1e-12 (genes with the same counts in
different cells); the one gene of 2,000 that differs on CAT-ATAC is one of such a pair at the
cut-off. Their order depends on the last bits of the fitted values, which agree with R's `loess`
to 4.5e-14 to 7.2e-14 (relative) and not bit for bit.

| RNA embedding against `RunPCA(seed.use = 0)`, same cells | PBMC: largest coordinate difference | cells whose 14 nearest neighbours differ | CAT-ATAC: largest coordinate difference | cells whose 14 nearest neighbours differ |
|---|---|---|---|---|
| defaults | 4.8 (other genes) | 2,719 of 2,811 | 11.7 | 10,658 of 10,705 |
| `--rna-hvg-fit interpolated` | 0.027 | 39 | 0.25 | 386 |
| and `--rna-pca-center no` | 6.5e-4, last component | 0 | 2.0e-4 | 4 |
| `--rna-compat seurat5` (all four) | 2.6e-5, last component | 0 | 4.9e-6 | 0 |

From the third row on, components 1 to 9 agree to 2e-6 for seed 0 (the stored embedding is
single precision); with the compatibility value and seeds 0 to 10 on PBMC they agree to 2e-6 in
eight seeds and to 1.5e-5 in the others. Neighbours here are the exact 14 nearest in the stored
embedding.

With `--cluster-compat seurat5` as well, the RNA neighbour graph and the RNA clusters were
compared with the chain's `FindNeighbors` and `FindClusters(algorithm = 4)` for the same seed
(`RunPCA(seed.use = s)`, `random.seed = s`; PBMC, seeds 1 to 10):

| PBMC, ten seeds a side | neighbour graph equal to Seurat's | ARI, same seed: mean (min to max) | identical partitions | ARI, all 100 pairs |
|---|---|---|---|---|
| `--cluster-compat seurat5` only | 0 of 10 | 0.729 (0.648 to 0.831) | 0 | 0.745 |
| with `--rna-hvg-fit interpolated --rna-pca-center no` | 0 of 10 | 0.873 (0.728 to 0.957) | 0 | 0.859 |
| with `--rna-compat seurat5` | 4 of 10 | 0.919 (0.818 to 1.000) | 4 | 0.849 |
| Seurat against Seurat, two seeds (45 pairs) | | | | 0.829 (0.712 to 0.949) |

Where the graph is equal the partition is equal (seeds 1, 4, 5, 10; also seed 0, and seed 0 on
CAT-ATAC). Where it is not, 528 to 1,920 of about 86,500 edges differ although at most two cells
have another set of exact nearest neighbours: Seurat's neighbour search is approximate (annoy),
its trees are built from the coordinates, and a difference of 1e-4 in the last component is
enough to build some of them differently.

In a whole run stage on the chain's PBMC cells with the four compatibility values (`--rna-compat
seurat5 --cluster-compat seurat5 --joint-compat seurat5 --peak-compat signac`, seed 0, 12
threads) the RNA embedding, graph and clusters are those of the RNA steps run alone, the RNA
clusters are the chain's, and the peaks called from them are the chain's (53,607 of 53,607
intervals); the joint clusters have an ARI of 0.959 with the chain's.

Not reproduced, and written to the run record with the value (`rna_compat_not_reproduced`):
the order of variable genes with equal counts in different cells; the iterations of R's irlba
beyond the start and the working dimension (the last component, as above); double precision of
the normalized values (the suite holds them in single precision; a trial that ran the
decomposition on double-precision values left the differences of the last component as they
were); the sign of a component (the suite makes
the largest loading positive); and the lower clip the suite applies to a gene whose mean is more
than `--rna-pca-clip` standard deviations above zero (Seurat clips from above only; no gene of
the three datasets is such a gene, and the record of the embedding names the dense path when
one is).

### ATAC LSI as Signac's `RunSVD` runs it (`--atac-compat signac`)

Signac's `RunSVD` (1.15.0) calls R's irlba on the TF-IDF matrix of the kept peaks with `nv = n`
components, a working dimension of three times that number (`irlba.work = n * 3`) and a
tolerance of 1e-5, and standardizes each column of U to mean 0 and sd 1
(`scale.embeddings = TRUE`). The suite's decomposition is the same algorithm (the vendored
C++ irlba library) at the same tolerance, and by default it works in the components plus the
larger of 7 and their number: 20 dimensions for 10 components, where `RunSVD` uses 30. Both
stop when their tolerance is met, so in the smaller subspace the last component is further from
the converged vector.

| option | default | with `--atac-compat signac` |
|---|---|---|
| `--atac-lsi-extra-work` | `auto`: the larger of 7 and `--atac-n-comps` | twice `--atac-n-comps` |
| `--atac-lsi-start` | `suite`: drawn from `--seed` by the suite's generator | `r`: the vector R draws in `RunSVD` after `set.seed(--seed)` |
| `--atac-lsi-precision` | `single`: the TF-IDF values as the object holds them | `double`: the same values before they are rounded to single precision |
| `--atac-features`, `--atac-feature-value` | `count-quantile`, 0.05 | `count-percentile`, 0.05: the rule of `FindTopFeatures(min.cutoff = "q5")` |
| `--atac-n-comps` | 50 | 50 (`RunSVD(n = 50)`) |
| `--atac-lsi-drop-first` | `rule` | 1: the vignette's `dims = 2:n` (no default exists) |

`--atac-lsi-extra-work N` is the number of dimensions of the working subspace beyond
`--atac-n-comps` and can be given by itself; a given value overrides the compatibility value.
`--atac-lsi-start` can be given by itself likewise.

**The start vector (`--atac-lsi-start r`).** `RunSVD` has no seed argument: R's irlba draws
its start from the session's generator, one normal per column of the matrix it is given, and
the reference chain calls `set.seed(seed)` right before `RunSVD`. The columns are the kept
peaks in the order of `VariableFeatures`, which `FindTopFeatures` leaves by decreasing count,
peaks with the same count in the order of the rows of the peak matrix (R's `order` keeps equal
values in their order). With `r` the suite draws the same normals (the R-compatible stream of
the DoubletFinder caller, seeded with `--seed`, which must be below 2^31) and gives each kept
peak the draw of its place in that order. Most kept peaks share their count with another peak
(68,984 of 70,143 in a CAT-ATAC run), so the order of the matrix rows decides which peak gets
which draw. It is the order of the peak set that `CallPeaks` returns for groups, which is not
the suite's order of sequences:

- `CallPeaks` reads each group's peak file with `makeGRangesFromDataFrame`, which orders the
  sequences of that group as `GenomeInfoDb::rankSeqlevels` ranks them, joins the groups in the
  order in which they first appear among the cells, and reduces. The rows are therefore sorted
  by sequence, then start, with the sequences in this order: those with a call in the first
  group, ranked; then those that only a later group has, group by group.
- The ranking of sequence names was established from the documented calls on names of these
  forms, not from the package's source (`validation/atac_compat/export_seqlevel_order.R`, unit
  case `sequence_names_rank_as_r_ranks_them`): `chr1`, `chr2`, ... by number, `chrX`, `chrY`,
  `chrM`, `chrMT`; then `chr<number>_<suffix>`, names beginning `chrX` or `chrY`, `chrUn`,
  `chrM`, other `chr` names; then names beginning with `W`, `Z`, `X`, `Y`, `M` (GENCODE's
  `MU...` and `ML...` scaffolds); then every other name (`GL...`, `KI...`, `JH...`); within a
  class in byte order. Names without the prefix that are a number, `X`, `Y`, `M` or `MT` rank
  as the chromosomes do. Names of other forms (Roman numerals, a number followed by letters)
  are not covered: they fall in the last classes in byte order.
- When the peaks are not called by groups in the run (a supplied peak set or peak matrix), the
  order of the matrix given is used for equal counts, and the record says so.

A zero-count peak that `FindTopFeatures` keeps at quantile 0 comes after every peak with
counts, so the draws of the peaks kept here do not depend on such peaks. The record names the
first five peaks of the order and their draws (`results.atac.reduction.start_vector_first_peaks`,
`start_vector_first_values`), which are `set.seed(seed); rnorm(5)`.
`--atac-norm`, `--atac-features`, `--atac-n-comps` and `--lsi-depth-cor-max` keep their values;
the defaults of the first two are `RunTFIDF(method = 1, scale.factor = 10000)` and
`FindTopFeatures(min.cutoff = "q5")`. The default (`--atac-compat none`) is unchanged.

Against the reference chain's runs of 13 October (Signac 1.15.0, `RunSVD(n = 10)` after
`set.seed(seed)`), same seed, in the run stage itself with the chain's cells and RNA clusters as
inputs (`--cells`, `--peak-groups file:`) and `--peak-compat signac --atac-compat signac`
together with the Seurat values for RNA, clusters and the joint analysis:

| | LSI: largest coordinate difference, any retained component | cells with another ATAC neighbour list | ATAC graph: edges in one only | ATAC clusters equal |
|---|---|---|---|---|
| PBMC, seeds 1 to 5, `auto` (suite `bab77e5`) | 3.0e-3 to 1.0e-2 (the last component) | 57 to 68 of 2,888 | 328 to 434 of 78,000 | 1 of 5 |
| PBMC, seeds 1 to 5, `--atac-compat signac` | 9.4e-7 to 3.5e-6 | 0 | 0 | 5 of 5 |
| HIV, seeds 1 and 2, `auto` (suite `bab77e5`) | 1.5e-5 and 1.9e-5 | 1 and 435 of 6,859 | 8 and 3,457 | 0 of 2 |
| HIV, seeds 1 and 2, `--atac-compat signac` | 2.4e-7 and 2.5e-7 | 0 | 0 | 2 of 2 |

The rows above are runs with the suite's own start vector (`--atac-lsi-start suite`, what
`--atac-compat signac` was before it set the start). With R's start, against the chain's runs
with DoubletFinder of 13 October, same seed, the chain's cells, RNA clusters and joint clusters
as inputs:

| | LSI: largest coordinate difference, any retained component | cells with another ATAC neighbour list | ATAC graph: edges in one only | ATAC clusters equal |
|---|---|---|---|---|
| CAT-ATAC, seeds 1 and 2, suite's start (suite `b7f80e5`) | 1.2e-6 and 5.0e-7 | 1,132 of 11,083 and 0 of 11,078 | 9,142 and 0 | 1 of 2 (ARI 0.854 in seed 1) |
| CAT-ATAC, seeds 1 and 2, `--atac-lsi-start r` | 5.0e-7 and 5.0e-7 | 0 and 0 | 0 and 0 | 2 of 2 |
| HIV, seeds 1 and 2, `--atac-lsi-start r` | 2.4e-7 and 2.5e-7 | 0 and 0 | 0 and 0 | 2 of 2 |
| PBMC, seeds 1, 2, 3 and 5, `--atac-lsi-start r` (3 and 5: the kept cells only) | 9.4e-7 to 3.5e-6 | 0 | 0 | 4 of 4 |

In CAT-ATAC seed 1 the two starts give embeddings that differ by about 1e-6, and the
approximate neighbour search then returned other lists for a tenth of the cells; from R's start
the lists are the chain's. With only the chain's kept cells given, PBMC seeds 3 and 5 and HIV
seed 2 remain the chain's at every stage through the marker tables.

The embedding is held in single precision; a difference under 1e-5 of a standardized coordinate
after aligning the sign of each component is counted as equal. With only the chain's kept cells
given (everything else computed by the suite), the ATAC embedding, neighbour lists, graph and
clusters are the chain's for the same seed wherever the RNA clusters, which are the groups of
the peak calling, are the chain's: PBMC seeds 3 and 5 and HIV seed 2. In those two PBMC seeds
the modality weights (to 4e-6), the joint graph and the joint clusters are the chain's as well.
In PBMC seeds 1, 2 and 4 the RNA embedding differs in its last component (1e-4 to 1.5e-3; the
order of variable genes with equal standardized variances, see above), and in HIV seed 1 the
RNA neighbour lists differ for 606 cells on an RNA embedding that is equal to 1e-6; what
follows then differs too.

On constructed counts (400 cells, 3,000 peaks, the tenth singular value 4% above the eleventh;
test `atac_compat`) the embedding with `--atac-compat signac` is within 3e-7 of `RunSVD`'s in
every component, and the default's last component is 1.8e-4 from it. R's irlba in its own
default working dimension (`n + 7`, `--atac-lsi-extra-work 7` here) is 8.5e-4 from the full
decomposition in that component; from R's start in that working dimension the suite returns
R's unconverged vector to 1.9e-6, and from its own start a vector 9.3e-4 from it.

Not reproduced, and written to the run record with the value (`atac_compat_not_reproduced`):
the order of peaks with equal counts when the peaks are not called by groups in the run, and
for sequence names of forms not listed above; double precision of the stored embedding (the
object holds it in single precision); the sign of a component; the
rule that leaves out components by their correlation with depth, which is this command's
(`RunSVD` keeps every component); and peaks without counts, which `FindTopFeatures` keeps when
the quantile is 0 and the suite never keeps (zero columns of the decomposed matrix).

**Precision of the TF-IDF values (`--atac-lsi-precision`).** The object holds the TF-IDF
values in single precision, and by default the decomposition reads them so. Signac's values
are doubles. With `double` the decomposition reads the values of the kept peaks as they are
before rounding (computed again in double precision from the counts, with the totals and
document frequencies of the whole matrix); the object and the embedding stay in single
precision. The cost is 8 bytes per stored entry of the kept peaks during the decomposition
(about 0.3 GB for the 36 million entries of a CAT-ATAC run). With ten components the two
precisions give the same neighbour lists in every run above. With 50 components (the
vignette settings: 2,000 variable genes, 50 components of each modality, `k.param = 20`,
resolution 0.8, `min.cutoff = "q0"`, components 2 to 50), PBMC, the chain's cells and
clusters as inputs:

| seed | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| LSI, largest coordinate difference, `single` | 1.3e-4 | 6.9e-5 | 1.7e-5 | 1.6e-5 | 1.6e-5 |
| LSI, largest coordinate difference, `double` | 1.9e-6 | 1.8e-6 | 1.4e-6 | 1.8e-6 | 1.9e-6 |
| cells with another ATAC neighbour list, `single` / `double` | 0 / 0 | 0 / 0 | 1 / 0 | 0 / 0 | 0 / 0 |

The differences under `single` were in middle components and equal what R's own
decomposition gives when its TF-IDF values are rounded to single precision.

**Components kept by position (`--atac-lsi-drop-first`).** By default a component is left
out when its correlation with log depth reaches `--lsi-depth-cor-max` (`rule`). The Signac
vignette keeps components by position instead, `dims = 2:n`. `--atac-lsi-drop-first N` keeps
every component after the first N whatever its correlation (N = 1 for the vignette, 0 keeps
all); the correlations are still recorded, and `--lsi-depth-cor-max` cannot be given with it.
`RunSVD` leaves the choice to its caller, so there is no default; `--atac-compat signac` sets
`--atac-lsi-drop-first 1`, the vignette's choice, and `--atac-lsi-drop-first rule` beside the
value gives the depth rule. In the runs so far the two rules keep the same components: the first
component is the one that follows depth (PBMC at the vignette settings, seed 1: r = 0.95
for the first and at most 0.24 for the 49 others), and a run with
`--atac-lsi-drop-first 1` has the embedding, graphs, clusters and tables of the run under
the rule, value for value. The record has `params.resolved.atac_lsi_drop_first` and
`results.atac.reduction.kept_by` when the option is given.

Record: `params.resolved.atac_compat`, `atac_lsi_extra_work`, `atac_lsi_start`,
`atac_lsi_precision`, `atac_compat_reference` and `atac_compat_not_reproduced`, written when
one of the four options is given; `results.atac.reduction.extra_work` when the working
dimension is not the default; `results.atac.reduction.values_precision` with `double`;
`results.atac.reduction.start_vector`, `start_vector_order`, `start_vector_first_peaks` and
`start_vector_first_values` with `--atac-lsi-start r`.

## Joint embedding: weighted nearest neighbours (default)

Implemented from Hao et al. (Cell 2021). Per modality embeddings (RNA PCA, ATAC LSI, protein PCA)
are L2-normalized per cell; kNN within each modality (k = 20, candidates k = 200); for each cell,
within- and cross-modality predictions are the mean embedding of its own-modality and
other-modality neighbours; affinity `exp(-max(d - d_1, 0) / (sigma - d_1))` with d_1 the distance
to the nearest neighbour and **sigma the mean distance to the k nearest neighbours** (a
simplification: Seurat uses a Jaccard-based choice of neighbours for the bandwidth); modality
weights are the softmax over modalities of within / (cross + 1e-4); the weighted affinity over the
union of candidates gives each cell's 20 nearest neighbours; the graph is the fuzzy union
`a + b - ab` of the two directed affinities. `--wnn-bandwidth`, `--wnn-scores`,
`--wnn-k-counts-self` and `--wnn-graph` select Seurat's rule for each of these four points, and
`--joint-compat seurat5` sets all four (see "Neighbours, clustering and the joint graph as
Seurat 5 runs them" below).

## Graph, clustering, embedding

- **kNN:** exact (vantage-point tree, knncolle) up to 100,000 cells, HNSW above (`--knn-method`).
  k = 15, self excluded (`--knn-k`; Seurat's `k.param` counts the cell itself, so `k.param` is
  `--knn-k` + 1). `--knn-method annoy` is Annoy's approximate search as Seurat calls it (see
  "Annoy neighbours" below); the two compatibility values set it.
- **Graph (default `fuzzy`):** UMAP fuzzy simplicial set (umappp; local connectivity 1, set union),
  the weights scanpy stores as `connectivities`. Flags: `snn` (Jaccard, prune 1/15, as Seurat),
  `knn` (unweighted, symmetrized).
- **Leiden (default):** attributed GVE-Leiden f741a40 static kernels with
  suite-owned CSR storage and the retained community-zero fix (original notices
  under `licenses/removed-gve-leiden-f741a40/`), weighted modularity with resolution 1.0 (RB
  configuration). The seed permutes the vertex visiting order; the serial path is deterministic
  and does not depend on `--threads` (`--cluster-parallel yes` uses the OpenMP path, which is
  not). Clusters are numbered by size.
- **Leiden, second engine (`--leiden-engine reference`; default `gve`):** the Leiden algorithm of
  the networkanalysis package of the algorithm's authors (CWTS, Leiden University; Java, MIT,
  release 1.3.0), translated to C++ (`third_party/cwts_networkanalysis/leiden_reference.hpp`,
  wrapper `src/leiden_reference.cpp`). One iteration: fast local moving from a queue in random
  order, in which a vertex goes to the neighbouring or an empty cluster with the largest gain;
  refinement inside each cluster, in which a vertex still alone joins a well-connected cluster
  drawn with probability proportional to exp(gain / 0.01); aggregation on the refinement, the
  non-refined clusters being the start of the next level; and so on until every vertex of a
  level is alone. 10 iterations, each from the previous result (the package's default and
  Seurat's `n.iter`). Same objective as the first engine: modularity with resolution, which the
  package expresses as the Constant Potts Model on vertex weights (the weight of a vertex is
  the weight of its edges, a self-edge counted once) with the resolution divided by the total
  vertex weight. Stored edges of weight zero are left out (they do not enter the objective, and
  the algorithm takes positive weights). One thread; one result per seed whatever `--threads`
  is; `--cluster-parallel yes` is refused and `--leiden-rounds` is not read. Applies to every
  Leiden clustering of the run, the joint one and the tile clusters included.
  - Random numbers come through an interface. The engine uses MT19937 with its standard
    seeding from the low 32 bits of the seed, an integer below b as floor(draw x b / 2^32), a
    number in [0, 1) as draw / 2^32, and a permutation by a Fisher-Yates shuffle from the last
    position down. The seed is `--seed` itself, 0 read as 1, for every clustering of the run
    (Seurat hands `random.seed` to its library in the same way). The other implementation of
    the interface is `java.util.Random` with the package's own permutation (each position
    swapped with one drawn from all positions); it is used by the tests and by
    `msa_graph_compat_probe generator=java`.
  - The translation was checked against the Java program (the release jar, through its public
    classes, with `java.util.Random` on both sides; `validation/leiden_reference/`): the
    cluster of every vertex is the same after each of ten iterations on 65 small graphs with
    unit weights and 126 with weights, with and without self-edges, 10 or 20 seeds each, and on
    the ten neighbour graphs of the next section (2,822 to 10,687 cells) for 100 seeds. The
    translation unit is compiled without fused multiply-add so that this does not depend on the
    target architecture.
- **Leiden rounds (default `--leiden-rounds until-stable`):** one call of the algorithm is a
  round. The default runs a round to convergence (tolerance 0, with the library's limits on
  iterations and passes raised so that they never end a pass), starts the next round from that
  partition, and stops when a round does not raise modularity (at most 100 restarts; the record
  says if the limit ended a run). The partition with the highest modularity is kept. Each round
  is compared because the library returns the refinement of its last pass: a restart that stops
  in its first pass returns many small clusters. The restart is the wrapper's
  (`src/leiden_gve.cpp`), through the library's own entry point with an initial partition; the
  library is not changed. `--leiden-rounds 1` is one call with the library's default settings,
  the default of earlier builds. That call is not the first round of the default, and on a
  small graph it can score higher than the restarted result; the default makes it as well and
  keeps its partition in that case, so its modularity is never below one round's on the same
  graph and seed. With `--cluster-parallel yes` the first round is the OpenMP call with the
  library's settings and the restarts are sequential.
- **Vertex sweep (part of `--leiden-rounds until-stable`):** a library call moves single cells
  only in its first pass and returns the refinement of its last pass, and a round is kept only
  when it scores higher. The partition the rounds end with can therefore still hold cells that
  would raise modularity by changing cluster. After the rounds and the one-round comparison the
  wrapper makes one sweep of the library's own vertex-level local moving (`leidenMoveW`,
  tolerance 0, repeated until no cell moves) from the kept partition, and keeps the sweep's
  partition only when its modularity is higher, so the result is never below the rounds'. A cell
  moves only to the cluster of one of its neighbours; no cluster is added. The sweep is
  sequential and deterministic. It is made on the `--cluster-parallel yes` path as well, after
  that path's sequential restarts. `--leiden-rounds 1` makes no sweep. The library is not
  changed. The record holds `vertex_sweep` for each clustering: `kept`, `cells_moved` (cells the
  sweep put in another cluster; they stay there only when `kept`), `modularity_before`,
  `modularity_after`, `n_clusters_before`, `n_clusters_after` and `iterations`.
  - Why. On 24 neighbour graphs (RNA, ATAC and WNN of eight samples; 2,773 to 12,297 cells; ten
    seeds each) the rounds left 0.2-3.6% of cells (by graph) with a move that raises modularity;
    partitions of leidenalg 0.10.2 run until stable had none. The sweep was kept in 237 of 240
    runs, moved up to 747 cells, raised mean modularity by 0.0004-0.0139 by graph and never
    changed the number of clusters. On the 15 of these graphs with a saved leidenalg 0.10.2
    reference, the distance of mean modularity below leidenalg run until stable went from
    0.10-2.86% (median 1.35%) to 0.02-0.89% (median 0.42%). leidenalg versions differ (0.12.0
    returned lower modularity than 0.10.2 on all 24 graphs), so a comparison has to name the
    version.
  - Why. The reference implementations run the algorithm again from the previous partition:
    leidenalg twice by default, Seurat's `FindClusters` ten times. On nine neighbour graphs
    (RNA, ATAC and WNN of PBMC 10k multiome, K562 and an HIV sample; 6,250 to 9,631 cells; ten
    seeds each), one round of ours matched one iteration of leidenalg in modularity (leidenalg
    minus ours, mean per graph: -0.004 to +0.003, 0.000 overall) and was 0.2-2.8% below
    leidenalg run until stable. The default takes three to five rounds on average (two to
    seven). Its mean modularity is above leidenalg's, or within 0.001 of it, on eight graphs
    and 0.006 below on one (HIV ATAC); it was above one round's in every run.
  - Agreement is judged against leidenalg's own seed-to-seed ARI, 0.60-0.93 on these graphs.
    One round against leidenalg was 0.006-0.065 below that figure on eight graphs. The default
    against leidenalg (0.59-0.93) is at or above it on eight graphs and 0.006 below on HIV
    ATAC, and its own seed-to-seed ARI is 0.60-0.94, from 0.53-0.90. These are means over
    seeds: in 7 of 99 single runs the default agreed less with leidenalg than one round did.
    Cluster numbers move by one to four between seeds under either setting, with no
    systematic shift.
- **Leiden, third engine (`--leiden-engine seurat5`):** for a seed it returns the partition that
  Seurat 5.3.0's Leiden call (`FindClusters(algorithm = 4)`, through leidenbase 0.1.35) returns
  on the same graph. It is made of the second engine's translated parts (network, clustering,
  fast local moving, aggregation; MIT) and six rules that were found from the documentation of
  the library Seurat calls and by running that library through its public interfaces
  (`src/leiden_seurat5.hpp`; the record of what established each rule is
  `src/leiden_seurat5.PROVENANCE.md`). No source of leidenbase, leidenalg or igraph was read, and
  none of them is linked. The rules: (1) MT19937 with standard seeding, an integer below b as
  floor(draw x b / 2^32), a permutation by a Fisher-Yates shuffle from the last position down;
  (2) in local moving the empty cluster is looked at after the neighbouring clusters; (3) the
  refinement takes one permutation of all vertices of the level, and a vertex still alone joins
  the refined cluster of a neighbour inside its cluster with the largest positive gain, the
  last met among equals, with no draw and no well-connectedness test; (4) aggregate vertices
  are numbered by decreasing size, then by decreasing number of vertices of the level, then by
  cluster id; (5) the neighbours of an aggregate vertex are in increasing order; (6) every
  level is refined after local moving and an iteration ends when a refinement merges nothing.
  10 iterations; seed, threads and the handling of weights as the second engine.
  - Checked against leidenbase 0.1.35 for the call Seurat makes (every edge 1, one self-edge
    per vertex, RB configuration objective, 10 iterations), same seed, same partition: ten
    neighbour graphs with exact neighbours (2,822 to 10,687 cells), 100 seeds each, 1,000 of
    1,000; Seurat's own graphs of the same ten, 20 seeds each, 200 of 200; resolutions 0.3, 0.5,
    2 and 4 on two of them, 160 of 160; 65 constructed graphs of 2 to 500 vertices, 20 seeds
    each, 1,294 of 1,300.
  - Known not to match, or not covered. On small graphs two moves can have exactly equal
    gains, or a gain of exactly zero, and the library's arithmetic then decides (the 6 of 1,300;
    none on the neighbour graphs). Weighted graphs were not checked: Seurat hands over no
    weights. Other versions of the library return other partitions for the same seed: the
    Python packages leidenalg 0.10.2 and 0.12.0 differ from leidenbase 0.1.35 in 9 and 182 of
    200 cases on the ten graphs. Clusters are numbered by decreasing size in both; two clusters
    of the same size can come in the other order (40 of the 1,000 runs had such a pair), and
    Seurat's labels start at 1 where the suite's start at 0.
- **Leiden, the engines of the Python packages (`--leiden-engine leidenalg` and `igraph`; library
  interface: `LeidenScheme::Leidenalg` of `leiden_reference()`, and `leiden_igraph()`):** for a seed
  they return the labels, cluster numbers included, that the Python packages return on the same
  graph. They are made of the second engine's translated parts (MIT) and rules found from the
  documentation of leidenalg and igraph and by running the two libraries through their public
  interfaces (`src/leiden_leidenalg012.hpp`, `src/leiden_igraph10.hpp`; the record of what
  established each rule is `src/leiden_python.PROVENANCE.md`). No source of leidenalg,
  libleidenalg, igraph or python-igraph was read, and none of them is linked.
  - **What the packages call.** scanpy 1.11.5's `sc.tl.leiden()` at its defaults hands leidenalg
    0.12.0 a directed graph with one arc per stored entry of `connectivities` (an arc each way per
    pair), the stored weights, the RB configuration objective, resolution 1, `n_iterations = -1`
    (until an iteration without improvement) and the seed; the labels are the library's.
    `sc.tl.leiden(flavor="igraph", n_iterations=2)`, the call of scanpy's tutorial and the future
    default its warning announces, hands igraph 1.0.0 an undirected graph with one edge per stored
    entry (two per pair) with the stored weights, the objective "modularity", and a generator
    object built on numpy's `RandomState(seed)`. SnapATAC2 2.8.0's `snap.tl.leiden()` at its
    defaults hands igraph an undirected graph with one edge per stored entry of the neighbour
    matrix of `snap.pp.knn` (two between mutual neighbours), no weights, the objective
    "modularity", `n_iterations = -1` and Python's `random` module seeded with the seed; it then
    numbers clusters by size and gives clusters under 5 cells the label `-1`.
  - **The rules of leidenalg 0.12.0** (`LeidenScheme::Leidenalg`; `iterations` <= 0 is "until
    no vertex moves"): (1) MT19937 with standard seeding, a seed of 0 replaced by 4357, an integer
    below b as floor(draw x b / 2^32) with the uneven draws rejected, a shuffle from the last
    position down; (2) the package's local moving with the empty cluster after the neighbouring
    clusters, the first of equal gains, and no move for a gain up to 10 x 2^-52; (3) clusters
    renumbered after every step by decreasing size, then number of vertices of the level, then the
    number before; (4) a refinement that draws: a vertex still alone has an entry per arc end to
    a vertex of its own cluster, a first integer below (entries + 1) that is zero leaves it, a
    second takes an entry, and it joins that neighbour's refined cluster when the gain is not
    negative, with no search for the best cluster and no well-connectedness test (the earlier
    versions behind `seurat5` take the largest gain instead); (5) aggregation with neighbours in
    increasing order; (6) every level refined, an iteration ending when a refinement merges
    nothing; (7) the gain evaluated in the form in which the library's `diff_move` returns it bit
    for bit.
  - **The rules of igraph 1.0.0** (`leiden_igraph()`, objective modularity): igraph asks its
    generator object for 32-bit words and reals; integers and shuffle as above. The algorithm is
    the package's (fast local moving, local merging in each cluster with a draw in proportion to
    exp(gain / beta) among well-connected clusters, aggregation), with clusters numbered by first
    appearance, `exp()` itself, a real drawn for a cluster of one vertex, the moves of an
    aggregate level dropped when that level ends with every vertex alone, the labels of the last
    level, and, for a negative number of iterations, iterations until no local moving moved a
    vertex. The two callers' generators are Python's `random` (MT19937 seeded through its array
    routine) and scanpy's wrapper of `RandomState`.
  - Checked against label tables written by the packages, same seed and graph, every label equal:
    `leidenalg` on scanpy's RNA and weighted-nearest-neighbour graphs of five reference runs, 100
    seeds each, 1,000 of 1,000; on the ten neighbour graphs of the `seurat5` study with their SNN
    weights, 100 seeds each, 1,000 of 1,000, and with unit weights, 20 seeds, 200 of 200; on 64
    constructed graphs of 2 to 500 vertices, 20 seeds, with weights 1,280 of 1,280 and with unit
    weights 1,280 of 1,280. `igraph` as SnapATAC2 calls it on SnapATAC2's ATAC and joint
    neighbour matrices of the five runs, 100 seeds, 1,000 of 1,000; as scanpy calls it on scanpy's
    ten graphs and the ten SNN graphs, 100 seeds, 2,000 of 2,000; on the constructed graphs
    1,280 of 1,280 (SnapATAC2's call) and 2,560 of 2,560 (scanpy's, with weights and with unit
    weights). Resolutions 0.3, 0.5, 2 and 4 and other numbers of iterations: 280, 280 and 280 of
    as many. The clusters five reference runs had written themselves (RNA and joint by scanpy,
    ATAC and joint by SnapATAC2): 20 of 20 files.
  - The libraries against themselves (their own graphs of one run, 10 seeds): a repeat, four
    threads and another BLAS kernel setting give the same labels. Another seed gives another
    partition in 45 of 45 pairs for scanpy's two calls (ARI 0.62 to 0.95, median 0.82; 68 to 694
    of 2,718 cells change cluster) and in 79 of 90 pairs for SnapATAC2's (median ARI 0.996). One
    stored pair removed from the graph changes the partition of the same seed in 21 of 40 cases
    for `sc.tl.leiden()` (up to 311 cells), in 3 of 20 with `flavor="igraph"` and in 3 of 40 for
    SnapATAC2; one weight raised by one unit in the last place changed none of 100. On every such
    graph the engine again returned the library's labels (300 of 300).
  - Known not to match, or not covered. With real-valued weights, two gains that are equal as
    real numbers could be decided differently from leidenalg, whose sums can differ in the last
    place (none occurred; with whole-number weights all runs agree). Only the calls above: for
    leidenalg the RB configuration objective on a symmetric matrix without a diagonal; for igraph
    the objective "modularity" (the objective "CPM", SnapATAC2's `use_leidenalg=True`, its
    `objective_function='RBConfiguration'` and `weighted=True` are not covered). Other versions of
    the two libraries were not run. scanpy's helper raises on a matrix without entries; the
    engines return every cell alone.
  - **In the run stage (`--leiden-engine leidenalg|igraph`).** Every Leiden clustering of the run
    takes the engine: each modality's clusters, the joint clusters and the tile clusters used for
    peak calling without RNA. One thread; `--cluster-parallel yes` is refused and
    `--leiden-rounds` is not read.
    - What is handed over is the graph the run stores for the step (`obsp/connectivities` of a
      modality, the joint graph, the tile graph): a symmetric matrix without a diagonal in which
      every pair is stored both ways. For `leidenalg` that is one arc each way per pair with the
      stored weight, as `sc.tl.leiden()` makes its directed graph from `connectivities`. For
      `igraph` every stored entry is one undirected edge, so each pair is joined by two edges of
      the stored weight, as `sc.tl.leiden(flavor = "igraph")` makes its graph from the same
      matrix. With `--graph fuzzy --graph-fuzzy-arith umap-learn` and scanpy's search the matrix
      is the one scanpy stores (the section on the scanpy values).
    - The seed is `--seed` itself, as the packages hand `random_state` over; it is not replaced
      by 1 as for `reference` and `seurat5`. leidenalg reads a seed of 0, the default of scanpy's
      function, as 4357, and the engine does the same. With `--leiden-generator numpy` the seed
      has to be below 2^32 (numpy's `RandomState`).
    - The single options, read by these two engines only (given with another engine the command
      stops):

      | option | default | what it sets | the packages' calls |
      |---|---|---|---|
      | `--leiden-iterations until-stable\|N` | `until-stable` | the library's `n_iterations`: until an iteration moves no cell (`-1`), or N iterations | `sc.tl.leiden()` and `snap.tl.leiden()`: `-1`; scanpy's tutorial: `2` |
      | `--cluster-weights graph\|unit` (existing) | `graph` | `unit`: no weights are handed over, every arc or edge counts 1 | `use_weights = False` of scanpy; `weighted = False`, the default of SnapATAC2 |
      | `--leiden-generator numpy\|python` (`igraph`) | `numpy` | the generator object igraph draws from: scanpy's wrapper of numpy's `RandomState(seed)`, or Python's `random` module after `random.seed(seed)` | scanpy: `numpy`; SnapATAC2: `python` |
      | `--leiden-numbering library\|size` (`igraph`) | `library` | the cluster numbers written: those igraph returns, or by decreasing size with equal sizes by first cell | scanpy keeps igraph's numbers; SnapATAC2 renumbers by size |
      | `--leiden-min-cluster-size N` (`igraph`, with `size`) | `0` | clusters under N cells get no label | SnapATAC2: `min_cluster_size = 5`, the label `-1` |

      `--cluster-self-loops yes` is refused with both engines (neither library was run on a graph
      with self-edges), so `--cluster-compat seurat5` beside one of them needs
      `--cluster-self-loops no`. `--resolution` is the library's resolution.
    - The three calls: `sc.tl.leiden()` at its defaults is `--leiden-engine leidenalg` (what
      `--cluster-compat scanpy` sets); `sc.tl.leiden(flavor = "igraph", n_iterations = 2)` is
      `--leiden-engine igraph --leiden-iterations 2`; `snap.tl.leiden()` at its defaults is
      `--leiden-engine igraph --cluster-weights unit --leiden-generator python --leiden-numbering
      size --leiden-min-cluster-size 5` on SnapATAC2's neighbour matrix, which this command does
      not build yet (below). The run record names the call and the versions the rules were
      observed for (`leiden_call` in the resolved options and `call` in each clustering's
      record).
    - Numbering and labels. The labels written are the library's numbers: for `leidenalg` by
      decreasing size with the library's own order among clusters of equal size, for `igraph` the
      numbers igraph returns (not ordered by size) unless `--leiden-numbering size`. They are not
      renumbered by this command, so the `leiden` column of a modality, `rna_leiden` and the like
      in `tables/cells.tsv`, the groups of the marker tables (`--marker-groups auto`: named by the
      label) and the peak groups (`--peak-groups auto|rna-leiden`: `rna_cluster_N`, and
      `tile_cluster_N` for the tile clusters) carry the numbers the package would write (scanpy's
      labels are these numbers as text). A cell of a cluster under `--leiden-min-cluster-size`
      has no label: its entry in the object's categorical column is missing (code -1), its field
      in `cells.tsv` is empty, and it is in no marker group and no peak group, as a cell missing
      from a groups file is. If no cluster of a clustering reaches the size the command stops
      (SnapATAC2 would label every cell `-1`). `--cluster-singletons merge` beside these engines joins one-cell
      clusters as before and numbers the clusters by size (no package does that; the scanpy
      value sets `keep`), and does not combine with `--leiden-min-cluster-size`. The other
      engines' labels are unchanged (0 is the largest cluster).
    - SnapATAC2's graph. `snap.tl.leiden()` reads `obsp['distances']` of `snap.pp.knn`: for
      every cell its `n_neighbors` (50 by default) nearest cells with their distances, a matrix
      that is not symmetric, of which every stored distance that is not zero becomes one
      undirected edge without a weight. The run stage builds that matrix for the ATAC modality
      and for the joint embedding of `--joint multi-spectral` when the clustering has its own
      call (`--atac-knn-method snapatac2 --atac-graph distances` and the same with `--joint-`;
      the SnapATAC2 section): `leiden_igraph()` is then handed the matrix as `entries` (one
      stored entry per cell and listed neighbour; an entry both ways for mutual neighbours,
      which then counts twice; no diagonal; a neighbour at distance exactly 0 left out, as
      scipy's `nonzero()` leaves it out) with `unit_weights = true`, `generator =
      PythonRandom`, `number_by_size = true`, `min_cluster_size = 5`, `iterations = -1` and the
      run's seed. Handed the run's symmetric graph instead (the run-wide options above without
      `distances`), the same options return what `snap.tl.leiden()` returns when it is given
      that matrix (checked on a constructed input, `scanpy_leiden_run`), which is not the
      partition SnapATAC2 computes from its own neighbours.
- **Louvain (flag):** GVE's Louvain, same objective. **k-means (flag):** k-means++ initialization,
  Hartigan-Wong refinement, best of 10 seeded starts by within-cluster sum of squares.
- **UMAP (default on; not for claims):** umappp, 2-D, min_dist 0.5, spread 1, spectral
  initialization (single-threaded), epochs 200 + 300 × min(1, 10,000 / cells), rounded up (500 up
  to 10,000 cells, 350 at 20,000, nearing 200 for larger data; the run record gives the number);
  optimization threads
  give the single-thread result, so one input gives one layout at every `--threads`. The joint
  layout can still differ between thread counts: on PBMC, 8 and 12 threads gave identical RNA
  and ATAC layouts and identical RNA, ATAC and joint clusters, but modality weights that differed
  in their last digits (at most 5e-12) and a joint layout that differed by up to 10.9 units,
  because the optimization amplifies differences of that size in its input. One local change
  to umappp: a thread that waits for work yields its CPU after 4,096 checks, so the step does not
  stall when it has fewer CPUs than threads (`third_party/umappp/MODIFICATIONS.md`); the layout is
  not affected.

### Neighbours, clustering and the joint graph as Seurat 5 runs them (`--cluster-compat seurat5`, `--joint-compat seurat5`)

Two compatibility values set single options to what Seurat 5.3.0 does in `FindNeighbors`,
`FindClusters(algorithm = 4)` and `FindMultiModalNeighbors` at the functions' defaults
(`k.param = 20`, `dims = 1:10`, `resolution = 0.8`, `k.nn = 20`, `knn.range = 200`; defaults
`none`). Each single option can be given by itself, and a given option overrides the
value a compatibility setting would choose. `--leiden-rounds` is not set. Earlier builds set
`--knn-k 14` (the earlier chain's `k.param = 15`) and left the resolution at 1.0 and the
neighbours on every component; `--knn-k 14 --resolution 1 --neighbor-dims all` beside the value
gives those settings, and the comparisons of this section were made with them. What Seurat does was read from the installed package and checked by running it; the
libraries it calls (leidenbase, igraph, RcppAnnoy, RANN) were used through their documented calls
only.

| option | default | with `--cluster-compat seurat5` |
|---|---|---|
| `--knn-k` | 15 | 19 (`k.param = 20`) |
| `--neighbor-dims` | `all` | 10 (`dims = 1:10`; RNA and protein) |
| `--resolution` | 1.0 | 0.8 |
| `--graph` | `fuzzy` | `snn` |
| `--cluster` | `leiden` | `leiden` |
| `--cluster-weights` | `graph` | `unit` |
| `--cluster-self-loops` | `no` | `yes` |
| `--cluster-singletons` | `keep` | `merge` |
| `--cluster-singleton-ties` | `largest` | `r` |
| `--knn-method` | `auto` | `annoy` |
| `--annoy-trees` | 50 | 50 |
| `--annoy-search-k` | 0 | 0 |
| `--leiden-engine` | `gve` | `seurat5` |

| option | default | with `--joint-compat seurat5` |
|---|---|---|
| `--wnn-k` | 20 | 20 (`k.nn`) |
| `--wnn-k-range` | 200 | 200 (`knn.range`) |
| `--wnn-bandwidth` | `knn-mean` | `snn-far` |
| `--wnn-scores` | `mean-cross` | `pairwise` |
| `--wnn-k-counts-self` | `no` | `yes` |
| `--wnn-graph` | `fuzzy` | `snn` |
| `--knn-method` | `auto` | `annoy` |
| `--annoy-trees` | 50 | 50 |
| `--annoy-search-k` | 0 | 0 |

`--knn-method` is one option for the whole run: either value sets it for the neighbours of every
modality and for the joint analysis. `--knn-method exact` beside a value gives the exact search
of earlier builds.

What Seurat does, and the option that selects it:

- **Neighbours (`--knn-k`, `--neighbor-dims`, `--knn-method annoy`).** `FindNeighbors(k.param
  = 20)` returns the cell itself and 19 other cells, found with Annoy (50 trees) on the first
  ten components (`dims = 1:10`). `--knn-k` counts the other cells only; the search asks Annoy
  for `--knn-k` + 1 items, so `--knn-k 14` is `k.param = 15`. `--neighbor-dims N` gives the RNA
  and the protein neighbours the first N components; the ATAC neighbours read the kept LSI
  components and the joint step every computed component.
- **Graph (`--graph snn`).** For two cells with s cells in common among their neighbour sets
  (each set holds the cell itself), the weight is s / (2 k.param - s); edges under `prune.SNN` =
  1/15 are removed. The matrix Seurat stores has 1 on the diagonal.
- **What Leiden reads (`--cluster-weights unit`, `--cluster-self-loops yes`).**
  `FindClusters(algorithm = 4)` makes a graph from the SNN matrix and calls leidenbase's
  `leiden_find_partition` with the RB configuration objective, the resolution, `num_iter` = 10
  and `edge_weights = NULL`. Every edge then counts 1 whatever its SNN weight, and the diagonal
  entry of each cell is an edge from the cell to itself, which adds 1 to the cell's degree and to
  twice the total weight in the null model. With `unit` the suite's Leiden and Louvain count
  every edge 1; with `yes` each cell has that edge to itself. The stored graph
  (`connectivities`) keeps its weights and has no diagonal.
- **One-cell clusters (`--cluster-singletons merge`, `--cluster-singleton-ties r`).** Seurat
  joins a cluster of one cell to the cluster with the highest mean SNN weight between that cell
  and the cluster's cells (`group.singletons = TRUE`); a cell without edges ties every cluster.
  `merge` does the same. When several clusters share the highest mean, Seurat's
  `GroupSingletons` calls `set.seed(1)` and then R's `sample` on the tied clusters, which stand
  in the order in which the clusters first appear among the cells. The seed is the constant 1,
  not `random.seed`, and it is set before every draw, so the draw depends only on the number of
  tied clusters: the first of them for up to eight, the ninth for nine to sixteen.
  `--cluster-singleton-ties r` makes that draw with the R-compatible generator of the
  DoubletFinder caller; `largest` (the default with `merge`) gives the tie to the largest of the
  tied clusters. A cell that has joined a cluster counts in it for the cells that follow, under
  both rules.
- **Iterations, seed and engine (`--leiden-engine seurat5`).** Seurat runs the library for
  `n.iter` = 10 iterations, each from the previous partition, with `random.seed` as the seed
  of the library's generator (0 is reset to 1). R's own random stream takes no part: with a
  seed given, `set.seed` does not change the library's result and the call leaves R's stream
  where it was (checked by running it). The second and third engines run 10 iterations with `--seed`
  as the seed of their generator. `--leiden-rounds` belongs to the first engine and is not changed
  by the compatibility value.
- **The engine and the library.** The library Seurat calls (leidenbase, which builds in
  leidenalg 0.8.10 and C igraph 0.9.8 according to its description) and the networkanalysis
  package are two implementations of the Leiden algorithm. What follows was found from the
  library's documentation and by running it, on constructed graphs where one choice shows; its
  source was not read. The order in which the library first visits the vertices, for a seed
  and a number of vertices, is the Fisher-Yates shuffle from the last position down of MT19937
  with floor(draw x b / 2^32), which is why the engine's generator is that one (60 of 60 orders
  recovered for 6 to 32 vertices and seeds 1 to 12; the package's own permutation gives none
  of them). With it the first local-moving pass of the two is the same partition (80 of 80
  graph-seeds on four of the graphs below, through the Python package of the same library,
  which returns leidenbase's labels for 191 of 200 graph-seeds). The refinement differs: the
  library's documentation says that it does not test whether clusters are well connected, and
  in runs it takes the cluster with the largest gain in one order over all vertices and does
  not draw one. The numbering of aggregate vertices and the end of an iteration differ as
  well. So for one seed the labels of the second engine and the library can differ. The third
  engine takes the package's parts and these rules of the library, and the compatibility value
  selects it.
- **Joint analysis, k (`--wnn-k-counts-self yes`).** In `FindMultiModalNeighbors`, `k.nn` = 20
  and `knn.range` = 200 count the cell itself: 19 other cells of a modality predict a cell, and
  199 other cells per modality are candidates. The weighted neighbour list has 20 other cells.
- **Joint analysis, the two searches (`--knn-method annoy`).** Seurat searches each modality
  twice with Annoy, on the rows scaled to length one: for 20 items (the first is left out, the
  other 19 predict; the distance Annoy returns for the second item is the distance to the first
  neighbour) and for 200 items (the first is left out, the other 199 are candidates). The second
  search collects ten times as many items from the trees, so its first 20 are not always the
  first search's 20 (they differ in 1 to 5% of cells for RNA and ATAC and in 44% for the
  protein embedding of the HIV sample). With `annoy` and a joint option that is not the default
  the suite makes the same two searches; all other distances are computed in double precision,
  as in Seurat.
- **Bandwidth (`--wnn-bandwidth snn-far`).** For a cell in a modality, Seurat takes the Jaccard
  index between its neighbour set (the cell and its 19 neighbours) and every other cell's set,
  keeps the 20 cells with the lowest non-zero index (cells tied with the twentieth are kept and
  the 20 largest distances among them used), and averages their distances to the cell, each
  reduced by the distance to the cell's first neighbour and floored at 0. The kernel of a
  distance d is exp(-max(d - d_1, 0) / bandwidth).
- **Modality weights (`--wnn-scores pairwise`).** For modality m and every other modality o the
  score is within / (cross + 1e-4), limited to at most 200, where within and cross are the
  kernels of the distances between the cell and its prediction from m's and from o's neighbours.
  The weight of m is the sum of exp(score) over its scores divided by the sum over all scores of
  all modalities. With two modalities this is the default rule with the limit added; with three
  it is a different rule.
- **Joint graph (`--wnn-graph snn`).** `wsnn` is the shared-neighbour graph of the 20 weighted
  neighbours of each cell: for s shared cells the weight is s / (40 - s), and edges under 1/15
  are removed. The lists do not hold the cell itself, so two cells that list each other and
  share fewer than three other cells have no edge. Seurat then clusters `wsnn` with
  `FindClusters` as above; the cluster options apply to the joint clustering as well.

Checks on identical inputs (the embeddings of the R reference chain's runs: PBMC 2,822 cells,
CAT-ATAC 10,687, an HIV sample 6,596 with RNA, ATAC and protein). The first two were made with
exact neighbours on both sides (`--knn-method exact`; in R `nn.method = "rann"` and, for the
joint analysis, Seurat's search pointed at the exact one); the others are against Seurat as it
runs, with both values as they are now:

- Exact neighbours on both sides: the SNN graph of every modality has Seurat's edges (76,688 to
  325,778 per graph), with weights equal to single precision. The modality weights equal
  Seurat's to 4e-15, the weighted neighbours are the same 20 cells in the same order in every
  row, and the joint graph has Seurat's edges (100,301 to 280,653).
- The objective: on 185 partitions returned by the library (three data sets, every modality and
  the joint graph, five seeds; with and without weights, with and without the diagonal) the
  modularity the library reports equals the objective described above, computed from the graph
  and the labels, to 4e-13.
- Seurat as run (annoy): every neighbour list equals Seurat's, cell for cell and in order, on
  the three data sets: the 15 items of `FindNeighbors` for RNA, ATAC and protein with their
  distances, and the 20 and the 200 items of the two searches of the joint analysis for every
  modality (seven embeddings, 21 searches, 2,822 to 10,687 rows each, no row different). The
  SNN graphs have the edges of the graphs the chain stored (76,653 to 325,411 per graph), the
  distance to the first neighbour is equal bit for bit, the bandwidths to 5e-16 and the modality
  weights to 5e-15, the weighted neighbours are the same 20 cells in the same order in every
  row, and `wsnn` has the chain's edges (100,275, 280,622 and 186,404).
- Cluster agreement with the chain's own calls on the same embeddings (ARI, ten seeds a side,
  mean and range; the chain's own seed pairs in brackets; the figure with exact neighbours
  after the semicolon), first engine (`--leiden-engine gve`). The graphs are now the chain's, so what is left is the Leiden step.
  PBMC RNA 0.85, 0.69 to 1.00 [0.91, 0.83 to 1.00; 0.86], ATAC 0.90, 0.79 to 1.00 [0.89, 0.80
  to 1.00; 0.90], joint 0.97, 0.87 to 1.00 [1.00, 0.99 to 1.00; 0.97]; CAT-ATAC RNA 0.71 [0.71;
  0.70], ATAC 0.83 [0.83; 0.82], joint 0.90 [0.91; 0.90]; HIV RNA 0.73 [0.75; 0.75], ATAC 0.73
  [0.73; 0.71], protein 0.78 [0.78; 0.71], joint 0.80 [0.86; 0.76]. Of the 100 seed pairs, 92
  to 100 are at or above the lowest of the chain's own pairs in seven of the ten rows; 56 for
  PBMC RNA, 20 for the PBMC joint clusters (the chain's own pairs are all at 0.994 or above,
  the suite's own at 0.87 to 1.00) and 81 for the HIV joint clusters. With the best of five
  vertex orders per seed (a measurement, not an option) those three rows are at 0.92, 1.00 and
  0.84 with 99, 88 and 96 pairs. With the defaults: 0.55 to 0.76 for the modalities and 0.48 to
  0.75 for the joint clusters. Cluster numbers: ATAC on PBMC 10 or 11 as the chain (15 to 17 by
  default).
- The same comparison with the third engine (`--leiden-engine seurat5`, which the value sets; ten
  seeds a side, 100 pairs): PBMC RNA 0.916 (0.832 to 1.000), ATAC 0.904 (0.800 to 1.000), joint
  0.997 (0.994 to 1.000); CAT-ATAC RNA 0.734, ATAC 0.843, joint 0.921; HIV RNA 0.778, ATAC 0.756,
  protein 0.799, joint 0.871; 98 to 100 of the 100 pairs are at or above the lowest of the
  chain's own pairs. The ten pairs with the same seed on both sides are the same partition in
  nine of the ten rows (90 of 90 runs). In the tenth, the CAT-ATAC joint clusters, one cell
  without edges is a one-cell cluster, which Seurat joined to the cluster of its draw and the
  suite, at the time of that comparison, to the largest: that one cell differs in each of the
  ten runs and the others are the same. With `--cluster-singleton-ties r` (set by the value
  since) the cell joins Seurat's cluster: on the chain's CAT-ATAC joint graph, seeds 1 to 5,
  the partition is `FindClusters`'s in 5 of 5 (0 of 5 with `largest`), and on the chain's HIV
  embeddings of seed 2, where one cell has no joint edges, the joint clusters are the chain's
  (ARI 0.9996 with `largest`). Where the partition is the same, every cell has the chain's label counted from 0 in 87
  of the 90 runs; in three, two clusters of the same size come in the other order.
- The same comparison with the second engine (`--leiden-engine reference`;
  ten seeds a side, 100 pairs): PBMC RNA 0.917 (0.830 to 1.000), ATAC 0.892 (0.788 to 1.000),
  joint 0.997 (0.993 to 1.000); CAT-ATAC RNA 0.726, ATAC 0.849, joint 0.917; HIV RNA 0.748, ATAC
  0.746, protein 0.805, joint 0.867. 94 to 100 of the 100 pairs are at or above the lowest of
  the chain's own pairs in every row. The ten pairs with the same seed on both sides: mean ARI
  0.964, 0.941, 0.998; 0.933, 0.950, 0.967; 0.885, 0.846, 0.948, 0.924; the same partition in 4,
  2 and 1 of 10 on the three PBMC rows and in none on the others.
- The same graph on both sides (R with exact neighbours), 100 seeds a side: the second engine
  against the library agrees as two seeds of the library do on all ten graphs (mean ARI, the
  library's own pairs in brackets: PBMC 0.92 [0.92], 0.89 [0.89], 0.99 [0.99]; CAT-ATAC 0.72
  [0.72], 0.85 [0.84], 0.91 [0.91]; HIV 0.71 [0.70], 0.72 [0.72], protein 0.78 [0.78], joint
  0.80 [0.80]; pooling the runs and permuting which tool made them gives P from 0.63 to 1.00),
  and its modularity has the library's distribution (0 to 2 of 100 runs below the library's
  lowest; the first engine 0 to 15). For the same seed the engine returns the library's
  partition in 23, 14 and 80 of 100 seeds on the three PBMC graphs and in 0 to 2 of 100 on the
  others; the mean ARI of same-seed pairs is 0.98, 0.92, 0.99; 0.92, 0.95, 0.96; 0.85, 0.85,
  0.94, 0.89.
- End to end on PBMC with seeds matched to the chain's (five a side, the chain's cells,
  `--peak-compat signac`, both values; first the 25 pairs, then the five pairs with the same
  seed): third engine RNA 0.692 and 0.676, ATAC 0.863 and 0.872, joint 0.852 and 0.854; second
  engine 0.695 and 0.686, 0.858 and 0.847, 0.850 and 0.860; the chain's own ten pairs 0.789,
  0.867, 0.855. In none of these runs was a graph the chain's (edges shared with the chain's
  graph of the same seed over edges in either: RNA 0.41 to 0.56, ATAC 0.64 to 0.68, joint 0.55
  to 0.63), because end to end the embeddings are the suite's. The same partition for the same
  seed needs the same graph, so here pairs with the same seed agree as other pairs do.
- End to end on PBMC (five seeds a side, the chain's cells, `--peak-compat signac`, both
  values, first engine): against the chain's runs, RNA clusters 0.67 (0.59 to 0.86), ATAC 0.87 (0.78 to 0.95)
  and joint 0.83 (0.72 to 0.92), where the chain's own seed pairs are at 0.79 (0.65 to 0.94),
  0.87 (0.82 to 0.92) and 0.86 (0.79 to 0.92); 14, 22 and 20 of the 25 pairs are at or above
  the lowest of the chain's own pairs. With exact neighbours (`--knn-method exact`) the same
  runs gave 0.66, 0.85 and 0.84 (17, 19 and 22 pairs). End to end the embeddings are the
  suite's, not the chain's, so the lists are not the chain's either, and the neighbour method
  moves these figures by less than a change of seed does (the suite's own seed pairs: 0.82,
  0.87, 0.85). Without the two values: ATAC 0.67 and joint 0.68. RNA clusters stay near 0.67:
  the chain's clustering calls on the suite's RNA embeddings give 0.69 against the chain's runs,
  so that difference is upstream of the neighbour graph.
- End to end on CAT-ATAC and the HIV sample, with exact neighbours (three seeds against two
  runs of the chain, so six pairs and one pair of the chain's own; not repeated with annoy):
  with the two values RNA 0.65 and 0.66, ATAC 0.79 and 0.67, joint 0.75 and 0.68, protein (HIV)
  0.71; without them 0.57 and 0.53, 0.70 and 0.50, 0.58 and 0.48, 0.55; the chain's own pair
  0.57 and 0.71, 0.78 and 0.58, 0.77 and 0.76, 0.74.

Not reproduced, and recorded as such (`params.resolved.cluster_compat_not_reproduced`,
`joint_compat_not_reproduced`):

- With the third engine: exact ties of gains on small graphs, the order of two clusters of the
  same size, and other versions of the Leiden library (see the third engine above). With
  `--leiden-engine reference`, the library's own moves after the first local-moving pass (see
  "The engine and the library" above): for one seed the second engine's labels can differ from
  the library's, and over seeds the two agree as the library agrees with itself. With `--leiden-engine gve` the
  vertex order, the refinement and the number of rounds are the first engine's, and in some
  seeds its partition has lower modularity than the library's.
- One-cell clusters whose candidate clusters are equal in Seurat's double precision without
  being zero: the suite sums the single-precision weights of its graph, so such clusters can
  fail to tie, and the reverse. A cell without edges ties every cluster under both.
- The distance stored with a weighted neighbour is 1 - affinity, not Seurat's
  sqrt((1 - affinity) / 2); the joint UMAP reads it. UMAP settings are not part of either value.
- The tile clusters used for peak calling without RNA keep the fuzzy graph and its weights.
- Identical cells. Annoy returns equal distances in cell order, so a cell with an identical
  cell before it is not first in its own list. The suite takes the cell itself out of the list
  of a modality wherever it is; when the list does not hold the cell at all (as many identical
  cells before it as the list is long), Seurat's set leaves the cell out and the suite's keeps
  it. In the joint analysis the suite leaves the first item of each list out, as Seurat does,
  and never lists a cell among its own weighted neighbours. Seurat keeps the whole first list
  for the predictions when one of 50 cells it samples (with a fixed seed) is not first in its
  own list, and a cell with an identical cell before it becomes its own weighted neighbour.
  None of the seven embeddings above has such a cell in the lists.
- When another `--knn-method`, `--annoy-trees` or `--annoy-search-k` is given beside a value,
  the neighbours are not Seurat's, and the record says so.

Seurat 4 is not covered and has no value. Seurat's release notes say that version 5.2.0 changed
`RunLeiden` from the `leiden` package to leidenbase, deprecated its `method` argument and began
to reset a seed of 0 to 1. The earlier call was not run here, so whether it read the weights of
the graph is not known.

Record: `params.resolved` holds `cluster_compat`, `cluster_weights`, `cluster_self_loops`,
`cluster_singletons`, `cluster_singleton_ties` (with `merge`), `leiden_engine`, `joint_compat`, `wnn_bandwidth`, `wnn_scores`,
`wnn_k_counts_self` and `wnn_graph` when one of these options is given, and `annoy_trees`,
`annoy_search_k`, `annoy_search_k_rule` and `annoy_seed` when `knn_method` is `annoy`; each
clustering records `edge_weights`, `self_loops` and `singletons`, and with the second engine
`engine`, `generator`, `seed`, `iterations` and `randomness`; `results.*.neighbors.knn_method`
names the search with its trees and search-k; `results.wnn` records the bandwidth, score and
graph rules, the number of predicting cells and of candidates and, under annoy, the two
searches. Tests: unit tests `snn_graph_with_and_without_self_matches_bruteforce`,
`clustering_graph_options`, `group_singletons_joins_one_cell_clusters`,
`group_singletons_draws_as_r` (Seurat's results for constructed graphs, written by
`validation/graph_cluster_compat/export_group_singletons_reference.R`),
`wnn_options_against_the_default_path`, `annoy_lists_hold_the_cell_and_do_not_depend_on_threads`,
`annoy_identical_rows_come_in_cell_order` and `wnn_annoy_makes_two_searches`; for the second
engine `leiden_reference_generator_is_java_util_random`,
`leiden_reference_returns_the_java_programs_partitions` (seven graphs, with and without
self-edges and weights, three seeds, after 1, 2 and 10 iterations) and
`leiden_reference_engine_record_and_edges`; for the third engine
`leiden_seurat5_returns_the_librarys_partitions` (six small graphs, three resolutions, five
seeds; partitions written by leidenbase, `validation/leiden_seurat5/`) and
`leiden_seurat5_engine_options`;
`tests/python/test_graph_cluster_compat.py` (ctest `graph_cluster_compat`), which compares the
graphs, weights, weighted neighbours and objective with files written by Seurat 5.3.0 on
constructed embeddings, with exact neighbours and with Seurat's own annoy search
(`validation/graph_cluster_compat/`).

### Annoy neighbours (`--knn-method annoy`, `--annoy-trees`, `--annoy-search-k`)

Annoy (Spotify, Apache-2.0) is an approximate search over a forest of random-projection trees.
The suite uses an attributed specialized C++ forest derived from v1.17.3, with
its own coordinate/plane, node and leaf storage. Only the in-memory Euclidean
API is retained; file mapping, serialization and alternative metrics are absent.
Draw order, arithmetic, node numbering and ranking follow the release that
RcppAnnoy 0.0.22 bundles according to RcppAnnoy's NEWS; Seurat 5.3.0 searches through
RcppAnnoy. The table is what Seurat's calls do, read from Seurat's R code and checked by running
it (RcppAnnoy through its documented methods only), and what the suite does.

| point | Seurat 5.3.0 (`FindNeighbors`, `FindMultiModalNeighbors`) | the suite with `--knn-method annoy` |
|---|---|---|
| metric | Euclidean (`annoy.metric = "euclidean"`; the joint analysis on rows scaled to length one) | the same |
| trees | `n.trees` = 50; `FindMultiModalNeighbors` has no argument for it | `--annoy-trees` (50) |
| search-k | -1 in every call, which is Annoy's default: items asked for x trees (750 for 15 items, 1,000 for 20, 10,000 for 200) | `--annoy-search-k` (0: the same rule) |
| seed | none is set, so Annoy's default; R's seed has no effect | Annoy's default; `--seed` has no effect |
| items | added in cell order, numbered from 0 | the same |
| precision | the index stores single precision; rows are rounded when added and when queried | the same |
| query | every cell's row against the index of the same rows, by vector | the same |
| the cell itself | one of the items returned, at distance 0, first unless an identical cell comes before it | the same lists; the generic search then takes the cell out |
| equal distances | in cell order | the same |
| distances | single precision. `FindNeighbors` reads the cells only; the joint analysis reads one distance, to the second item of the 20-item list, and computes all others in double precision | the same |
| threads | the index is built on one thread; queries one at a time unless a multicore plan is set | the index is built on one thread; queries on `--threads` threads |
| repeatability | two runs and two R seeds give the same lists and distances | the same lists at every `--threads` |

- **Thread independence.** The trees are built on one thread from Annoy's fixed default seed,
  with the items added in cell order, so the index is the same in every run. A query reads the
  finished index and writes its own row; queries run in parallel.
- **Arithmetic.** Annoy's splits and distances are single precision in a fixed order. The file
  `src/knn_annoy.cpp` uses no manual SIMD distance alternative and is compiled
  with `-ffp-contract=off`, so that the lists are those of a plain build whatever `-march` the
  rest of the library gets. With either safeguard removed in a `-march=native` build, the
  distances differed from Seurat's in 20% and in 99% of the rows of one embedding (the cells
  returned stayed the same there).
- **`--knn-k`.** The search asks for `--knn-k` + 1 items and takes the cell out, so `--knn-k 14`
  is `FindNeighbors(k.param = 15)`. The stored distances are Annoy's.
- **Joint analysis.** With a joint option that is not the default, two searches per modality as
  described above. With the default joint options, one search of `--wnn-k-range` + 1 items.
- **Short lists.** A query that returns fewer items than asked for stops the run with a message
  (a small `--annoy-search-k`); Seurat fails in that case as well.
- **Cost.** Building 50 trees is single-threaded and takes longer than the exact search on small
  data sets; no timing is claimed.
- **Not Seurat's when** the options differ from 50 trees and search-k 0, or the build is not
  x86-64 with IEEE single precision (not tested elsewhere).

## Output

`analysis.h5mu` (modalities `rna`, `atac`, `protein`, `gene_activity`; joint obs with QC,
clusters, WNN weights; `.obsm['X_umap']` from WNN; `.uns['analysis']` = the run record),
`peaks/merged_peaks.bed` and per-group narrowPeak/summits, `tables/*.tsv` (cells, peaks, genes,
fragment sizes, TSS profile, stage timings), `run_record.json`. Optional per-modality `.h5ad`
(`--write-h5ad yes`) and the tile matrix (`--write-tiles-h5ad yes`).

## Markers (Wilcoxon rank-sum; the non-GLM part of Phase 4)

Each group against all other cells, for RNA (shifted log), protein (normalized) and gene activity
(shifted log). Ranks are computed per feature over the sparse column with the zeros as one tied
block; z is the normal approximation of the Mann-Whitney U with tie correction and no continuity
correction; two-sided p; Benjamini-Hochberg over all features within a group. Log fold change:
`log2(mean(expm1(x_in)) + 1) - log2(mean(expm1(x_out)) + 1)` for log1p-scaled values, the mean
difference for dsb. Groups: WNN clusters when present (else RNA, ATAC, protein), or `obs:COL` /
`file:PATH` labels. The top 100 per group by z are written to `tables/markers_<modality>.tsv`.

Peak accessibility uses the same groups, independently of `--markers`:
`--atac-markers lr|wilcoxon|none` defaults to `lr`. RapidGLM fits binomial
`in_group ~ intercept + log_depth + raw_peak_count`, with one reduced
`in_group ~ intercept + log_depth` fit per group and a two-sided likelihood-ratio
test per peak. Depth is the complete raw peak-count total, before feature
selection, transformed as `log(max(depth,1))`. No binarization is applied to
the predictor. `--atac-marker-min-pct` (default 0.05, inclusive range 0–1)
retains peaks with count > 0 in at least that fraction of cells in either arm.
Missing group labels exclude cells from both arms. Groups with fewer than two
cells in either arm produce no tests and are recorded as `insufficient_cells`.
BH adjustment includes all tested peaks within each group; failed tests remain
in the table and in the multiplicity denominator (as P=1 for adjustment).

A peak with a count > 0 in one arm only (in no cell of the group, or in no cell
outside it) has no finite coefficient: the estimate is infinite. Its LR statistic
is finite and is reported. In the limit the cells with a count are fitted exactly
and add nothing to the log likelihood, and the peak is zero in every other cell,
so the largest log likelihood the model can reach is that of the reduced model
fitted on the cells with a zero count (0 when those cells are all in one arm).
The statistic is twice that value minus twice the reduced model's log likelihood
on all cells, with one degree of freedom; it is decided from the counts, without
fitting the diverging model. These rows have `fit_status` `separation_limit` and
`test_valid` true, a missing coefficient and SE, and `z` signed by the arm
(positive when the peak is seen only inside the group). Their P values are
ranked, adjusted and counted like any other. Referring this statistic to
chi-square follows common practice (R's `glm`-based LR tests report the same
deviance difference); its calibration for an infinite estimate is not asserted.
Filter on `fit_status` to leave these rows out. A row stays invalid, with the
status of the full fit (`separation` as a rule), when the fit on the zero-count
cells is not itself a regular fit; a constant or aliased peak stays invalid
(`rank_deficient`).

The alternative `wilcoxon` calls the existing rank-sum implementation on the
normalized ATAC X layer, with the same raw-count prevalence filter and BH over
the retained peaks. For both tests, `logfc` is avg_log2FC using the RNA
`Log1pMean` formula on log1p(CP10K) peak counts; `mean_in` and `mean_out` are
means of that log1p layer, and `pct_in`/`pct_out` use raw counts. LR also reports
the raw-count coefficient, SE, LR statistic, fit status and test validity;
boundary estimates are diagnostics, not finite MLEs. Its `z` column is signed
sqrt(LR), using the coefficient's sign (the arm's for `separation_limit` rows),
and missing for invalid tests. Wilcoxon
has missing coefficient/SE and reports its z statistic.

`tables/markers_atac.tsv` keeps the first `--marker-top` tested peaks per group
(default 100; 0 keeps all), by ascending P value (feature index breaks ties;
missing P sorts with P=1). The record's `rows_per_group` states this display cap;
`full_rows_per_group` is 0 for the complete table.
`tables/markers_atac_full.tsv.gz` contains every tested peak. Both retain the
other marker tables' leading columns and append the fit diagnostics, with
round-trip double precision. The run record is under
`uns['analysis']['markers']['atac']` and `run_record.json`'s
`results.markers.atac`: test, filter, full-assay depth convention, group names,
per-group tested/untested/invalid counts, significant unique peaks and significant
peak–group tests at BH < 0.05, and the thread budget. For LR it also holds, per
group and in total, the rows tested through the limiting likelihood
(`separation_limit`) and the invalid rows by status (`invalid_by_status`).
Groups run sequentially;
RapidGLM parallelizes peaks within the analysis budget with one internal BLAS
worker. The caller's BLAS thread setting is restored when each LR call returns
or throws. `markers_atac` has its own stage timing.

`count` passes `[analysis] atac_markers,lr|wilcoxon|none` (default `lr`) to
`analyze run` and records the choice in `multiomics_run.json`. Its
`outs/summary.json` includes the test, group count, tested/untested/invalid
counts, and both significant unique-peak and peak–group counts at BH < 0.05.

### Marker tests as Seurat's `FindMarkers` runs them (`--marker-compat seurat5`)

`--marker-compat seurat5` stands for `FindAllMarkers` at its defaults on each assay: the
Wilcoxon test on the normalized values (the TF-IDF values for peaks), `logfc.threshold = 0.1`,
`min.pct = 0.01`, `min.cells.group = 3`, `return.thresh = 0.01`. The options it sets for the
rows, the fold change and the precision are described in "Compatibility values: the packages'
own defaults". The rest of this section describes three rules of the tests and the comparison
with the earlier reference chain, whose settings are explicit options now (`--atac-markers lr
--atac-marker-min-pct 0.05 --marker-min-pct 0 --marker-logfc-threshold 0
--marker-min-cells-group 0 --marker-max-pval none --marker-fold-change suite --marker-pct-round
none` beside the value).

The earlier reference chain calls Seurat 5.3.0's `FindMarkers` for each group against the other cells:
`test.use = "wilcox"` with `min.pct = 0` and `logfc.threshold = 0` on the normalized values of
RNA, protein and gene activity, and `test.use = "LR"` on the peak counts with the latent
variable `log1p(nCount_ATAC)` and `min.pct = 0.05`. Three rules of those calls differ from the
defaults above, and `--marker-compat seurat5` sets a single option for each (default `none`;
each option can be given by itself and overrides the value):

| option | default | with `--marker-compat seurat5` |
|---|---|---|
| `--marker-continuity` | `no` | `yes` |
| `--atac-marker-depth` | `log` | `log1p` |
| `--atac-marker-pct-round` | `none` | `3` |

- `--marker-continuity yes`: the Wilcoxon statistic is moved half a rank towards its
  expectation before the normal approximation, as R's `wilcox.test(correct = TRUE)` and the
  rank-sum test Seurat calls do. It applies to the Wilcoxon tables of RNA, protein and gene
  activity and to `--atac-markers wilcoxon`.
- `--atac-marker-depth log1p`: the depth covariate of the LR test is `log(1 + depth)`, the
  chain's latent variable, where the default is `log(max(depth, 1))`. This is the chain's
  choice of covariate, not a default of Seurat.
- `--atac-marker-pct-round 3`: `FindMarkers` rounds the two detection fractions (cells with a
  count over cells, inside the group and outside it) to three decimals with R's `round` and
  compares the rounded values with `min.pct`, so a peak detected in 4.95% of a group passes a
  minimum of 0.05. With the option the fractions are rounded the same way before the comparison
  with `--atac-marker-min-pct`, and `pct_in` and `pct_out` of the peak tables are the rounded
  values. R's `round` (4.0.0 and later) returns the nearer of the two neighbours with three
  decimals to the number as represented in binary, and the one with the even last digit when
  both are equally near; of the fractions that are a half in the third decimal, about half go
  up and half down (99/2000 goes up). `r_round3` reproduces it for the 4,200 such fractions
  with denominators 400, 2,000, 4,000, 6,000 and 10,000.

Against the chain's tables (Seurat 5.3.0), the chain's cells and its joint clusters as groups
(`--marker-groups file:`), all compatibility values, PBMC seeds 1 to 5 and HIV seeds 1 and 2:

| table | rows, suite / chain | largest \|difference of log10 P\| before | with `--marker-compat seurat5` |
|---|---|---|---|
| RNA (PBMC) | 439,212 to 475,813, equal | 0.014 to 0.027 | 2.2e-6 |
| gene activity (PBMC) | 232,728 to 252,122, equal | 0.014 to 0.027 | 2.2e-6 |
| peaks (PBMC) | before 979 to 2,372 fewer than the chain's 317,766 to 364,539; with the value equal in 5 of 5 | 0.079 to 0.112 | 3.0e-6 |
| RNA, gene activity (HIV) | 402,611 and 439,212; 213,334 and 232,728, equal | 0.006 | 2.2e-6 |
| peaks (HIV) | before 947 and 455 fewer than the chain's 165,840 and 151,506; with the value equal in 2 of 2 | 0.056 and 0.064 | 3.2e-6 |

The Wilcoxon tables print P with six significant digits, which is 2.2e-6 in log10; the peak
tables print 17. For peaks the median difference is 1e-15, and 99% of the rows (99.97% on HIV)
are within 1e-6; the largest differences are of the size at which R's `glm` stops iterating.
On constructed counts with peaks detected in 17 to 22 of 400 cells of a group and a minimum of
0.048 the tested peaks are Seurat's (281 of 281) and their P values agree to 2e-13 in log10
(test `marker_compat`).

Not reproduced with those earlier settings, and written to the run record
(`marker_compat_not_reproduced`): the fold-change, mean and adjusted-P columns, which stay
this command's (the Wilcoxon tables also keep unrounded detection fractions); the statistic of
a peak with counts in one group only, which is the limit of the likelihood here; the minimum
group size (two cells here, three in `FindMarkers`); and the row order. With the value alone
the fold change, the detection fractions, the group size and the listed rows are Seurat's;
the adjusted P, the means and the row order stay this command's.

Record: `params.resolved.marker_compat`, `marker_continuity`, `atac_marker_depth`,
`atac_marker_pct_round`, `marker_compat_reference` and `marker_compat_not_reproduced`, written
when one of the options is given; `results.markers.<modality>.method` names the continuity
correction, and `results.markers.atac.depth` and `.filter` the covariate and the rounding.

## Differential tests (Phase 4)

`multiomics-analyze differential` runs the pinned RapidGLM header-only library; no R or
Python is called. The author-approved contract is
`docs/contracts/RAPIDGLM_CONTRACT_20260927.md`. Responses are CSC **cells × features**,
equivalently CSR features × cells after a sparse transpose. Designs are row-major cells ×
covariates with an explicit intercept. Inputs must have aligned, unique cell and feature IDs.
The `counts` layer is required by default; `--layer X` is an explicit assertion that X is the
intended response, preventing accidental use of normalized values in a count-family fit.

- `da-lr`: binomial logistic `group ~ log_depth + covariates + raw_peak_count`, with a common
  reduced model and an LR test per peak. Depth is the full-assay raw peak total before feature
  selection, transformed as `log(max(depth,1))`. Peak counts are not implicitly binarized.
  A peak with a count > 0 in one arm only is tested through the limiting likelihood, as for
  peak markers above: `fit_status` `separation_limit`, `test_valid` true, `separation` and
  `coefficient_boundary` set, coefficient and SE missing, `iterations` those of the fit on the
  zero-count cells and `diagnostics_available` `limiting_fit`. The record counts these rows
  (`n_separation_limit_tests`) and the invalid rows by status (`invalid_tests_by_status`).
- `pseudobulk-nb`: aggregate cells into replicate × group units using RapidGLM; require two
  biological replicates per arm. Use NB ML with log full-assay unit totals as offsets. Numeric
  and categorical nuisance covariates must be constant within a unit. Pairing is represented
  explicitly by a replicate factor (`--factor-covariates replicate`), not inferred.
- `regression`: NB, Poisson, binomial or Gaussian with the treatment indicator appended to
  the nuisance design, tested by two-sided Wald or nested LR. Count families report log2FC
  and its SE; logistic effects are log odds and Gaussian effects are mean differences.
- [`normalisr`](NORMALISR.md) uses fixed guide calls for high-MOI RNA screens.
  The default for this method adjusts for other targets. The optional
  `--normalisr-mode ignore` fits one target at a time with the technical covariates.
  Both use Normalisr 1.0.0 normalization and analytic partial R² tests.
- `sceptre`: fixed pipe-separated upstream guide calls, guide-target metadata and either an
  explicit pair list (`--pairs`) or targets tested against every feature without a list
  (`--targets`). MOI and the non-targeting naming convention must be provided. Low MOI defaults
  to NT controls/permutations; high MOI to complement controls/CRT. Assignment and pair QC
  remain enabled, but engine cell QC is disabled because the input universe has already been
  filtered. This avoids applying the engine's fixed mitochondrial cutoff a second time.
  Full NB ML is the default null; the optional `sceptre` null recipe is explicit and recorded.
  The pin is RapidGLM `v1.9.4`. The library's own SCEPTRE defaults are a KS fit check, draws shared by target and no confirmation; this layer states the fit check, `reuse_draws`, the confirmation draws, the screens and the early stop on every call. With NT controls and `--null-model sceptre`, its pair
  nulls start from the response's all-cells reference and are refined to the cold fit's
  convergence criteria (`--null-start refine`, its default; `cold` gives the earlier nulls).
  The pin keeps the 1.4 policy,
  strict fitted-tail checks and automatic confirmation at
  `10*(last_budget+1)-1`: 199,999 total draws for budgets 499, 4,999, 19,999.
  Confirmation applies when a sound fitted tail extends beyond the last budget's
  reach; a rejected fit uses the empirical p-value. Association explicitly
  selects the strict check. Positive families use fixed budgets without tail
  approximation, sequential screening or early stopping, so need no fitted-tail
  confirmation. This was also the strict policy of the previous 1.3.0 pin.
  A pair's random draws depend on the seed, its feature name and its target only
  (`--stream-keys identity`), so its p-value is the same wherever the pair is listed, whatever
  else is requested and at any thread count. Pair QC requires a nonzero count in at least
  `--min-nonzero` treated cells and as many control cells. With `--targets`, a feature is
  requested when it has a nonzero count in at least `--min-nonzero` cells; the pairs that pass
  pair QC are tested and get rows equal to those of a list of the same pairs, and the others
  are counted by target and kind in `tables/ID.tally.tsv` (`few_treatment`: too few treated
  cells with a nonzero count; `few_control`: enough of those, too few control cells with one).

`--association-compat sceptre` (`association` and `differential --method sceptre`; in a count
experiment `[analysis] perturbation.association-compat,sceptre`) sets SCEPTRE's documented
defaults, with one exception: SCEPTRE's first-stage return is off, so every pair reaches the
fitted stage. The default is `none`, whose outputs do not change. The value sets single options,
each of which can still be given:

| Setting | Value | Source |
|---|---|---|
| Null model | `--null-model sceptre`: Poisson coefficients, then the NB size | SCEPTRE methods chapter; RapidGLM METHODS |
| Design | intercept, `log(n_umis)`, `log(n_nonzero)` (`--log-detected yes`; never in the site family of named tests); at high MOI also the guide `log(n_nonzero)` and `log(n_umis)` (`--log-guide-counts yes`); with several captures, the capture as a factor | SCEPTRE manual, `formula_object`, which sums the covariates, batch among them |
| Resamples | one set per target, shared by its pairs (`--reuse-draws yes`) | Chosen for this setting; SCEPTRE's methods chapter mentions recycling computation across permutation tests without details |
| Tail | skew normal accepted on its overall discrepancy (`--fit-check ks`), no confirmation draws (`--confirm-draws 0`) | SCEPTRE manual; RapidGLM `docs/SCEPTRE_STAGING.md` |
| Early exits | `--screen 0 --sequential-screen no --early-stop-p 0` | The exception above |
| Side, integration, adjustment | both, union, BH at 0.1 (the existing defaults) | `set_analysis_parameters` |
| Controls, resampling | NT cells and permutations at low MOI, complement and CRT at high MOI (the existing defaults) | SCEPTRE manual |
| Pair QC | 7 nonzero treated and control cells (the existing default) | `run_qc` |

Every family uses these settings, the positive controls included: they do not use the fixed
budgets of the default. CRT with non-targeting controls cannot share draws, so that combination
is refused. The batch is the obs column `capture` when it has more than one value, as in an object
pooled from several captures; with one value or no such column the design has no batch term. A
`differential --factor-covariates` list replaces this choice, and the record names the column
(`batch_covariate`). Three things are not SCEPTRE's and stay as in the default. Cells are those of
the analysis object: `run_qc`'s cell filters are not applied a second time. Guide calls are the
fixed calls of the object. The draw budgets stay 499, 4,999 and 19,999,
because SCEPTRE's documentation does not give its own; with `--screen 0` the skew normal is
fitted from the first budget. A count covariate that is constant, or another design column plus a
constant (for example guide UMIs when every call has the same count), is left out and named in
the record (`design_columns_left_out`). The record holds the value and every
resolved setting.

Every row, including missing target features and invalid fits, is preserved (with
`--targets`, every pair that passes pair QC). For `regression`, `da-lr` and `pseudobulk-nb`, BH
denominators include failed tests (p=1 for adjustment only). For `sceptre`, RapidGLM adjusts
within the discovery, negative-control and positive-control families separately, over the
pairs that pass pair QC (`--adjustment-family tested`): a pair that passes pair QC and whose
test then fails counts with p=1, and a pair that fails pair QC, or names a feature that is not
in the object, is outside the family and has no adjusted p-value. `--adjustment-family listed`
is the earlier family: every requested pair, the untested ones counting with p=1. With
`--stream-keys position` it reproduces the tables made with RapidGLM 1.2.0. The adapter
applies no adjustment of its own to this method. Undefined values are TSV `NA`, JSON `null`
and HDF5 NaN. Full alternative-fit diagnostics are carried for regression/DA, while SCEPTRE uses the
approved `pair_status_only` limitation: unavailable boundary/separation flags remain missing.
The complete table and parameters are written to TSV and
`uns['analysis']['differential'][test_id]` in a fresh output MuData. Existing analyses are
retained; duplicate test IDs are refused.

The build verifies the exact RapidGLM commit and clean tree. The initial supported numerical
backend is thread-safe OpenBLAS with one internal worker; the adapter checks that backend
and applies the single analysis thread budget to RapidGLM. Seed, design, offsets, feature
universe, all resolved engine options and backend identity are recorded. Biological gates
and performance comparisons are recorded separately from the API tests.

## Regulatory analysis (Phase 5)

`multiomics-analyze regulatory` consumes an existing, aligned `rna`/`atac` MuData.
It preserves the cell universe and writes a separate `motif` modality with z-scores
in `X` and bias-corrected deviations in `layers['deviations']`. Raw counts must be
explicitly selected (`--layer counts`, or `--layer X` for raw-count X). See
`multiomics-analyze --help-regulatory` for all flags. The bundled default is
`jaspar2026-untrimmed`, a pinned same-core variant of JASPAR 2026 CORE vertebrates
non-redundant (1,019 profiles); see
[Default motif collection](#default-motif-collection-and-short-motif-rules).
`--motif-collection jaspar2026` selects the unmodified release, and `--motifs` accepts
an alternative JASPAR-format PFM collection, including converted cis-BP matrices.

Scanning fetches BED-style peak intervals from an indexed FASTA. The background
is the pooled A/C/G/T GC fraction of the scanned sequences, with A=T and C=G,
clamped to [0.01,0.99]. Ambiguous bases invalidate overlapping motif windows.
PFMs receive 0.8 background-weighted pseudocounts per column. The scanner computes
`floor(1000 * natural_log_odds)` per base, then uses dynamic programming for the
exact discrete null distribution. Its threshold has upper-tail probability
strictly below 5e-5 per position and strand. Both strands are scanned and combined
into binary peak/motif incidence. A seven-base seed index only prunes impossible
windows; complete scores determine hits. Score quantization is explicit and can
produce small differences from continuous-score scanners.

Enrichment is an upper-tail hypergeometric test with BH adjustment over every
scorable motif; unscorable profiles have status `unscorable` and missing p-values. By default, up to 40,000 non-foreground peaks are sampled without replacement
using density-corrected GC matching (100 bins, Gaussian width 0.025), and the
foreground is included in the resulting population. `--universe` supplies an
explicit population. The actual population IDs and seed are exported. Matching
is constrained by the available peak population; it is not an exact balance claim.

chromVAR backgrounds use Cholesky-whitened log10 total accessibility and GC, a
50-by-50 grid, Gaussian width 0.1, density correction, and 50 draws with replacement
per peak. Per-peak seeds make results independent of thread count. Zero-count peaks
are excluded from sampling and map to themselves. A covariance ridge of
`max(1e-12, trace(covariance)*1e-10)` permits singular bias distributions. The global
peak-count fraction times each cell's total defines expected counts. The raw
relative deviation is corrected by the mean background deviation and divided by
its sample SD (ddof=1); repeated background peaks retain multiplicity. Empty motifs,
expected counts below 1, empty cells and zero background SD produce missing scores.
Motif Wilcoxon tests use only motifs with finite scores for all included cells;
excluded IDs are recorded, not converted to zero. Shared backgrounds can be supplied
for numerical comparisons.

Links correlate ATAC counts with RNA log1p(CP10K) within 500 kb of a strand-aware gene
TSS, using the peak midpoint. Genes/peaks need at least 10 nonzero cells and nonzero
variance. The Pearson correlation is computed for every such pair. The link test then
follows the default rule of Signac's `LinkPeaks`:

- A pair gets a background and a z-score only when its absolute correlation exceeds
  `--link-min-correlation` (0.05). Its peak gets up to 200 trans-chromosomal background
  peaks, sampled without replacement with Gaussian similarity in standardized GC, log1p
  total accessibility and log length, and the correlation is standardized against the
  correlations of those peaks with the gene. A peak's background is seeded by the peak, so
  it does not depend on the thread count or on which pairs are tested.
- A pair is returned when its one-sided normal p-value, `pnorm(-|z|)`, is below
  `--link-pvalue` (0.05).

`--link-min-correlation 0 --link-pvalue 1` tests and returns every pair. A returned pair
has the same row in both tables except for `padj`, and the same `link` number (its place
among the correlated pairs).

`pval` is the two-sided normal p-value, twice the value the rule compares with
`--link-pvalue`. `padj` is the BH adjustment of `pval` over every pair whose correlation
was computed, a pair without a z-score counting as p = 1; it is therefore no smaller than
in the every-pair table, and the family does not depend on the cutoffs. Signac applies no
multiple-testing correction; `padj` is an addition. With `--link-pvalue 1`, a pair with an
insufficient or constant background is kept with a failed status and missing p-values;
otherwise it is not returned. The run record gives the pairs correlated, passing the
correlation cutoff and returned, the two cutoffs and the BH family size. Missing or
ambiguous gene annotations are listed.

Known differences from Signac that remain: a peak is in a gene's window by its midpoint,
where Signac uses overlap with the window; genes and peaks need nonzero counts in at least
`--link-min-cells` cells (`>=`), where Signac requires more than `min.cells` (`>`); and
the background is drawn once per peak by the sampler above, where Signac draws one per
pair with its own sampler. A pair near the p-value cutoff can therefore be returned by one
tool and not the other. These describe the defaults; the opt-in compatibility values
below select different rules.

### Regulatory compatibility values

`--motif-compat chromvar` sets the chromVAR 1.30.1 defaults: 50 backgrounds,
50 bins, width 0.1, minimum expected count 1, and the run's seed for a single
R-compatible Mersenne-Twister stream. It also selects pooled sequence A/C/G/T
frequencies, GC divided by full sequence length, and the maximum-score policy
for profiles whose requested tail is unattainable. The reference scanning call
uses pseudocount 0.8 and motif P 5e-5. Every explicit single option overrides
the preset. `--motif-compat native` and absence of the new options preserve
the previous defaults.

The new single options are `--motif-background gc-symmetric|sequence`,
`--motif-gc-denominator acgt|all`, and `--background-draw native|chromvar`.
The chromVAR draw visits occupied bins in order, peaks in input order within
each bin, then iterations; each alias draw consumes one uniform. It does not
regularize a singular covariance or admit zero-accessibility peaks. Existing
options control iterations, bins, width, pseudocount, P and short profiles.
The full compatibility workflow selects peaks with positive total counts in
the requested layer before scanning and drawing backgrounds, as the reference
wrapper does before calling chromVAR. It records the retained count and excluded
peak IDs. Supplied matches must cover the original peak order and are subsetted
consistently; supplied background indices refer to the retained peak order in
`peak_motifs.h5ad`. The original ATAC assay is retained in the output object and
used for link analysis. `--scan-only` continues to scan all input peaks.
With precomputed matches, this mode reads numeric GC bias directly, preserving
its stored precision; the default retains its previous text conversion.
The value sets `--motif-scoring moods`, the rules of MOODS 1.9.4.1, the scanner
behind motifmatchr: log2 odds in double precision with pseudocount 0.8; a
threshold from the null distribution of the scores rounded to 1/2000, the lowest
rounded score whose upper tail is at most P; the forward profile's threshold on
both strands; for a profile that cannot reach P, its best score less half its
smallest column gap; and a profile shorter than 7 bases cannot end on the last
base of an A/C/G/T run. `--motif-scoring native` keeps the integer log-odds
scanner and its exact discrete tail.
For exactly equidistant bias-grid points, native coordinate rounding also
differs from nabor's tie order; biological background equality does not claim
equivalence for that edge case.
An A/C/G/T run shorter than MOODS's 7-base window follows this scanner's boundary
rule, and the scan record counts such runs (`acgt_runs_under_window`). These
limits appear in the opt-in record.

`--link-compat signac` selects Signac 1.15.0 `LinkPeaks` defaults in one serial
call. RNA `X` is used unchanged, corresponding to the supplied Seurat `data`
layer. Distance is 500,000, minimum cells 10, backgrounds 200, absolute score
cutoff 0.05, and P cutoff 0.05. Genes and peaks must be detected in strictly
more than the minimum cells; peaks overlap the strand-aware TSS window; a
gene requires two cis peaks. Genes follow the supplied annotation order.
Each passing pair consumes a fresh weighted sample without replacement from
the single R-compatible stream initialized with the run's seed. The score
cutoff therefore affects all later draws.

For the planned Part D speed comparison, the R chain instead runs its parallel
link wrapper with 16 workers, matching the suite's 16 threads. The wrapper
assigns eligible genes round-robin in RNA feature order and initializes
L'Ecuyer-CMRG worker streams from the run's seed. Each worker calls Signac
1.15.0 `LinkPeaks` on its assigned genes. Changing the worker count changes
the partition and background draws, so the returned links differ slightly
from the serial call's. The D1 agreement comparisons retain the single serial
call described above. This describes the approved comparator protocol; no
timed Part D result is established by these compatibility checks.

The following single options override the link value:

| Option | Native default | `signac` |
|---|---|---|
| `--link-window` | `midpoint` | `overlap` |
| `--link-detection` | `at-least` | `more` |
| `--link-sampler` | `native` | `signac` |
| `--link-rng` | `native` | `r` |
| `--link-trans` | `chromosome` | `prefix` |
| `--link-min-peaks` | 1 | 2 |
| `--link-p-column` | `two-sided` | `one-sided` |
| `--link-p-adjust` | `bh` | `none` |
| `--rna-layer` | `counts` | `X` |
| `--link-rna-normalization` | `log1p` | `none` |
| `--link-gene-order` | `expression` | `annotation` |
| `--link-gene-names` | `annotation` | `annotation` |
| `--link-gc-source` | `motif` | `sequence` |

`--link-gene-names input` retains input feature IDs in the table when comparing
to an ID-labelled reference. Coordinate selection still requires the same
collapsed annotation. Matching covariates for `signac` are GC percent, raw
total count, and sequence length. `sequence` obtains combined C/G counts from
the supplied FASTA divided by full peak length, as `RegionStats` does, rather
than reusing the motif bias or its display-rounded representation. Their singleton Gaussian densities use
bandwidth 1, 512 points and R's default range; interpolation assigns 0.0001
outside that range. The product of the three weights feeds weighted sampling.
The fixed singleton convolution is numerical output of public R 4.5.0 calls,
retaining its FFT rounding because near ties affect weight ordering. No R
implementation source is included. Chromosome exclusion uses Signac's prefix
rule, so `chr1` also excludes `chr10`. Returned P is one-sided, unadjusted,
and strictly below the selected cutoff. The suite retains its table schema
and traversal ordering, and requires enough trans candidates for the
requested background size. R's double RNA values are read into the suite's
single-precision sparse storage; correlation rounding can remain.

The compatibility record, emitted only when a new option is supplied, lists
resolved values and limitations. R-compatible seeds range from 0 through
2147483647. No default regulatory calculation or default record is changed.
The procedure and public-interface experiments are described in
[`R_BEHAVIOR.md`](../validation/regulatory_same_seed/R_BEHAVIOR.md).

The normal approximation behind these p-values is known to be anti-conservative for
sparsely detected pairs (Su et al., Nature Communications 2025, scMultiMap; Leblanc and
Lettre, Scientific Reports 2023), so links are candidates, and they do not establish
causal regulation.

## Perturbation response and gene scores (Phase 6)

`multiomics-analyze perturbation` consumes aligned MuData with original target labels
and explicit NT controls. RNA is log1p(CP10K) from the chosen raw layer. It writes
cell scores/classes to observation metadata, selected differential-gene perturbation
signatures to a `perturbation` modality, and model diagnostics/control neighbor indices.
Run `multiomics-analyze --help-perturbation` for all flags.

Every cell needs a label in the target column. `--unlabelled-cells drop` leaves
cells with an empty or missing label out of every step and records how many in
the run record (`results.unlabelled_cells`), in `uns` and in the log; the default,
`error`, stops. `multiomics count` passes `drop` (for DOGMA-plex, cells without a
condition call).

By default, the signature uses 40 scaled RNA PCs from 2,000 VST HVGs; an existing
RNA embedding can be supplied to isolate downstream differences. Each cell's
signature follows Seurat 5.3.0: `log1p(mean(expm1(log_expression[NT neighbors])))
- log_expression[cell]`, an expected-minus-observed residual using 20 exact nearest
NT neighbors in the optional signature split. NT cells include themselves as eligible neighbors,
matching Seurat's convention. Distance ties use cell order. Insufficient controls
are errors. Classification can use a separate split; the default pools splits,
as in the Seurat vignette.

For each target, initial RNA differential genes use two-sided tie-corrected Wilcoxon,
Bonferroni over the complete feature universe, adjusted p < 0.05, min.pct 0.1, and
absolute Seurat-v5 log2 fold change >= 0.25:
`log2((sum(expm1(target))+1)/n_target) - log2((sum(expm1(NT))+1)/n_NT)`.
This initial feature set stays fixed during the ten classification iterations.
At least five DE genes and five perturbed cells are required. Signatures are scaled
within target+NT cells, with an upper clip at 10, then projected onto the current
perturbed-minus-NT mean direction. A Gaussian mixture fixes the NT mean/SD while
fitting the second component. By default the fit is started from three mixture weights
(0.25, 0.5, 0.75) and the best likelihood is retained.
EM allows 5,000 iterations, an absolute likelihood tolerance of 1e-8 and an SD floor
of NT SD times 1e-6. As in Seurat, the classification probability uses equal prior
component densities, with threshold >0.5; fitted mixture weights are diagnostic.
Insufficient DE genes yield NP. Failed/degenerate fits yield `Unclassified`; iteration
caps and insufficient final cells remain explicit. Numerical parity is assessed,
not assumed.

**Seurat's Mixscape at its own defaults (`--mixscape-compat seurat5`).** The value sets
every option of the signature, the classification and the LDA to what Seurat 5.3.0 does
when its functions are called at their defaults: an argument takes the function's own
default, and where a function has none (the number of control neighbours) the value of the
Mixscape vignette. Each option can be given by itself and then overrides the value.

| option | default | with `--mixscape-compat seurat5` | Seurat |
|---|---|---|---|
| `--embedding` | `computed`: the stage's own PCA of `--hvg` variable genes on the labelled cells | `X_pca`: the RNA PCA of the run | `CalcPerturbSig(reduction = "pca")` |
| `--pcs` | 40 | 15 | `ndims = 15` |
| `--neighbors` | 20 | 20 | `num.neighbors` has no default (`NULL` stops the function); the vignette's 20 |
| `--signature-features` | `de`: the Mixscape genes | `variable`: the variable genes of the RNA modality, then the Mixscape genes outside them | `features = NULL` |
| `--min-de-genes`, `--min-cells`, `--iterations`, `--logfc`, `--de-pvalue` | 5, 5, 10, 0.25, 0.05 | the same | `RunMixscape(min.de.genes = 5, min.cells = 5, iter.num = 10, logfc.threshold = 0.25)`, adjusted P below 0.05 |
| `--mixscape-de-test` | `suite`: Wilcoxon without continuity correction, fractions as they are | `seurat5`: the test as `FindMarkers` runs it | `FindMarkers(test.use = "wilcox", min.pct = 0.1)` |
| `--mixscape-em-start` | `three`: weights 0.25, 0.5, 0.75, best likelihood | `r`: the one start described below | `normalmixEM` without mixing proportions |
| `--mixscape-em-at-cap` | `unclassified`: a fit that reaches 5,000 iterations without meeting its tolerance leaves the target's cells `Unclassified` | `classify`: the cells are classified from the fit at the cap | the fit is used as returned |
| `--mixscape-lda-genes` | `target`: the Mixscape genes of the target | `class`: recomputed from the classified cells (see the LDA below) | `PrepLDA` |
| `--lda-pcs` | 10 | 10 | `PrepLDA(npcs = 10)` |

- The embedding. `CalcPerturbSig` finds the control neighbours in the first 15 components
  of the object's PCA, by an exact search. With the value the stage takes the RNA PCA the
  run stage wrote (`X_pca`) and stops with a message when the object has none or fewer than
  15 components. Without the value it computes its own PCA on the labelled cells, as
  before; `--embedding computed` spells that out.
- The features of the signature. With `features = NULL` Seurat's signature assay holds the
  variable features of the RNA assay (2,000 at its defaults), and `RunMixscape` then adds
  the signature of every Mixscape gene outside them, from the stored neighbours. The
  signature of a gene, and with it every class, is therefore the same whatever the assay
  holds. `variable` gives the signature object the same features: the variable genes the
  run stage marked (`var` `highly_variable`, in the order of `highly_variable_rank`; the
  stage's own under `--embedding computed`; every feature when the modality marks none, as
  `CalcPerturbSig` does), then the Mixscape genes outside them in the order of the features
  (Seurat appends them target by target). `all` holds every RNA feature, a dense matrix of
  cells by features.
- The test of the Mixscape genes. `RunMixscape` takes the genes of a target from
  `FindMarkers(test.use = "wilcox", logfc.threshold, min.pct = 0.1)` with adjusted P below
  0.05. `seurat5` runs the suite's test with that function's conventions: the continuity
  correction, its tie term (`--effect-ties below-largest`, described with the effect
  tables) and the detection fractions rounded to three decimals before the minimum. The
  genes of an LDA class are selected by the same test.
- The start of the fit. `RunMixscape` gives its mixture fit (mixtools' `normalmixEM`, first
  component fixed at the control mean and SD) no mixing proportions, and the function then
  draws them from R's generator. The draw is not random in effect: `RunMixscape` looks up
  the cells of the target right before each fit, and that lookup (SeuratObject's
  `WhichCells`) calls `set.seed(1)`. The start is therefore always the first two uniforms
  after `set.seed(1)`, normalized: 0.41640 for the control component and 0.58360 for the
  perturbed one. The fit is the same under any seed of the session (shown on the chain's
  objects by repeating its call under other seeds).

- With `r` the fit is the one `normalmixEM` returns for `RunMixscape`'s call. Its
  iteration is not the plain EM update, which was established from the values the function
  returns after one, two, three, 60 and up to 5,000 iterations on constructed data, not
  from its source (mixtools is under the GPL): it takes the posteriors, updates the
  proportion and the mean of the perturbed component, takes the posteriors again with
  those, and updates the standard deviation and the proportion from them; it stops when
  the log-likelihood rises by less than 1e-8, or after 5,000 iterations with the parameters
  of the last one. On the constructed cases the parameters agree to 2e-15 and the number
  of iterations is the same (unit case `mixscape_mixture_is_the_fit_runmixscape_gets`,
  reference written by `validation/mixscape_compat/`).
- A fit at the cap: `normalmixEM` prints that it has not converged and returns, and
  `RunMixscape` classifies from what it returns. With `classify` the suite does the same and
  says so: the status of the target ends in `_em_at_cap` and the model table has the column
  `em_fits_at_cap` (the fits of the target that stopped at the cap).

Against the reference chain run at the package defaults (Seurat 5.3.0, mixtools 2.0.0;
`CalcPerturbSig(ndims = 15, features = NULL, num.neighbors = 20)`), CAT-ATAC, 20 targets,
`--mixscape-compat seurat5` and no other Mixscape option (the data's own options aside:
target column, control label, `KD`). Inputs: the run stage's object on the chain's kept
cells and its peak set, with the chain's RNA embedding (50 components) and its 2,000
variable genes written into it, so that the perturbation stage is what is measured:

| | seed 1 | seed 2 |
|---|---|---|
| labelled cells (suite / chain) | 5,865 / 5,865 | 5,881 / 5,881 |
| cells with the chain's 20 control neighbours, in its order | 5,865 of 5,865 | 5,881 of 5,881 |
| features of the signature (suite / chain / both) | 2,101 / 2,101 / 2,101 | 2,100 / 2,100 / 2,100 |
| signature, largest difference | 3.8e-7 | 3.8e-7 |
| targets with the chain's Mixscape genes | 19 of 19 (10 classified) | 19 of 19 (12 classified) |
| first projection, largest difference | 2.1e-7 | 3.2e-7 |
| cells with the chain's class | 5,865 of 5,865 | 5,881 of 5,881 |
| classes KD / NP / NT | 1,474 / 2,754 / 1,637 | 1,659 / 2,592 / 1,630 |
| posterior probability, largest difference | 1.4e-7 | 1.5e-7 |
| targets with a fit at the cap | SLTM, ZBED6 | ZBED6 |

On the run stage's own RNA embedding and variable genes (`--rna-compat seurat5`, 2,000
genes, 50 components) the result depends on the run stage. In seed 1 its 2,000 variable
genes are the chain's and its embedding agrees to 1.3e-6 in the first 15 components: every
figure of the seed-1 column is the same (one cell has its 20 neighbours in another order).
In seed 2 four of the 2,000 variable genes differ. They are eight genes tied at the cut:
their standardized variances are equal here and differ in the last digit in R, which
decides its choice. The embedding then differs (up to 0.09 in the first 15 components),
5,768 of 5,881 cells have the chain's 20 neighbours and 5,879 of 5,881 its class. The
effect tables do not read the embedding and are the chain's in both seeds.

The earlier reference chain called `CalcPerturbSig` with 10 components and every RNA
feature. `--mixscape-compat seurat5 --pcs 10 --signature-features all` on its inputs gives
its classes as before: 5,869 of 5,869 cells in seed 1 and 5,881 of 5,881 in seed 2
(posterior probabilities within 1.4e-7; with the default fit 5,650 and 5,656, the cells of
ZBED6 being `Unclassified`).

The chain's classes of the targets whose fit stops at the cap are reproduced cell for cell.
Not reproduced, and written to the record with the value
(`params.mixscape_compat_not_reproduced`): the restarts of `normalmixEM` from random values
when a fit breaks down (none occurred in these runs); a target with fewer than `--min-cells`
cells in an arm, which gets no genes here while `FindMarkers` tests from three cells;
`RunMixscape`'s handling of fewer perturbed cells than the minimum and of a posterior of
exactly 0.5; the order of the Mixscape genes appended to the signature; and, for the LDA,
the components of a class whose gene set is barely larger than the number of components
(below). The value follows `PrepLDA` at its own defaults (`de.assay = "RNA"`) and `RunLDA`,
as the Mixscape vignette and the reference chain call them. `MixscapeLDA` called with its
own default `assay = NULL` hands `PrepLDA` no assay, and the genes of a class are then
selected on the signature assay (read from Seurat's source; not run). No step draws from
`--seed` in a way that changes a converged result: in Seurat the start of the fit is fixed
by `set.seed(1)` and the `RunPCA` inside `PrepLDA` keeps its own seed. The record has
`params.mixscape_compat`, the resolved options (`embedding`, `pcs`, `neighbors`,
`signature_features`, `mixscape_de_test`, `mixscape_em_start`, `mixscape_em_at_cap`,
`mixscape_lda_genes`, `lda_pcs`), the values the value sets (`mixscape_compat_sets`) and
the reference when one of the options is given, and `results.signature_features` (source
and number of the features) unless the signature holds the Mixscape genes only.

LDA projects class-specific signature PCs (ten per class by default) into all cells,
then solves a within-class-whitened discriminant problem. KO/KD and NT cells train
the axes; NP/Unclassified cells are projected only. Within-class eigenvalues below
max(1e-12, largest*1e-8) are removed and the retained rank is recorded. Classes with
insufficient markers/cells are excluded from the PCA feature construction. This
rank-controlled Eigen implementation can differ from Seurat/MASS LDA; an unavailable
LDA is recorded rather than filled with zero axes.

**LDA gene sets (`--mixscape-lda-genes`).** By default the genes whose signature gives a
class its components are the Mixscape genes of the target: differential between all
cells of the target and the controls (`target`). Seurat's `PrepLDA` computes them again
on the object it is given, which in the reference chain holds the classified cells and
the controls: the differential genes of the classified cells of the target against the
controls, by the same test (`class`; set by `--mixscape-compat seurat5`). The signature
of a recomputed gene is taken from the stored control neighbours by the formula of the
signature step. A class needs more genes than components, as before. With `class` the
genes of every class are written to `tables/mixscape_lda_genes.tsv` and to the record
(`results.lda.class_genes`), and the components of the classes to the signature object
(`obsm/X_mixscape_lda_components`; `results.lda.component_classes` names the classes in
the order of the columns).

Against the chain's `PrepLDA` and `RunLDA` (Seurat 5.3.0) on CAT-ATAC at the package
defaults (the runs and inputs of the Mixscape table above), `--mixscape-compat seurat5`, on
the cells of the chain's LDA:

| | seed 1 | seed 2 |
|---|---|---|
| cells of the LDA; targets | 3,111; 10 | 3,289; 12 |
| classes with the chain's gene set | 10 of 10 | 12 of 12 |
| classes with components (suite / chain) | 6 / 6 | 5 / 5 |
| classes whose ten components are the chain's (\|r\| above 0.999999 each) | 6 of 6 | 4 of 5 |
| largest difference of a component, those classes | 2e-7 to 4e-4 (the last ones) | 3e-7 to 2e-3 (the tenth) |
| LDA axes (suite / chain) | 10 / 10 | 12 / 12 |
| canonical correlations of the axes | all within 9e-10 of 1 | ten within 3e-8 of 1, then 0.9976 and 0.988 |
| same-numbered axes: \|r\|; largest coordinate difference | 1.000000 each; 3e-5 to 2e-4 | 0.990 to 0.99998; 0.04 to 0.6 |

In seed 1 the LDA embedding is the chain's to 2e-4 of a coordinate. In seed 2 the first
quantity that differs is the ninth component of the class BRD2, whose gene set has 11
genes: Seurat's `RunPCA` asks R's irlba for 10 of 11 singular vectors there, and irlba
returns with the warnings that too large a share of the singular values is asked for and
that it did not converge. Its last two singular values are 39.22 and 38.76 where a full
decomposition of the same matrix (R's `svd`) has 39.41 and 38.89, and the two sets of cell
scores have a lowest canonical correlation of 0.966. The suite's ten components of that
class are those of the converged decomposition (eight of them the chain's to 7e-7); the two
LDA axes that differ follow from the other two, and the unconverged vectors are not
reproduced.

The same case occurred in the earlier reference chain (10 components, every RNA feature in
the signature; reached now with `--mixscape-compat seurat5 --pcs 10 --signature-features
all`), in the other seed:

| earlier chain | seed 1 | seed 2 |
|---|---|---|
| classes with the chain's gene set | 10 of 10 | 12 of 12 |
| classes with components (suite / chain) | 6 / 6 | 5 / 5 |
| classes whose ten components are the chain's (\|r\| above 0.999999 each) | 5 of 6 | 5 of 5 |
| largest difference of a component, those classes | 3e-7 to 1.2e-3 (the tenth) | 3e-7 to 1.6e-3 (the tenth) |
| LDA axes (suite / chain) | 10 / 10 | 12 / 12 |
| canonical correlations of the axes | eight within 3e-9 of 1, then 0.989 and 0.842 | all within 6e-9 of 1 |
| same-numbered axes: \|r\|; largest coordinate difference | 0.23 to 0.9998 | 1.000000 each; 5e-5 to 4e-4 |
| before (`target` genes, default fit): canonical correlations | 0.98 to 0.52 (9 axes against 10) | 0.98 to 0.52 (11 against 12) |

There the first quantity that differs is in seed 1: the tenth component of the class ADNP, whose
gene set has 12 genes. Seurat's `RunPCA` asks R's irlba for 10 of 12 singular vectors there,
and irlba returns with the warnings that too large a share of the singular values is asked
for and that it did not converge; the tenth vector it returns has a singular value of 39.09
where a full decomposition of the same matrix (R's `svd`) has 39.84, and correlates 0.27 with
the full decomposition's tenth. The suite's ten components of that class are the full
decomposition's (lowest canonical correlation 1.000000000 against R's `svd` of the chain's
matrix). The two LDA axes that differ follow from that component; the unconverged vector is
not reproduced. In seed 2 no class is in that case and the LDA embedding is the chain's to
4e-4 of a coordinate, which is what the tolerance of the decompositions leaves in the tenth
component of a class.

Module scores subtract mean matched-control expression from mean gene-set expression.
Genes are placed in 24 equal-frequency mean-expression bins, with seeded tie ordering;
100 controls per gene are sampled without replacement and combined as a unique union.
Small bins cap draws and report the cap. Exact symbol matching is required, ambiguous
symbols are errors, missing genes are listed, and empty sets produce missing scores.
Control genes can be supplied explicitly for arithmetic comparisons. The native RNG
and tie handling differ from R. Cell-cycle scoring uses S/G2M modules with control
count equal to the smaller input set: both scores negative => G1, otherwise the
larger => S/G2M, ties => Undecided, missing scores => Unscored. The pinned human
Seurat 2019 sets are in `analysis/data/gene_sets/`.

Effect tables compare each original target against NT, optionally within each cluster,
across RNA, protein and ATAC, on RNA log1p(CP10K), protein per-cell CLR and ATAC
log-TFIDF. A feature passes the detection rules when it is detected (value > 0) in at
least a minimum fraction of the cells of either arm and in at least a minimum number of
cells of either arm. It is tested when its absolute log2 fold change also reaches a
threshold (RNA and protein under every set; accessibility under the Seurat sets). Features
that are not tested are not listed.
`--effect-compat` names a set of these rules. Each value also has its own option, which
overrides the set.

| | `none` (default) | `seurat5` | `seurat4` |
|---|---|---|---|
| minimum fraction, `--effect-min-pct` | 0.01 | 0.01 | 0.1 |
| fold-change threshold, `--effect-logfc` | 0.1 | 0.1 | 0.25 |
| RNA `effect` | `log2((sum(expm1(x))+1)/n)` difference | the same | `log2(mean(expm1(x))+1)` difference |
| minimum detecting cells, `--effect-min-feature-cells` | 10 | 0 | 0 |
| fractions rounded, `--effect-pct-round` | `none` | `3` | `3` |
| continuity correction, `--effect-continuity` | `no` | `yes` | `yes` |
| tie term, `--effect-ties` | `all` | `below-largest` | `below-largest` |
| cells per arm, `--effect-min-group-cells` | the value of `--min-cells` (5) | 3 | 3 |
| accessibility test, `--effect-atac-test` | `lr` | `wilcoxon` | `wilcoxon` |
| accessibility minimum fraction, `--effect-atac-min-pct` | 0.05 | 0.01 | 0.1 |
| accessibility minimum detecting cells, `--effect-atac-min-feature-cells` | 3 | 0 | 0 |
| accessibility fold-change threshold, `--effect-atac-logfc` | 0 (not applied) | 0.1 | 0.25 |
| accessibility `effect`, `--effect-atac-fold-change` | `mean-diff` | `signac` | `signac` |

`none` is the suite's set: the detection fraction, fold-change threshold and fold change
of Seurat 5 with a floor of ten detecting cells. Below a few detecting cells the normal
approximation of the rank-sum test gives P values far below the exact probability, and
the floor keeps such features out of the table. Earlier builds named this set `seurat5`,
and it was and is the default.

`seurat5` is what Seurat 5.3.0's `FindMarkers(ident.1 = target, ident.2 = control, assay)`
does with its defaults, for every modality, and nothing of the suite's:

- `min.pct = 0.01` is compared with the two detection fractions after they are rounded to
  three decimals (`round(x, 3)` as R rounds), and the table holds the rounded fractions:
  0.0095 passes a minimum of 0.01.
- `logfc.threshold = 0.1` on the fold change with the pseudocount added to each arm's sum.
- The Wilcoxon P carries the continuity correction (the statistic is moved half a rank
  towards its expectation).
- The tie term. Seurat runs its Wilcoxon test through presto when that is installed
  (1.0.0 in the reference chain). The P that comes back is that of R's `wilcox.test(correct
  = TRUE, exact = FALSE)` on the same values, except for a feature whose largest value is
  shared by several of the compared cells: the tie term then lacks the group of that
  value, the variance is larger and so is P. This was established from the values the
  function returns on constructed data (presto is under the GPL and its source was not
  read): with every positive value distinct the two P values are the same, with every
  positive value held by two cells they differ in each case, and leaving the largest
  group out of the term gives presto's P to 4e-14 on every row of the constructed tables
  (one gene row and 35 to 37 peak rows otherwise differ, by up to 1.4e-5 in log10 P).
  `--effect-ties below-largest` follows it; `all` is the term of `wilcox.test`. The stage
  leaves the group out when the largest value is above zero, which covers RNA and
  accessibility values. For values at or below zero the function's result depends on
  whether its input is a dense or a sparse matrix (probed on constructed data, not
  characterised); this concerns protein values only, which the sets do not reproduce.
- No floor on detecting cells: `min.cells.feature = 3` is read by Seurat's Poisson and
  negative binomial tests only (in its source the value reaches no other test), so a
  feature detected in one cell is tested.
- `min.cells.group = 3`: a comparison needs three cells in each arm. Seurat stops when an
  arm has fewer; here the comparison is left out and counted (`skipped_insufficient_cells`).
- A peak assay gets the same call: the Wilcoxon test on its data layer, the same minimum
  fraction and the same threshold (below).

`seurat4` holds the `FindMarkers` defaults that Seurat 4 documents (`min.pct = 0.1`,
`logfc.threshold = 0.25`, the pseudocount added to the mean, `min.cells.group = 3`, and
`min.cells.feature` documented as used by the Poisson and negative binomial tests only).
Seurat 4 was not run: the rounding, the continuity correction, the tie term and the
accessibility call are set as established for 5.3.0.

Before this change `seurat5` and `seurat4` left the accessibility options and the tie
term outside their sets. A command or experiment file that names one of them now gets
other accessibility tables (the Wilcoxon test in place of the LR test) and, for the few
features whose largest value is shared, another P; omitting the option or giving `none`
gives the earlier default tables byte for byte.

RNA and protein use the two-sided tie-corrected Wilcoxon test under the normal
approximation. The protein `effect` is the CLR mean difference, and its threshold is
applied in log2 units (`|effect| / ln 2`).

**Accessibility under `none`** uses the LR test of the peak markers (`--effect-atac-test
lr`), target cells against the control cells of the comparison: `in_target ~ log_depth +
raw peak count` against `in_target ~ log_depth`, with depth the full-assay raw peak total.
The covariate is `log(max(d, 1))` of that total d, or `log(1 + d)` with
`--effect-atac-depth log1p`, the earlier reference chain's latent variable.
Its detection rules are 5% of the cells of either arm (`--effect-atac-min-pct`), as for
peak markers, and three cells (`--effect-atac-min-feature-cells`); no fold-change
threshold is applied. `mean_target`, `mean_control` and `effect` are the log-TFIDF means
and their difference, `z` is the signed square root of the LR statistic, and the table
carries the peak-marker columns `coefficient`, `standard_error`, `statistic`,
`test_valid` and `fit_status`. A peak with counts in one arm only is tested through the
limiting likelihood (`separation_limit`), as for peak markers. A row without a test
(`test_valid` false) has no P value, is listed last and is never called.
`--effect-atac-test wilcoxon` gives the Wilcoxon test on log-TFIDF; its two detection rules
are then those of the Wilcoxon tests (`--effect-min-pct`, `--effect-min-feature-cells`)
unless the accessibility options are given.

**Accessibility under the Seurat sets** is `FindMarkers` at its defaults on a peak assay,
as for RNA. The call reads the data layer, which in a Signac workflow holds
`RunTFIDF(method = 1)` values of every cell of the object:

- The test is the Wilcoxon test on those values (`--effect-atac-test wilcoxon`), with the
  continuity correction and the tie term of the set; there is no depth covariate.
- The detection fractions are of those values, rounded as for RNA, with the set's minimum
  (0.01); there is no floor on detecting cells.
- The fold-change threshold applies to peaks too (`--effect-atac-logfc`, 0.1).
- The fold change is Signac's. A peak assay is Signac's `ChromatinAssay`, and Signac
  registers its own fold-change method for that class, which `FindMarkers` then uses:
  `log2(mean(x) + 1e-4)` of the target minus that of the control, on the data-layer values
  x, without `expm1` (`--effect-atac-fold-change signac`). Seurat's own fold change,
  `log2((sum(expm1(x))+1)/n)`, applies when the same values sit in a plain assay
  (`--effect-atac-fold-change seurat5`; `seurat4` is `log2(mean(expm1(x))+1)`). A peak has
  the same P and fractions either way; the rows of the table differ, because the threshold
  meets another fold change.
- With `signac`, `seurat5` or `seurat4` the accessibility values (tested, averaged and
  counted as detected) are the log-TF-IDF values over every cell of the input, before
  unlabelled cells are dropped, as the data layer of the object is; with `mean-diff` they
  are computed on the labelled cells. `mean_target` and `mean_control` are their means.
- Under a Seurat set the three accessibility thresholds are those of the Wilcoxon options
  (`--effect-min-pct`, `--effect-min-feature-cells`, `--effect-logfc`), one call serving
  every modality, unless the accessibility options are given. With
  `--effect-atac-fold-change mean-diff` a threshold is read in log2 units
  (`|effect| / ln 2`).

The earlier reference chain did not call `FindMarkers` at its defaults for peaks: it
tested slices of the peak matrix held in plain assays with `FindMarkers(test.use = "LR",
slot = "counts", latent.vars = "log_depth", min.pct = 0.05, logfc.threshold = 0)`. Each of
its arguments is a single option over the value: `--effect-compat seurat5
--effect-atac-test lr --effect-atac-min-pct 0.05 --effect-atac-logfc 0 --effect-atac-depth
log1p --effect-atac-fold-change seurat5`. Seurat takes its fold change and its detection
fractions from the data layer whatever layer the test reads (`slot = "counts"` moves the
test only). Signac's documented recipe, `FindMarkers(test.use = "LR", latent.vars =
"nCount_peaks")`, differs again: its predictor is the TF-IDF value, not the raw count; its
covariate is the raw depth, not its log; and it keeps the fold-change threshold.

`padj` is Benjamini-Hochberg over the features of the comparison that pass the detection
rules. A feature dropped by the fold-change threshold only stays in that family with
P = 1 and is not listed, as a peak-gene pair under the correlation cutoff stays in the
family of the link table; a row without a test also counts as P = 1.
`padj_bonferroni` is P times the number of features of the modality, capped at 1, as
Seurat reports its adjusted P. `pct_target` and `pct_control` are the detection
fractions. A feature detected in the target cells and in no control cell can pass the
rules and be called; the record counts such calls.

The record holds the set and the resolved values (`params.effect_*`; `effect_pct_round`,
`effect_continuity`, `effect_ties`, `effect_min_group_cells`, `effect_atac_depth`,
`effect_atac_fold_change`, `effect_atac_logfc` and, under a Seurat set,
`effect_compat_reference`, the values the set gives (`effect_compat_sets`) and
`effect_compat_not_reproduced` when `--effect-compat` or one of these options is given)
and, per modality
(`results.effects.<modality>`), the test, the rules and, per comparison, the features
dropped by each rule (a feature is counted under the first rule that drops it), tested,
the BH family (`bh_family`), and called at 0.05 by each adjustment, with the called
features that have no detection in one arm (`called_*_one_arm_only`); under LR also
`invalid` and `separation_limit`.

`--effect-compat seurat4 --effect-min-pct 0 --effect-min-feature-cells 0 --effect-logfc 0
--effect-pct-round none --effect-continuity no --effect-ties all --effect-min-group-cells 5
--effect-atac-test wilcoxon --effect-atac-fold-change mean-diff` gives the tables of the
builds before the detection rules: every feature, Wilcoxon, BH over all features.

Against the Seurat effect step of the reference chain at the package defaults (Seurat
5.3.0, Signac 1.15.0, presto 1.0.0; `FindMarkers(ident.1 = target, ident.2 = control,
assay)` and no other argument, for RNA and for the peak assay), CAT-ATAC, `--effect-compat
seurat5` and no other effect option. Inputs: the run stage's object on the chain's kept
cells with the chain's peak set as a supplied peak file (its peak matrix has the chain's
sum and number of cells for every peak); 20 targets against 1,637 and 1,630 control cells:

| seed | modality | rows suite / R / both | log10 P: largest difference | fold change: largest difference | detection fractions | Bonferroni < 0.05: suite / R / both |
|---|---|---|---|---|---|---|
| 1 | RNA | 216,546 / 216,546 / 216,546 | 1.1e-13 | 2.9e-7 | every row the same | 545 / 545 / 545 |
| 1 | accessibility | 1,494,133 / 1,494,133 / 1,494,133 | 1.9e-13 | 1.6e-7 | every row the same | 774 / 774 / 774 |
| 2 | RNA | 215,572 / 215,572 / 215,572 | 1.2e-13 | 2.9e-7 | every row the same | 565 / 565 / 565 |
| 2 | accessibility | 1,463,320 / 1,463,320 / 1,463,320 | 1.6e-13 | 1.3e-7 | every row the same | 776 / 776 / 776 |

The rows, the fractions and the Bonferroni calls are Seurat's, and the P values are its P
values to the last digits. What remains is the fold change, at single precision (the stage
holds the normalized values in single precision): a feature whose fold change lies within
about 3e-7 of the threshold could be listed on one side only; none of the 2.96 million
accessibility rows and 0.43 million RNA rows is. With Seurat's own fold change for peaks
(`--effect-atac-fold-change seurat5`, a plain assay) the accessibility table has other
rows: 1,516,507 in seed 1, of which 1,388,610 are in the chain's table, with its P to
1.9e-13 and its 774 calls.

Against the earlier reference chain's effect step (RNA: `FindMarkers` with its defaults;
accessibility: `FindMarkers(test.use = "LR", slot = "counts", latent.vars = "log_depth",
min.pct = 0.05, logfc.threshold = 0, min.cells.feature = 0)` with `log_depth = log1p(peak
counts)`, on slices held in plain assays), CAT-ATAC, that chain's cells and peaks as
inputs, 20 targets against 1,638 and 1,630 control cells, `--effect-compat seurat5
--effect-atac-test lr --effect-atac-min-pct 0.05 --effect-atac-logfc 0 --effect-atac-depth
log1p --effect-atac-fold-change seurat5`:

| seed, set | modality | rows suite / R / both | log10 P: largest difference | fold change: largest difference | Bonferroni < 0.05: suite / R / both |
|---|---|---|---|---|---|
| 1, `seurat5` | RNA | 216,504 / 216,504 / 216,504 | 1.3e-13 | 2.9e-7 | 549 / 549 / 549 |
| 1, `seurat5` | accessibility | 433,536 / 433,536 / 433,536 | 1.4e-6 | 5.7e-7 | 94 / 94 / 94 |
| 2, `seurat5` | RNA | 215,572 / 215,572 / 215,572 | 1.2e-13 | 2.9e-7 | 565 / 565 / 565 |
| 2, `seurat5` | accessibility | 434,736 / 434,736 / 434,736 | 1.1e-6 | 6.4e-7 | 95 / 95 / 95 |
| 1, `none` | RNA | 202,580 / 216,504 / 202,580 | 1.7e-3 | 2.9e-7 | 335 / 549 / 335 |
| 1, `none` | accessibility (defaults) | 431,433 / 433,536 / 431,433 | 1.3e-3 | another quantity | 94 / 94 / 94 |
| 2, `none` | RNA | 203,388 / 215,572 / 203,388 | 1.8e-3 | 2.9e-7 | 344 / 565 / 344 |
| 2, `none` | accessibility (defaults) | 431,669 / 434,736 / 431,669 | 1.4e-3 | another quantity | 88 / 95 / 88 |

The RNA P values agreed to 1.2e-7 before the tie term of the test was followed. Under
`seurat5` the detection fractions of every row are Seurat's. The accessibility P
values of converged fits agree to 8e-10 in log10; the largest differences are peaks with
counts in one arm only, where the suite takes the limiting likelihood and R's `glm` stops
near it. Not reproduced, and written to the record with the value
(`params.effect_compat_not_reproduced`): the order of the rows and the columns Seurat does
not have; the protein fold change (per-cell CLR here; `FindMarkers` would take the fold
change of the assay's data layer by the rule of the normalization the object records, and
no protein reference was run); a comparison below the cells per arm, which Seurat refuses;
single precision of the stored values.

These descriptive cell-level tests are not replicate-aware causal estimates; the
Phase 4 RapidGLM commands provide covariate-adjusted and pseudobulk tests. Dose-trend
analysis remains outside this phase's authorized scope.

**Short motif boundary.** Some short PWMs cannot attain the requested null tail even
at their maximum score. Strict scanning marks these as `unattainable_pvalue` and
returns no hits. `--short-motif-policy max-score` explicitly permits maximum-score
hits for those profiles, recording their actual null tail and
`max_score_fallback_above_requested_pvalue`; it does not claim the requested p-value
was met. The default remains strict. In the default collection, the six-base HIC2
MA0738.2 is replaced by its same-core nine-base predecessor MA0738.1; the unmodified
`jaspar2026` collection retains MA0738.2. The separately pinned MA0738.1 file remains
for the CAT-ATAC paper check.

## Compatibility specifications (Phase 7 subset)

`resolve-spec --spec FILE.json` translates explicit native, Seurat or SnapATAC2
parameters without loading matrices. `run --spec FILE.json` uses those settings
through the native pipeline and records the original JSON, versioned mapping,
input hashes and CLI overrides. Unsupported settings and conflicts block execution.
Unspecified settings retain native defaults, including the median + 3 scaled MAD
mitochondrial rule. A fixed percentage is available only with an explicit non-native
dialect. See [spec schema and mapping boundaries](specs/README.md). This interface
does not establish upstream algorithm/default parity; native Seurat RDS input and
complete tutorial configurations remain outstanding.

### Default motif collection and short-motif rules

The default is `--motif-collection jaspar2026-untrimmed` with
`--short-motif-policy strict` (author decision, 29 September 2026, after the
registered [trimming study](../validation/analysis_layer/JASPAR_TRIMMING_20260928.md)).
The collection is the pinned 1,019-profile JASPAR 2026 CORE vertebrates non-redundant
release in which 665 profiles are replaced by their immediate predecessor, only where
that predecessor is longer and has a unique, exactly identical contiguous core plus
the flank columns later trimmed. The other 354 profiles are unchanged. Older models
with a different core (for example PAX5 MA0014.2) are not replacements. The file's
SHA-256 is `cb31c69008215438ee3fe7cb0c784f310138c4671a25837a6a605fafe3507c27`; a
bundled file that differs from this pin is refused. One fixed collection gives the
same matrix for a motif ID in every dataset, with no dataset-dependent swap list.
`--motif-collection jaspar2026` selects the unmodified release (SHA-256
`4005b5449ba07d9b58495f51143186e7e3959efd0ad670770fbddf57bf941e8f`).

Every substitution is marked. A feature's ID is the matrix actually scanned, so a
substituted feature carries the predecessor ID. The motif feature metadata
(`var` of `peak_motifs.h5ad` and `motif_scores.h5ad`, and the `motif` modality of
`analysis.h5mu`) has `jaspar_current_id`, `substituted`,
`substituted_predecessor_id` (empty when not substituted), and
`flank_columns_added_left`, `flank_columns_added_right` and `flank_columns_added`.
`run_record.json` (`results.motif_collection`) states the collection name, file,
SHA-256, the source release and its SHA-256, the swap audit's SHA-256, the counts of
profiles and substitutions, and a table of every selected substitution. Precomputed
matches carry these columns forward.

Against the unmodified release, the registered study supports these statements and
no more:
- a definite coverage gain: strictly unscorable profiles fall from 222 to 45 of 1,019
  on T1 (44, 41, 45 and 45 on T7, T8, T9 and T4); for example HIC2, TCF7 and GATA1
  regain scores at the strict threshold;
- small or neutral specificity changes on scorable profiles: 7 of 9 lineage TFs
  improved, median AUROC change +0.008, below the pre-registered +0.02, and not always
  positive (PAX5 decreased on colon, T8);
- about 9% more scan time on T1 (median 366 s against 336 s, one scanner thread,
  exclusive Bridges-2 node).

The default is an author decision on these completed results. It is not the study's
pre-registered proposed default (untrimmed plus `summit-or-cluster`), which was not
validated.

Under the default `strict` policy, a profile whose maximum score cannot reach the
per-site tail is reported as unscorable, never scored as zero: `scan_status`
`unattainable_pvalue`, `scorable` false, no incidence, missing chromVAR scores
(`valid_cells` 0), enrichment status `unscorable` with missing p-values outside the
BH family, exclusion from motif Wilcoxon tests, and a list in `run_record.json`
(`results.unscorable_motifs`). `max-score` (the legacy, motifmatchr-like behaviour),
`summit`, `cluster` and `summit-or-cluster` remain explicit, experimental flags; they
are not validated and apply only to such profiles. Attainable profiles use the
unchanged discrete PWM tail test, regardless of selected short policy.

For unattainable profiles only, `summit`, `cluster`, and `summit-or-cluster`
use the largest-count base in each column (ties A,C,G,T). Packed 2-bit XOR and
population count compute Hamming distance on both strands; the default is zero
mismatches. Each genomic start counts once, including palindromes; overlapping
starts are distinct. Any non-ACGT base invalidates its whole motif window.
The site centre, retaining half-base coordinates, must be within ±50 bp of
the summit for `summit`. Both parameters are exposed as `--max-mismatches` and
`--summit-window`. A 501-bp peak implies summit offset 250; other widths require
`--summits`, a four-column BED with chromosome, zero-based summit, summit+1,
and exact peak ID. Missing or misaligned summits are errors.

For each peak, valid-base GC (clamped to [0.01,0.99]) defines an iid A=T,C=G
prior. A joint mismatch-count dynamic program calculates the exact probability
q of a match on either strand at a start, accounting for strand overlap.
With V valid starts and C central valid starts, the **Poisson approximation**
uses lambda=Vq and lambda_c=Cq. The summit chance rate is 1-exp(-lambda_c).
The cluster threshold is the smallest integer k≥2 whose Poisson upper tail is
no greater than that rate. Cluster is disabled when C=0 or k exceeds V. Under
independent central/distal Poisson components, the union chance rate is
1-exp(-lambda_c) + exp(-lambda_c) Pr[Poisson((V-C)q)≥k]. It can exceed the summit
rate. These are model expectations, not guaranteed error control: overlapping
words and estimating GC from the tested sequence can affect calibration.
Pre-registered GC-matched simulations evaluate that approximation explicitly.

The registered September 2026 evaluation did not validate a new default.
On the available default null simulations, 86.9% of cluster combinations met
the fixed tolerance (95% required); summit and union met that fraction, but
T4/T9 lacked verified summits for complete validation. The full
[trimming and calibration report](../validation/analysis_layer/JASPAR_TRIMMING_20260928.md)
retains failures and cohort-dependent biological effects. These policies therefore
remain explicit, experimental choices, and `strict` remains the default.

`peak_motifs.h5ad` stores binary incidence and an `annotation_rule` sparse layer:
1 PWM, 2 maximum-score fallback, 4 summit alone, 8 cluster alone, 12 both short
criteria. Binary incidence follows the requested policy; rule codes describe
which criteria the accepted peak satisfies. `short_motif_nulls.tsv.gz` records
q, lambda, k, all three model rates, valid-window and observed-anchor counts for
every short-profile/peak pair, including negatives. Per-motif summaries,
collection, swap audit and parameters are linked in `run_record.json`.
`max-score` preserves the explicit legacy relaxation. It does not turn an
unattainable profile into a strict-threshold result.

Native T1 scan overhead is measured for Methods on an exclusive Bridges-2 RM
node. Scan compute includes FASTA fetch, motif construction, matching and
in-memory provenance. Serialization is a separate stage; process high-water
RSS is not incremental allocated memory. There is no R timing comparison.

## The RNA chain as scanpy runs it (`--rna-compat scanpy`, `--cluster-compat scanpy`, `--marker-compat scanpy`)

The Seurat-style compatibility values make the suite reproduce Seurat, Signac, dsb and
DoubletFinder at those packages' defaults. This section is the first part of the same for the
Python tool chain: the RNA steps of scanpy 1.11.5 with every function at its defaults
(normalize_total, log1p, highly_variable_genes, scale, pca, neighbors, rank_genes_groups),
reproduced as library code, checked step by step on identical inputs against files written by
scanpy, and reached from the run stage through three values and their single options (the
subsections from "The values and the single options of `run`" on). The rule for what is reproduced is the one of the other compatibility values: the
function's default in the installed version; where a function requires a value, the value of the
package's own tutorial; the run's one seed in every seeded step. Nothing needs Python at run time
and nothing reads a package's output.

The code is in files of its own: `include/msa/scanpy_rna.hpp` (namespace
`msa::scanpy`; `src/scanpy_rna.cpp`, `scanpy_pca.cpp`, `scanpy_neighbors.cpp`,
`scanpy_markers.cpp`), `include/msa/numpy_random.hpp` (`src/numpy_random.cpp`) and
`include/msa/pynndescent.hpp` (`src/pynndescent.cpp`); the run stage calls it from
`src/pipeline.cpp`. Without the options below the defaults and every other option of `run` are
unchanged. The clustering, `leiden()` as scanpy calls it, is reached through the engines
`leidenalg` and `igraph` of the Leiden section above (rules found by running the two libraries,
which are under the GPL and whose source was not read); the subsections from "The values and the
single options of `run`" on say what the cluster value sets and what was measured. UMAP layouts,
the doublet step, ATAC, the joint step and protein are not part of this section.

Reference environment: scanpy 1.11.5, anndata 0.10.9, numpy 1.26.4, scipy 1.17.1, scikit-learn
1.9.1, scikit-misc 0.5.2, numba 0.67.0, umap-learn 0.5.12, pynndescent 0.6.0, pandas 2.1.1,
statsmodels 0.15.0, on x86-64 with AVX2 and FMA and without AVX-512. The routines were written
from the public sources of scanpy, numpy, scipy, scikit-learn, umap-learn, pynndescent and
statsmodels (BSD) and from the listing numba prints for two of pynndescent's functions; pandas
(binning and group statistics) from its documentation and its results; leidenalg and igraph were
only run, to obtain groups of cells for the marker step.

### What scanpy does at each step, and what it draws

| step | call and defaults | arithmetic | random draws |
|---|---|---|---|
| normalize | `normalize_total(target_sum=None, exclude_highly_expressed=False)` | integer counts are cast to single precision. A cell's total is a double-precision sum rounded to single. The target is the median of the totals of all cells (the single-precision mean of the two middle ones for an even number of cells). Factor = total / target and value / factor in single precision; a cell without counts keeps its zeros. For a dense matrix scanpy takes the median of the totals above 0 instead | none |
| logarithm | `log1p(base=None)` | natural logarithm in single precision (the C library's `log1pf`) | none |
| variable genes, default | `highly_variable_genes(flavor="seurat", n_top_genes=None, min_mean=0.0125, max_mean=3, min_disp=0.5, max_disp=inf, n_bins=20, batch_key=None)` | `expm1` of the values in single precision; per-gene mean and variance (n - 1) from double-precision sums of the values and of their single-precision squares; mean 0 becomes 1e-12; dispersion = variance / mean, 0 becomes missing; log of the dispersion and `log1p` of the mean; 20 bins of equal width over the range of the means (pandas `cut`: first edge lowered by 0.1% of the range, bins closed on the right); per bin the mean (compensated sum) and the standard deviation (n - 1, running mean) of the dispersions; a bin with one gene gets deviation = its mean and mean 0, so that gene scores 1; normalized dispersion = (dispersion - bin mean) / bin deviation, stored in single precision. Selected: mean in (0.0125, 3) and normalized dispersion above 0.5 (missing counts as 0). With `n_top_genes`: every gene at or above the n-th highest normalized dispersion | none |
| variable genes, `seurat_v3` | `highly_variable_genes(flavor="seurat_v3", n_top_genes=2000, span=0.3)` on counts; the documentation calls `n_top_genes` mandatory for this flavour and the code takes 2,000 when it is left out | mean and variance as above (squares exact for integer counts, single precision for single-precision counts); loess (scikit-misc: degree 2, span 0.3, interpolated surface) of log10 variance on log10 mean over genes with variance above 0; counts clipped at mean + sqrt(n) x expected sd; sums over the stored values in their order; rank = position in numpy's sort of the negated standardized variance, so equal values stand in the order numpy's sort leaves them | none |
| scale | `scale(zero_center=True, max_value=None)` | every gene: mean and standard deviation (n - 1) as above, deviation 0 becomes 1; the matrix becomes dense double precision, (x - mean) / sd, not clipped | none |
| pca | `pca(n_comps=None, zero_center=True, svd_solver=None, random_state=0, dtype="float32")`: 50 components (one fewer than the smaller of cells and genes when that is 50 or fewer), solver `arpack`; reads the variable genes when the column `highly_variable` exists | scikit-learn `PCA`: columns centred, ARPACK (scipy `svds`, tolerance 0) from the start vector `RandomState(seed).uniform(-1, 1, min(cells, genes))`; each component's sign makes its loading of largest absolute value positive; embedding U x S rounded to single precision; variance S^2 / (n - 1). Double precision when `scale` ran; single precision throughout when it did not (the matrix is then sparse single precision) | the start vector |
| neighbours | `neighbors(n_neighbors=15, n_pcs=None, metric="euclidean", method="umap", random_state=0)` | reads all columns of `X_pca` (the matrix itself when it has 50 genes or fewer). The cell itself counts: 14 other cells. Below 8,192 cells exact: scikit-learn's brute-force search, ranked by the double-precision squared distance \|x\|^2 + \|y\|^2 - 2 x.y, the distance returned being the single-precision square root of that value rounded to single precision; scanpy then sets the distance of each cell to itself to 0 (scikit-learn reports up to 3e-6 there, for 64% of the cells). From 8,192 cells approximate: pynndescent for 16 items, min(64, 5 + round(sqrt(n) / 20)) trees, max(5, round(log2 n)) iterations, `n_jobs = scanpy.settings.n_jobs` (1), of which the 15 nearest are kept | exact: none. Approximate: `RandomState(seed).randint` for 6 + 3 x trees words, which seed the three-word generators of the trees and of the descent |
| graph | `connectivities` = umap-learn `fuzzy_simplicial_set(local_connectivity=1, set_op_mix_ratio=1)` on the lists | distances in single precision; rho = the first distance above 0 in list order; the kernel width by bisection on the sum over the 14 others to log2(15), in double precision (the source declares single precision, which does not reach the body of its parallel loop), kept in single precision and not below 0.001 x the cell's mean distance (x the mean of all distances for a cell without a distance above 0); weight exp(-(d - rho) / width) by the C library's `expf`, 1 at or below rho; union a + b - a x b in single precision | none |
| markers | `rank_genes_groups(groupby, method=None, reference="rest", n_genes=None, corr_method="benjamini-hochberg", tie_correct=False, rankby_abs=False)`; reads `.raw` when it exists, else `X` | `method=None` is `"t-test"`: Welch's test from each group's and the rest's mean and variance (as above), scipy `ttest_ind_from_stats`, P from Student's t with real degrees of freedom; a missing statistic becomes score 0 and P 1. Fold change log2((expm1(mean in) + 1e-9) / (expm1(mean rest) + 1e-9)). Benjamini-Hochberg over all genes (statsmodels). Every gene is returned, by decreasing score in the order numpy leaves equal scores; scores and fold changes in single precision. `method="wilcoxon"`: average ranks over all cells, no tie correction, P from the normal distribution | none |

The package's current tutorial (Preprocessing and clustering, documentation of 1.11) calls
`normalize_total()`, `log1p()`, `highly_variable_genes(n_top_genes=2000, batch_key="sample")`
with the default flavour, `pca()` without `scale`, `neighbors()`, and
`rank_genes_groups(method="wilcoxon")` (read from the documentation, not run). So the default flavour `seurat` is the tutorial's;
`seurat_v3`, which reads counts, is implemented as well. The tutorial's `batch_key` (one selection per
sample, then combined) is not reproduced here.

### What the library reproduces

Each step on identical inputs, against files written by scanpy
(`validation/scanpy_compat/`). PBMC: the RNA counts of the 10x 3k multiome, 2,888 cells kept by
the R reference chain, 36,601 genes. CAT-ATAC: 11,075 cells, 36,601 genes. Seed 0 unless said.
"Identical" is bit for bit.

| step | PBMC | CAT-ATAC |
|---|---|---|
| normalize_total, log1p | 4,811,072 values identical | 24,879,541 values identical |
| variable genes, `seurat` | means, dispersions, normalized dispersions of all genes identical; 4,376 genes by the cutoffs and 2,000 by `n_top_genes=2000`, the same genes | identical; 1,540 and 2,000 genes, the same genes |
| variable genes, `seurat_v3` | means and variances identical; standardized variance to 1.2e-12 (relative); the same 2,000 genes in the same order | identical; 1.4e-12; the same 2,000 genes in the same order |
| scale | mean and sd identical; 12,637,888 scaled values identical | identical; 17,055,500 values |
| pca | signs equal in 50 of 50 components; 7 of 144,400 single-precision values differ, by at most 1.2e-7; variance to 4e-15 | 50 of 50; 25 of 553,750 values differ, the largest by 3e-8; variance to 6e-15 |
| neighbours, on scanpy's embedding | exact search: 2,888 of 2,888 lists identical in order; 40,432 distances identical | approximate search: 11,075 of 11,075 lists identical in order, 166,125 distances identical; the same for each of the seeds 1 to 5 |
| graph, on scanpy's embedding | 69,062 weights identical | 280,160 weights identical (280,104 to 280,210 for seeds 1 to 5, all identical) |
| markers, t test | 439,212 rows (12 groups) in scanpy's order; scores and fold changes identical; P to 2.4e-13 (relative) | 439,212 rows in scanpy's order; identical; P to 2.2e-13 |
| markers, Wilcoxon | rows in scanpy's order; scores and fold changes identical; P to 3.9e-14 | rows in scanpy's order; identical; P to 5.8e-14 |

End to end, with the library's own embedding (which has no seed) in front of the neighbour search
and the search given the seed, against what scanpy stores for the same seed, for each of the
seeds 0 to 5: on PBMC (exact search) every cell has scanpy's list in scanpy's order and all
40,432 distances and 69,062 graph weights are identical; on CAT-ATAC (approximate search) all
11,075 lists, 166,125 distances and every graph weight (280,104 to 280,210 per seed) are
identical. The few embedding values that differ did not change a single-precision distance in
these runs; nothing guarantees that for every data set.

Against a finished run of the Python reference chain (PBMC, seed 1; 2,718 cells and 23,064 genes
after that chain's `filter_cells` and `filter_genes(min_cells=3)`; its exported tables are the
reference, and the library is given the counts of the kept cells and genes only;
`validation/scanpy_compat/compare_reference_run.py`): the statistics of all genes and the 3,919
selected genes identical; the mean and deviation of `scale` identical; 7 of 135,900 embedding
values differ, the largest by 3e-8; from the library's own embedding all 2,718 lists, 38,052
distances and 64,712 graph weights identical; all 253,704 marker rows (11 groups, the chain's RNA
clusters) in the chain's order with scores and fold changes identical and P equal to the nine
digits of the table. The same holds against that chain's two runs under other OpenBLAS kernels
(`OPENBLAS_CORETYPE` Sandybridge and Haswell): 7 and 8 embedding values differ, the lists,
distances, graph weights and marker rows are identical.

- **numpy's generator** (`NumpyRandomState`): 32-bit outputs, `random_sample`, `uniform`,
  `randint` (ten ranges, including those wider than 32 bits), `standard_normal`, `normal`,
  `permutation`, `choice` with and without replacement, a stream of mixed calls, and the
  three-word generator of umap-learn and pynndescent: every value equal to numpy's on 15 seeds x
  9 sizes (135 cases per routine). `numpy.random.default_rng` is not implemented: no step above
  draws from it.
- **Reproduced to rounding, not bit for bit.** The embedding: scikit-learn iterates ARPACK to
  machine precision from a seeded start vector; the library takes the eigenvectors of the
  smaller cross-product matrix in double precision and has no seed. The standardized variance of
  `seurat_v3`: the fit is the library's interpolated loess (`loess_fit_interpolated`), not
  scikit-misc's code. P values: Student's t through Boost.Math and the normal distribution through
  the C library's `erfc`, where scipy has its own routines.
- **The embedding and the seed.** After `scale` the decomposition is in double precision and
  scanpy's embedding does not depend on the seed beyond rounding: on PBMC the embeddings of seeds
  1 to 5 differ from seed 0 in 6 to 10 of 144,400 single-precision values (CAT-ATAC: 21 to 32 of
  553,750), by at most 1.2e-7; the library's differs from seed 0 in 7 (25). Without
  `scale`, as in the tutorial, scikit-learn decomposes the sparse single-precision matrix in
  single precision, and scanpy's embedding depends on the seed in nearly every value: on PBMC
  (2,000 genes of `n_top_genes=2000`) seeds 1 to 5 differ from seed 0 by up to 4e-4 to 1.1e-3 of
  a coordinate. The library's double-precision embedding differs from seed 0 by up to 4.1e-4
  (1.9e-4 of the component's largest value), inside scanpy's own range; all 50 signs are equal,
  every cell has the same 14 neighbours in the same order as in scanpy, and the graph has the
  same 63,528 entries with weights within 9e-5.
- **Which steps change with the seed in scanpy** (seeds 1 to 5 against seed 0): normalize, log1p,
  variable genes, scale and the marker tables take no seed. The embedding: as above. The exact
  search and its graph take no seed and are identical for all seeds on PBMC with `scale`. The
  approximate search does: on CAT-ATAC 4,689 to 4,738 of 11,075 cells keep the same list, the
  lists share 92.6% of their cells on average, and 256,850 to 257,112 of about 280,150 graph
  entries are common to two seeds. Its lists hold 93.7% of the 14 exact nearest cells on average
  (4,980 cells differ from the exact search in at least one). The library reproduces each seed's
  lists.
- **Sums over cells and numba's threads.** scanpy adds each gene's values in as many partial sums
  as numba has threads (cells i, i + T, i + 2T, ... in one partial sum), so in principle its means
  depend on the number of threads of the machine. With single-precision values of a few thousand
  cells every such sum is exact in double precision and the order does not matter: scanpy with one
  and with four threads wrote identical files on PBMC. The routines take the number as an
  argument (`stripes`); it is checked on a constructed matrix whose values span sixty binary orders
  of magnitude, where scanpy's means with one and four threads differ and the library equals
  each.
- **numpy's sort and equal values.** The order of genes with equal standardized variance and of
  marker rows with equal scores (thousands of genes without counts in a group score 0) is the
  order numpy's default sort leaves them in. `numpy_argsort` is that sort for double precision as
  numpy 1.26 runs it on processors without AVX-512 (an introsort: median of three, insertion sort
  for runs of 16 items or fewer; equal to `numpy.argsort` on 91 arrays of up to 100,000 values
  with many equal ones). numpy's source sends the same call to another routine on processors with
  AVX-512; that was read, not run: scanpy's own order of equal values may be another one there.
- **The approximate search.** The lists depend on the single-precision rounding of two kernels
  that pynndescent compiles with fast-math, so on the order in which numba's machine code adds:
  the library follows the listing for AVX2 with FMA (four accumulators of eight lanes, fused
  multiply-add, pairwise addition of the lanes; `-ffp-contract=off` for the file, explicit fused
  operations where the listing has them). The listing was taken on one processor (AVX2, FMA, no
  AVX-512). numba compiles for the processor it runs on, so a processor with wider vectors is
  expected to add in another order and scanpy itself may return other lists there; no such
  machine was tried, and that case is not reproduced. The lists also depend on
  the number of threads of the descent, which is `scanpy.settings.n_jobs` (1 by default) and not
  the number of processors. With `n_jobs = 4` the package returns other lists for 3,524 of 9,000
  cells of a synthetic embedding than with 1; the library given four threads reproduces all 9,000
  (the trees do not depend on it). A cell whose heap the leaves do not fill draws random cells
  from the index's generator; no embedding above reaches that step (0 draws on CAT-ATAC and on
  the synthetic embeddings), so it is checked on inputs with fewer cells than the 16 items, where
  the package's lists, missing items included, are reproduced (16 runs).
- **Not reproduced, or not examined.** `highly_variable_genes` with `batch_key`; `normalize_total`
  on a dense matrix or with `exclude_highly_expressed`; `scale` with `max_value` or `mask_obs`;
  `pca` with another solver; `neighbors` with another metric or `method="gauss"`;
  `rank_genes_groups` with `reference` other than the rest, `tie_correct`, `logreg`; the matrix
  scanpy stores as `distances` after the approximate search (16 items per cell, the cell itself
  included; the library keeps the 15 the graph reads).
- **Cells with identical embeddings in the exact search are not reproduced.** scikit-learn ranks
  by a squared distance that carries the rounding of its matrix product, so cells at exactly the
  same distance come in an order no rule of the library gives (the library takes the lower index
  first), and scanpy drops the first item of every list as the cell itself, which for a cell with
  an identical twin can be the twin. On a constructed embedding of 1,500 cells of which 27 lie in
  groups of identical rows, 18 of the 27 kept themselves in the list scanpy stores, a twin stood
  at a distance of rounding size (3e-7) in place of 0, 54 cells got another list than the
  library's (the 29 outside the groups all have a cell of a group among their 14; 40 cells
  another set) and 100 of 34,736 graph entries differed. The exact-search comparisons on PBMC had
  no such cell. The approximate
  search has no such dependence: its constructed embeddings contain identical rows and are
  reproduced.

### Existing options of `run` against scanpy's rules

Measured on the same data (`validation/scanpy_compat/compare_suite_options.py`).

| existing option | scanpy's rule | PBMC | CAT-ATAC |
|---|---|---|---|
| `--rna-norm shifted-log`, target 10,000 | `normalize_total(target_sum=1e4)` + `log1p` (not the default target) | 931,398 of 4,811,072 values differ, by at most 1.2e-7 (relative; the last place of single precision) | 5,369,454 of 24,879,541 |
| `--rna-hvg vst` | `flavor="seurat_v3"`, 2,000 genes | 1,987 genes in common | 1,990 |
| `--rna-hvg vst --rna-hvg-fit interpolated` | the same | the same 2,000 genes; 1,478 at the same rank | the same 2,000 genes; 1,493 at the same rank |
| `--rna-pca-clip 0`, `--rna-pca-center yes`, `--rna-n-pcs 50`, sign by the largest loading | `scale(max_value=None)` and `pca()` | the same rules; the suite's decomposition stops at a tolerance, scanpy's at machine precision (not measured here) | |
| `--knn-method exact --knn-k 14` | `neighbors(n_neighbors=15)` | the same 14 cells in the same order for 2,888 of 2,888 cells; 5,255 of 40,432 distances differ, by at most 1.2e-7 (relative; scikit-learn's rounding) | scanpy searches approximately: 4,980 of 11,075 cells differ |
| `--graph fuzzy` | `connectivities` on the same lists | the same 69,062 entries; 62,708 weights differ, by up to 2.7e-6 | the same 280,160 entries; 255,632 weights differ, by up to 2.7e-6 |
| `--markers wilcoxon` without tie correction, `--marker-top 0` | `rank_genes_groups(method="wilcoxon")` | z equal in single precision for all 439,212 rows; P to 2.1e-13; the fold change is another quantity | the same; P to 2.3e-13 |

So `--graph fuzzy` gives the edges scanpy stores and weights that agree to 3e-6, not the stored
values: the suite's graph (umappp) computes the kernel width and the weights in double precision
with its own stopping rule, umap-learn in the mixed precision above.

### The values and the single options of `run`

The rule for the scanpy side: WHICH steps exist follows the package's current tutorial
(Preprocessing and clustering, documentation of 1.11); the ARGUMENTS of each step are the
function's own defaults; the tutorial's explicit arguments are single options; `--seed` is the
seed of every seeded step. So the value of the RNA stage does not scale (the tutorial does not
call `scale`), selects variable genes by the function's cut-offs (the tutorial passes
`n_top_genes = 2000`) and the marker value tests with Welch's t-test (the tutorial passes
`method = "wilcoxon"`). `filter_genes` has no default; its value is the tutorial's.

| value | the calls it stands for | sets |
|---|---|---|
| `--rna-compat scanpy` | `filter_genes(min_cells = 3)`, `normalize_total()`, `log1p()`, `highly_variable_genes()`, `pca()` on the log-normalized values of the variable genes | `--rna-gene-min-cells 3 --rna-norm shifted-log --rna-target-sum median --rna-norm-arith scanpy --rna-hvg seurat --rna-n-hvg 0 --rna-hvg-min-mean 0.0125 --rna-hvg-max-mean 3 --rna-hvg-min-disp 0.5 --rna-sum-stripes 1 --rna-pca-scale no --rna-pca-clip 0 --rna-pca-center yes --rna-reduction pca --rna-n-pcs 50 --rna-pca-solver exact --rna-embedding-precision single` |
| `--cluster-compat scanpy` | `neighbors()`: the lists and the graph; `leiden()`: resolution 1, the graph's weights, `n_iterations = -1`, the leidenalg backend, `random_state` = the seed | `--knn-k 14 --neighbor-dims all --knn-method scanpy --pynndescent-trees auto --pynndescent-iters auto --pynndescent-threads 1 --graph fuzzy --graph-fuzzy-arith umap-learn --cluster leiden --resolution 1 --leiden-engine leidenalg --leiden-iterations until-stable --cluster-weights graph --cluster-self-loops no --cluster-singletons keep` |
| `--marker-compat scanpy` | `rank_genes_groups()` on the normalized values of RNA, gene activity and protein | `--markers t-test --marker-tie-correct no --marker-fold-change scanpy --marker-order numpy --marker-top 0 --marker-continuity no --marker-min-pct 0 --marker-logfc-threshold 0 --marker-min-cells-group 0 --marker-max-pval none --marker-pct-round none --marker-precision single --marker-ties all` |

The tutorial's and the legacy tutorial's arguments beside a value: `--rna-n-hvg 2000`
(`n_top_genes = 2000`), `--rna-hvg seurat-v3` (the flavour on counts; 2,000 genes unless
`--rna-n-hvg` is given), `--rna-pca-scale yes` (`scale()` at its defaults, no clip),
`--rna-pca-scale yes --rna-pca-clip 10` (`scale(max_value = 10)`, the legacy tutorial's call),
`--markers wilcoxon` (`method = "wilcoxon"`), `--leiden-engine igraph --leiden-iterations 2`
(`leiden(flavor = "igraph", n_iterations = 2)`, the igraph backend, which the function's warning
announces as its future default). A single option given explicitly overrides a value,
and the run record lists it among the items the value does not reproduce.

The clustering. scanpy's `leiden()` runs the leidenalg backend at its function defaults
(`flavor = "leidenalg"`, resolution 1, `use_weights = True`, `n_iterations = -1`,
`random_state = 0`): the cluster value sets the engine that returns that call's labels for the
seed (leidenalg 0.12.0 as scanpy 1.11.5 calls it), with `--seed` as `random_state`. The engine
is seeded with the seed itself; the library reads a seed of 0 as 4357, and so does the engine.
The labels are the library's cluster numbers, and the marker groups carry them. The record of
the value names the call and the version (`cluster_compat_reference`, `leiden_call`), lists the
limits of the engine, and lists the clustering as not reproduced only when another `--cluster`
or another engine is given beside the value. The same engine clusters the joint graph and the
tile clusters, which are this command's graphs, not scanpy's.

Not set by a value and not implemented: `highly_variable_genes(batch_key = ...)`, the tutorial's
per-sample selection (the genes are selected once over all cells; the record says so). UMAP
layouts, the peak table (`--atac-markers`), the cell filter and the doublet step are not set by
these values either.

| option | default | what it sets | routine |
|---|---|---|---|
| `--rna-gene-min-cells N` | `0` | genes with a count above 0 in fewer than N cells leave the RNA modality (`filter_genes(min_cells = N)`). Counted over the cells that pass the cell filter, before the doublet step removes any: the order of the tutorial (`filter_cells`, `filter_genes`, `scrublet`) | `Pipeline::filter_genes` |
| `--rna-target-sum N\|median` | `10000` | `median`: the median of all cells' totals (`target_sum = None`) | `normalize_total(counts, 0)` |
| `--rna-norm-arith suite\|scanpy` | `suite` | `scanpy`: totals rounded to single precision, count / (total / target) and the logarithm in single precision | `normalize_total`, `log1p_inplace` |
| `--rna-hvg vst\|seurat\|seurat-v3\|none` | `vst` | the flavour: `seurat` on the log-normalized values, `seurat-v3` on the counts | `highly_variable_genes_seurat`, `highly_variable_genes_seurat_v3` |
| `--rna-n-hvg N` | `2000` | with `seurat`: every gene at or above the N-th highest normalized dispersion; `0`: the cut-offs decide (`n_top_genes = None`) | `HvgSeuratOptions::n_top_genes` |
| `--rna-hvg-min-mean`, `--rna-hvg-max-mean`, `--rna-hvg-min-disp` | `0.0125`, `3`, `0.5` | the cut-offs of `seurat` with `--rna-n-hvg 0` | `HvgSeuratOptions` |
| `--rna-sum-stripes N` | `1` | the partial sums of the per-gene sums (variable genes, scaling, t-test): the number of numba threads of the scanpy run to be reproduced | `stripes` |
| `--rna-pca-scale yes\|no` | `yes` | `no`: the centred log-normalized values are decomposed (needs `--rna-pca-clip 0`); with the default solver the same matrix through the iterative decomposition | `dense_columns`; `PcaOptions::scale` |
| `--rna-pca-solver irlba\|exact` | `irlba` | `exact`: the dense values in double precision (scanpy's mean and deviation when scaled), a decomposition taken to rounding, no seed. `--rna-pca-clip N` then sets values above N to N and below -N to -N (`scale(max_value = N)` with `zero_center`), and the columns are centred again | `scale_parameters`, `scaled_columns`, `scanpy::pca` |
| `--rna-embedding-precision double\|single` | `double` | `single`: the embedding is rounded to single precision before the neighbours, the batch correction and the joint step read it (scanpy stores `X_pca` in single precision) | `scanpy::pca(single_output)` |
| `--knn-method ...\|scanpy` | `auto` | the search of `neighbors()` on the embedding in single precision: below 8,192 cells exact with scikit-learn's ranking, from there pynndescent with `--seed` as `random_state` (below 2^32). For each modality's own neighbours; the joint step and the tile clusters search as with `auto` | `neighbors_exact`, `pynndescent_neighbors` |
| `--pynndescent-trees auto\|N`, `--pynndescent-iters auto\|N`, `--pynndescent-threads N` | `auto`, `auto`, `1` | scanpy's numbers of trees and iterations; the threads of the package's descent (`scanpy.settings.n_jobs`) | `PynndescentOptions` |
| `--graph-fuzzy-arith umappp\|umap-learn` | `umappp` | `umap-learn`: the weights of `--graph fuzzy` as umap-learn computes them, on the lists of any search | `scanpy::connectivities` |
| `--leiden-engine ...\|leidenalg\|igraph` | `gve` | `leidenalg`: the labels of `leiden()` at its defaults (leidenalg 0.12.0). `igraph`: those of `leiden(flavor = "igraph")` (igraph 1.0.0) | `leiden_reference(LeidenScheme::Leidenalg)`, `leiden_igraph` |
| `--leiden-iterations until-stable\|N` | `until-stable` | `n_iterations` of the two engines (`-1`, or N) | `LeidenReferenceOptions::iterations`, `LeidenIgraphOptions::iterations` |
| `--leiden-generator numpy\|python`, `--leiden-numbering library\|size`, `--leiden-min-cluster-size N` | `numpy`, `library`, `0` | for `igraph`: scanpy's generator object and igraph's numbers (the defaults), or SnapATAC2's (`python`, `size`, 5) | `LeidenIgraphOptions` |
| `--markers wilcoxon\|t-test\|none` | `wilcoxon` | `t-test`: Welch's t-test as `rank_genes_groups` runs it | `rank_genes_groups` |
| `--marker-tie-correct yes\|no` | `yes` | `no`: the Wilcoxon test as `rank_genes_groups(method = "wilcoxon", tie_correct = False)`: z in single precision, no tie term | `rank_genes_groups` |
| `--marker-fold-change suite\|seurat5\|scanpy` | `suite` | `scanpy`: log2((expm1(mean in) + 1e-9) / (expm1(mean out) + 1e-9)) in single precision | `rank_genes_groups` |
| `--marker-order z\|numpy` | `z` | `numpy`: equal scores in the order numpy's sort leaves them (needs one of scanpy's two tests) | `numpy_argsort` |

Names that differ from the proposal the library was written with: the rounding of the embedding
is `--rna-embedding-precision` (`--rna-pca-precision` exists and is about the values the
decomposition reads); the scaling is an option of its own (`--rna-pca-scale`); the default of
`--marker-fold-change` is named `suite`.

What the run stage does beyond calling the routines:

- **The marker table.** scanpy's table has scores, fold changes, P and adjusted P. The table of
  this command keeps its columns: `z` is the score, `logfc`, `pval`, `padj` are scanpy's, and
  `pct_in`, `pct_out`, `mean_in`, `mean_out` are this command's own (scanpy returns no detection
  fractions unless `pts = True`). With one of scanpy's statistics, its fold change or its order,
  `z` and `logfc` are written with nine significant digits (a single-precision number is read
  back exactly) and `pval`, `padj` with seventeen. The three options can be given one at a time:
  the t-test with this command's fold change and order, scanpy's fold change beside this
  command's Wilcoxon test. The row rules of the Wilcoxon tables (`--marker-min-pct`,
  `--marker-logfc-threshold`, `--marker-max-pval`, `--marker-min-cells-group`,
  `--marker-pct-round`), `--marker-continuity yes`, `--marker-precision double|rank-single` and
  `--marker-ties below-largest` do not combine with them; the command stops with a message.
  Cells without a group take no part.
- **The record.** Each new entry is written only when one of the new options is given.
  `rna_compat_not_reproduced`, `cluster_compat_not_reproduced` and
  `marker_compat_not_reproduced` list the options that depart from a value and the fixed items
  below; the neighbour record names the processor class whose arithmetic the approximate search
  follows (x86-64 with AVX2 and FMA, without AVX-512), the trees, the iterations allowed and
  run, the descent threads and the number of random fills. With `--leiden-engine leidenalg` or
  `igraph` the resolved options hold `leiden_iterations`, `leiden_call` (the package's call with
  its arguments, and the library version the rules were observed for) and `leiden_labels`, for
  `igraph` also `leiden_generator`, `leiden_numbering` and `leiden_min_cluster_size`; each
  clustering records `engine`, `call`, `seed`, `seed_role`, the iterations run, and for
  `igraph` the iterations asked, the edges read, and the cells left without a label.
- **Double-precision options of the other chain.** `--rna-pca-precision double` and
  `--marker-precision double|rank-single` read the shifted-log values before this command
  rounds them, which scanpy's arithmetic never holds: with `--rna-norm-arith scanpy` the command
  stops with a message.
- **The object.** `X` holds the log-normalized values and a layer the counts; `var` holds
  `means`, `dispersions`, `dispersions_norm` (before scanpy rounds that column to single
  precision) and, with `--rna-pca-scale yes`, `mean` and `std`; the scaled matrix scanpy leaves
  in `X` is not stored.

### What scanpy does without scale, and what the value does

Without `scale` the matrix `pca` reads is the sparse single-precision matrix of the variable
genes. scanpy hands it to scikit-learn's `PCA(svd_solver = "arpack")`, which keeps the matrix
sparse and in single precision, subtracts the column means implicitly (a linear operator),
and runs ARPACK through scipy's `svds` with tolerance 0 from the start vector
`RandomState(seed).uniform(-1, 1, min(cells, genes))`; the signs follow the loading of largest
absolute value and the embedding is U x S in single precision. In single precision the result
moves with the seed in nearly every value (below). The value decomposes the same centred values
in double precision (`dense_columns`, the eigenvectors of the smaller cross-product matrix),
takes no seed and rounds the embedding to single precision. Its embedding therefore agrees with
scanpy's for a seed as closely as scanpy's own embeddings of two seeds agree, and what follows
for the same seed is measured, not guaranteed: the exact search keeps nearly every list, the
approximate search does not. With `--rna-pca-scale yes` the matrix is dense double precision in
scanpy as well, its embedding does not depend on the seed beyond rounding, and the bit-level
results of the library apply.

### Through the run stage

Runs of `multiomics-analyze run` with the three values, one thread; scanpy 1.11.5 with one numba
thread. "Identical" is bit for bit. Scripts and tables: `validation/scanpy_compat/`
(`export_scanpy_rna.py`, `export_scanpy_scale_clip.py`, `export_scanpy_neighbors.py`; for the
clusters `compare_leiden_run.py`, `compare_leiden_export.py`, `export_scanpy_leiden_labels.py`
and `leiden_yardsticks.py`). In the cluster rows both sides have the same seed, the labels of
the Python side are those of leidenalg 0.12.0 and igraph 1.0.0 as scanpy 1.11.5 calls them, and
"every label equal" means cell by cell with the cluster numbers.

**PBMC 3k, `--rna-pca-scale yes`, against five finished runs of the Python reference chain**
(seeds 1 to 5; that chain called `scale()` without a clip; 2,706 to 2,718 kept cells, the
23,064 genes its `filter_genes` kept; the run stage is given the counts of those cells and genes
and the chain's RNA clusters as marker groups; the chain's exported tables are the reference).

| quantity | seeds 1 to 5 |
|---|---|
| log-normalized matrix (4.45 to 4.48 million values) | the chain's digest in 5 of 5 |
| variable genes (3,904 to 3,925) | the same genes in 5 of 5; means and dispersions of all genes identical, normalized dispersions identical once rounded to the single precision scanpy stores |
| `scale`: mean and deviation of 23,064 genes; scaled matrix of the variable genes (10.6 million values) | identical in 5 of 5; the matrix recomputed from the object has the chain's digest in 5 of 5 |
| embedding (about 135,600 values) | 8, 8, 11, 8 and 9 values differ, by at most 2.4e-7; 50 of 50 signs equal |
| neighbour lists | every cell in 5 of 5; distances identical in four seeds, 2 of 37,968 differ (1.9e-6) in seed 2 |
| graph (64,376 to 64,712 entries) | the same entries in 5 of 5; weights identical in four seeds, 4 differ (1.6e-7) in seed 2 |
| marker table by the chain's RNA clusters (253,704 to 322,896 rows) | rows in the chain's order, scores and fold changes identical in 5 of 5; P equal at the nine digits of the chain's table except 3 to 6 rows per seed (see below) |
| clusters by the value's engine (`leidenalg`) against the chain's RNA clusters (`sc.tl.leiden(random_state = seed)`, leidenalg 0.12.0), the same seed | every label equal, cluster numbers included, in 5 of 5 (11, 12, 11, 11 and 14 clusters), the seed whose graph differs in 4 weights among them |
| marker table on the run's OWN clusters (`--marker-groups auto`, no groups file) against the chain's table by its clusters | the chain's rows in its order, scores and fold changes identical in 5 of 5 (253,704 to 322,896 rows); P equal at the nine digits of the chain's table except 3 to 6 rows per seed, all of them rows where scipy returns 0 (see below) |
| the tutorial's call (`--leiden-engine igraph --leiden-iterations 2` beside the values) against scanpy's `leiden(flavor = "igraph", n_iterations = 2, random_state = seed)` run for this purpose on the graph the chain exported (igraph 1.0.0) | every label equal in 5 of 5 (13, 13, 13, 14 and 13 clusters) |
| the run's labels against scanpy's call on the RUN's own graph, the same seed (both calls) | every label equal in 10 of 10 |
| with `--leiden-engine gve` beside the value: this command's own Leiden, what the value gave before it set the engine (measured then) | ARI 0.904, 0.845, 0.929, 0.700, 0.580 against the chain's (mean 0.792); the chain's own clusters of two seeds: 0.747 (0.569 to 0.898) |

**PBMC 3k, the values as they are (no scale), against five finished runs of the Python reference
chain without `scale`** (seeds 1 to 5; the chain as rerun for the rule above: no `scale`, no
`.raw`; 2,706 to 2,718 kept cells and the 23,064 genes of each run; the chain's RNA clusters as
marker groups). The yardsticks in the right-hand column are scanpy's own, from scanpy run for
this purpose on the kept cells of the chain's seed 1 with seeds 1 to 5
(`export_scanpy_rna.py --no-scale-chain`; for seed 1 those files give the same figures as the
chain's).

| quantity | seeds 1 to 5, the same seed | scanpy against itself, two seeds |
|---|---|---|
| log-normalized matrix, variable genes (3,904 to 3,925) | the chain's digest and genes in 5 of 5 | no seed |
| embedding (about 135,600 values, coordinates up to 12) | nearly every value differs; largest difference 5.8e-4, 1.1e-3, 6.6e-4, 3.7e-4 and 1.4e-3; 50 of 50 signs equal | 6.5e-4 to 1.5e-3 |
| neighbour lists | 2,714 of 2,718, 2,709 of 2,712, 2,696 of 2,711, 2,703 of 2,706 and 2,705 of 2,706 cells have the chain's list in its order; the same 14 cells for all but 0 or 1 cells | 2,711 to 2,714 of 2,718 cells |
| graph (59,894 to 60,322 entries) | the chain's entries in one seed (56,056 of 60,182 weights differ, by at most 3.2e-4); all but 0 to 2 entries in common in the other four | |
| marker table by the chain's RNA clusters (253,704 to 299,832 rows) | rows in the chain's order, scores and fold changes identical in 5 of 5; P equal at the nine digits of the chain's table except 2 to 7 rows per seed (see below) | no seed |
| clusters by the value's engine (`leidenalg`) against the chain's RNA clusters (leidenalg 0.12.0), the same seed | every label equal, cluster numbers included, in seeds 1, 2 and 5 (12, 13 and 12 clusters); 4 of 2,711 cells in another cluster in seed 3 (11 clusters in both; ARI 0.9986); 288 of 2,706 in seed 4 (13 clusters against 12; ARI 0.869) | ARI 0.854 (0.755 to 0.924) from scanpy's own chain with two seeds; on ONE graph (each chain graph, seeds 1 to 5: 50 pairs) never the same partition, ARI 0.827 (0.702 to 0.935), 97 to 633 cells in another cluster |
| the run's labels against scanpy's `leiden()` on the RUN's own graph, the same seed | every label equal in 5 of 5 | |
| marker table on the run's OWN clusters against the chain's table by its clusters | seeds 1, 2 and 5: the chain's rows in its order, scores and fold changes identical (276,768 to 299,832 rows; P as in the row above). Seed 3: 9 of 11 groups hold the chain's cells and their rows, scores and fold changes are identical; the other 2, matched to the chain's, share 47 of the 50 leading genes. Seed 4: 2 of the chain's 12 groups; the other 10 share 30 or more of the 50 leading genes (44 on average) | no seed |
| the tutorial's call (`--leiden-engine igraph --leiden-iterations 2`) against scanpy's `leiden(flavor = "igraph", n_iterations = 2)` run for this purpose on the graph the chain exported (igraph 1.0.0), the same seed | every label equal in seeds 2 and 4 (14 and 13 clusters); 4, 412 and 42 cells in another cluster in seeds 1, 3 and 5 (ARI 0.996, 0.828, 0.979); against scanpy's call on the run's own graph every label equal in 5 of 5 | on one graph, two seeds (50 pairs): never the same partition, ARI 0.847 (0.585 to 0.972), 39 to 812 cells in another cluster |
| with `--leiden-engine gve` beside the value: this command's own Leiden, what the value gave before it set the engine (measured then) | against the chain's: ARI 0.818, 0.862, 0.845, 0.728, 0.888 (mean 0.808); against the tutorial's call on the cells of seed 1: 0.723, 0.964, 0.910, 0.949, 0.796 (mean 0.869) | 0.854 (0.755 to 0.924); 0.788 (0.578 to 0.955) |

Where the clusters differ without `scale`, the first quantity upstream that differs is the
embedding, in nearly every value (at most 3.7e-4 to 1.4e-3 of coordinates up to 12): scanpy
decomposes in single precision from a seeded start, the value in double precision without a
seed. What follows from it, per seed:

| seed | cells with the chain's 14 neighbours in another order | cells with another 14th neighbour (the run's 14th distance against the chain's) | stored pairs only in the run's graph / only in the chain's | weights that differ in the common entries (largest) | cells in another cluster, default call / tutorial's call |
|---|---|---|---|---|---|
| 1 | 3 | 1 (the same single-precision number) | 1 / 1 | 55,924 of 60,320 (2.3e-4) | 0 / 4 |
| 2 | 3 | 0 | 0 / 0 | 56,056 of 60,182 (3.2e-4) | 0 / 0 |
| 3 | 14 | 1 (3.2e-5 apart) | 0 / 1 | 56,056 of 60,062 (0.040 for the pair of that cell and its other neighbour; 1.2e-3 next) | 4 / 412 |
| 4 | 2 | 1 (3.3e-6 apart) | 1 / 1 | 55,634 of 59,912 (6.1e-4) | 288 / 0 |
| 5 | 0 | 1 (1.2e-5 apart) | 1 / 0 | 55,702 of 59,894 (0.067 for the pair of that cell and the neighbour it has in the chain only; 2.5e-4 next) | 0 / 42 |

Which part changes the labels was read from scanpy itself, run with the seed on two mixed graphs
(the chain's entries with the run's weights where both have the entry, and the run's entries
with the chain's weights). In seed 3 the one stored pair accounts for the whole difference, for
both calls: with the chain's entries and the run's weights scanpy returns the chain's labels.
With the tutorial's call in seeds 1 and 5 it is the weights alone (the chain's entries with the
run's weights give the run's labels). In seed 4 both parts change labels (272 cells with the
weights alone, 149 with the pair alone, 288 together). The same kinds of difference leave every
label in place in other seeds, as the libraries themselves keep some changed graphs' partitions
and not others (one stored pair removed: another partition in 21 of 40 cases for
`sc.tl.leiden()`). So without `scale` the labels of a seed are scanpy's where the graph happens
to give the same partition (3 of 5 seeds for the default call, 2 of 5 for the tutorial's), and
otherwise differ by less than, or as much as, two seeds of scanpy differ.

scanpy itself does not keep the clusters of a seed without `scale` from one machine setting to
another. From the Python reference chain's own runs (the chain without `scale`, PBMC seeds 1 to
5, the same seed under another BLAS kernel setting, `OPENBLAS_CORETYPE=Sandybridge`): its
embedding differs by up to 1.4e-3 (with `scale`: at most 1.2e-7), and its RNA clusters are the
same partition in 1 of 5 seeds (ARI 0.856, 0.9905, 0.992, 0.9986 and 1); in seed 2 every
neighbour list is the same and the partition still differs (0.992), so the weights of the graph
alone move scanpy's clusters there too. Between two seeds of that chain the RNA clusters are at
ARI 0.784 (0.711 to 0.855); with `scale` every clustering is the same in 5 of 5 under the other
kernel. The figures of this paragraph were measured by the reference runs, not by the runs of
this section; beside them, the run stage against the chain for the same seed without `scale`
is at ARI 1, 1, 0.9986, 0.869 and 1.

The run stage against itself, the same seed (PBMC, the values as they are, seeds 1 to 5; the
binary of this change): under the kernel OpenBLAS picks on the test machine (Prescott, OpenBLAS
0.3.20), under `OPENBLAS_CORETYPE` Sandybridge and Haswell, and at four threads with one or
four BLAS threads, every table is the same byte for byte and the embedding, the distances, the
graph and the labels are the same value for value in 20 of 20 comparisons with the one-thread
run. The decomposition of the value is Eigen's own code in double precision and does not go
through BLAS, and it takes no seed. With `--rna-pca-scale yes` (seeds 1 and 2) the kernel
settings give the same in 4 of 4; at four threads seed 1 is the same, and in seed 2 one of
135,600 embedding values differs in the last place of single precision (1.5e-8), with it one
distance and two graph weights (1.3e-7), while the labels and every table stay the same.

**PBMC 3k, `--rna-pca-scale yes --rna-pca-clip 10`** (the same input, seeds 1 and 2, against
scanpy with `scale(max_value = 10)`): 6,707 of 10,651,842 scaled values are set to 10 and none
to -10. Embedding: 28 and 24 of 135,900 values differ, by at most 2.4e-7 (scanpy's two seeds: 4
values, 3e-8). Every cell has scanpy's list; 4 of 38,052 distances differ in the last place; the
graph has scanpy's 64,572 entries and 6 weights differ, by at most 2.1e-6.

**CAT-ATAC RNA (12,223 cells, 36,601 genes): the approximate search**, 11 trees, 14 iterations
allowed, 6 run, no random fill.

| | `--rna-pca-scale yes` | the values as they are (no scale) |
|---|---|---|
| log-normalized matrix (29,004,952 values), variable genes (1,517) | identical | identical |
| embedding (611,150 values), seeds 1 and 2 | 13 and 20 values differ, by at most 6e-8 (scanpy's two seeds: 17 values) | largest difference 2.6e-4 and 4.2e-4 (scanpy's two seeds: 5.3e-4) |
| lists, the same seed | 12,223 of 12,223 cells in both seeds; 1 of 171,122 distances differs | 6,652 and 6,354 cells have scanpy's list; 94.8% and 94.2% of the neighbours are shared |
| graph, the same seed | scanpy's 309,026 and 308,996 entries; 2 weights differ (3.6e-7) | 289,336 and 287,534 entries in common of about 306,400 |
| lists, another seed | 5,442 cells (scanpy's own two seeds: 5,442) | 5,216 and 5,203 cells (scanpy's own two seeds: 5,223; 91.9% shared) |
| scanpy's search with the same seed on its own embedding of the other seed | | 6,785 cells; 94.9% shared |
| four threads of the descent (`--pynndescent-threads 4`; scanpy with `settings.n_jobs = 4`) | 12,223 of 12,223 cells; against scanpy with one thread 7,447 | |
| clusters by the value's engine against scanpy's `leiden(random_state = seed)` on scanpy's own graph of the seed (leidenalg 0.12.0), seeds 1 and 2 | every label equal, cluster numbers included, in both seeds (9 and 12 clusters), with the 2 weights that differ | 2,717 and 1,934 cells in another cluster (ARI 0.697 and 0.729) |
| the tutorial's call (`--leiden-engine igraph --leiden-iterations 2`) against scanpy's on its own graph (igraph 1.0.0), seeds 1 and 2 | every label equal in both seeds (10 and 12 clusters) | 871 and 1,154 cells in another cluster (ARI 0.873 and 0.809) |
| the run's labels against scanpy's call on the RUN's own graph, the same seed (both calls) | every label equal in 4 of 4 | every label equal in 4 of 4 |
| scanpy's own clusters of seeds 1 and 2 (its own chain; default call, tutorial's call) | 2,170 and 2,871 cells in another cluster (ARI 0.716 and 0.611) | 5,575 and 3,844 cells (ARI 0.399 and 0.551) |

So with `scale` the approximate search returns scanpy's lists for the seed and the thread
count, and the clusters are scanpy's for the seed. Without `scale` it does not: the embedding
moves at scanpy's own seed-to-seed level and
the search turns that into other lists for about half of the cells, in this command as in scanpy
itself (its search with one seed on its own embeddings of two seeds agrees for 6,785 of 12,223
cells), and the clusters of a seed then differ from scanpy's, by less than scanpy's own clusters
of two seeds differ. The Python reference chain's own runs on CAT-ATAC without `scale` (12,223
input cells, 10,169 kept; measured by those runs, not here) show the same for scanpy against
itself with one seed: under another BLAS kernel setting 5,200 of 10,169 neighbour lists differ
and the RNA clusters are at ARI 0.614; on one embedding another seed of the search changes 59%
of the lists (clusters at 0.71) and four threads of the descent 41% (0.71).

**The gene filter** (`--rna-gene-min-cells 3`, PBMC, the five chain seeds). On the 2,809 cells
that passed the chain's QC, the cells its `filter_genes` counted over, the filter keeps the
chain's 23,064 genes in its order in 5 of 5. On the chain's kept cells, after its ATAC doublet
step removed 91 to 103 cells, it keeps 22,793 to 22,838 genes, 226 to 271 fewer. With
`--rna-pca-scale yes` those few genes matter: 22 to 37 of the chain's variable genes are then
not among the run's (3,873 to 3,896 in common), the largest difference of an embedding
coordinate is 38 to 76, and 0 to 3 cells keep the chain's neighbour list (clusters against the
chain's: ARI 0.749 to 0.867). A run given another chain's kept cells is therefore given its
genes as well (`--rna-gene-min-cells 0` on an input that holds them), as in the tables above.

**Defaults and the Seurat-side values** are unchanged. A replay of the archived PBMC 3k run
stage (seed 1, one thread) with this build and with a build of the commit before it: without a
compatibility value 39 of 39 tables and peak files byte for byte and every data array of the
output object equal (1,635 datasets; the 5 that differ are the build's revision and paths); with
every Seurat-side value at the packages' defaults from the cells before QC 17 of 17 files and
1,850 datasets (the same 5). The same two replays with the build in which the cluster value
sets the clustering and the build before it give the same figures (39 of 39 and 17 of 17 files;
1,635 and 1,850 datasets, the same 5 apart), and the engines that existed before (`gve` with
both settings of the rounds, `reference`, `seurat5` as the Seurat value calls it, and the
library's `leidenalg`) return the label tables of the build before byte for byte on three RNA
graphs of the runs above (15 of 15 tables, five seeds each).

Not reproduced through the run stage, beyond the items of the library above:

- Without `scale`, the embedding value for value, and with the approximate search the lists
  (above).
- Without `scale`, the clusters of a seed where the run's graph does not lead the library to the
  same partition: 2 of 5 PBMC seeds for the default call and 3 of 5 for the tutorial's (4 to 412
  cells in another cluster), and both CAT-ATAC seeds (the approximate search). On the run's own
  graph the labels are those scanpy's call returns in every one of these runs.
- Exactly tied gains on a graph with real-valued weights, which the engine could decide
  differently from leidenalg (none occurred in any run); other versions of leidenalg and
  igraph; other arguments of `leiden()` than the resolution, `n_iterations`, `use_weights`,
  `random_state` and the flavour (`partition_type`, `directed`, `restrict_to`, further
  arguments passed on to the library).
- The joint clusters and the tile clusters as a Python chain computes them, with these values
  alone: the engine runs on this command's own joint graph and tile graph. SnapATAC2's ATAC
  and joint clustering are reached through `--atac-compat snapatac2` and `--joint-compat
  snapatac2` (the SnapATAC2 section).
- P values below the smallest normal double (2.2e-308): scipy returns 0, the library a
  subnormal number (2 to 6 of 253,704 to 322,896 rows per PBMC run). One further P value of
  the ten runs stands at a rounding boundary of the chain's nine-digit table
  (0.08409334235: the library's value rounds down, the chain's up).
- With `scale`, a single-precision distance at a rounding boundary: the few embedding values
  that differ in the last place changed 2 of 37,968 distances in one PBMC seed of five and 1 of
  171,122 on CAT-ATAC, and with them 4 and 2 graph weights.
- The order of the chain when this command removes doublets itself: the gene filter counts the
  cells that passed this command's cell filter; a chain that filters genes on other cells keeps
  other genes.
- `scale(max_value)` values below the negative limit: no value of the data sets above reaches
  -10 (or -3 in the constructed test), so that side of the clip is the rule as read from
  scanpy's source, not a measured case.

Tests: `scanpy_compat` (ctest; `tests/python/test_scanpy_compat.py` with the reference files of
`tests/python/scanpy_compat/`, written by `validation/scanpy_compat/make_reference.py` for
constructed inputs: every step, degenerate neighbour lists for the graph, five embeddings of 3 to
64 dimensions and two seeds for the approximate search, a matrix whose sums depend on the number
of threads, numpy's generator and sort against the numpy of the test environment), the unit
cases `numpy_random_*`, `scanpy_*` and `pynndescent_*`, and for the run stage
`scanpy_run_compat` (ctest; `tests/python/test_scanpy_run.py`: the three values and each single
option on the same constructed counts; the chain without scale and with `scale(max_value = 3)`
against `pca_noscale.tsv`, `pca_clip.tsv`, `neighbors_noscale.tsv` and `neighbors_clip.tsv`,
written by `validation/scanpy_compat/make_reference_run.py`), `scanpy_leiden_run` (ctest;
`tests/python/test_scanpy_leiden_run.py`: the clustering of the cluster value and the single
options of the two engines through the run stage on the same constructed counts with `scale`,
18 calls and seeds, against `leiden_run_labels.tsv`, the labels scanpy 1.11.5 (leidenalg 0.12.0,
igraph 1.0.0) and SnapATAC2 2.8.0 wrote on scanpy's graph of that chain
(`validation/scanpy_compat/make_reference_leiden_run.py`): the default call for four seeds, of
which seed 0, with resolution 2, with two iterations and without weights; the igraph backend
with two iterations for four seeds, until stable, and without weights; SnapATAC2's call on the
same matrix with a smallest cluster size of 40, which leaves 12 to 18 cells without a label.
Every label is the package's where the run's graph is scanpy's bit for bit, which it is on the
machine the files were written on, and in every case the labels are those of the library
interface on the run's own graph) and the option-validation case
`package_default_options_pass_the_run_stage_validation`.

## The ATAC chain as SnapATAC2 runs it (`--qc-compat snapatac2`, `--atac-compat snapatac2`, `--peak-compat snapatac2`, `--joint-compat snapatac2`)

This section is the ATAC part of the Python tool chain: the steps of SnapATAC2 2.8.0 with every
function at its defaults (`import_fragments` and its per-cell metrics, `metrics.tsse`,
`filter_cells`, `select_features`, `tl.spectral`, `pp.knn`, the tags and the call of `tl.macs3`
per group, `tl.merge_peaks`, `pp.make_gene_matrix`, `tl.multi_spectral`), reproduced as library
code, checked step by step on identical inputs against files written by SnapATAC2, and reached
from the run stage through four values and their single options (the subsections from "The
values and the single options of `run`" on). The rule for
what is reproduced is the one of the other compatibility values: the function's default in the
installed version; where a function requires a value, the value of the package's own tutorial; the
run's one seed in every seeded step. Nothing needs Python at run time and nothing reads a
package's output.

The code is in files of its own: `include/msa/snapatac2_atac.hpp` (namespace
`msa::snapatac2`; `src/snapatac2_atac.cpp`, `src/snapatac2_spectral.cpp`); the run stage calls it
from `src/pipeline.cpp`. The peak caller of the existing stage (`include/msa/peaks.hpp`) has four
fields whose defaults are the earlier call (`PeakCallOptions::tag_ends`, `tag_keep_duplicates`,
`call_summits`, `min_fold`), set by `--peak-tag-ends`, `--peak-keep-dup`, `--peak-call-summits`
and `--peak-min-fold`. Without the options of this section the defaults and every other option
of `run` are unchanged. SnapATAC2's Leiden call goes to python-igraph, which is under the GPL
and was not read: it is reached through the engine `igraph` of the Leiden section above (rules
found by running the library). SnapATAC2's doublet step (`pp.scrublet`, `filter_doublets`),
`marker_regions`, `diff_test`, motif enrichment, UMAP and its network functions are not part of
this section; what was seen of them while reading is at its end.

Reference environment: SnapATAC2 2.8.0, MACS3 3.0.4, numpy 1.26.4, scipy 1.17.1, anndata 0.10.9,
polars 1.44.2, on x86-64 with AVX2 and FMA and without AVX-512. The routines were written from the
public source of SnapATAC2 (MIT: the Python layer as installed and the Rust source at the tag
v2.8.0) and, for the cells `multi_spectral` samples, from the Rust crates rand 0.8.5, rand_chacha
0.3.1 and rand_core 0.6.4 (MIT or Apache-2.0). MACS3 3.0.4 (BSD-3-Clause) was read in its
installed source for what SnapATAC2's call of it computes (the call without a control, the fold
filter, the sub-peak summits); the caller linked is RapidMACS and no code was written from MACS3.
What SnapATAC2 takes from other crates (its interval sets, its k-d tree) was
established from its results on small made-up inputs
(`validation/snapatac2_compat/blackbox_points.py`), not read. python-igraph and leidenalg were not
opened.

### What SnapATAC2 does at each step, and what it draws

| step | call and defaults | rule | random draws |
|---|---|---|---|
| import | `pp.import_fragments(fragment_file, chrom_sizes, min_num_fragments=200, sorted_by_barcode=True, whitelist=None, chrM=["chrM", "M"], shift_left=0, shift_right=0)`; the tutorial passes `chrom_sizes=snap.genome.hg38` (25 sequences) and `sorted_by_barcode=False` for a file sorted by position | the sequences of `chrom_sizes` are held in byte order of their names (chr1, chr10, ..., chr2, ...), which is the order of the tiles and of everything derived from them. With `sorted_by_barcode=False` a first pass counts the file's lines per barcode on every sequence and keeps the barcodes with at least 200, intersected with the whitelist. Lines of zero length are dropped. For a barcode, the lines on the table's sequences are its fragments, one per line whatever the fifth column says: `n_fragment` = lines outside the mitochondrial sequences; `frac_mito` = mitochondrial lines / all lines; `frac_dup` = 1 - lines / sum of the fifth column. A barcode enters the object when `n_fragment` >= 200. The object's cells are in byte order of the barcodes | none |
| TSS enrichment | `metrics.tsse(adata, gene_anno, exclude_chroms=["chrM", "M"])` | TSS = the distinct (sequence, position, strand) of the `transcript` records (start - 1, or end - 1 on the reverse strand; a strand other than `-` counts as forward), those on the excluded sequences left out. Window: 2,000 bp either side (4,001 positions; its start is cut at 0, which shifts the positions of a forward TSS within 2,000 bp of a sequence start). Both ends of every stored fragment (start and end - 1), mitochondrial ones included, are insertions; an insertion adds 1 at its position in every window that holds it. Score = (sum of the 11 centre positions / 11) / ((first 100 + last 100 positions) / 200 + 0.1). `library_tsse` is the same on the summed profile; `frac_overlap_TSS` = insertions in at least one window / all insertions | none |
| cell filter | `pp.filter_cells(min_counts=1000, min_tsse=5.0, max_counts=None, max_tsse=None)` | `n_fragment >= 1000` and `tsse >= 5`; a bound of `None` or 0 is not applied | none |
| tile matrix | `pp.add_tile_matrix(bin_size=500, exclude_chroms=["chrM", "chrY", "M", "Y"], counting_strategy="paired-insertion")` | 500-bp tiles in the order of the sequences; a fragment adds 1 to the tile of each end, once if both ends are in one tile. This is the suite's existing tile matrix (`tile_matrix`), given the same table in byte order | none |
| feature selection | `pp.select_features(n_features=500000, filter_lower_quantile=0.005, filter_upper_quantile=0.005, whitelist=None, blacklist=None, max_iter=1)` | column sums; the columns are ranked by `numpy.argsort` (default kind); columns with a sum of 0 are left out; of the n left, `int(0.005 * n)` are cut at each end; the 500,000 highest of the rest are selected. Columns with equal sums stand in the order numpy's sort leaves them, which decides the three cuts | none |
| embedding | `tl.spectral(n_comps=30, features="selected", random_state=0, sample_size=None, distance_metric="cosine", weighted_by_sd=True, feature_weights=None)` | counts (not binarized) of the selected columns in double precision; weight of a column = ln(n / c), c the cells with the column (0 counted as 1, n as n - 1; all weights 1 if every column has the same c); rows times the weights, then to unit length; degree d_i = x_i . (sum of all rows) - 1; rows times sqrt(1 / d_i); operator v -> X (X' v) - v / d, that is D^-1/2 (X X' - I) D^-1/2, never formed. `scipy.sparse.linalg.eigsh` (ARPACK, tolerance 0) returns its k = min(30, cells - 1, features - 1) eigenpairs of LARGEST MAGNITUDE; the trivial first pair is kept; they are sorted by decreasing eigenvalue, the pairs whose eigenvalue is not above 0 dropped (so fewer than 30 components result: 17 on PBMC) and the vectors multiplied by sqrt(eigenvalue). No cells are sampled at the defaults, whatever their number | the start vector `numpy.random.rand(n)` after `numpy.random.seed(random_state)`; it decides the sign of each component and the last digits, nothing else (measured, below) |
| neighbours | `pp.knn(n_neighbors=50, use_rep="X_spectral", method="kdtree")` | exact search (a k-d tree) on all components in double precision: the 50 nearest OTHER cells by the squared distance summed in the order of the components; the stored distance is its square root. The result is `obsp["distances"]`, 50 entries per row, column indices ascending | none (`random_state` is read by `method="pynndescent"` only) |
| graph for Leiden | `tl.leiden(resolution=1, objective_function="modularity", min_cluster_size=5, n_iterations=-1, random_state=0, weighted=False)` | python-igraph `Graph(n, edges, directed=False)` with one edge (row, column) per stored entry above 0, in row order: two cells that list each other are joined by two edges. No weights at the default (`weighted=True` would use exp(-distance)). Afterwards clusters under 5 cells are labelled -1 and the others numbered by decreasing size | inside igraph (Python's `random`, seeded with `random_state`); not this section's |
| peaks per group | `tl.macs3(groupby, qvalue=0.05, call_broad_peaks=False, replicate=None, max_frag_size=None, nolambda=False, shift=-100, extsize=200, min_len=None, blacklist=None)` | every fragment of the group's cells, mitochondrial ones included, gives two tags to a MACS3 `FWTrack`: its start on the forward strand and its last base (end - 1) on the reverse strand; no duplicate filter is applied. `PeakDetect` without a control: each tag covers 100 bp either side (d = 200, shift -100); lambda = the larger of d x tags / genome size and the 10-kb pile-up of the tags scaled by d / 10,000; genome size = the sum of the table's sequences; q < 0.05; maximum gap 30, minimum length 200; `call_summits` on (one row per sub-peak summit of a region); then `filter_fc(fc_low=1.0)`: calls with fold enrichment below 1 dropped. Table: start, end, score (int(10 x q-score), at most 1,000), fold, -log10 P, -log10 q, summit - start | none. The groups come back in the order of a hash map, which changes from process to process; the calls do not |
| merged peaks | `tl.merge_peaks(peaks, chrom_sizes, half_width=250)` | every call becomes [summit - 250, summit + 251), its start cut at 0; the windows are sorted (sequence names in byte order, then start); windows that overlap or touch form a cluster (windows one base apart do not); in a cluster the window with the highest -log10 P is taken (of equal values the last in sorted order), every window overlapping it removed, and so on; windows are cut at the sequence end after that. Rows: clusters in sorted order, within a cluster by decreasing -log10 P. A group's column marks the merged peaks that one of the group's own calls (not its window) overlaps | none |
| peak matrix | `pp.make_peak_matrix(use_rep=peaks, counting_strategy="paired-insertion")` | a fragment adds 1 to a peak that holds its start or its last base; columns in the row order of `merge_peaks`. This is the suite's existing counting (`region_matrix`), whose columns come out by position | none |
| gene matrix | `pp.make_gene_matrix(gene_anno, id_type="gene", upstream=2000, downstream=0, include_gene_body=True, counting_strategy="paired-insertion")` | one region per `transcript` record of any gene type: with left = start - 1 and right = end - 1, [left - 2000, right) on the forward strand and [left, right + 2000) on the reverse (start cut at 0, end not cut at the sequence end), so the last base of a forward transcript and the base 2,000 bp upstream of a reverse one are outside. A fragment adds 1 to a region that holds its start or its last base. A gene's value is the LARGEST of its transcripts' values; genes are keyed by `gene_name` (transcripts on different sequences that share a name are one gene) and stand in the order of their first transcript in the file; every fragment of the object counts, mitochondrial ones included. Two transcripts with the same region are counted separately (tested) | none |
| joint embedding | `tl.multi_spectral(adatas, n_comps=30, features="selected", weights=None, random_state=0, weighted_by_sd=True)`; the tutorial and the reference chain pass `features=None` with matrices already cut to their features | every matrix is weighted and its rows set to unit length as in `spectral`; its norm is what the call `numpy.power(X @ X.T, 2).sum()` returns for a scipy sparse matrix, the sum of all entries of the MATRIX product of X X' with itself, minus the number of rows, square root: sqrt(sum over cells of (x_i . sum of the rows)^2 - n). Up to 2,000 cells every row enters; above, 2,000 rows drawn without replacement. Each matrix is multiplied by sqrt((1 / norm) / sum of the reciprocal norms), the columns are concatenated in the order given and the decomposition of `spectral` follows with k = 30 | the 2,000 rows: Rust's `StdRng::seed_from_u64(2023)` (ChaCha with 12 rounds) and `rand::seq::index::sample`, a FIXED seed, the same rows for every matrix and every run; then the start vector as in `spectral` |

### How SnapATAC2 behaves against itself

Measured, not inferred. First table: the PBMC runs of the Python reference chain, each step on
that run's own upstream results (`validation/snapatac2_compat/self_variation_runs.py`; 3,011 input
cells, one thread unless said, seed 1). Second table: `tl.spectral` and `tl.multi_spectral` rerun
on ONE fixed input, the seed-1 matrices of 2,718 cells
(`self_variation_spectral.py`, `self_variation_summary.py`).

| step, in the chain | repeat | 4 threads | `OPENBLAS_CORETYPE=Sandybridge` | another seed (1 against 2; 3 against 4) |
|---|---|---|---|---|
| `import_fragments`, `tsse` | identical, 2,943 cells | identical | identical | identical (no step reads the seed) |
| `filter_cells` | identical, 2,809 kept | identical | identical | identical |
| `select_features` | identical, 500,000 tiles | identical | identical | identical |
| `scrublet`, `filter_doublets` (not this section's) | identical, 2,718 kept | identical | identical | 2,718 and 2,712 kept, 2,706 in both; 2,711 and 2,706, 2,698 in both |
| `spectral` | bit-identical, 17 components | bit-identical | 17 components; largest difference 7.6e-15, eigenvalues 9.0e-15 (relative); no component changes sign | other cells: 17 components each; lowest correlation of same-numbered components 0.988; 0.979 |
| `knn` | the same 50 neighbours for 2,718 of 2,718 cells | the same | the same | other cells |
| `leiden` (not this section's) | identical, 12 clusters | identical | identical | 12 clusters each; ARI on the shared cells 0.994; 0.888 |
| `macs3` per cluster | 548,648 of 548,648 calls with the same interval and summit, P identical | the same | the same | other groups |
| `merge_peaks` | 123,862 peaks identical in order | identical | identical | 123,862 and 123,845 peaks, 90,397 in both; 120,937 and 121,779, 55,524 in both |
| `make_peak_matrix` | identical | identical | identical | other peaks |
| `make_gene_matrix` | identical | identical | identical | identical on the shared cells (0 of their entries differ) |
| `multi_spectral` | bit-identical, 30 components | bit-identical | largest difference 1.1e-15, eigenvalues 5.1e-15 | other cells: lowest correlation of same-numbered components 0.806; 0.713 |
| `knn` on the joint embedding | the same for 2,718 of 2,718 | the same | the same | other cells |
| `leiden` on it (not this section's) | identical, 11 clusters | identical | identical | 11 clusters each; ARI 0.965; 0.947 |

With `OPENBLAS_CORETYPE=Haswell` every row is identical to the run without the setting. So in the
chain nothing of this section moves with the thread count or on a repeat; the BLAS kernel moves
the two embeddings in their last digits and nothing after them; the seed enters through the
doublet step (other cells) and through Leiden (other groups), and what follows from there moves
with it: 27% (seeds 1 and 2) and 54% (seeds 3 and 4) of one seed's merged peaks are not among the
other's as the same interval.

| `tl.spectral` and `tl.multi_spectral` on one fixed input | `spectral` (17 components) | `multi_spectral` (30 components) |
|---|---|---|
| the same seed in another process | bit-identical | bit-identical |
| the same seed in another script, against the values the chain exported | bit-identical | bit-identical |
| 4 threads (one processor) | bit-identical | bit-identical |
| `OPENBLAS_CORETYPE=Haswell` | bit-identical | bit-identical |
| `OPENBLAS_CORETYPE=Sandybridge` | largest difference 7.6e-15 (eigenvalues 9.0e-15, relative); no sign changes; the same 50 neighbours for 2,718 of 2,718 cells | 1.1e-15 (5.1e-15); the same neighbours |
| seed 1 against seeds 2, 3, 4, 5 | the same 17 components to 2.9e-15 .. 7.6e-15 once signs are aligned (eigenvalues 7.5e-15 .. 9.1e-15); 6 to 8 components have the other sign; the same 50 neighbours for 2,718 of 2,718 cells in every pair | 1.3e-15 .. 5.6e-15 (6.8e-15 .. 8.5e-15); 9 to 15 components have the other sign; the same neighbours in every pair |

On the CAT-ATAC matrix (11,758 cells x 500,000 tiles; 30 components) `spectral` differs from
itself by 3.1e-14 under `OPENBLAS_CORETYPE=Sandybridge` (no sign changes) and by 4.8e-14 and
7.6e-14 between seed 1 and seeds 3 and 2 (15 of 30 components with the other sign), with the same
50 neighbours for 11,758 of 11,758 cells in each of the three comparisons; a rerun in another
script is bit-identical.

So the seed of `spectral` and `multi_spectral` decides the sign of each component and the last
digits, and no neighbour list: on a fixed input the embedding is a property of the matrix.

### What the library reproduces

Each step on identical inputs, against files written by SnapATAC2
(`validation/snapatac2_compat/`), and end to end from the fragment file with SnapATAC2's own
decisions only at the steps that are not this section's (the cells its doublet step removes, its
Leiden clusters as the groups of the peak calls). "Identical" is bit for bit.

PBMC: the 10x 3k multiome, the 3,011 called cells, the Python reference chain's runs for seeds 1
to 5 (2,943 cells imported, 2,809 passing `filter_cells`, 2,706 to 2,718 kept after the chain's
doublet step, 12 ATAC clusters). CAT-ATAC: 12,223 called cells, SnapATAC2 run here on the fragment
file without a doublet step or clustering (`validation/snapatac2_compat/run_snapatac2_atac.py`;
12,161 imported, 11,758 kept), seed 1. Both with the 25 sequences of `snap.genome.hg38`
(6,062,095 tiles) and the GRCh38 2020-A annotation (199,138 transcripts, 36,591 gene names).

On identical inputs (PBMC, seed 1; the input of each step is SnapATAC2's own):

| step | input | result |
|---|---|---|
| `select_features` | SnapATAC2's tile matrix, 2,809 cells x 6,062,095 tiles | the same 500,000 tiles |
| `spectral` | SnapATAC2's matrix of the kept cells and selected tiles, 2,718 x 500,000 | 17 of 17 components (30 computed, 13 not above 0); eigenvalues to 8.9e-15 (relative); every component correlates with SnapATAC2's at 0.9999999999999997 or above; largest difference 3.2e-15 with signs aligned (10 of 17 have the other sign); residual of the decomposition 3.2e-15 |
| `knn` | SnapATAC2's embedding | identical: the same 135,900 entries, every distance bit for bit, the same edge list for Leiden |
| `merge_peaks` | SnapATAC2's calls of the 12 clusters (548,648 calls, P to nine digits) | identical: 123,862 peaks in SnapATAC2's row order, every entry of the 12 group columns |
| `multi_spectral` | the chain's RNA matrix (2,718 x 3,000) and the selected tiles | 30 of 30 components; eigenvalues to 9.2e-15; largest difference 7.2e-15 with signs aligned (16 of 30 have the other sign). The 2,000 sampled cells are SnapATAC2's: with the first 2,000 cells instead the eigenvalues differ by 6e-3, with all cells by 3e-4, and with the elementwise square in place of the matrix product by 4e-2 (`joint_norm_check.py`) |

End to end from the fragment file (the library's own result of every earlier step as the input of
the next; from SnapATAC2 only the cells its doublet step keeps and its ATAC clusters as groups;
for `multi_spectral` the other matrix is the chain's RNA matrix on PBMC and SnapATAC2's gene matrix
on CAT-ATAC):

| step | PBMC, each of seeds 1 to 5 | CAT-ATAC |
|---|---|---|
| imported cells and their order | identical, 2,943 | identical, 12,161 |
| `n_fragment`, `frac_dup`, `frac_mito`, `tsse` | identical for every cell (0 of 2,943 differ in any of the four) | identical (0 of 12,161) |
| library TSS profile (4,001 positions), `library_tsse`, `frac_overlap_TSS`, fragment size distribution | identical | identical |
| `filter_cells` | identical, 2,809 | identical, 11,758 |
| `select_features` | identical, 500,000 of 3,975,370 tiles with counts | identical, 500,000 of 5,390,787 |
| `spectral` | 17 of 17 components (16 of 16 for seed 5); largest difference 3.2e-15 to 4.8e-15 with signs aligned | 30 of 30 components (none not above 0); eigenvalues to 9.7e-15; largest difference 4.4e-14; lowest correlation 0.9999999999999994 |
| `knn` | the same 50 neighbours for every cell (2,706 to 2,718 of them) in every seed; distances equal to the nine digits the chain exports | the same 50 neighbours for 11,758 of 11,758 cells; the same edge list; distances to 1.1e-14 |
| `make_gene_matrix` | identical: 36,591 gene names in order, every entry (18.1 to 18.3 million stored) | identical: 62,993,234 stored entries |
| `multi_spectral` | 30 of 30 components; largest difference 1.3e-15 to 7.4e-15 | with the gene matrix as the other matrix (2,000 of 11,758 cells sampled): 30 of 30; eigenvalues to 1.4e-14; largest difference 1.1e-14 |
| `knn` on the joint embedding | the same 50 neighbours for every cell in every seed | not compared |
| `macs3` per cluster (12 clusters) | identical: 542,939 to 560,025 calls per seed, every row (interval, summit, score) SnapATAC2's, in SnapATAC2's order, in 12 of 12 clusters; fold, -log10 P and -log10 q agree to 5e-6 (the six digits of the caller's file) | four groups of the kept cells dealt in turn (cell i to group i mod 4): identical, 535,965 calls in SnapATAC2's order |
| `merge_peaks` | identical: 120,937 to 123,862 peaks in SnapATAC2's row order, every entry of the 12 group columns | 153,442 peaks on both sides; all but one are SnapATAC2's intervals at SnapATAC2's rows (the other is 35 bases apart; see "Not reproduced, and why") |
| peak matrix | identical (0 entries differ), columns in SnapATAC2's order | not compared |

The second version of the reference chain (the same SnapATAC2 calls; on PBMC its exports of
these steps are byte-identical to the first version's for seeds 1 to 5) adds runs of CAT-ATAC and
HIV that include SnapATAC2's doublet step and the chain's RNA matrix and end after the joint
step. End to end against them, seeds 1 and 2 each:

| step | CAT-ATAC (12,223 cells in; 10,169 and 10,164 kept) | HIV (8,123 cells in; 6,093 and 6,058 kept) |
|---|---|---|
| imported cells, the four metrics, TSS profile, `filter_cells` | identical: 12,161 imported, 11,758 pass | identical: 7,577 imported, 6,571 pass |
| `select_features` | identical, 500,000 tiles | identical, 500,000 tiles |
| `spectral` | 30 of 30 components; largest difference 1.1e-13 and 1.4e-13 with signs aligned (SnapATAC2 against itself under another BLAS kernel on the seed-1 run: 2.3e-14) | 30 of 30; 2.9e-14 and 2.9e-14 (SnapATAC2 under another kernel: 3.0e-14, and 14 of its 30 components change sign) |
| `knn` | the same 50 neighbours for 10,169 of 10,169 and 10,164 of 10,164 cells | the same for 6,093 of 6,093 and 6,058 of 6,058 |
| `multi_spectral` with the chain's RNA matrix | 30 of 30; 2.4e-15 and 2.1e-15 (SnapATAC2 under another kernel: 2.3e-15) | 30 of 30; 6.3e-15 and 1.7e-14 (1.7e-15) |
| `knn` on the joint embedding | the same 50 neighbours for every cell | the same for every cell |

In these runs SnapATAC2's repeat is identical in every step, and between its seeds 1 and 2 the
doublet step keeps other cells (9,849 of 10,169 shared on CAT-ATAC, 5,995 of 6,093 on HIV) and
Leiden other groups (ATAC clusters: ARI 0.78 and 0.81 on the shared cells; joint: 0.72 and 0.68).

So with SnapATAC2's cells and clusters given, everything up to the graph Leiden reads, the gene
matrix and the joint graph is SnapATAC2's own, and so are the per-group calls, the merged peaks
(but for one window of 153,442 on CAT-ATAC) and the peak matrix. The three peak rows of the table
were measured with RapidMACS v1.3.1; with v1.0.2 about one call in ten thousand had its
summit one base later (see "Not reproduced, and why"). On the test's made-up data (64 kept cells,
57 calls) the per-group calls, the merged peaks and the peak matrix are identical as well.

The library against itself (measured on PBMC, seed 1, end to end): a second run gives the same
files, and four threads give the same files as one (every output: tables, embeddings, neighbour
matrices, gene matrix, calls, merged peaks, peak matrix). No routine of this section reads a seed
(the embeddings start from a fixed vector and are converged; the 2,000 sampled cells use
SnapATAC2's fixed seed), and none calls a BLAS, so there is no kernel setting to vary. The two
source files are compiled without fused multiply-add, whatever the target architecture.

### Not reproduced, and why

- **The sign of a component** of the two embeddings. SnapATAC2's sign follows ARPACK's start
  vector, hence its seed (6 to 8 of 17 components change sign between two of its own seeds), and
  the BLAS kernel as well (14 of 30 components on HIV change sign for the same seed); the
  library's rule is its own (the entry of largest absolute value is positive). No distance and no
  neighbour depends on it. Reproducing the signs, and the embedding bit for bit, needs ARPACK's own
  iteration from numpy's start vector; that was not attempted.
- **The last digits of the embeddings**: on PBMC 3e-15 to 5e-15 against SnapATAC2 for `spectral`
  and 1e-15 to 7e-15 for `multi_spectral`, where SnapATAC2 differs from itself by 8e-15 and 1e-15
  under another BLAS kernel and by 3e-15 to 8e-15 and 1e-15 to 6e-15 between seeds. On CAT-ATAC
  4e-14 for `spectral`, where SnapATAC2 differs from itself by 3e-14 and by 5e-14 to 8e-14; on the
  CAT-ATAC cells after the doublet step 1e-13, where SnapATAC2 under another kernel differs by
  2e-14 (two components with close eigenvalues carry the difference). No neighbour list changed
  in any of these comparisons.
- **Sub-peak summits where the smoothed slope is zero: reproduced with RapidMACS v1.3.1.** With
  RapidMACS v1.0.2, 48 to 60 of about 550,000 calls per PBMC run had their summit one base
  later than MACS3's, and the number of rows differed by at most 2; every other row (interval,
  summit, score) was the same. Cause, measured on two such calls with v1.0.2
  (`validation/snapatac2_compat/summit_rounding_check.py`): MACS3 smooths the pile-up with
  coefficients from `numpy.linalg.pinv` and `numpy.convolve` and rounds the slope to 16 decimals
  before taking its sign. At the base where the slope is zero in exact arithmetic numpy left
  -1e-17 and -3e-17, which round to 0: the sign falls twice, MACS3's routine returns that base and
  the one before, and the call reports the one before. The same 201 terms summed one by one with
  the coefficients k / sum(k^2), as RapidMACS's source then evaluated them, left +5e-17 and +4e-16,
  a positive slope: one maximum, at the base itself, which was the summit RapidMACS reported for
  both calls. Over all 60 regions of PBMC seed 1 with a differing call (`summit_rounding_all.py`,
  the pile-up rebuilt from the fragment file): the two evaluations gave different maxima in 60 of
  60; SnapATAC2's summits were among the maxima of MACS3's routine in 59 and the library's among
  the maxima of the term-by-term sum in 57 (the shape filter MACS3 applies after the maxima was not
  rebuilt; in one region it leaves a summit 48 bases away). A sum that pairs the terms either side
  of the base gave the maxima of MACS3's routine in 48 of the 60 regions. Downstream, 6 to 14 of
  about 122,000 merged windows differed, nearly all by exactly one base and at the same rows.
  From v1.3.0 RapidMACS computes this slope exactly on a pile-up of whole numbers, which a call
  without a control has, and applies the rule of MACS2 and of MACS3 through 3.0.4 to a slope of
  zero. With v1.3.1,
  for the reference's kept cells and clusters, every per-group call is SnapATAC2's row in
  SnapATAC2's order: all 542,939 to 560,025 calls of each of the five PBMC seeds (12 clusters) and
  all 535,965 calls on CAT-ATAC (four groups). On PBMC the merged peaks and the peak matrix are
  identical in the five seeds. The same comparison with v1.2.6 on PBMC seed 1 gave 59 calls that
  were not SnapATAC2's rows and 14 merged windows that differed. The library's option for the
  slope in floating point as MACS computes it on one numerical library (`legacy_slope`) is not set.
- **One merged window where two calls tie at the six digits of the caller's file.** On CAT-ATAC one
  of 153,442 merged windows is 35 bases from SnapATAC2's. Two overlapping calls there have -log10 P
  10.39251 and 10.39254 in SnapATAC2's export and 10.3925 both in the caller's file, which has six
  digits. `merge_peaks` takes the window with the higher value, and of equal values the last in
  sorted order, which here is the other one. `merge_peaks` on SnapATAC2's own calls is reproduced
  exactly. MACS3 itself gave the same
  548,648 calls under the two BLAS kernel settings tried.
- **Cells at exactly the same distance at the 50th place** in `knn`: SnapATAC2's choice follows
  the layout of its k-d tree (tested: neither the lower nor the higher index); the library keeps the
  lower index and counts such cells. There were none in any run here (PBMC, five seeds; CAT-ATAC).
- **Fragments longer than 65,535 bp** are not held by the suite's fragment store (SnapATAC2 keeps
  them), and a duplicate count above 65,535 is held as 65,535. Neither occurs in the two data sets
  (0 records dropped).
- **From 500,000 cells** rand draws `multi_spectral`'s 2,000 rows by another routine; it is
  written from the source and was not run against SnapATAC2.
- **The neighbour search** compares every pair of cells (exact, quadratic in the number of cells);
  SnapATAC2's k-d tree gives the same lists.
- Not implemented: `sample_size` (the Nystrom approximation) and `distance_metric="jaccard"` of
  `spectral`; `feature_weights`; `whitelist`, `blacklist` and `max_iter > 1` of `select_features`;
  replicates, broad peaks, `max_frag_size` and `nolambda` of `macs3`; `id_type="transcript"` and
  `use_x` of `make_gene_matrix`; single-ended fragments (a strand column); `weights` of
  `multi_spectral`; the object's HDF5 layout.

### The values and the single options of `run`

Four values reach the routines of this section, each setting the defaults of SnapATAC2 2.8.0's
functions through single options; an option given explicitly overrides what a value sets, and the
run record then lists it among the items the value does not reproduce. Without them nothing
changes.

| value | the calls it stands for | sets |
|---|---|---|
| `--qc-compat snapatac2` | `pp.import_fragments` (`min_num_fragments = 200`; `chrom_sizes = snap.genome.hg38`, the tutorial's value), `metrics.tsse`, `pp.filter_cells` (`min_counts = 1000`, `min_tsse = 5.0`) | `--atac-sequences primary --atac-sequence-order bytes --atac-import-min-fragments 200 --qc-fragment-count nuclear --qc-tsse snapatac2 --min-atac-fragments 1000 --min-tsse 5 --max-nucleosome-signal none` |
| `--atac-compat snapatac2` | `pp.add_tile_matrix`, `pp.select_features`, `tl.spectral`, `pp.knn`, `tl.leiden` | `--atac-sequences primary --atac-sequence-order bytes --tile-matrix yes --tile-size 500 --tile-counting paired-insertion --atac-reduction-input tiles --atac-features snapatac2 --atac-feature-value 500000 --atac-reduction spectral-arpack --atac-n-comps 30`, and for the ATAC modality's own neighbours and clusters `--atac-knn-k 50 --atac-knn-method snapatac2 --atac-graph distances --atac-leiden-engine igraph --atac-leiden-iterations until-stable --atac-cluster-weights unit --atac-leiden-generator python --atac-leiden-numbering size --atac-leiden-min-cluster-size 5` |
| `--peak-compat snapatac2` | `tl.macs3(groupby = the ATAC clusters)`, `tl.merge_peaks`, `pp.make_peak_matrix`, `pp.make_gene_matrix` | `--atac-sequences primary --atac-sequence-order bytes --peak-calling cluster --peak-groups atac-leiden --peak-pileup shifted-tag --peak-tag-ends both --peak-keep-dup all --peak-call-summits yes --peak-min-fold 1 --peak-qvalue 0.05 --peak-gsize table --peak-min-length 200 --peak-max-gap 30 --peak-mito-fragments include --peak-merge snapatac2 --peak-half-width 250 --peak-matrix-order merge --peak-counting paired-insertion --gene-activity snapatac2 --gene-activity-upstream 2000 --gene-activity-downstream 0 --gene-activity-counting paired-insertion --gene-types all` |
| `--joint-compat snapatac2` | `tl.multi_spectral` on the RNA matrix of the package's tutorial and the selected tiles, `pp.knn`, `tl.leiden` | `--joint multi-spectral --joint-n-comps 30 --joint-rna-n-hvg 3000 --joint-rna-target-sum 10000 --joint-knn-k 50 --joint-knn-method snapatac2 --joint-graph distances --joint-leiden-engine igraph --joint-leiden-iterations until-stable --joint-cluster-weights unit --joint-leiden-generator python --joint-leiden-numbering size --joint-leiden-min-cluster-size 5` |

`--resolution` (1) and `--cluster` (`leiden`) keep their values, which are the function's. Each of
the first three values sets the sequence table, because each of its functions reads the object
`import_fragments` made. `--peak-compat snapatac2` needs the ATAC clusters before the peaks, hence
`--atac-compat snapatac2` or `--atac-reduction-input tiles` beside it, and `--joint-compat
snapatac2` the tiles of the reduction; given alone they stop with that message. The Python path of
the reference chain is these four values beside scanpy's for RNA: `--qc-compat snapatac2
--rna-compat scanpy --cluster-compat scanpy --marker-compat scanpy --atac-compat snapatac2
--peak-compat snapatac2 --joint-compat snapatac2`. The run-wide neighbour and Leiden options
(`--knn-k`, `--knn-method`, `--graph`, `--leiden-engine` and the others), which `--cluster-compat
scanpy` sets, then apply to RNA (and protein), and the ATAC modality and the joint embedding take
their own.

The single options (new unless marked):

| option | default | value for SnapATAC2 | what it sets | routine |
|---|---|---|---|---|
| `--atac-sequences all\|primary` | `all` | `primary` | which sequences of `--chrom-sizes` make the sequence table, hence which fragments exist for every step. `primary`: the sequences named as chromosomes, a number, X, Y or M after an optional `chr` (MT without it); for the GRCh38 index of 194 sequences these are the 25 of `snap.genome.hg38` with the same lengths. The record lists them (`results.atac_sequences`) | |
| `--atac-sequence-order table\|bytes` | `table` | `bytes` | the order of the sequences: byte order of their names, as SnapATAC2's object holds them, which is the order of the tiles, of the caller's tags and of the merged rows | `byte_ordered` |
| `--atac-import-min-fragments N` | `0` | `200` | `min_num_fragments`: a cell with fewer fragments outside the mitochondrial sequences has no TSS enrichment, fails the cell filter and is marked in `atac_imported`. With `sorted_by_barcode = False` SnapATAC2 first counts a barcode's lines on every sequence; a cell with 200 such fragments has 200 lines, so the same cells result and the file is not read a second time | `QcOptions::min_num_fragments` |
| `--qc-tsse suite\|signac\|snapatac2` (new value) | `suite` | `snapatac2` | `metrics.tsse`: the TSSs of every transcript record outside chrM and M, windows cut at the sequence start, the imported cells only. The value equals SnapATAC2's bit for bit. `suite` is the same formula on this command's own TSS set; on PBMC and CAT-ATAC the two agree to 7e-15 for every cell (computed from the two insertion counts of the cell table) | `qc` |
| `--qc-fragment-count` (exists) | `nuclear` | `nuclear` | `n_fragment`; `atac_frac_dup` and `atac_frac_mito` are the same quotients as SnapATAC2's and equal them on the same table | |
| `--min-atac-fragments`, `--min-tsse` (exist) | `1000`, `5` | `1000`, `5` | `filter_cells` | |
| `--max-nucleosome-signal N\|none` (new value) | `2` | `none` | no nucleosome criterion | |
| `--tile-matrix`, `--tile-size`, `--tile-counting` (exist) | `auto`, `500`, `paired-insertion` | `yes`, `500`, `paired-insertion` | `add_tile_matrix`; with the table in byte order the columns are SnapATAC2's | `tile_matrix` |
| `--atac-reduction-input peaks\|tiles` | `peaks` | `tiles` | the matrix the ATAC reduction, neighbours and clusters read, and the order of the steps: with `tiles` they come before the peaks | |
| `--atac-features ...\|snapatac2` (new value) | `count-quantile` | `snapatac2` | `select_features` on the tile matrix of the cells that pass the cell filter, before the doublet step removes any; `--atac-feature-value` is `n_features`; the two quantiles are the function's 0.005. The other rules (`top-n` and the like) select on the cells of the reduction | `select_features` |
| `--atac-reduction ...\|spectral-arpack` (new value) | `lsi` | `spectral-arpack` | the eigenpairs of largest magnitude, those not above 0 dropped, times sqrt(eigenvalue); on the selected tiles, or on the selected peaks without `--atac-reduction-input tiles` | `spectral` |
| `--atac-n-comps` (exists) | `50` | `30` | `n_comps` | |
| `--atac-knn-k N`, `--joint-knn-k N` | `--knn-k` | `50` | the neighbours of the ATAC modality and of the joint embedding (scanpy's 14 others stay for RNA) | `knn` |
| `--atac-knn-method M`, `--joint-knn-method M` | `--knn-method` | `snapatac2` | every value of `--knn-method`, and `snapatac2`: `pp.knn`'s exact search on the embedding in double precision | `knn` |
| `--atac-graph G`, `--joint-graph G` | `--graph` | `distances` | every value of `--graph`, and `distances`: the neighbour matrix itself, one entry per cell and listed neighbour at a distance above 0, not symmetric (needs the `igraph` engine without weights) | `leiden_graph` |
| `--atac-leiden-engine`, `--atac-leiden-iterations`, `--atac-leiden-generator`, `--atac-leiden-numbering`, `--atac-leiden-min-cluster-size`, `--atac-cluster-weights`, and the same with `--joint-` | the run-wide option | `igraph`, `until-stable`, `python`, `size`, `5`, `unit` | the Leiden call of the ATAC clusters and of the joint clusters (the options of the Leiden section, for one clustering) | `leiden_igraph` |
| `--peak-groups ...\|atac-leiden` (new value) | `auto` | `atac-leiden` | the peak groups are the ATAC clusters of this run | |
| `--peak-pileup` (exists) | `fragment` | `shifted-tag` | tags, 100 bp either side | |
| `--peak-tag-ends start\|both` | `start` | `both` | the start on the forward strand and the last base on the reverse strand | `PeakCallOptions::tag_ends` |
| `--peak-keep-dup 1\|all` | `1` | `all` | no duplicate filter | `tag_keep_duplicates` |
| `--peak-call-summits no\|yes` | `no` | `yes` | one call per sub-peak summit | `call_summits` |
| `--peak-min-fold F` | `0` | `1` | calls with a fold enrichment below F are left out | `min_fold` |
| `--peak-gsize ...\|table` (new value) | `hs` | `table` | the sum of the lengths of the table's sequences (3,088,286,401 for the 25 sequences) | |
| `--peak-qvalue`, `--peak-min-length`, `--peak-max-gap`, `--peak-mito-fragments`, `--peak-half-width`, `--peak-counting` (exist) | off, `200`, `30`, `exclude`, `250`, `paired-insertion` | `0.05`, `200`, `30`, `include`, `250`, `paired-insertion` | | |
| `--peak-merge ...\|snapatac2` (new value) | `fixed-width` | `snapatac2` | `merge_peaks`: clusters of touching windows, the last of equal P values, rows by cluster then by decreasing P | `merge_peaks` |
| `--peak-matrix-order position\|merge` | `position` | `merge` | the columns of the peak matrix in the row order of `merge_peaks` | |
| `--gene-activity ...\|snapatac2` (new value) | `gene-body-promoter` | `snapatac2` | `make_gene_matrix`: regions per transcript, the largest transcript value per gene name, every gene type, every fragment of the table | `gene_matrix` |
| `--joint ...\|multi-spectral` (new value) | `wnn` | `multi-spectral` | `multi_spectral` of an RNA matrix and the tiles of the reduction; then the joint embedding's own neighbours and clusters, written as `joint_leiden` | `multi_spectral` |
| `--joint-n-comps N` | `30` | `30` | `n_comps` of `multi_spectral` | |
| `--joint-rna-n-hvg N`, `--joint-rna-target-sum X` | `3000`, `10000` | `3000`, `10000` | the RNA matrix of the joint step (below) | `scanpy::highly_variable_genes_seurat_v3`, `normalize_total` |

Against the proposal the library task left: `--atac-knn-arith snapatac2` became `--atac-knn-method
snapatac2` (a search, like `--knn-method scanpy`); `--graph knn` with one edge per entry became the
graph value `distances`, which says that the matrix is not symmetrized; `--joint-knn-k` and the
`--atac-leiden-...`/`--joint-leiden-...` options were added, because the RNA clustering of the same
run is scanpy's; `--qc-tsse` has the value `snapatac2` (the proposal kept `suite`, which agrees to
rounding, not bit for bit, and does not leave out the cells below the import minimum);
`--atac-sequences primary` was added so that the value needs no file of its own; `--gene-activity
snapatac2` is set by `--peak-compat`, as `--peak-compat signac` sets Signac's gene activity, not by
`--atac-compat`.

**The order of the steps.** With `--atac-reduction-input tiles` the run stage follows SnapATAC2's
order: QC and cell filter; the gene filter; the tile matrix and, with `--atac-features snapatac2`,
the feature selection on the cells that passed the filter; the doublet step (`--doublets`), after
which the rows of the tile matrix follow the kept cells; RNA; the embedding of the selected tiles,
its neighbours and the ATAC clusters; the peaks (on the ATAC clusters with `--peak-groups
atac-leiden`), the peak matrix and the gene matrix; the joint step. Without it the ATAC reduction
reads the peak matrix after the peaks, as before.

**The RNA matrix of the joint step.** `multi_spectral` requires one matrix per modality and has no
default for RNA. The run stage builds the matrix SnapATAC2's tutorial hands in, which the reference
chain takes (its `scripts/py_chain.py`): scanpy's `highly_variable_genes(flavor = "seurat_v3",
n_top_genes = 3000)` on the counts of the cells of the embedding and of the genes the run holds
(after `--rna-gene-min-cells`), those genes in the order of the object, `normalize_total(target_sum
= 1e4)` over the selected genes only, `log1p` (`scanpy::highly_variable_genes_seurat_v3`,
`normalize_total`, `log1p_inplace`). It is recorded as the chain's choice
(`results.joint.rna_input`), and the two numbers are options.

**The doublet step.** SnapATAC2's own (`pp.scrublet` on the selected tiles, `filter_doublets`) is
not part of these four values: it is the value `--doublet-compat snapatac2` of the next section,
which runs between the feature selection and the embedding, where the run stage applies its
doublet step. In the comparisons of this section the reference chain's decisions are handed in
with `--doublets supplied`, so that the steps before it see the cells before it and the steps
after it the kept cells; the next section has the path with SnapATAC2's doublet step itself.

**What a run writes.** `tables/atac_qc_snapatac2.tsv` (the four metrics per cell as computed; the
cell tables round to eight digits), `tables/atac_qc_snapatac2_library.tsv`,
`tables/tss_profile_snapatac2.tsv`, `tables/fragment_size_distribution_snapatac2.tsv`;
`tables/atac_tile_features.tsv` (the tiles of the reduction); `tables/atac_spectral.tsv` and
`tables/joint_spectral.tsv` with their eigenvalues (17 significant digits; the object holds single
precision); `tables/atac_neighbors.tsv` and `tables/joint_neighbors.tsv` (cell, neighbour,
distance); `tables/joint_rna_genes.tsv`; `peaks/calls/<group>.tsv` (the columns of the table
`tl.macs3` returns) and `peaks/merged_peaks_groups.tsv` (the table `merge_peaks` returns). In the
object: `X_spectral` and, with `distances`, `obsp/distances` only (no `connectivities`) in the ATAC
modality; `obsm/X_joint` and `obsp/joint_distances` at the top; `atac_leiden` and `joint_leiden` in
the cell table, the numbers being SnapATAC2's. A cell of a cluster under five cells has no label
and is in no peak group and no marker group.

### Through the run stage

The whole Python path through the run stage (scanpy's values for RNA, the four values of this
section) against the runs of the Python reference chain (its second version, the path as fixed;
SnapATAC2 2.8.0, igraph 1.0.0, MACS3 3.0.4, scanpy 1.11.5, leidenalg 0.12.0), the same seed on both
sides, one thread, stage by stage (`validation/snapatac2_compat/compare_run_stage.py`). The
reference's numbers are read from its export at the precision it was written with (17 significant
digits for double-precision values, 9 for single precision, for neighbour distances and for MACS3's
values), the run stage's from the tables listed above and from the output object. PBMC: the 10x 3k
multiome, seeds 1 to 5; CAT-ATAC and HIV: seeds 1 and 2, whose reference runs end after the joint
step (no peaks, no matrices). "Identical" is value for value; a count is the number of cells or
rows that agree.

**From the reference's kept cells.** The run is given the cells that passed the chain's QC, without
a cell filter, and the chain's doublet step as supplied calls; every step after the doublet step
then runs on the chain's kept cells and the two steps before it (the gene filter and the feature
selection) on the cells the chain ran them on:

| stage | PBMC, seeds 1 to 5 | CAT-ATAC, seeds 1 and 2 | HIV, seeds 1 and 2 |
|---|---|---|---|
| QC metrics per cell (`n_fragment`, `frac_dup`, `frac_mito`, `tsse`) | identical, 2,809 of 2,809 cells | identical, 11,758 of 11,758 | identical, 6,571 of 6,571 |
| selected tiles | identical, 500,000 of 6,062,095 | identical | identical |
| spectral embedding | 17 of 17 components (16 of 16 for seed 5); 3.2e-15 to 4.8e-15 with signs aligned (7 to 12 components have the other sign) | 30 of 30; 1.1e-13 and 1.4e-13 (15 signs) | 30 of 30; 2.9e-14 and 2.9e-14 (16 and 15 signs) |
| ATAC neighbours | the same 50 for every cell (2,706 to 2,718) in 5 of 5 seeds; distances equal to the 9 digits of the reference | the same for 10,169 of 10,169 and 10,164 of 10,164 | the same for 6,093 of 6,093 and 6,058 of 6,058 |
| **ATAC clusters, cell by cell** | **identical in 5 of 5 seeds** (12 clusters, the same numbers) | **identical in 2 of 2** (8 clusters) | **identical in 2 of 2** (7 and 8 clusters) |
| peak calls per cluster | of 542,939 to 560,025 calls per seed all but 48 to 60 are SnapATAC2's rows (interval, summit, score); the number of calls differs by at most 2 | not in the reference runs | not in the reference runs |
| merged peaks | 120,937 to 123,862 peaks, SnapATAC2's number in every seed; all but 6 to 14 are SnapATAC2's intervals at SnapATAC2's rows, with every entry of the 12 group columns equal on those rows | | |
| peak matrix | no entry differs in the columns of the peaks both sides have (120,924 to 123,848 columns, 14.4 to 14.5 million stored entries), columns in SnapATAC2's order | | |
| gene matrix | identical: 36,591 gene names in order, every entry (18.1 to 18.3 million stored) | | |
| RNA matrix of the joint step | the same 3,000 genes in the same order, the same ranks | the same | the same |
| joint embedding | 30 of 30 components; 1.3e-15 to 7.4e-15 (13 to 16 signs) | 2.4e-15 and 2.1e-15 | 6.3e-15 and 1.7e-14 |
| joint neighbours | the same 50 for every cell in 5 of 5 seeds | the same for every cell | the same for every cell |
| **joint clusters, cell by cell** | **identical in 5 of 5 seeds** (11 clusters) | **identical in 2 of 2** (9 and 8 clusters) | **identical in 2 of 2** (8 clusters) |

The differences in the peak rows are the sub-peak summits of "Not reproduced, and why". The calls
that are not SnapATAC2's rows stand in 48 to 60 intervals per seed, every one of which both sides
call: in 44 to 54 of them the summit is one base later, in 3 to 5 it is elsewhere in the interval,
and in at most one the interval has another number of rows. Fold enrichment, -log10 P and -log10 q
of the other calls agree to 5e-6 (relative; the caller's file has six digits). The merged peaks
that differ are one base apart at the same rows; in three of the seeds one or two are 36 to 48
bases apart.

The three peak rows of this table and the paragraph above were measured before RapidMACS v1.3.1.
With v1.3.1 the per-cluster calls for the reference's kept cells and clusters, the merged peaks
and the peak matrix are SnapATAC2's in the five PBMC seeds (the step table above); the run-stage
comparison was not repeated with it.

SnapATAC2 against itself in these reference runs, to read beside the two rows of clusters: a repeat
with the same seed is byte-identical; another BLAS kernel leaves its ATAC and joint clusters
unchanged in 5 of 5 PBMC seeds; between two seeds the ARI is 0.916 (ATAC) and 0.969 (joint) on
PBMC, 0.784 and 0.716 on CAT-ATAC, 0.811 and 0.683 on HIV; one input cell removed moves the
clusters about as much as another seed.

**From the input cells.** The run is given every input cell of the chain and filters them itself
(`--qc-compat snapatac2`; the chain's RNA criterion `--min-rna-counts 0 --min-rna-genes 100`, no
mitochondrial limit; the chain's doublet step still supplied). Seed 1 of each data set:

| | PBMC | CAT-ATAC | HIV |
|---|---|---|---|
| input cells | 3,011 | 12,223 | 8,123 |
| imported (at least 200 fragments) | 2,943, the reference's | 12,161, the reference's | 7,577, the reference's |
| QC metrics of the imported cells | identical | identical | identical |
| library TSS enrichment, fraction of insertions at TSSs, TSS profile (4,001 positions), fragment size distribution | identical | identical | identical |
| cells passing the filters | 2,809, the reference's cells | 11,758, the reference's cells | 6,571, the reference's cells |
| every later stage | as in the table above, row for row (the same output tables) | as in the table above | as in the table above |

**The RNA side**, as wired before (the section on the scanpy values), in the same runs. The genes
after the gene filter and the variable genes are identical in every run (23,064 genes and 3,904 to
3,925 variable genes on PBMC; 23,774 and 1,634 or 1,635 on CAT-ATAC; 26,746 and 4,803 or 4,787 on
HIV), and the marker table on the joint clusters has the chain's rows in its order with scores and
fold changes equal to its nine digits (PBMC, 253,704 rows, 5 of 5 seeds). At the value (no `scale`,
as the chain's second version) the embedding differs from scanpy's by 3.7e-4 to 1.4e-3 on PBMC
(1.3e-3 and 1.4e-3 on HIV, 5.2e-4 and 6.3e-4 on CAT-ATAC), as scanpy's own embeddings of two seeds
do; the 14 neighbours are the chain's for all but 0 or 1 cells per PBMC seed and for every cell on
HIV (the exact search), and for 5,123 of 10,169 and 7,780 of 10,164 cells on CAT-ATAC (the
approximate search); the RNA clusters are the chain's in 3 of 5 PBMC seeds (ARI 0.9986 and 0.869 in
the other two), in 1 of 2 HIV seeds (0.878 in the other) and in neither CAT-ATAC seed (0.726 and
0.698); for PBMC these are the figures of the section on the scanpy values. With the scaling
option (`--rna-pca-scale yes`, against the chain's first version, which scales; PBMC, five seeds):
8 to 11 of about 135,000 embedding values differ, by one unit in the last place of single
precision; the neighbours are the same for every cell in 5 of 5 seeds; the graph is identical in 4
seeds and differs in 4 of 64,592 weights in one; the RNA clusters are identical in 5 of 5; the ATAC
and joint rows are those of the table above.

**The run stage against itself in this mode** (PBMC, seed 1, the first design; every table and peak
file byte for byte, every dataset of the output object, the record without timings and paths): a
repeat gives 59 of 59 tables and peak files and 1,001 of 1,001 datasets;
`OPENBLAS_CORETYPE=Sandybridge` and `Haswell` the same, with nothing that differs; four threads
(CPUs 0 to 3) give 59 of 59 files and 993 of 1,001 datasets, the 8 others being the singular
values, variances and variance ratios of the RNA decomposition in the record (28 values each, by up
to 6e-14) and the reader's own account of the fragment input. Every label, embedding, neighbour
list, matrix and peak is the same in all four.

**Unchanged.** Replays of the archived PBMC 3k run stage (seed 1, one thread) with this build and
with the build of the commit before: without a compatibility value 39 of 39 tables and peak files
byte for byte and 1,635 equal datasets of the output object; with every Seurat-side value at the
packages' defaults 17 of 17 files and 1,850 datasets; with the three scanpy values 37 of 37 files
and 1,660 datasets (the 5 datasets that differ in each are the build's revision and paths of the
run). In a fresh build directory of an archive of the commit every ctest suite passes (32 of 32).

Not covered by these runs: SnapATAC2's doublet step, `marker_regions`, `diff_test` and motif
enrichment (not part of these four values; the next section has them); peaks and matrices on
CAT-ATAC and HIV against SnapATAC2 (the reference runs end before them; one CAT-ATAC run with the
peak and matrix steps completes, with 704,004 calls in 8 clusters and 148,315 merged peaks, which
have nothing to be compared with); a cluster under five cells (none occurs in a reference run: the
cells SnapATAC2 labels `-1` would be one more group of `tl.macs3`, and are in no group here); cells
at exactly the same distance at the 50th place (none occurred: `cells_with_a_tie_at_the_last_place`
is 0 in every run); samplesheets of several captures and batch correction beside these values (they
run through the same code and were not compared with a package).

### Outside this section, as far as the rules were seen

The doublet step, `marker_regions`, `diff_test` and `motif_enrichment` are now reproduced, and the
network functions measured, in the next section, which has their rules in full; the notes below
are what was seen while this section was written.

- **`pp.scrublet`, `filter_doublets`** (the next task's). On the selected tiles: neighbours
  `int(round(0.5 * sqrt(cells)))`; 2 x cells simulated doublets, the pairs from
  `numpy.random.seed(random_state); numpy.random.randint(0, cells, size=(n_sim, 2))` (with
  replacement; `NumpyRandomState::randint` in the library is that stream), a doublet = the sum of
  the two rows; the observed and simulated rows stacked and embedded by `tl.spectral(features=None,
  n_comps=15)` WITHOUT the seed (always 0; the routine `spectral` here, whose result does not depend
  on it beyond signs); the k-d tree search of `pp.knn` for `round(k * 3)` neighbours (`knn` here);
  Scrublet's score with rate 0.1; scikit-learn's `BayesianGaussianMixture(n_components=2, n_init=10,
  max_iter=1000, random_state)` on the simulated scores, the probability of the component with the
  larger mean, cells above 0.5 removed. The mixture fit is the part that is not written yet.
- **`tl.marker_regions(groupby, pvalue=0.01)`** (read, not written): the peak matrix summed per
  group (groups in natural order), each group's sums divided by (its total / 1e6) and by the peak's
  length in kb, log2(1 + x), a z-score of every peak across the groups (scipy `zscore`, n in the
  denominator); a peak is a marker of a group when the upper normal tail of its z is below 0.01. No
  cell-level test and no draws: a table operation on the existing peak matrix.
- **`tl.diff_test(min_log_fc=0.25, min_pct=0.05)`** (read, not written): peaks kept when at least
  5% of the cells of either group have a count and |log2 of the ratio of the groups' counts per
  million (summed counts + 1)| >= 0.25; per peak a likelihood-ratio test of two logistic
  regressions on presence/absence (scikit-learn, lbfgs, no penalty, `random_state=0`, 1,000
  iterations at most) with log1p(the cell's total count) as the covariate and the group as the
  tested term, chi-square with 1 degree of freedom, Benjamini-Hochberg over the tested peaks.
- **`tl.motif_enrichment`**: not read here; the gap table of the reference task describes it.
- **Network functions** (`tl.init_network_from_annotation`, `add_cor_scores`, `add_regr_scores`):
  a region is linked to every gene (protein-coding by default, keyed by gene name) whose TSS lies
  within 250 kb either side; the score of a link is the Spearman correlation of the region's
  column and the gene's column across cells (no test, no P value), or the coefficient of an elastic
  net (alpha 1, l1_ratio 0.5) or the importance in a boosted-tree regression of the gene on its
  linked regions. `pagerank` there calls igraph.

Tests: `snapatac2_compat` (ctest; `tests/python/test_snapatac2_compat.py` with the made-up fragment
file, annotation and SnapATAC2's results in `tests/python/snapatac2_compat/`, written by
`validation/snapatac2_compat/make_reference.py`: every step from the fragment file, exact where the
tables above say identical, and the same on four threads), the unit cases `snapatac2_*`
(`tests/unit/test_snapatac2_atac.cpp`: the Rust generator against rand's own test vectors, the
sampled cells, the rules of `select_features`, `merge_peaks`, `knn` and the gene matrix on
SnapATAC2's results for small inputs, the decomposition against a dense one), and for the run stage
`snapatac2_run` (ctest; `tests/python/test_snapatac2_run.py`: the four values on the same made-up
fragment file and on made-up RNA counts against `tests/python/snapatac2_run/`, written by SnapATAC2
2.8.0 and scanpy 1.11.5 for the test's seed (`validation/snapatac2_compat/make_reference_run.py`):
64 of 77 cells kept, the QC metrics, the 496 selected tiles, both neighbour matrices, the ATAC
clusters (41 and 23 cells) and the joint clusters (25, 21 and 18) cell by cell, the 26 and 25 calls
of the two clusters, the 28 merged peaks with their group columns, the peak matrix, the gene matrix
and the genes of the joint RNA input value for value, the two embeddings to 1e-10; the values
against their single options given one by one; four threads against one; options given beside a
value; six combinations that are refused) and the option-validation case
`package_default_options_pass_the_run_stage_validation`.

## The SnapATAC2 steps after the ATAC chain: doublets, marker regions, the two-group test, motif enrichment (`--doublet-compat snapatac2`, `--atac-marker-compat snapatac2`, `regulatory --enrichment-compat snapatac2`, `differential --method snapatac2-lr`)

This section continues the Python tool chain after the ATAC steps of the previous section: the
doublet step of SnapATAC2 2.8.0 (`pp.scrublet`, `pp.filter_doublets`), `tl.marker_regions`,
`tl.diff_test` and `tl.motif_enrichment`, each with every argument at its default, reproduced as
library code and checked on identical inputs against files written by SnapATAC2. The rule is the
one of the other compatibility values: the function's default in the installed version; where a
function requires a value, the value of the package's own tutorial; the run's one seed in every
seeded step. Nothing needs Python at run time and nothing reads a package's output. At its end
the section records two things without code: what SnapATAC2's network functions give for
peak-to-gene links, and the rules of scanpy's `sc.pp.scrublet`.

The code is in files of its own: `include/msa/snapatac2_doublets.hpp`, `snapatac2_markers.hpp`,
`snapatac2_motifs.hpp` (namespace `msa::snapatac2`) and the two scikit-learn pieces they need,
`include/msa/sklearn_mixture.hpp` and `sklearn_logistic.hpp` (namespace `msa::sklearn`), with
their sources under `src/`. The commands reach them through the values and single options of the
subsection "The values and the single options of the commands": the run stage for the doublet
step and the marker regions (`src/pipeline.cpp`), `regulatory` for motif enrichment
(`src/regulatory_snapatac2.cpp`) and `differential` for the two-group test
(`src/differential_snapatac2.cpp`). Without them the defaults and every existing option of the
three commands are unchanged. The subsections up to "Not reproduced, and why" describe the
library routines on identical inputs; "Through the commands" has the whole Python path from the
input cells.

Reference environment: SnapATAC2 2.8.0, scikit-learn 1.9.1, scipy 1.17.1, numpy 1.26.4, anndata
0.10.9, polars 1.44.2, pyfaidx 0.7.2.2, natsort 8.4.0, on x86-64 with AVX2 and FMA and without
AVX-512. Written from the public sources of SnapATAC2 (MIT: the Python layer as installed, the
Rust source at the tag v2.8.0), scikit-learn (BSD-3-Clause: the mixture, k-means, the logistic
loss and `log_loss`), scipy (BSD-3-Clause: the z-score, and `scipy/optimize/__lbfgsb.c`, its C
translation of L-BFGS-B 3.0 with the MINPACK-2 line search) and numpy (BSD-3-Clause: the legacy
generator's draws and the order of its sums). Used through their interfaces only, not read:
natsort (the order of group names), pyfaidx, python-igraph (`pagerank` of the network functions),
the k-d tree crate SnapATAC2 searches with, and scipy's special and distribution functions: the
library takes the normal and chi-square tails from the C library's `erf` and `erfc`, the
log-gamma function from its `lgamma`, and has its own digamma and its own sum of the
hypergeometric probabilities, each checked against scipy's values.

### What SnapATAC2 does at each step, and what it draws

| step | call and defaults | rule | random draws |
|---|---|---|---|
| doublet scores | `pp.scrublet(adata, features="selected", n_comps=15, sim_doublet_ratio=2.0, expected_doublet_rate=0.1, n_neighbors=None, use_approx_neighbors=False, random_state=0)`. In this environment the in-memory path with `features="selected"` fails (with scipy 1.17.1: `'Series' object has no attribute 'nonzero'`), so the reference chain passes the same column as a boolean array; no value changes (checked: the call with the array equals `features=None` on the cut matrix, and the pieces below, bit for bit) | on the matrix `X[:, features]` of the cells before the doublet step (the selected tiles; the features were selected on these cells): `int(cells x 2.0)` simulated doublets, each the sum of the rows of two cells drawn with replacement, so a cell is paired with itself now and then; the cells and the doublets stacked (cells first) and embedded by `tl.spectral(features=None, n_comps=15)` of the previous section, vectors times sqrt(eigenvalue); k = `int(round(0.5 * sqrt(cells)))` (numpy's round: halves to the even number, 26 for 2,809 cells) and k_adj = `int(round(k * (1 + n_sim / cells)))` = 3 k; for every stacked row its k_adj nearest OTHER rows by the exact search of `pp.knn` (only the row's own index is left out: another row at the same position counts); with nd the simulated rows among them, N = k_adj, r = n_sim / cells and rho = 0.1: q = (nd + 1) / (N + 2), score = q rho / r / (1 - rho - q (1 - rho - rho / r)). A score has at most k_adj + 1 different values (79 on PBMC). `obs["doublet_score"]`: the cells' scores; `uns["scrublet_sim_doublet_score"]`: the doublets' | the pairs: `numpy.random.seed(random_state); numpy.random.randint(0, cells, size=(n_sim, 2))`, 2 n_sim draws of the legacy generator in row order. The embedding is called WITHOUT the seed (its own default 0, whatever the run's seed): ARPACK's start vector decides signs and last digits |
| doublet probability | inside `pp.scrublet`: `BayesianGaussianMixture(n_components=2, n_init=10, max_iter=1000, random_state=random_state).fit(simulated scores)`, every other argument at scikit-learn's default (`covariance_type="full"`, `tol=1e-3`, `reg_covar=1e-6`, `init_params="kmeans"`, `weight_concentration_prior_type="dirichlet_process"`, the priors `None`) | priors from the data: mean prior = the mean of the simulated scores, covariance prior = their variance (n - 1 in the denominator), weight concentration prior 1/2, mean precision prior 1, degrees of freedom prior 1. Ten starts; each start labels the scores by `KMeans(n_clusters=2, n_init=1)` (scores centred on their mean; k-means++: the first centre is one score chosen uniformly, the second the better of two candidates drawn in proportion to the squared distance from the first; Lloyd iterations until the labels repeat or the squared shift of the centres is at most 1e-4 x the variance), then alternates the E-step and the M-step of the variational mixture until the lower bound changes by less than 1e-3 (1,000 iterations at most). The start with the largest final lower bound is kept, the first of equal ones. `obs["doublet_probability"]` = `predict_proba(cells' scores)` of the component with the larger mean (`numpy.argmax(means_)`) | `RandomState(random_state)`, ONE generator for the ten starts in turn: three uniform draws per start (one for the first centre, two for the candidates of the second), 30 in all; nothing else is random |
| doublet filter | `pp.filter_doublets(probability_threshold=0.5, score_threshold=None)` | a cell is removed when its probability is ABOVE 0.5; `uns["doublet_rate"]` = removed / cells | none |
| marker regions | `tl.marker_regions(data, groupby, pvalue=0.01)` on the peak matrix | `tl.aggregate_X(groupby, normalize="RPKM")`: the counts of every peak summed over the cells of a group, the groups in the order of the natsort package (`natsorted(numpy.unique(labels))`: 0, 1, 2, ..., 10, 11, then -1); a group's sums divided by (their total / 1e6) and by (the peak's length / 1,000), the length read from the name `chrom:start-end`; log2(1 + x); for every peak `scipy.stats.zscore` over the groups: mean and standard deviation with n in the denominator, z = (x - mean) / sd, NaN where sd <= machine epsilon x abs(mean) (a peak with the same value in every group); a peak is a marker of a group when `norm.sf(z)`, the upper normal tail, is below `pvalue`. Returned: per group that has one, its marker peaks in the order of the matrix. No cell-level test. Over G groups a z-score is at most sqrt(G - 1), so the default 0.01 (z > 2.326) can be met from seven groups on (sqrt(6) has a tail of 0.0072) and by no peak with six groups or fewer (sqrt(5): 0.0127) | none |
| two-group test | `tl.diff_test(data, cell_group1, cell_group2, features=None, covariates=None, direction="both", min_log_fc=0.25, min_pct=0.05)`. The reference chain's stage gives the two largest ATAC clusters as the groups and the peaks called in either as `features` | the cells of the two groups, group 1 first. Over ALL peaks of the matrix: per group the summed counts + 1, divided by (their total / 1e6); log2 of the ratio, group 1 over group 2. A feature is tested when at least 5% of the cells of either group have a count and abs(log2 ratio) >= 0.25. Test of a feature: its presence in a cell (a stored entry) as the response of two scikit-learn `LogisticRegression(penalty=None, solver="lbfgs", max_iter=1000)` fits with an intercept, the reduced one on log1p(the cell's total count over all peaks), the full one on that and the group (0 for group 1, 1 for group 2); chi = -2 (log-likelihood reduced - full) with the log-likelihood from `-log_loss(y, predict_proba(X), normalize=False)`; P = `chi2.sf(chi, 1)`; Benjamini-Hochberg over the tested features; rows sorted by the adjusted P value (rows with equal values in no defined order). scikit-learn stops scipy's L-BFGS-B when the largest gradient component of the MEAN loss is at most 1e-4 (or the loss falls by less than 64 machine epsilons, relatively), so each fit is short of the maximum of the likelihood by an amount that depends on the path of the iteration; the covariate is not centred (6.0 to 11.1 on PBMC, mean 8.3) | none (`random_state=0` is not read by this solver) |
| motif sites | `motif.with_nucl_prob().exists(sequences)`: `with_nucl_prob(a=0.25, c=0.25, g=0.25, t=0.25)`, `exists(seqs, pvalue=1e-5, rc=True)`; motifs from `snap.read_motifs(MEME file)` | the letter-probability rows of the MEME file (its background line is not read); probabilities of exactly 0 become 0.0001 and the row is divided by its sum when that is not 1 (no other pseudocount); score of a base at a position = ln(probability / 0.25), N scores 0, any other letter stops the program, lower case counts as upper; a site's score is the sum over the motif. Threshold: the distribution of the score under the uniform background, built position by position on a grid (bins of 1e-5 or wider, 200,000 at most), and the score at which it reaches 1 - 1e-5, interpolated between two grid points. A sequence holds the motif when a site on it or on its reverse complement scores at least the threshold | none |
| motif enrichment | `tl.motif_enrichment(motifs, regions, genome_fasta, background=None, method=None)`; the reference chain passes the marker regions of the joint clusters and the suite's JASPAR collection written as a MEME file (every row divided by its sum and printed with six decimals: the chain's conversion, not SnapATAC2's) | sequences of the regions by pyfaidx, as the file has them; background = the distinct regions of all groups, hence the hypergeometric test. Per motif and group, with n_fg of N_fg regions of the group and n_bg of N_bg regions of the background holding the motif: log2 fold change = log2((n_fg / N_fg) / (n_bg / N_bg)), 0 when both counts are 0, -inf or +inf when one is; P = 1 - `hypergeom.cdf(n_fg, N_bg, n_bg, N_fg)` when the fold change is >= 0, that is the probability of MORE than n_fg (the observed count itself is outside), and `hypergeom.cdf` otherwise; a motif found in no region gets fold change 0 and P = 0. Benjamini-Hochberg over the motifs within a group | none. The regions are held in a Python set, whose order changes from process to process; no value depends on it |

### How SnapATAC2 behaves against itself

Measured, not inferred. The doublet step and `marker_regions` from finished runs of the Python
reference chain, each step on that run's own upstream results
(`validation/snapatac2_compat/self_variation_later_steps.py`; one thread unless said). `diff_test`
and `motif_enrichment` rerun on fixed inputs (`self_variation_tables.py`).

| doublet step, PBMC (2,809 cells in) | simulated scores that differ | cell scores that differ | largest difference of a probability | cells kept |
|---|---|---|---|---|
| seed 1, repeat | 0 of 5,618 | 0 of 2,809 | 0 (2,809 of 2,809 bit-identical) | 2,718 and 2,718, identical |
| seed 1, 4 threads | 0 | 0 | 1.9e-13 (57 bit-identical) | identical |
| seed 1, `OPENBLAS_CORETYPE=Haswell` | 0 | 0 | 1.1e-13 (57 bit-identical) | identical |
| seed 1, `OPENBLAS_CORETYPE=Sandybridge` | 0 | 0 | 5.7e-15 (66 bit-identical) | identical |
| seed 2, Sandybridge against none | 1 | 3 | 0.067 | 2,712 and 2,712, identical |
| seed 3, Sandybridge against none | 0 | 1 | 3.8e-5 | 2,711, identical |
| seed 4, Sandybridge against none | 2 | 0 | 5.5e-5 | 2,706, identical |
| seed 5, Sandybridge against none | 0 | 0 | 1.3e-15 | 2,706, identical |
| seed 1 against seed 2 | 5,350 | 2,566 | 0.97 | 2,718 and 2,712, 2,706 in both (91 and 97 removed, 85 in both) |
| seed 3 against seed 4 | 5,329 | 2,553 | 0.98 | 2,711 and 2,706, 2,698 in both |
| seed 1 against seed 5 | 5,328 | 2,580 | 0.96 | 2,718 and 2,706, 2,699 in both |

On CAT-ATAC (11,758 cells in) the repeat is identical and the Sandybridge run differs in no score
and by 4.4e-15 in a probability; seeds 1 and 2 keep 10,169 and 10,164 cells, 9,849 in both (1,589
and 1,594 removed, 1,274 in both). On HIV (6,571 cells in) the repeat is identical, the
Sandybridge run differs in 1 simulated score and by 1.5e-5 in a probability with the same 6,093
cells kept; seeds 1 and 2 keep 6,093 and 6,058, 5,995 in both.

So for one seed the pairs and, with them, nearly everything is fixed; what moves with the BLAS
kernel is of two kinds. The mixture takes three sums of every iteration from the BLAS, which
moves the probabilities in their last digits (1e-13) and no call. And a score moves by one step
where a simulated doublet pairs a cell with itself (0 to 4 of the 5,618 pairs here): the cell and
its doublet have the same embedding up to the residue of the eigenvector iteration, about 1e-16,
so which of the two is the k_adj-th neighbour of a third row, and with it whether that row counts
one more simulated neighbour, is decided below rounding and changes with the kernel. Seed 1 of
PBMC has no such pair and every score is the same under every setting; with such pairs up to 4
scores of a run change, a cell whose own score changes moves its probability by up to 0.07, and
a changed simulated score moves every probability by 1e-5 to 6e-5 through the fit. No kept cell
changed in any of these runs.
Another seed draws other pairs: 6 to 19 of about 100 removed cells are not removed by the other
seed on PBMC, a fifth on CAT-ATAC.

What moves downstream of the doublet step (same table of runs): with the same cells kept, the
ATAC clusters, the joint clusters and the merged peaks are identical (repeat, 4 threads, both
kernel settings; ARI 1.0000; 123,862 of 123,862 peaks on PBMC seed 1). Between seeds, where the
doublet step keeps other cells and Leiden draws another order: ARI of the ATAC clusters on the
shared cells 0.99, 0.89 and 0.89 for the three PBMC pairs (0.78 on CAT-ATAC, 0.81 on HIV), of
the joint clusters 0.97, 0.95 and 0.99 (0.72, 0.68), and 90,397, 55,524 and 48,018 of about
123,000 merged peaks are in both runs as the same interval.

| `marker_regions`, PBMC, in the chain | rows by joint cluster | rows by ATAC cluster |
|---|---|---|
| seed 1: repeat, 4 threads, Haswell, Sandybridge | 13,674, files identical | 18,037, files identical |
| seeds 2 to 5, Sandybridge against none | identical (13,633; 13,171; 12,745; 13,210 rows) | identical (17,848; 17,009; 16,360; 16,771) |
| seed 1 against seed 2; 3 against 4; 1 against 5 (other cells, clusters and peaks) | 13,674 and 13,633 rows, 11,935 peaks in both as the same interval; 13,171 and 12,745, 8,110; 13,674 and 13,210, 8,249 | 18,037 and 17,848, 15,975; 17,009 and 16,360, 9,954; 18,037 and 16,771, 9,673 |

| `diff_test` on one fixed input (PBMC seed 1: 505 against 376 cells, 74,912 features given, 26,548 tested) | P values bit-identical | relative difference of P: median, largest | rows above 1e-12, 1e-9, 1e-6 | adjusted P below 0.01 |
|---|---|---|---|---|
| another process | 26,548 of 26,548 (files identical) | 0, 0 | 0, 0, 0 | 11,144 and 11,144, the same |
| `OPENBLAS_CORETYPE=Sandybridge` | 11,134 | 2.1e-14, 6.0e-10 | 211, 0, 0 | the same 11,144 |
| `OPENBLAS_CORETYPE=Haswell` | 10,224 | 2.9e-14, 5.1e-8 | 955, 23, 0 | the same 11,144 |
| the first 6,000 features of the same call (2,287 tested): another process; 4 threads | 2,287 of 2,287 each (files identical) | 0, 0 | 0, 0, 0 | 949, the same |
| the same 6,000 features: Sandybridge; Haswell | 906; 904 | 2.9e-14, 3.9e-10; 2.9e-14, 4.4e-9 | 22, 0, 0; 64, 4, 0 | the same 949 |

The fold changes are bit-identical in every row of every comparison and the tested features the
same. The P values move with the BLAS kernel because each logistic fit stops at a tolerance: the
kernel changes the last digit of a sum, the iteration takes a path that differs in the last
digits, and where it stops the log-likelihood differs enough to move P by up to 5e-8 (relative).
Four threads give the same files as one.
`diff_test` reads no seed; between seeds of the chain its groups and features are other cells
and other peaks: of 26,548 and 26,343 tested features of seeds 1 and 2, 11,466 are in both as
the same interval (9,167 for seeds 3 and 4; 5,793 for seeds 1 and 5), and on those 4,609 of 4,904
and 4,805 calls at 0.01 are shared (3,033 of 3,826 and 3,155; 1,816 of 2,254 and 1,867), with
the log2 fold changes correlating at 0.99 to 1.00.

| `motif_enrichment` on one fixed input | sequences found per motif | tables |
|---|---|---|
| PBMC seed 1 in the chain, repeat (13,674 regions, 1,019 motifs) | | 11 of 11 byte-identical |
| 660 of those regions (60 per group): another process, 4 threads, `OPENBLAS_CORETYPE=Sandybridge`, `Haswell` | identical in all four (18,685 of 672,540 entries with a site) | 11 of 11 byte-identical in all four |

Between seeds the regions are other regions (other clusters and peaks upstream), and the tables
differ in most rows: the largest difference of a log2 fold change is 4.4 and of a P value 0.81
between seeds 1 and 2 of PBMC.

### What the library reproduces

Each piece on identical inputs, against files written by SnapATAC2 (`validation/snapatac2_compat/`:
`export_doublet_steps.py`, `export_marker_steps.py`, `export_motif_steps.py` write SnapATAC2's
pieces; `compare_*.py` compare). "Identical" is bit for bit. Data: the Python reference chain's
runs (second version) of PBMC (seeds 1 to 5), CAT-ATAC and HIV (seeds 1 and 2; the chain's runs
of these two end after the joint step, so one complete run of each, seed 1, was made with the
chain's own script for the later steps). SnapATAC2's pieces, rerun here in another script,
equal the chain's exported probabilities, scores, simulated scores and kept cells bit for bit in
all nine runs.

The doublet step, piece by piece on SnapATAC2's own input of each piece:

| piece | input | result (PBMC seeds 1 to 5; CAT-ATAC seeds 1, 2; HIV seeds 1, 2) |
|---|---|---|
| simulated pairs | cells, seed | identical in all nine runs (5,618; 23,516; 13,142 pairs) |
| neighbours and scores | SnapATAC2's embedding of the stacked matrix (8,427; 35,274; 19,713 rows, 15 components) | the same count of simulated neighbours for every row and every score bit-identical in eight runs; in HIV seed 2 one simulated row differs by one neighbour: two rows, a cell and a simulated doublet, are at EXACTLY the same distance at the last place (the k-d tree's choice there is not reproduced; the library keeps the lower index and counts such rows) |
| mixture | SnapATAC2's simulated scores | in all nine runs the k-means labels of all ten starts, the k-means iterations, the iterations of every start (32 to 122 for the kept one) and the kept start are scikit-learn's; final lower bounds to 6e-10 (of 6,100 to 34,400); fitted means to 2e-14 and variances to 1.1e-13 (relative); probabilities of the cells to 4e-14 (70 to 922 of them bit-identical); the same cells above 0.5 |

The whole step from SnapATAC2's tile matrix (every piece from the library's own previous piece),
and end to end from the fragment file (the library's own import, QC, tile matrix and feature
selection of the previous section, then the doublet step; nothing from SnapATAC2):

| run | cells in | embedding of the stacked matrix: largest difference, signs aligned (15 of 15 components) | rows with another neighbour count (of them cells) | simulated scores that differ | largest difference of a probability | cells kept: library, SnapATAC2 | end to end from the fragment file |
|---|---|---|---|---|---|---|---|
| PBMC seed 1 | 2,809 | 2.3e-14 | 0 | 0 | 4.4e-15 | 2,718, 2,718, identical | the same 2,809 cells in the same order before the step; the chain's 2,718 kept cells |
| PBMC seed 2 | 2,809 | 4.8e-14 | 2 (2) | 0 | 6.9e-5 | 2,712, 2,712, identical | the chain's 2,712 |
| PBMC seed 3 | 2,809 | 3.3e-14 | 1 (1) | 0 | 3.8e-5 | 2,711, 2,711, identical | the chain's 2,711 |
| PBMC seed 4 | 2,809 | 1.8e-14 | 3 (0) | 3 | 3.1e-4 | 2,706, 2,706, identical | the chain's 2,706 |
| PBMC seed 5 | 2,809 | 2.2e-14 | 0 | 0 | 4.4e-15 | 2,706, 2,706, identical | the chain's 2,706 |
| CAT-ATAC seed 1 | 11,758 | 2.3e-14 | 0 | 0 | 3.6e-14 | 10,169, 10,169, identical | the chain's 10,169 |
| CAT-ATAC seed 2 | 11,758 | 7.2e-14 | 2 (1) | 1 | 1.4e-3 | 10,164, 10,164, identical | the chain's 10,164 |
| HIV seed 1 | 6,571 | 3.5e-13 | 1 (0) | 1 | 1.5e-5 | 6,093, 6,093, identical | the chain's 6,093 |
| HIV seed 2 | 6,571 | 2.9e-14 | 2 (0) | 2 | 8.8e-5 | 6,058, 6,058, identical | the chain's 6,058 |

So in every run the library keeps exactly the cells SnapATAC2 keeps, from the fragment file on.
Where no simulated doublet pairs a cell with itself at a neighbour cut (PBMC seeds 1 and 5,
CAT-ATAC seed 1) every score is SnapATAC2's and the probabilities agree to 4e-14; elsewhere 1 to 3
of 8,427 to 35,274 rows count one simulated neighbour more or fewer, as they do in SnapATAC2
itself under another BLAS kernel (table above: the same kind of row, up to 4 scores, a probability
moving by up to 0.07 there and by up to 1.4e-3 here). The closest a cell's probability comes to
0.5 in these runs is 0.001 (CAT-ATAC) and 0.016 to 0.061 (PBMC, HIV).

Six more seeds for which the chain has no run (PBMC 6 to 10, HIV 3; SnapATAC2's pieces against
the library on the same tile matrix): pairs identical; on SnapATAC2's scores the labels, the
iterations and the kept start of all ten starts as scikit-learn, probabilities to 7e-14; in the
whole step 0 or 1 row per run with another neighbour count (1 to 4 pairs of a cell with itself
per run) and the same cells kept in all six (2,703; 2,712; 2,713; 2,704; 2,707 of 2,809; 6,117
of 6,571).

`marker_regions` on SnapATAC2's peak matrix and the chain's clusters, both groupings (joint
clusters, ATAC clusters):

| run | groups | values of the summed and normalized counts and of z | tail probabilities | rows |
|---|---|---|---|---|
| PBMC seeds 1 to 5 | 11 and 12 | bit-identical, every value (1.33 to 1.49 million per grouping) | to 2.1e-15 (relative) | identical in order: 13,674 and 18,037; 13,633 and 17,848; 13,171 and 17,009; 12,745 and 16,360; 13,210 and 16,771 |
| CAT-ATAC seed 1 | 9 and 8 | bit-identical (1.33 and 1.19 million) | to 2.1e-15 | identical in order: 8,837 and 5,897 |
| HIV seed 1 | 8 and 7 | bit-identical (0.53 and 0.47 million) | to 2.1e-15 | identical in order: 4,420 and 3,030 |

`diff_test` on SnapATAC2's peak matrix, the two largest ATAC clusters, the peaks called in either:

| run | cells of the two groups | features given; tested (both sides) | fold changes | P values bit-identical | relative difference of P: median, largest | rows above 1e-12, 1e-9, 1e-6 | adjusted P below 0.01: library, SnapATAC2, both |
|---|---|---|---|---|---|---|---|
| PBMC seed 1 | 505, 376 | 74,912; 26,548 | bit-identical | 1,175 | 2.9e-14, 2.2e-8 | 773, 20, 0 | 11,144, 11,144, 11,144 |
| PBMC seed 2 | 504, 371 | 74,687; 26,343 | bit-identical | 1,226 | 2.9e-14, 5.0e-8 | 760, 11, 0 | 10,950, 10,950, 10,950 |
| PBMC seed 3 | 583, 376 | 73,860; 26,899 | bit-identical | 1,181 | 3.0e-14, 3.9e-7 | 847, 11, 0 | 12,143, 12,143, 12,143 |
| PBMC seed 4 | 496, 370 | 73,587; 26,142 | bit-identical | 1,200 | 2.9e-14, 3.2e-7 | 830, 9, 0 | 10,354, 10,354, 10,354 |
| PBMC seed 5 | 477, 364 | 75,090; 26,041 | bit-identical | 1,264 | 2.9e-14, 7.4e-8 | 752, 14, 0 | 10,087, 10,087, 10,087 |
| CAT-ATAC seed 1 | 2,426, 1,803 | 115,163; 5,216 | bit-identical | 497 | 1.2e-13, 2.1e-9 | 298, 2, 0 | 16, 16, 16 |
| HIV seed 1 | 1,306, 1,138 | 48,487; 8,879 | bit-identical | 250 | 2.2e-14, 1.6e-9 | 84, 1, 0 | 4,689, 4,689, 4,689 |

The tested features and their fold changes are SnapATAC2's in every run. The two fits of a
feature were followed one by one in scikit-learn, for every tested feature of PBMC seed 1 and
for the first 400 of the other runs: each of the library's fits stops after scikit-learn's number
of iterations (26,548 of 26,548 reduced fits and 26,548 of 26,548 full ones on PBMC seed 1, 23
and 36 iterations at most, all ended by the gradient test; log-likelihoods to 8e-11 and 2e-8).
The P values agree as SnapATAC2 agrees with itself under another BLAS kernel (previous
subsection): to rounding for most rows, to 2e-9 .. 4e-7 for the row of each run where the path
of the iteration amplifies a last digit most; no adjusted P value crosses 0.01 in any run.

The motif scanner and `motif_enrichment` on the sequences SnapATAC2 scanned (the marker regions
of the joint clusters, 501 bp each, the chain's MEME file of 1,019 motifs):

| run | sequences x motifs | entries with a site: SnapATAC2, library | entries that differ | fold changes | P values |
|---|---|---|---|---|---|
| PBMC seed 1 | 13,674 x 1,019 | 385,167, 385,167 | 0 of 13,933,806 | 11,209 of 11,209 bit-identical (242 infinite) | largest absolute difference 1.8e-15 (2,133 bit-identical) |
| CAT-ATAC seed 1 | 8,837 x 1,019 | 272,084, 272,084 | 0 of 9,004,903 | 9,171 of 9,171 bit-identical (3,449 infinite) | 8.9e-16 (4,385 bit-identical) |
| HIV seed 1 | 4,420 x 1,019 | 116,633, 116,633 | 0 of 4,503,980 | 8,152 of 8,152 bit-identical (504 infinite) | 1.2e-15 (2,683 bit-identical) |
| PBMC seeds 2 to 5, against the chain's exported tables (nine digits; SnapATAC2's scan was not repeated) | 13,633; 13,171; 12,745; 13,210 x 1,019 | | | 11,209 of 11,209 equal at nine digits in each seed | 11,148 to 11,158 of 11,209 equal at nine digits; the others, small P values, differ by at most 1e-14 (absolute) |

The probabilities themselves need no MEME file: the count matrices of the suite's JASPAR
collection, each row divided by its sum and rounded to six decimals (`motif_from_counts`), equal
the rows of the chain's MEME file for all 1,019 motifs (50,164 of 50,164 values).

The scanner finds a motif in exactly the sequences SnapATAC2 finds it in, in every run; the fold
changes are bit-identical, infinite ones included; the P values agree to 2e-15 in absolute terms,
which is the precision the package's own formula leaves for an enriched motif (1 minus a
distribution function near 1: its P values below about 1e-10 are multiples of 1.1e-16, and 0 for
the strongest).

The library against itself (measured on PBMC seed 1, and in the test `snapatac2_steps`): a second
run gives the same files and four threads give the same files as one, for the doublet step (12
of 12 files: pairs, embedding, neighbour counts, scores, mixture, probabilities, kept cells),
`marker_regions`, `diff_test` and `motif_enrichment` (14 of 14 files). None of the routines calls
a BLAS or reads a seed beyond the two draws above (pairs, mixture starts); `diff_test` and the
motif scan work on features and motifs independently.

### Not reproduced, and why

- **Which of two rows at the same position is the nearer one.** A simulated doublet of a cell
  with itself has the cell's own embedding; SnapATAC2's two rows differ by the residue of ARPACK's
  iteration and the library's by the residue of its own, so for a third row whose k_adj-th
  neighbour is one of the two, the count of simulated neighbours can differ by one. 0 to 3 rows
  per run (table above). Checked row by row (`validation/snapatac2_compat/check_self_pair_rows.py`,
  the 15 runs above): each of the 15 rows whose count differs has, as the LAST neighbour in
  SnapATAC2's own list, a cell or that cell's own doublet, with the other of the two just outside
  the list; SnapATAC2's distances from the row to the two differ by 0 to 8e-15 (relative), and the
  cell and its own doublet are 5e-19 to 7e-17 apart in SnapATAC2's embedding. No row differs
  for another reason, and runs without such a pair at a cut are identical. SnapATAC2 differs from
  itself in rows of this kind under another BLAS kernel. Reproducing its choice would need its
  eigenvectors bit for bit (ARPACK from numpy's start vector on the same BLAS kernel).
- **Rows at exactly the same distance at the k_adj-th place**: SnapATAC2's choice follows the
  layout of its k-d tree; the library keeps the lower index and reports the rows this concerns
  (`DoubletScores::ties_at_cut`, and how many of them are between a cell and a simulated doublet).
  One row in nine runs (HIV seed 2, on SnapATAC2's embedding).
- **The last digits of the mixture's parameters and of the probabilities.** scikit-learn takes the
  weighted mean and the weighted variance of a component, and the prior variance, from the BLAS;
  the order of those sums depends on the kernel (SnapATAC2 against itself: 1e-13). The library
  adds in the order of the samples and agrees to 4e-14; sums that numpy makes itself are made in
  numpy's order. scipy's digamma, log-gamma and log-beta are replaced by the textbook recurrence
  and series and the C library's `lgamma`; they agree to 5e-15 on the arguments that occur and
  enter the lower bound (to 5e-10), which only decides the stop and the kept start.
- **A k-means start that leaves a cluster without scores**: scikit-learn moves a centre to the
  farthest score, chosen through `numpy.argpartition`; not written, and an error here. With two
  clusters on one feature it cannot happen.
- **The last digits of `diff_test`'s P values**, for the reason given above: scikit-learn's fit is
  not converged, so its log-likelihood depends on the path of scipy's iteration. The library
  follows that path (same start, first step, line search and its constants, the same rule for
  keeping a correction pair, ten pairs of memory, the same two stopping tests in the same order)
  with two differences that are equal up to rounding: the search direction is evaluated by the
  two-loop recursion where scipy's routine uses its compact matrices, and the sums scikit-learn
  takes from the BLAS are made in the order of the samples. scipy's routine drops its memory when
  the factorization of those small matrices fails; the two-loop form has no such event. None was
  seen in the fits followed (every followed fit ends after scikit-learn's number of iterations).
- **The order of rows with equal adjusted P values** in `diff_test`'s table (polars' sort does not
  keep the order of equal keys); the library returns the tested features in the order given and
  a stable order by adjusted P.
- **The last digits of scipy's tail and distribution functions** (`norm.sf`: 2e-15 relative;
  `chi2.sf`; `hypergeom.cdf`: 2e-15 absolute): the library uses the C library's `erfc` and its own
  sum of the hypergeometric probabilities. A z-score within 2e-15 (relative, of its tail
  probability) of the threshold of `marker_regions` could fall on the other side; the nearest
  one in the PBMC seed-1 run is 2.1e-5 (relative), and 1.3e-5 in any of the seven runs away.
- **Letters other than A, C, G, T and N** in a sequence stop SnapATAC2 (a panic); the library
  reports an error.
- Not implemented: `use_approx_neighbors=True` and a list of objects as the input of
  `pp.scrublet`; a mixture of more than one feature or with other covariance types;
  `covariates` of `diff_test` (SnapATAC2 raises for it too); a separate `background` and
  `method="binomial"` of `motif_enrichment`; the `name` and `family` columns of its tables (empty
  for a MEME file); backed objects.

### The values and the single options of the commands

Four entries reach the routines of this section, each setting the defaults of SnapATAC2 2.8.0's
functions through single options; an option given explicitly overrides what a value sets, and the
record then lists it among the items the value does not reproduce. Without them nothing changes.

| value | the calls it stands for | sets |
|---|---|---|
| `run --doublet-compat snapatac2` | `pp.scrublet(features = "selected", n_comps = 15, sim_doublet_ratio = 2.0, expected_doublet_rate = 0.1, n_neighbors = None, use_approx_neighbors = False, random_state = --seed)`, whose mixture is scikit-learn 1.9.1's `BayesianGaussianMixture(n_components = 2, n_init = 10, max_iter = 1000, random_state = --seed)`, and `pp.filter_doublets(probability_threshold = 0.5, score_threshold = None)` | `--doublets snapatac2 --doublet-modality atac --doublet-stage post-qc --doublet-sim-ratio 2 --doublet-n-comps 15 --doublet-neighbors auto --doublet-rate 0.1 --doublet-threshold bayesian-mixture --doublet-probability 0.5 --doublet-cell-order input --doublet-batch-mode pooled --doublet-action remove` |
| `run --atac-marker-compat snapatac2` | `tl.marker_regions(peak matrix, groupby, pvalue = 0.01)` for the joint clusters and for the ATAC clusters | `--atac-markers rpkm-zscore --atac-marker-pvalue 0.01 --atac-marker-groups joint,atac` |
| `regulatory --enrichment-compat snapatac2` | `tl.motif_enrichment(motifs, regions, genome_fasta, background = None, method = None)`, whose scanner is `motif.with_nucl_prob().exists(pvalue = 1e-5, rc = True)`; the motifs as the reference chain writes them to a MEME file | `--enrichment snapatac2 --motif-pvalue 0.00001 --enrichment-probabilities six-decimals` |
| `differential --method snapatac2-lr` (a method whose options default to the function's values) | `tl.diff_test(data, cell_group1 = the cells of --treatment, cell_group2 = those of --control, features = None, covariates = None, direction = "both", min_log_fc = 0.25, min_pct = 0.05)` | `--da-min-log-fc 0.25 --da-min-pct 0.05 --da-direction both` |

The single options (new unless marked):

| option | default | value for SnapATAC2 | what it sets | routine |
|---|---|---|---|---|
| `--doublets ...\|snapatac2` (new value) | `iterative-xgb` | `snapatac2` | the caller: `pp.scrublet` on the tiles `select_features` chose (`--atac-features snapatac2`, set by `--atac-compat snapatac2`), on the cells that passed the cell filter; `int(cells x ratio)` simulated doublets from numpy's legacy generator (`randint`, with replacement), each the sum of the rows of two cells; cells and doublets stacked and embedded as `--atac-reduction spectral-arpack` embeds (no seed read); for every row its `round(k (1 + doublets / cells))` nearest OTHER rows by exact search, halves to the even number; Scrublet's score; the mixture on the simulated scores | `scrublet` |
| `--doublet-modality`, `--doublet-stage` (exist) | `atac` and `post-qc` for this caller | `atac`, `post-qc` | the caller scores the ATAC tiles of the cells after the filters; `rna` and `pre-qc` are refused | |
| `--doublet-sim-ratio`, `--doublet-n-comps`, `--doublet-neighbors`, `--doublet-rate` (exist) | 2, 15, `auto`, 0.1 for this caller | 2, 15, `auto`, 0.1 | `sim_doublet_ratio`, `n_comps`, `n_neighbors` (`auto`: round(0.5 sqrt(cells)), halves to the even number), `expected_doublet_rate`; `--doublet-rate auto` (the loading rule of the other callers) is refused | `ScrubletOptions` |
| `--doublet-threshold ...\|bayesian-mixture\|NUMBER` (new value) | `auto`: `bayesian-mixture` for this caller | `bayesian-mixture` | a cell is called when its probability of the mixture's component with the larger mean is above `--doublet-probability`; a NUMBER calls the cells whose score is above it (`filter_doublets`' `score_threshold`) | `doublet_probability`, `filter_doublets` |
| `--doublet-probability P` | 0.5 | 0.5 | `probability_threshold` | `filter_doublets` |
| `--doublet-cell-order input\|barcodes` | `input` | `input` | the order of the cells the pairs are drawn in (below) | |
| `--doublet-batch-mode`, `--doublet-action` (exist) | `pooled` for this caller; `remove` | `pooled`, `remove` | one call for all cells (`separate` is refused: a call per capture is not implemented); `flag` keeps the called cells | |
| `--doublet-neighbor-rounding`, `--doublet-simulation-rounding` (exist) | | `half-even`, `floor` | the caller's two rounding rules; other values are refused | |
| `--atac-markers ...\|rpkm-zscore` (new value) | `lr` | `rpkm-zscore` | `marker_regions` on the peak matrix: no test of cells; a table per grouping (group, peak, rpkm, z, p_value) and no `markers_atac` table; cells without a cluster label form the group -1, as SnapATAC2's labels have them | `marker_regions` |
| `--atac-marker-pvalue P` | 0.01 | 0.01 | `pvalue` | `MarkerRegionsOptions::pvalue` |
| `--atac-marker-groups LIST` | the grouping of `--marker-groups` | `joint,atac` | one or more of `joint`, `wnn`, `rna`, `atac`, `protein`, `obs:COLUMN`; groups in natural order | `natural_order` |
| `regulatory --enrichment suite\|snapatac2` | `suite` | `snapatac2` | `suite`: the command's own enrichment (`--foreground`, `--universe`); `snapatac2`: `tl.motif_enrichment` of every group of regions against the distinct regions of all groups, with SnapATAC2's scanner (scores ln(probability / 0.25), probabilities of 0 taken as 0.0001, the threshold from the binned score distribution, both strands) and its tail rule | `MotifScanner`, `motif_enrichment` |
| `--enrichment-regions FILE` | the run's `tables/marker_regions_by_joint.tsv` beside `--input` | | the groups of regions: a table with the columns group and peak (or region); the analysis object itself is not opened | |
| `--motif-pvalue` (exists) | 0.00005; 0.00001 on this path | 0.00001 | the P value of a site | `MotifEnrichmentOptions::pvalue` |
| `--enrichment-probabilities six-decimals\|exact` | `six-decimals` | `six-decimals` | how the count matrices of a JASPAR file become probabilities: each row divided by its sum and rounded to six decimals (the reference chain's MEME conversion), or the quotients themselves. A MEME file given as `--motifs` is read as `snap.read_motifs` reads it | `motif_from_counts` |
| `differential --method ...\|snapatac2-lr` (new value) | | `snapatac2-lr` | `diff_test`: its feature filter, its two fits, its P values, rows by adjusted P; needs no RapidGLM | `diff_test` |
| `--da-min-log-fc X`, `--da-min-pct F`, `--da-direction both\|positive\|negative` | 0.25, 0.05, `both` | the same | `min_log_fc`, `min_pct`, `direction` | `DiffTestOptions` |
| `--features-file FILE` | | | the features to test, one name per line (`features`; a list of 75,000 peaks does not fit a command line); `--features LIST` as before | |

The reference chain prepares the gene matrix for its marker table by joint cluster with the values
of SnapATAC2's tutorial, scanpy's `filter_genes(min_cells = 5)`, `normalize_total()` and `log1p()`.
Three single options of the run stage give that matrix; no compatibility value sets them (they are
not the defaults of a function: `filter_genes` requires a value, and the tutorial's is taken),
and without them the gene matrix is unchanged:

| option | default | value of the reference chain | what it sets |
|---|---|---|---|
| `--gene-activity-min-cells N` | 0 | 5 | a gene with counts in fewer than N cells of the run is left out of the gene matrix (`filter_genes(min_cells)`) |
| `--gene-activity-norm suite\|scanpy` | `suite` | `scanpy` | the values (X) of the gene matrix: `scanpy` is `normalize_total` and `log1p` in single precision, the arithmetic of `--rna-norm-arith scanpy`; `suite` is the shifted log of before |
| `--gene-activity-target-sum N\|median` | 10000 | `median` | the target; `median` is `normalize_total`'s default, the median of the cells' totals over the kept genes |

Against the proposal the library task left:

- `--doublet-input selected-tiles`, `--doublet-pairs numpy-randint`, `--doublet-embedding
  spectral-arpack` and `--doublet-neighbor-self exclude` are not options: each is the one form the
  caller has (the routine `scrublet` takes the selected tiles, draws its pairs with numpy's
  generator, embeds with `spectral` and leaves out the row's own index), so an option would name
  one value; they are rules of `--doublets snapatac2` and the record states them.
  `--doublet-simulation-rounding floor` and `--doublet-neighbor-rounding half-even`, which exist
  for the Scrublet caller, are accepted with these values only.
- `--doublet-cell-order` is new: the order of the cells is a rule with two forms (below).
- The marker regions are a value of their own, `--atac-marker-compat snapatac2`, not the value
  `snapatac2` of `--marker-compat`: one run of the Python path holds scanpy's rules for the RNA and
  gene-matrix tables (`--marker-compat scanpy`) and SnapATAC2's for the regions, and a value of
  `--marker-compat` cannot be both. `--atac-marker-compat` is applied after `--marker-compat`, so
  `--marker-compat seurat5 --atac-marker-compat snapatac2` gives SnapATAC2's regions as well.
- `--atac-marker-groups` takes several groupings; the value sets both the reference chain exports.
- `regulatory`: the proposal's `--motif-compat`, `--motif-scanner`, `--motif-background`,
  `--motif-zero-probability`, `--foreground` with `--universe groups-union` and `--enrichment-tail`
  became `--enrichment-compat`, `--enrichment`, `--enrichment-regions` and
  `--enrichment-probabilities`. The background (0.25 each), the probability given to a zero (0.0001)
  and the tail rule are fixed in `tl.motif_enrichment`, which takes none of them as an argument, so
  they are rules of `--enrichment snapatac2`; the names do not overlap the options of the command's
  own motif stage. The enrichment is a path of its own: it reads a table of region groups and the
  genome, not the analysis object, and writes tables and a record.
- `differential --method snapatac2-lr` as proposed, with `--features-file`.

**The order of the steps.** With `--doublets snapatac2` the run stage follows SnapATAC2's order: QC
and the cell filter of both modalities; the gene filter; the tile matrix and `select_features` on
the cells that passed the filter (`--atac-features snapatac2`); the doublet step on those cells and
the selected tiles; after it the rows of every matrix follow the kept cells, and RNA, the embedding
of the selected tiles, the ATAC clusters, the peaks, the matrices, the joint step and the marker
tables run on the kept cells. The record has the cells the step read (`results.doublets.n_cells`).
`--doublets supplied` keeps the place it had.

**The order of the cells.** The simulated doublets are pairs of POSITIONS, so the result depends on
the order of the cells in the object that `pp.scrublet` reads. The object `pp.import_fragments`
makes holds its cells in byte order of the barcodes; the reference chain puts the cells of both
modalities in the order of the RNA count matrix before the doublet step (`atac[common]`, `common`
in the order of the RNA object), and SnapATAC2 on the same 6,571 HIV cells with the same seed (9)
removes 560 and 463 cells in the two orders, 419 of them the same ("Through the commands"). The
value uses the order of the chain: `--doublet-cell-order input`, the cells in the order of the
input of the run stage, which is the order of the RNA count matrix of the input object (the run
keeps the order of its input; the cells that pass the filters keep it). `--doublet-cell-order
barcodes` draws the pairs on the cells in byte order of their barcodes, the order of an object of
`import_fragments` that is not reordered. The record states the order
(`results.doublets.cell_order`), and `tables/doublets_snapatac2.tsv` gives each cell its position.

**The seed.** `--seed` is `random_state` of `pp.scrublet`: numpy's legacy generator draws the pairs
with it, and scikit-learn's mixture draws its ten k-means starts from one `RandomState(--seed)`.
The embedding of the stacked matrix reads no seed (SnapATAC2 calls it with its default 0, which
moves signs only). numpy's seeds end at 4294967295; a larger `--seed` is refused.

**What a run writes.** `tables/doublets_snapatac2.tsv` (per cell that passed the filters: its
position in the order of the pairs, the simulated rows among its neighbours, score, probability,
call; 17 significant digits; the cell tables round to eight),
`tables/doublets_snapatac2_simulated.tsv` (per simulated doublet: the positions of its two cells,
the simulated rows among its neighbours, its score), `results.doublets` with the mixture's fit
(priors, kept start, iterations, lower bound, weights, means, variances) and the counts of pairs of
a cell with itself and of ties at the last place; `tables/marker_regions_by_GROUPING.tsv` and
`results.markers.marker_regions` per grouping. `regulatory --enrichment snapatac2` writes
`tables/motif_enrichment_GROUP.tsv` (identifier and name of the JASPAR record, log2 fold change, P,
adjusted P and the four counts of the test) and `tables/motif_thresholds.tsv`; `differential
--method snapatac2-lr` writes `tables/ID.tsv` with the function's four columns and, with
`--write-object yes`, the table in the object.

A valid marker-region table containing only its header represents zero groups.
SnapATAC2 2.8.0 returns `{}` for `regions = {}`. The command likewise completes
with zero regions/groups, no per-group enrichment tables and the recorded
status `no_regions`; its threshold table records zero region hits. Missing or
malformed tables still fail. The marker threshold and non-empty calculations
are unchanged.

**Count.** `multiomics count` forwards the run stage's new values and options as `[analysis]
run.FLAG,value`; its own key `atac_markers` accepts `rpkm-zscore`, and without that key a forwarded
`run.atac-marker-compat` sets the peak-marker step (count then passes no `--atac-markers`). The
enrichment path is not forwarded: count's regulatory stage writes the analysis object that its
later stages read, and this path writes none (`regulatory.enrichment-compat` is refused). It runs
as its own command on the run stage's output.

### Through the commands

The whole Python path from the input cells with nothing supplied, against the runs of the Python
reference chain (its second version; SnapATAC2 2.8.0, scikit-learn 1.9.1, igraph 1.0.0, MACS3
3.0.4, scanpy 1.11.5, leidenalg 0.12.0), the same seed on both sides, one thread. The run stage:
`--qc-compat snapatac2 --rna-compat scanpy --cluster-compat scanpy --marker-compat scanpy
--atac-compat snapatac2 --peak-compat snapatac2 --joint-compat snapatac2 --doublet-compat
snapatac2 --atac-marker-compat snapatac2`, with the chain's RNA criterion (`--min-rna-counts 0
--min-rna-genes 100 --dialect snapatac2 --max-rna-pct-mito 100`, scanpy's `filter_cells(min_genes
= 100)` of the tutorial) and its preparation of the gene matrix (`--gene-activity-min-cells 5
--gene-activity-norm scanpy --gene-activity-target-sum median`); then `regulatory
--enrichment-compat snapatac2 --input <the run's analysis.h5mu> --fasta <the genome>` on the run's
marker regions of the joint clusters. Every input cell of the chain goes in and nothing of the
chain's is handed in. PBMC (the 10x 3k multiome, 3,011 input cells) runs the whole chain for seeds
1 to 5; CAT-ATAC and HIV (12,223 and 8,123 input cells), whose reference runs end after the joint
step, run seeds 1 and 2 without the peak, matrix and marker steps (`--peak-calling none
--gene-activity none --markers none --atac-markers none`). Two more reference runs were made for
the check of the previous section's values on inputs no task had used for development, and were
kept for the end of this one: every other input cell of PBMC (1,506 cells) with seed 11, the whole
chain without motif enrichment, and HIV with seed 9 through the joint step. The reference's
numbers are read from its export at the precision it was written with (17 significant digits for
the doublet scores and probabilities, nine for the marker and motif tables), the suite's from its
tables (`validation/snapatac2_compat/compare_run_stage.py`, `compare_motif_enrichment_run.py`;
inputs by `make_run_inputs.py` and `make_run_inputs_from_config.py`).

The doublet step, cell by cell (before it every run has the reference's QC metrics for every
cell, its TSS profile and its 500,000 selected tiles):

| run | cells passing the filters | simulated scores that differ | cell scores that differ (pairs of a cell with itself) | largest difference of a probability | calls: suite, reference | cells kept |
|---|---|---|---|---|---|---|
| PBMC seed 1 | identical, 2,809 | 0 of 5,618 | 0 (0) | 4.4e-15 | 91, 91, 0 differ | the reference's 2,718 |
| PBMC seed 2 | identical, 2,809 | 0 of 5,618 | 2 (4) | 6.9e-05 | 97, 97, 0 differ | the reference's 2,712 |
| PBMC seed 3 | identical, 2,809 | 0 of 5,618 | 1 (2) | 3.8e-05 | 98, 98, 0 differ | the reference's 2,711 |
| PBMC seed 4 | identical, 2,809 | 3 of 5,618 | 0 (3) | 3.1e-04 | 103, 103, 0 differ | the reference's 2,706 |
| PBMC seed 5 | identical, 2,809 | 0 of 5,618 | 0 (3) | 4.4e-15 | 103, 103, 0 differ | the reference's 2,706 |
| CAT-ATAC seed 1 | identical, 11,758 | 0 of 23,516 | 0 (3) | 3.6e-14 | 1,589, 1,589, 0 differ | the reference's 10,169 |
| CAT-ATAC seed 2 | identical, 11,758 | 1 of 23,516 | 1 (5) | 1.4e-03 | 1,594, 1,594, 0 differ | the reference's 10,164 |
| HIV seed 1 | identical, 6,571 | 1 of 13,142 | 0 (1) | 1.5e-05 | 478, 478, 0 differ | the reference's 6,093 |
| HIV seed 2 | identical, 6,571 | 2 of 13,142 | 0 (3) | 8.8e-05 | 513, 513, 0 differ | the reference's 6,058 |
| PBMC, every other input cell, seed 11 (kept for the end) | identical, 1,406 | 0 of 2,812 | 0 (0) | 7.3e-15 | 62, 62, 0 differ | the reference's 1,344 |
| HIV seed 9 (kept for the end) | identical, 6,571 | 0 of 13,142 | 0 (1) | 1.0e-13 | 560, 560, 0 differ | the reference's 6,011 |

In every run the step calls the reference's cells and keeps the reference's cells, so every later
stage reads the reference's cells. Where a score differs it is the case of "Not reproduced, and
why": a simulated doublet of a cell with itself sits at the cell's own position, and which of the
two is the last neighbour of a third row is decided below rounding (the runs without such a pair
at a cut, PBMC seed 1 among them, have every score of the reference). The closest a probability
of the reference comes to 0.5 in these runs is 0.0011 (CAT-ATAC seeds 1 and 2, PBMC seed 11); in
the others it is 0.016 to 0.061. In all eleven runs the ATAC and the joint embedding agree with
the reference's to 1.4e-13 or better (signs aside), the 50 neighbours of every cell are the
reference's in both, and the RNA input of the joint step is the reference's; the peak calls
differ, as in the previous section, in sub-peak summits one base later in about one call in ten
thousand (measured before RapidMACS v1.3.1, whose calls for the reference's cells and clusters
are the reference's; these runs were not repeated with it). The stages after it:

| run | ATAC clusters | joint clusters | RNA clusters | merged peaks at the reference's rows | marker regions by joint cluster | by ATAC cluster | RNA markers | gene-matrix markers | motif enrichment |
|---|---|---|---|---|---|---|---|---|---|
| PBMC seed 1 | identical (12) | identical (11) | identical (12) | 123,848 of 123,862 | identical, 13,674 rows | identical, 18,037 rows | equal at 9 digits, 253,704 rows | equal at 9 digits, 370,062 rows | 11,209 of 11,209 fold changes equal; 11,164 P values equal at 9 digits, the others to 4.4e-16 |
| PBMC seed 2 | identical (12) | identical (11) | identical (13) | 123,835 of 123,845 | identical, 13,633 rows | identical, 17,848 rows | equal at 9 digits, 253,704 rows | equal at 9 digits, 371,041 rows | 11,209 of 11,209 fold changes equal; 11,162 P values equal at 9 digits, the others to 4.4e-16 |
| PBMC seed 3 | identical (12) | identical (11) | ARI 0.999 | 120,924 of 120,937 | 13,170 of 13,171 rows in both (1 only in the reference, 1 of them with a peak the suite does not have) | identical, 17,009 rows | equal at 9 digits, 253,704 rows | equal at 9 digits, 369,314 rows | 11,209 of 11,209 fold changes equal; 11,162 P values equal at 9 digits, the others to 5.6e-16 |
| PBMC seed 4 | identical (12) | identical (11) | ARI 0.868 | 121,770 of 121,779 | identical, 12,745 rows | identical, 16,360 rows | equal at 9 digits, 253,704 rows | equal at 9 digits, 367,136 rows | 11,209 of 11,209 fold changes equal; 11,166 P values equal at 9 digits, the others to 3.4e-16 |
| PBMC seed 5 | identical (12) | identical (11) | identical (12) | 123,113 of 123,119 | identical, 13,210 rows | identical, 16,771 rows | equal at 9 digits, 253,704 rows | equal at 9 digits, 364,639 rows | 11,209 of 11,209 fold changes equal; 11,163 P values equal at 9 digits, the others to 4.9e-16 |
| CAT-ATAC seed 1 | identical (8) | identical (9) | ARI 0.726 |  |  |  |  |  |  |
| CAT-ATAC seed 2 | identical (8) | identical (8) | ARI 0.698 |  |  |  |  |  |  |
| HIV seed 1 | identical (7) | identical (8) | identical (12) |  |  |  |  |  |  |
| HIV seed 2 | identical (8) | identical (8) | ARI 0.878 |  |  |  |  |  |  |
| PBMC, every other input cell, seed 11 (kept for the end) | identical (7) | identical (9) | identical (9) | 98,031 of 98,040 | identical, 6,471 rows | identical, 3,851 rows | equal at 9 digits, 184,140 rows | equal at 9 digits, 282,663 rows |  |
| HIV seed 9 (kept for the end) | identical (8) | identical (9) | ARI 0.817 |  |  |  |  |  |  |

The marker regions are identical row for row in 11 of the 12 tables. The other (PBMC seed 3, by
joint cluster, 13,171 rows) has one row whose peak is one of the merged peaks one base apart (the
sub-peak summits of the previous section's "Not reproduced, and why"), so the suite's row names the
peak the suite has there; the other 13,170 rows are the reference's. The motif-enrichment tables of
the five PBMC seeds (11 groups x 1,019 motifs each) have every fold change of the reference (224 to
280 of them infinite), and the P values equal at nine digits but for 43 to 47 per seed, small P
values (below 7e-8) that differ by at most 6e-16 in absolute terms, which is the precision the
function's own formula leaves there (1 minus a distribution function near 1). The RNA marker tables
by joint cluster and the marker tables of the gene matrix have the chain's rows in its order with
scores and fold changes equal to its nine digits in every run that has them; the gene matrix has
the chain's genes after its gene filter (genes with counts in at least 5 cells) with every entry
equal. The RNA clusters are those of the section on the scanpy values: the reference's in 5 of the
11 runs (PBMC seeds 1, 2, 5 and 11, HIV seed 1), ARI 0.999 (PBMC seed 3), 0.87 (PBMC seed 4), 0.73
and 0.70 (CAT-ATAC), 0.88 (HIV seed 2) and 0.82 (HIV seed 9) in the others, where scanpy's PCA
without `scale` gives an embedding the suite's differs from as scanpy's own embeddings of two seeds
do.

**The order of the cells, on data no task had used.** HIV seed 9, 6,571 cells after the filters:
in the order of the input the step calls 560 cells, the reference's 560; with
`--doublet-cell-order barcodes` (the cells in byte order of their barcodes, the order of the
object `import_fragments` makes) it calls 463 cells, 419 of them among the 560. SnapATAC2 itself on
the cells in that order (`export_doublet_cell_order.py`) calls the same 463 cells (one score
differs, a pair of a cell with itself; probabilities to 9e-4). The run in the barcodes' order then
keeps other cells than the reference chain, and its ATAC and joint clusters differ from the
chain's (ARI 0.84 and 0.87 on the shared cells).

**The two-group test.** `differential --method snapatac2-lr --group-column joint_leiden
--treatment 0 --control 1` against SnapATAC2's `tl.diff_test` at its defaults (every peak given)
on the chain's peak matrix (`export_diff_test_joint.py`, `compare_diff_test_run.py`):

| input of `differential` | cells of the two groups | features tested: suite, SnapATAC2, in both | fold changes | P values bit-identical | relative difference of P: median, largest | rows above 1e-12, 1e-9, 1e-6 | adjusted P below 0.01: suite, SnapATAC2, both | row order |
|---|---|---|---|---|---|---|---|---|
| PBMC seed 1, the chain's peak matrix | 581 and 358 | 26,961, 26,961, 26,961 | 26,961 of 26,961 bit-identical | 937 | 3.0e-14, 8.7e-08 | 987, 20, 0 | 13,409, 13,409, 13,409 | SnapATAC2's |
| PBMC seed 1, the suite's object from the input cells | 581 and 358 | 26,961, 26,961, 26,955 | 26,955 of 26,955 bit-identical | 937 | 3.0e-14, 8.7e-08 | 987, 20, 0 | 13,407, 13,407, 13,407 | 26,955 of 26,961 rows at SnapATAC2's place |
| PBMC seed 2, the chain's peak matrix | 583 and 366 | 27,006, 27,006, 27,006 | 27,006 of 27,006 bit-identical | 1,054 | 3.0e-14, 2.5e-08 | 920, 17, 0 | 12,305, 12,305, 12,305 | SnapATAC2's |
| PBMC seed 2, the suite's object from the input cells | 583 and 366 | 27,006, 27,006, 27,002 | 27,002 of 27,002 bit-identical | 1,054 | 3.0e-14, 2.5e-08 | 920, 17, 0 | 12,304, 12,304, 12,304 | 27,002 of 27,006 rows at SnapATAC2's place |

On the chain's own matrix the tested features and the row order are SnapATAC2's, the fold changes
bit for bit, and the P values agree as SnapATAC2 agrees with itself under another BLAS kernel; on
the suite's object the peaks one base apart are other features, and every shared one is tested
with the same result.

**The run stage against itself in this mode** (PBMC seed 1, from the input cells; every table and
peak file byte for byte, every dataset of the output object, the record without timings and paths):

| against the run of one thread | tables and peak files byte for byte | datasets of the object equal |
|---|---|---|
| a repeat | 63 of 63 | 1,130 of 1,130 |
| `OPENBLAS_CORETYPE=Sandybridge` | 63 of 63 | 1,130 of 1,130 |
| `OPENBLAS_CORETYPE=Haswell` | 63 of 63 | 1,130 of 1,130 |
| four threads (CPUs 0 to 3) | 63 of 63 | 1,122 of 1,130: the singular values, variances and variance ratios of the RNA decomposition in the record (28 values each, to 6e-14) and the reader's account of the fragment input differ |

**Unchanged.** Replays of the archived PBMC 3k run stage (seed 1, one thread) with the build of this
work and with the build of the commit before it: without a compatibility value 39 of 39 tables and
peak files byte for byte and 1,635 equal datasets of the output object; with every Seurat-side
value at the packages' defaults 17 of 17 files and 1,850 datasets; with the three scanpy values
37 of 37 files and 1,660 datasets; the Python path with the chain's doublet calls supplied
(`--doublets supplied`, PBMC seed 1 from the input cells) gives 59 of 59 files and 1,030
datasets. The datasets that differ are the build's revision and the paths of the run. In a fresh
build directory of an archive of the commit every ctest suite passes (34 of 34).

Not covered by these runs: a doublet call that changes between the two sides (none occurred: no
call and no kept cell differs in any of the eleven runs); the doublet step of a samplesheet of
several captures (`--doublet-batch-mode separate` is refused: SnapATAC2 takes one object per call);
cells without a cluster label in the marker regions (the group -1; none occurs in a reference run);
the motif enrichment of CAT-ATAC and HIV (their reference runs end before it);
`--enrichment-probabilities exact`, which on the test's motifs finds the same sites as the
six-decimal conversion; the `diff_test` of the ATAC clusters (the library section has it on the
chain's matrix).

### The suite's existing motif scanner on the same sequences

The suite's scanner (`regulatory`, `scan_motifs` at its defaults) and SnapATAC2's differ in
their rules: the site P value (5e-5 against 1e-5), the pseudocount (0.8 on the counts, spread by
the background, against 0.0001 on probabilities of exactly 0), the background (taken from the
scanned sequences against 0.25 each), the scores (multiplied by 1,000 and rounded for the
distribution against a binned distribution of unrounded scores), and the input (counts against
the six-decimal probabilities of the chain's MEME file). On identical sequences they do not give
the same presence matrix:

| sequences (1,019 motifs) | with a site: SnapATAC2's scanner | the suite's scanner | in both | Jaccard | motifs found in the same sequences by both | median correlation per motif |
|---|---|---|---|---|---|---|
| PBMC seed 1: 13,674 | 385,167 | 967,812 (defaults) | 271,007 | 0.250 | 9 | 0.48 |
| CAT-ATAC seed 1: 8,837 | 272,084 | 670,716 (defaults) | 209,979 | 0.287 | 12 | 0.48 |
| HIV seed 1: 4,420 | 116,633 | 295,710 (defaults) | 81,602 | 0.247 | 2 | 0.48 |
| PBMC seed 1, 660 of the regions | 18,685 | 46,810 (defaults) | 13,156 | 0.251 | 6 | 0.49 |
| the same 660 | 18,685 | 11,868 with `--motif-pvalue 0.00001` | 10,224 | 0.503 | 167 | 0.88 |

So the existing scanner cannot stand in for SnapATAC2's; the routine of this section is a
separate scanner.

### Peak-to-gene links as SnapATAC2's network functions give them (measured; no code)

For this candidate, significance-tested peak-to-gene links use the R path. The two
paths share processed inputs, permitting Python-path analysis together with the
R-path link procedure. A combined analysis records the selected steps and the
shared cell, peak and gene inputs; it is not a claim of equivalence to SnapATAC2's
candidate network. Agreement comparisons retain serial Signac 1.15.0 `LinkPeaks`;
speed comparisons use the documented sixteen-worker wrapper, whose background
draws depend on the worker count. The RNA comparison remains the unscaled scanpy
tutorial path; scaling is available explicitly and is not selected here.

The following measures what the package gives
(`validation/snapatac2_compat/measure_links.py`; SnapATAC2 2.8.0 on the PBMC seed-1 run of
the reference chain: its peak matrix of 2,718 cells x 123,862 peaks and its RNA counts of the
same cells, 23,064 genes).

The calls a user would make, and their defaults:

| call | defaults | what it computes | on PBMC |
|---|---|---|---|
| `tl.init_network_from_annotation(regions, anno_file)` | `upstream=250000, downstream=250000, id_type="gene_name", coding_gene_only=True` | a directed graph (rustworkx): one edge region -> gene for every region within 250 kb either side of the gene's promoter, protein-coding genes only, genes keyed by their name in upper case; the edge holds the distance. The tutorial's `anno_file` is the package's hg38 object, which downloads a GENCODE annotation; the run's annotation file was passed here | 119,571 regions and 19,394 genes, 798,633 edges; 4,291 of the peaks have no such gene; a region has 5 genes (median; 46 at most), a gene 40 regions (155 at most); distances 0 to 249,999 (median 114,589) |
| `tl.add_cor_scores(network, gene_mat=, peak_mat=)` | `select=None, overwrite=False` | per edge the Spearman correlation, over the cells, of the region's column of the peak matrix and the gene's column of the gene matrix (matched by upper-case name). A score, no test: no background, no P value, no cut-off | with the peak matrix as `make_peak_matrix` returns it (unsigned 32-bit counts) the call stops ("Cannot compute correlation for type uint32"); with both matrices as 64-bit floats it runs. 684,139 edges get a score (15,448 of the genes have expression values; 114,494 edges of 3,587 other genes get none). Median score -0.003; 1st and 99th percentiles -0.055 and 0.097; 38,300 edges above 0.05 and 9,162 below -0.05; 6,240 above 0.1 and 980 below -0.1 |
| `tl.add_regr_scores(network, peak_mat=, gene_mat=)` | `method="elastic_net", alpha=1.0, l1_ratio=0.5, scale_X=False, scale_Y=False` | per gene one regression of its column on the columns of its regions (scikit-learn `ElasticNet(random_state=0, max_iter=10000)`); the edge gets the coefficient, the gene the R2 | with sparse matrices the call stops (`ValueError: setting an array element with a sequence`); with dense ones it runs: of 684,139 coefficients 154 are not 0 (53 positive, 101 negative); the median R2 is 0 and 14 genes have an R2 above 0.01. `method="gb_tree"` needs xgboost, which this environment does not have |
| `tl.add_tf_binding`, `tl.link_tf_to_gene`, `tl.prune_network`, `tl.pagerank` | | motif nodes from the scanner of this section (P 1e-5), a TF-to-gene graph, filters, and personalized PageRank by python-igraph | not run |

What is random: nothing in the three calls above. A second network built and scored in the same
process has the same 798,633 edges with bit-identical scores; the order of its edges differs
(the links come back from a hash map). The elastic net's `random_state` is not read at its
default (cyclic) coordinate order. The correlation depends on the expression values given: with
log-normalized values (scanpy `normalize_total`, `log1p`) in place of counts the scores correlate
at 0.991 with those on counts and differ by up to 0.11 (ranks change with the cell's depth).

Beside Signac's default call and the suite's link stage. These were run on other cells and
other peaks (their own chains), so pairs are matched by gene name and overlapping peak; the
figures say how alike the scores are, not which tool is closer to a truth:

| | pairs | pairs with a SnapATAC2 edge of the same gene and an overlapping peak | correlation of the two scores over those (Pearson; Spearman) | the same sign |
|---|---|---|---|---|
| Signac 1.15.0 `LinkPeaks` at its defaults on the R reference chain's PBMC seed-1 run (2,888 cells, 74,861 peaks; Pearson correlation, 500 kb, a pair above 0.05 in absolute correlation is tested against 200 matched background peaks): the 51,597 tested pairs, 33,420 of them returned (one-sided P below 0.05) | 51,597 | 27,448 | 0.961; 0.847 | 99.6% |
| of these, the pairs Signac returns | 33,420 | 17,102; median absolute SnapATAC2 score 0.068, 12,804 of them above 0.05 | | 99.5% |
| the suite's link stage (`regulatory --links yes`, Signac's default rule) on a suite run of PBMC from the five-seed study of 12 October (seed 1, the suite's own cells and peaks): the returned pairs | 14,912 | 7,839 | 0.962; 0.858 | 99.7% |

So where they overlap the three scores are the same kind of quantity: a correlation between a
peak's accessibility and a gene's expression across cells (rank-based in SnapATAC2, on counts or
on what is passed; Pearson on normalized expression in Signac and the suite). They differ in
what surrounds it: SnapATAC2 scores every region within 250 kb of a protein-coding
gene (684,139 scores here) and applies no test and no cut-off, where Signac and the suite keep
the pairs above 0.05, test each against a background and return those with a small P value
(33,420 and 14,912 here, within 500 kb, any gene type). A SnapATAC2 value for the link stage
would therefore be a table of correlations with the user's own cut-off (the package's
documentation prunes by a threshold on the score), not a set of called links; its regression
scores at the defaults are almost all 0 on counts.

### scanpy's `sc.pp.scrublet` (recorded on this path; rules only, no code)

scanpy 1.11.5 has no call that removes cells; the reference chain records
`sc.pp.scrublet(rna, random_state=seed)`. Read from scanpy's source (BSD-3-Clause:
`scanpy/preprocessing/_scrublet/`), its rules at the defaults, beside the suite's existing options
for the scrublet package (`--doublet-compat scrublet`, above in this document):

| step | `sc.pp.scrublet` at its defaults | the suite's option and its `scrublet` value | gap |
|---|---|---|---|
| cells and genes in | `filter_genes(min_cells=3)` (a gene needs a count in 3 cells), `filter_cells(min_genes=3)` | `--doublet-gene-filter normalized`, `--doublet-min-counts 3 --doublet-min-cells 3` (3 normalized counts in 3 cells); no cell filter | another gene rule; a cell filter to add |
| gene selection | `normalize_total` (target: the median total), `log1p`, `highly_variable_genes` at its defaults (flavor `seurat`: dispersion bins, `min_mean=0.0125, max_mean=3, min_disp=0.5`, no fixed number) | `--doublet-gene-selection vscore` (the package's V-score percentile 85) or `vst` | a third selection; the library has scanpy's rule (`msa::scanpy`, the RNA chain) but this path does not call it |
| simulated pairs | `sample_comb((n, n), n_sim)`: scikit-learn's `sample_without_replacement` of n_sim cells of the n x n grid of ordered pairs (no pair twice; a cell with itself is possible), from `RandomState(random_state)` | the suite's generator; the package draws `randint` with replacement | another draw to write (scikit-learn's sampler) |
| normalization of the selected genes | `normalize_total(target_sum=1e6)` of the cells and of the doublets on the SELECTED genes' own totals; `log_transform=False` | `--doublet-normalization-total 1000000` on the full library totals, as the package | another denominator |
| scaling | `mean_center=True, normalize_variance=True`: z-scores with scanpy's variance (n - 1) from the cells | `--doublet-variance-ddof 0` (package); 1 exists | the existing value 1 |
| embedding | scikit-learn `PCA(n_components=30, svd_solver="arpack", random_state)` fitted on the cells, the doublets projected | 30 components by IRLBA | to rounding of a converged decomposition; signs by scikit-learn's rule (in the library for scanpy's PCA) |
| neighbours | k = round(0.5 sqrt(cells)), k_adj = round(k (1 + n_sim / cells)), Python's round; scanpy's `Neighbors` with `n_neighbors=k_adj`: exact Euclidean search under 8,192 stacked rows, pynndescent from 8,192 on (8,427 rows on PBMC); the row ITSELF is one of its k_adj neighbours (it is dropped only with `use_approx_neighbors=True`) | exact search, the row itself excluded, `--doublet-neighbor-rounding half-even` | the row itself as a neighbour (new option above); pynndescent as scanpy calls it (in the library for the RNA chain) |
| score | the same formula, `expected_doublet_rate=0.05`, `stdev_doublet_rate=0.02` | `--doublet-rate 0.1` (package), `--doublet-rate-stdev 0.02` | the value 0.05 (exists) |
| call | `skimage.filters.threshold_minimum` of the simulated scores; `predicted_doublet` = score above it; nothing removed | `--doublet-threshold minimum`, `--doublet-action flag` | none seen |

So the suite's existing options cover the scaling, the score, the threshold and the action; a
`scanpy` value needs four rules that are not options today (the cell and gene filter, scanpy's
gene selection in this path, scikit-learn's sampler for the pairs, the selected-gene totals), one
new option (the row itself among its neighbours) and scanpy's neighbour search from 8,192 stacked
rows on. This was read, not run against the library.

Tests: `snapatac2_steps` (ctest; `tests/python/test_snapatac2_steps.py` with made-up inputs and
the packages' results in `tests/python/snapatac2_steps/`, written by
`validation/snapatac2_compat/make_reference_steps.py`: the doublet step piece by piece and whole,
`marker_regions`, `diff_test` in two directions, the scanner and `motif_enrichment`, digamma,
numpy's sums, the hypergeometric function, Benjamini-Hochberg and one logistic fit; exact where
the tables above say identical, and the same on four threads) and the unit cases
`snapatac2_steps_*` (`tests/unit/test_snapatac2_steps.cpp`).


Signac peak row order (Signac 1.15.0): `--peak-compat signac` sets
`--peak-matrix-order signac`. A single `CallPeaks` imports the MACS peak-file
rows. Grouped calls combine sequence levels in first-appearance order and
sort reduced intervals by start within a sequence. The suite uses that row
order for the merged BED, peak matrix and peak metadata, and retains supplied
BED row order. `--peak-matrix-order position` explicitly selects chromosome-table
order. Own/default and Python compatibility choices are unchanged. Peak names
remain the suite's zero-based `chrom:start-end`; compare by genomic interval.

Peak order reaches TF-IDF and feature-selection ties, LSI start-vector draws,
peak marker ties, chromVAR background draws and motif deviations, and link
iteration/output. Previously the R-compatible LSI start-vector mapping alone
reconstructed the Signac order. The stored assay now carries it as well, so
positional chromVAR draws use the same peak indices.

## Accessibility promoter positive controls

`association --atac-positive-controls promoter --gtf annotation.gtf[.gz]
--chrom-sizes genome.fa.fai` adds a separate ATAC positive-control family.
The default `none` preserves existing requests and outputs. In a count/screen
experiment, `[analysis] association.atac-positive-controls,promoter` forwards
the option and obtains GTF/chromosome sizes from the existing reference manifest.
The explicit-pairs interface remains independent; it cannot be combined with
this automatic promoter request. High-multiplicity screens name their tests
instead; see [High-multiplicity tests](#high-multiplicity-tests-from-a-guide-design).

A promoter extends from 2,000 bases upstream through 500 bases downstream of
the GTF **gene-record** TSS, including both end bases. For a plus-strand gene
with zero-based TSS `t = gene_start - 1`, the BED window is `[t-2000,t+501)`.
For a minus-strand gene with `t = gene_end - 1`, it is `[t-500,t+2001)`.
Windows are clipped to `[0, chromosome_length)`. This uses gene-record TSSs,
not a canonical-transcript selection. Every matching gene record (gene name
or gene ID equal to the target) contributes a window; each target/peak pair
is requested once, even if several records overlap it. A peak qualifies when
it shares at least one base with a window. Merely touching the window does
not qualify. ATAC `var` coordinates are `chrom`, `chromStart`, `chromEnd`,
in zero-based half-open coordinates; peak IDs remain unchanged.

`pairs/atac_promoters.tsv` records target, annotation gene ID/name, chromosome,
window bounds, strand and TSS. `pairs/atac_positive.tsv` records every requested
positive pair, including peaks that will fail pair QC. Missing target annotation
and targets without an overlapping peak are recorded separately. The annotation
and chromosome table are hashed in the input record. No group is removed.

As for the RNA positive family, `association_atac_positive` uses fixed budgets:
`--sequential-screen no --early-stop-p 0 --approximation no`, with the existing
identity stream keys and tested-pair BH adjustment. A positive pair is removed
from the corresponding ATAC discovery request; negative-control requests are
unchanged. The positive family has its own BH denominator. Failed-QC positive
pairs retain rows and reasons; they are not negative evidence. Report a CRISPRi
recovery as a tested positive pair with BH-adjusted P at or below the recorded
alpha and a negative count effect; report significant effects in the other
direction separately. Target-level recovery means at least one such peak, with
the number of requested/tested/failed peaks also shown.
## Dense numerical backend and worker budgets

This current backend supersedes the earlier Eigen and temporary Fortran
implementation descriptions in this methods record.

Dense dot products, matrix products, Gram matrices and matrix-vector operators
use the pinned OpenBLAS backend. Symmetric eigendecompositions and dense or small
projected SVDs use LAPACK through LAPACKE. Sparse traversal and the restarted
Golub–Kahan procedure are suite code; dense basis rotations and orthogonalization
updates call BLAS. Householder QR remains suite code and uses the same dot-product
interface for its norms. These choices can change the last digits relative to a
different backend or summation order.

Each dense call requests at most its supplied thread budget, and
`OPENBLAS_NUM_THREADS` further caps that budget for the pthread backend
(`OMP_NUM_THREADS` for an OpenMP OpenBLAS build). `multiomics` runs every
analysis with `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1`, and with
`OPENBLAS_CORETYPE=Haswell` on x86-64 processors that have AVX2 and FMA, unless
the caller set the variable. OpenBLAS otherwise divides its work by its thread
count and picks a kernel for the processor it finds; both change the last digits
of a result, and clustering can turn such a difference into another group. The
suite's own parallel work follows `--threads` and is not limited by these
values. The run record of `count` lists them. Process-global thread
setting changes are serialized and restored on normal return or exception.
The run's build information records the backend configuration, kernel and maximum
worker budget. Same-seed reference comparisons state the kernel and worker count.
Initial input order and compatibility tie priority remain explicit parameters;
the numerical backend does not sort cells or features or alter random draws.

Iterative decompositions keep one complete SIMD dot-product reduction. Scaled
vector updates use fixed 4,096-element output blocks; dense matrix applications
and basis rotations use fixed blocks of 128 outputs or rows. Suite workers
compute independent complete output blocks, each through a one-worker BLAS
kernel. Small projected/fallback SVDs also use one backend worker. This fixes
the arithmetic grouping across worker counts while retaining SIMD and parallel
work on independent outputs. General dense operations outside exact RNA PCA keep their requested
scoped budget. The tested same-input, same-kernel controls preserve the old
one-worker outputs; cross-kernel behavior remains measured separately.

Exact RNA PCA, on either scaled or unscaled input, uses the one-worker numerical
configuration for its Gram matrix, symmetric eigensolver and Rayleigh–Ritz
refinement calls. The default Python comparison remains unscaled. On an
identical native PBMC input, the Gram matrix was identical at one/four workers;
the first difference was in LAPACK's symmetric eigensolver. Subsequent dense
products and SVD calls also changed their last bits when their inputs were
held identical. Keeping these calls in the one-worker configuration preserves
the accepted arithmetic without a process-wide permanent cap. Each numerical
helper restores the caller's setting; SIMD and other pipeline parallelism remain.


### Main RNA feature ranking after the doublet correction

`--rna-compat seurat5` selects `--rna-loess-arithmetic seurat5` for interpolated
VST, sharing the verified fit arithmetic used by DoubletFinder. The independent
choice is `native|seurat5`, with `native` as the ordinary default. Initial input
gene order resolves exact score ties. PCA assigns the R-compatible normal draws
in the resulting ranked variable-gene order; matching only the selected set does
not preserve that assignment. The chosen arithmetic is recorded. The earlier
ranking qualifications and measurements in this document describe the earlier
implementation, before this correction. The full-precision PBMC attribution is
in `docs/handoffs/TWO_CELL_WNN_ATTRIBUTION_20261014.md`; its controlled R-order
result is distinct from the still-required corrected full-pipeline validation.

## Coverage tracks

`run` writes one bigWig per group of kept cells that has at least `--coverage-min-cells` cells
(20) and one for all kept cells, after the joint step, from the fragment store it already holds
(`src/coverage.cpp`, `src/bigwig.cpp`).

- **Signal.** A fragment `[start, end)` gives two Tn5 insertions, at `start` and at `end - 1`,
  as the fragment file states them. A fragment counts once whatever its duplicate count, as in
  the default peak call. Insertions are counted in bins of `--coverage-bin` bases (10); the last
  bin of a chromosome may be shorter.
- **Normalization.** `cpm` (default): a bin's count times 10^6 over the track's insertions on
  the chromosomes outside the mitochondrial one. The mitochondrial chromosome is in the track
  and outside the scale. `none`: the count. The scale of each track is in
  `tables/coverage_tracks.tsv` and in the run record.
- **Groups.** `--coverage-groups auto` takes the joint clusters when the run made them, else
  the ATAC clusters, else the RNA clusters; `none` writes the all-cells track only. A cell
  without a label is in no group and is in the all-cells track.
- **Chromosomes.** A track holds the chromosomes of the run's sequence table, because it is
  written from the fragment store. With `--atac-sequences primary`, the value for SnapATAC2,
  these are the 25 primary sequences of the GRCh38 index (chr1 to chr22, chrX, chrY and chrM)
  out of its 194, and fragments on the other sequences are in no track; with `all` (default)
  the file lists every sequence of `--chrom-sizes`.
- **Smallest group.** A group with fewer than `--coverage-min-cells` kept cells (default 20)
  gets no track. A clustering can leave groups of two or three cells, and each would otherwise
  give a file with almost no signal. The cells of such a group stay in the all-cells track,
  which is always written. The run record names the groups without a track and their numbers
  of cells (`results.coverage_tracks.groups_without_track` and
  `cells_of_groups_without_track`), and the report states their number. `0` writes a track for
  every group. The track of a group is the same file whatever the value, and no other output
  of the stage depends on it. The value 20 is a choice of this layer.
- **File.** Neighbouring bins with the same count form one interval; bins without insertions
  are not stored. Chromosome ids follow the byte order of the names. Sections hold at most
  1,024 intervals and are compressed with zlib. Zoom levels summarize windows of 64 bins and then 4
  times more per level; the finest are left out until a level takes at most half the space of
  the data, the rule of the common writer of the format. Each record covers one window of a
  fixed grid. The same input gives the same bytes, whatever
  the number of threads.
- **Checks.** Unit tests read every file back with the layer's own reader. On the same input
  the chromosome tree and the data sections are the bytes UCSC `bedGraphToBigWig` writes, and
  the index is its index followed by zero padding; the zoom levels use other window sizes.
  An independent reader, pyBigWig 0.3.30, reads generated files and the tracks of a real run:
  chromosomes, every interval, the header and exact statistics agree with the input.
  Statistics a reader takes from zoom levels are exact over whole chromosomes and approximate
  in bins, for any writer: on the real tracks checked the binned means were within 5 to 14% of
  the exact ones, against 8 to 19% for the reference writer's files of the same intervals.
- **Not included.** Compatibility values that reproduce the export of another package
  (bin size, counting of fragments instead of insertions, its normalization) are not defined.

## The report

`report` reads the outputs of the stages and writes pages; it runs no test and fits no model
(`src/report.cpp`, `data/report/template.html`).

- **Inputs.** `run/analysis.h5mu` and `run/tables/` are required. `regulatory/`,
  `perturbation/`, `association/` and the count-level files given by option are used when
  present; a section whose inputs are absent is left out.
- **What is recomputed.** Only summaries for display: medians, means and detection fractions per
  cluster for the marker dot plot and the target pages, the standard deviation of each motif's
  z-score across cells, and windows of the coverage tracks. Thresholds, P values, adjusted P
  values and effect sizes are read from the tables. Normalisr volcanoes show normalized coefficients in log2 units. SCEPTRE volcanoes use the log2
  ratio of mean counts, which every tested pair has; the model's log2 fold change, where the
  table has it, is in the response tables of the target pages.
- **Thinning.** Figures drawn as vector graphics thin the points that carry no call: kept cells
  above 15,000 in the QC scatters, non-significant tests in the volcanoes (by rank of P), and
  genes outside the variable set. The legend states how many were drawn. Embeddings draw every
  cell up to `--max-cells` (200,000), then a fixed stride.
- **Inventory.** `inventory.tsv` lists every file a figure was drawn from with its size and
  SHA-256. A file larger than 256 MiB is listed with its size; its checksum is in the record of
  the stage that wrote it. The dataset page lists the same files by name.
- **Reproducibility.** The pages hold no clock, duration, host name, absolute path, file size or
  checksum. Two reports of the same outputs are identical byte for byte. Two runs with equal
  results give identical pages, figures and metrics; their `inventory.tsv` differs in the rows
  of the analysis objects and the stage records, whose bytes differ run to run (HDF5 object
  times, clocks), and their `run_record.json` in its clocks. Stage durations are in each
  stage's `run_record.json`; the run stage also writes `tables/stage_timings.tsv`.

## High-multiplicity tests from a guide design

The optional minimum-UMI caller thresholds each raw cell-by-guide count
in the library specified by the experiment. Deduplication is upstream.
The treatment set is the union of cells carrying a guide for the target.
Its complement includes cells with no guide calls. Each cell enters the
analysis once per test, including cells with guides for other targets.
The count of targeting guides excludes controls and all ineligible guides.

The named RNA, site and peak families have independent pair lists, tests,
covariates, calibration and BH adjustments. RNA pair keys use unique
Ensembl IDs by default. Symbols are retained for display. A numeric
`log1p(column)` covariate takes the natural logarithm of one plus the
value, requiring finite values greater than minus one. The optional
log-depth term uses the full response count sum before feature selection.
The site family never uses the detected-feature covariate (`log_detected`),
not even with `--association-compat sceptre`: it would be counted from the
tested windows.

For a position p in 1-based coordinates and radius r, the 0-based interval
is [p − 1 − r, p + r). The site radius is half the odd width rounded down.
The fragment reader selects the filtered cells with the same barcode
translation as the run stage. Each overlapping fragment record contributes
one count independent of duplicate support. One fragment can contribute to
several windows. The peak test uses every called peak intersecting the
interval defined by the peak radius. The example uses the suite's nuclear
fragment count as the accessibility depth covariate.

The usual filters and doublet removal determine the cells. See the
[experiment and file formats](../docs/guide-target-design.md).
