#include "msa/pipeline.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>

#include "msa/atac.hpp"
#include "msa/build_info.hpp"
#include "msa/common.hpp"
#include "msa/coverage.hpp"
#include "msa/doublets_batch.hpp"
#include "msa/scrublet_compat.hpp"
#include "msa/doubletfinder.hpp"
#include "msa/doubletfinder_rng.hpp"
#include "msa/doublets_iterative.hpp"
#include "msa/fragments.hpp"
#include "msa/genome.hpp"
#include "msa/graph.hpp"
#include "msa/h5io.hpp"
#include "msa/markers.hpp"
#include "msa/normalize.hpp"
#include "msa/peaks.hpp"
#include "msa/pool.hpp"
#include "msa/pynndescent.hpp"
#include "msa/qc.hpp"
#include "msa/record.hpp"
#include "msa/reduce.hpp"
#include "msa/scanpy_rna.hpp"
#include "msa/seurat_rds.hpp"
#include "msa/snapatac2_atac.hpp"
#include "msa/snapatac2_doublets.hpp"
#include "msa/snapatac2_markers.hpp"
#include "msa/textio.hpp"
#include "msa/wnn.hpp"

namespace msa {

std::string run_usage() {
  return R"(multiomics-analyze run: counts and fragments to results.

Every step has a default and 'none'. Flags name algorithms, not tools. All parameters, seeds
and choices are written to <out-dir>/run_record.json and to .uns['analysis'].

Inputs (one of: 10x matrix + fragments; --samples; --input-h5mu; --input-h5ad)
  --spec FILE.json             resolve a native/Seurat/SnapATAC2 parameter spec; CLI overrides recorded
  --out-dir DIR                 output directory (required)
  --samples PATH                samplesheet TSV with a header: sample, and any of rna_h5, rna_mex,
                                fragments, cells, barcode_translate. Cells become <sample>_<barcode>;
                                'sample' is the batch key for Harmony and per-sample doublet scoring.
                                Or, to pool packaged captures: sample, h5mu (the capture's MuData:
                                RNA, protein, labels and other modalities), fragments,
                                barcode_translate and protein_raw_mex (its raw matrix, for dsb
                                within each capture). Peaks are called once on the pooled fragments.
  --pooled-fragments PATH       with --samples: the captures' fragments as one coordinate-sorted file,
                                barcodes as <sample>_<barcode> (multiomics pool-fragments). Read only by
                                the steps defined on one fragment input: --peak-calling all-fragments
                                and --qc-nucleosome-lines cells:N or a line count
  --input-h5mu PATH             MuData with modalities rna, atac (peak counts), protein; others are
                                carried to the output unchanged (--rna-mod/--atac-mod/--protein-mod names)
  --input-h5ad PATH             one AnnData; features split by var['feature_types']
                                (--rna-feature-type, --atac-feature-type); 'counts' layer used when present
  --input-rds PATH              a Seurat object saved with saveRDS(): the counts of its assays become the
                                modalities, named as the assays in lower case (RNA -> rna, ATAC -> atac) and
                                protein for ADT; its cell metadata is carried as --input-h5mu's is
  --rds-assays LIST             assays of --input-rds to read [all]
  --rds-modality-names LIST     ASSAY=modality pairs for --input-rds, in place of the names above
  --rna-h5 PATH | --rna-mex DIR 10x feature-barcode matrix (filtered = called cells)
  --rna-feature-type T          feature type used as RNA [Gene Expression]
  --atac-feature-type T         feature type used as ATAC peaks in --input-h5ad [Peaks]
  --fragments PATH              fragments TSV(.gz) (tabix index used if present) or suite sidecar .bin
  --barcode-translate PATH      fragment barcode -> cell barcode table
  --cells PATH                  cell barcodes to analyse [barcodes of the RNA matrix]
  --chrom-sizes PATH            .fai or chrom.sizes (required with fragments)
  --gtf PATH                    gene annotation (required with fragments)
  --gene-types LIST             gene types for gene activity [protein_coding]; 'all' keeps every gene
  --peaks PATH                  count into a supplied peak BED (reference/consortium set) instead of calling
  --threads N [8]  --seed S [0]  --md5-inputs yes|no [no]

QC and cell filter (--cell-filter thresholds|none [thresholds])
  --min-rna-counts [1000] --min-rna-genes [200]
  Mitochondrial RNA: median + 3 MAD per sample (MAD scaled by 1.4826).
  --qc-sample-key auto|auto-capture|obs:COLUMN [auto: samplesheet, obs:sample, batch key, or one sample]
                              auto-capture: use obs:capture when it has multiple captures,
                              otherwise auto. Set by --qc-compat signac for the R chain.
  --dialect native|seurat|snapatac2 [native]
  --max-rna-pct-mito PERCENT    fixed cutoff; requires a non-native compatibility dialect
  --min-atac-fragments [1000] --min-tsse [5] --max-nucleosome-signal N|none [2]
                              none: no nucleosome criterion (SnapATAC2 has none).
  --atac-sequences all|primary [all]
                              the sequences of --chrom-sizes that make the sequence table, hence which
                              fragments exist for every step. primary: those named as chromosomes,
                              a number, X, Y or M after an optional chr (MT without it); for GRCh38
                              the 25 sequences of snap.genome.hg38, the chrom_sizes of SnapATAC2's
                              tutorial.
  --atac-sequence-order table|bytes [table]
                              the order of the table's sequences. bytes: byte order of their names
                              (chr1, chr10, ..., chr2, ...), as SnapATAC2's object holds them; the
                              tiles, the tags of the peak caller and the merged peaks follow it.
  --atac-import-min-fragments N [0]
                              a cell with fewer than N fragments outside the mitochondrial
                              sequences has no TSS enrichment and fails the cell filter
                              (import_fragments(min_num_fragments = N) of SnapATAC2, where such a
                              cell is not in the object); atac_imported records it. 0: every cell.
  --qc-fragment-count nuclear|all [nuclear]
                              what atac_n_fragment counts and --min-atac-fragments reads. nuclear:
                              a cell's fragments outside the mitochondrial chromosome. all: every
                              fragment of the cell (the frequency_count of Signac's
                              CountFragments).
  --qc-tsse suite|signac|snapatac2 [suite]
                              the TSS enrichment in atac_tsse, which --min-tsse reads. suite:
                              insertions at -5..+5 of unique transcript TSSs over the outer flanks
                              of +/-2,000 bp, with a pseudocount. signac: TSSEnrichment(fast =
                              TRUE) of Signac: fragment ends in 1,001 bp around the TSS of each
                              protein-coding gene over fragment ends in two 100-bp windows 901 to
                              1,000 bp away, without pseudocount. snapatac2: metrics.tsse of
                              SnapATAC2: the suite's formula over the distinct (sequence, position,
                              strand) of every transcript record outside chrM and M, both ends of
                              every fragment of an imported cell, windows cut at the sequence
                              start (needs --atac-sequence-order bytes).
  --qc-nucleosome-signal suite|signac [suite]
                              atac_nucleosome_signal, which --max-nucleosome-signal reads. suite:
                              fragments of 147 to 294 bp over shorter ones, without the
                              mitochondrial chromosome; 0 when there are none shorter. signac:
                              NucleosomeSignal of Signac: lengths above 147 and below 294 over
                              lengths below 147, every chromosome; a cell without shorter
                              fragments has no finite value and fails the threshold.
  --qc-nucleosome-lines all|N|cells:M [all]
                              the lines of the fragment input that --qc-nucleosome-signal signac
                              reads. all: every line (NucleosomeSignal(n = NULL)). N: the first N
                              lines of the input in the order of the file, whatever their barcode
                              (data lines of a fragments TSV, comment lines not counted; records
                              of a sidecar); a cell's signal comes from its lines among them, and
                              a cell without a line below 147 bp among them fails the threshold.
                              cells:M: N = M times the cells of this command before the filter
                              (cells:5000 is NucleosomeSignal's default n = ncol(object) * 5000).
                              One fragment input (--fragments) only.
  --qc-compat none|signac|snapatac2 [none]  signac: the three metrics as Signac 1.15.0
                              computes them at
                              the functions' defaults; sets --qc-fragment-count all --qc-tsse
                              signac --qc-nucleosome-signal signac --qc-nucleosome-lines
                              cells:5000 --qc-sample-key auto-capture. Each can be overridden. The thresholds keep their
                              values (Signac has none).
                              snapatac2: import_fragments, metrics.tsse and filter_cells of
                              SnapATAC2 2.8.0 at the functions' own defaults; sets
                              --atac-sequences primary --atac-sequence-order bytes
                              --atac-import-min-fragments 200 --qc-fragment-count nuclear
                              --qc-tsse snapatac2 --min-atac-fragments 1000 --min-tsse 5
                              --max-nucleosome-signal none. Each can be overridden. The RNA
                              criteria keep their values (filter_cells has none).

Doublets (--doublets iterative-xgb|scrublet|doubletfinder|snapatac2|supplied|none [iterative-xgb]); per capture
  iterative-xgb: independent scDblFinder-method GEX classifier; native XGBoost; RNA counts
                 only (an input without RNA stops with an error); cells with no RNA counts,
                 and captures with fewer than 100 cells that have counts, are kept unscored
  scrublet: the earlier default; RNA counts, or ATAC (flags only) when the input has no RNA
  --doublet-stage pre-qc|post-qc [pre-qc for iterative-xgb; post-qc otherwise]
  --doublet-sample-key auto|auto-capture|obs:COLUMN [auto: samplesheet, obs:sample, batch key, one capture]
                              auto-capture: use obs:capture when it has multiple captures,
                              otherwise auto. Set by --doublet-compat doubletfinder.
  Pre-QC scores are computed on upstream-called cells; removal follows downstream QC.
  --doublet-runs N [5]         iterative-xgb: average each cell's score over N runs (1-25)
                              seeded from the capture's seed and the run number, then apply
                              the threshold rule once; 1 is a single run
  --doublet-calls PATH         with supplied: scDblFinder Barcode/Classification/Score TSV
                              or barcode/class/score; complete coverage of post-QC cells
  --doublet-modality auto|rna|atac [auto: rna if present; atac: scrublet only]
  --doublet-action remove|flag [remove]
  --doublet-rate auto|RATE [auto: 0.008 per 1,000 cells called in the sample before QC, 10x
  Chromium's multiplet guideline, clamped to 0.01-0.3]
  --doublet-sim-ratio [1 for iterative-xgb; 2 for scrublet]
  --doublet-threshold auto|gmm|minimum|bayesian-mixture|NUMBER [auto]; gmm and minimum: scrublet
                              only; bayesian-mixture: snapatac2 only
  --doublet-compat none|scrublet|doubletfinder|snapatac2 [none]; each option can override
  --doublets snapatac2        SnapATAC2 2.8.0's pp.scrublet and pp.filter_doublets on the ATAC tiles
                              that --atac-features snapatac2 selected, on the cells that passed the
                              filters of both modalities; the reduction, the clusters and every
                              later step run on the cells it keeps. One call for all cells
                              (--doublet-batch-mode pooled). The simulated doublets are pairs of
                              cells drawn by POSITION with numpy's legacy generator seeded with
                              --seed (int(cells x --doublet-sim-ratio) pairs, with replacement),
                              so the result depends on the order of the cells (below); cells and
                              doublets are embedded together as --atac-reduction spectral-arpack
                              does (--doublet-n-comps components, 15 for this caller); a row's
                              neighbours are its nearest OTHER rows by exact search, round(k x (1 +
                              doublets / cells)) of them with k = --doublet-neighbors (auto:
                              round(0.5 sqrt(cells)), halves to the even number); the score is
                              Scrublet's with --doublet-rate (0.1 for this caller).
                              --doublet-threshold bayesian-mixture (this caller's auto): scikit-learn
                              1.9.1's BayesianGaussianMixture of two components on the simulated
                              scores (ten starts seeded with --seed, 1,000 iterations at most); a
                              cell is called when its probability of the component with the larger
                              mean is above --doublet-probability. A NUMBER instead calls the cells
                              whose score is above it (filter_doublets' score_threshold).
  --doublet-probability P [0.5]   snapatac2: filter_doublets' probability_threshold
  --doublet-cell-order input|barcodes [input]
                              snapatac2: the order of the cells the pairs are drawn in. input: the
                              cells in the order of the input (the RNA count matrix of the input
                              object), the order the reference chain gives its objects before the
                              step. barcodes: byte order of the barcodes, the order of the object
                              pp.import_fragments makes. Another order draws other pairs.
  --doublet-compat snapatac2 sets --doublets snapatac2 --doublet-modality atac --doublet-stage
                              post-qc --doublet-sim-ratio 2 --doublet-n-comps 15 --doublet-neighbors
                              auto --doublet-rate 0.1 --doublet-threshold bayesian-mixture
                              --doublet-probability 0.5 --doublet-cell-order input
                              --doublet-batch-mode pooled --doublet-action remove (the functions'
                              defaults; a caller's rules that have one form, --doublet-neighbor-rounding
                              half-even and --doublet-simulation-rounding floor, are accepted with
                              these values only). It needs --atac-features snapatac2 (set by
                              --atac-compat snapatac2).
  DoubletFinder: pre-QC RNA; single run per capture; existing removal action
  --doublet-pn [0.25] --doublet-pk sweep|FRACTION [sweep]
  --doublet-sweep-pn CSV [0.05,0.10,0.15,0.20,0.25,0.30]
  --doublet-sweep-pk CSV [0.0005,0.001,0.005,0.01,...,0.30]
  --doublet-sweep-cells [10000] --doublet-loess-span [0.3] --doublet-scale-max [10]
  --doublet-pca-tolerance [1e-5]
  --doublet-loess-cut before|after [before]
                              the variable-gene fit of the caller: where a cell of its
                              interpolation tree is cut when its median lies in a run of equal
                              means with both ends equally far. before: before the run (what the
                              caller was released with). after: after it, as R's loess does (the
                              rule of --rna-hvg-fit interpolated).
  --doublet-pca-extra-work auto|N [auto]
                              dimensions of the working subspace of the caller's PCA beyond
                              --doublet-n-comps. auto: the larger of 7 and --doublet-n-comps.
                              R's irlba adds 7.
  --doublet-cell-order input|barcodes|FILE [input]
                              DoubletFinder: preserve the initial cell order for draws and ties.
                              FILE lists every input cell exactly once, before QC.
  --doublet-gene-order input|FILE [input]
                              Initial gene order before variable-feature ranking; FILE lists
                              every input gene exactly once. Selected PCA genes stay ranked.
  --doublet-loess-arithmetic native|seurat5 [native]
                              seurat5 preserves initial gene order and classical LOESS
                              partition, QR/SVD and interpolation operations; compatibility selects it.
  --doublet-scale-arithmetic dense|seurat [dense]
                              Seurat's nonzero sums and analytic zero contribution to scaling.
                              --doublet-compat doubletfinder sets seurat; caller defaults stay dense.
  --doublet-cluster-knn exact|annoy [exact]
                              the neighbour search of the annotation clusters behind the
                              homotypic share. exact: exact search. annoy: Annoy with 50 trees
                              and its default search size, the search of Seurat's FindNeighbors
                              at its defaults.
  --doublet-compat doubletfinder sets the package rules:
                              --doublet-loess-cut after --doublet-pca-extra-work 7
                              --doublet-cluster-knn annoy --doublet-loess-arithmetic seurat5
                              --doublet-scale-arithmetic seurat; initial cell/gene order input.
                              --doublets doubletfinder alone preserves the released rules.
  --doublet-homotypic yes|no [yes] --doublet-homotypic-proportion auto|FRACTION [auto]
  --doublet-cluster-k [20] --doublet-cluster-resolution [0.8]
  --doublet-cluster-starts [10] --doublet-cluster-iterations [10]
  --doublet-expected-count auto|N [auto]; before homotypic adjustment
  DoubletFinder also uses --doublet-n-features [2000], --doublet-n-comps [10],
    --doublet-normalization-total [10000], --doublet-mean-center [yes],
    --doublet-normalize-variance [yes], --doublet-rate [auto], --doublet-batch-mode [separate].
  --doublet-gene-selection vst|vscore [vst] --doublet-gene-filter raw|normalized [raw]
  --doublet-min-counts [3] --doublet-min-cells [3] --doublet-vscore-percentile [85]
  --doublet-n-features [2000; vst only] --doublet-normalization-total [1000000]
  --doublet-log-transform yes|no [no] --doublet-mean-center yes|no [yes]
  --doublet-normalize-variance yes|no [yes] --doublet-variance-ddof 0|1 [1]
  --doublet-n-comps [30] --doublet-neighbors auto|N [auto] (configured RNA path)
  --doublet-neighbor-rounding half-away|half-even [half-away]
  --doublet-simulation-rounding nearest|floor [nearest]
  --doublet-umi-subsampling (0,1] [1] --doublet-rate-stdev [0.02]
  --doublet-threshold-fallback otsu|none [otsu]
  --doublet-batch-mode separate|pooled [separate] --doublet-min-sample-cells [100]
    scrublet compatibility: pre-QC RNA scoring, flag only, pooled cells, fixed rate 0.1,
    normalized expression filter, V-scores, population variance, half-even neighbor
    rounding, floor simulation count, minimum threshold without fallback or rate guard.
    Native random draws and exact neighbors remain; ATAC uses the suite's embedding.

RNA
  --rna-norm shifted-log|pearson|none [shifted-log]  --rna-target-sum N|median [10000]
                              median: the median of the cells' totals, every cell of the run
                              included (scanpy's normalize_total(target_sum = None)).
  --rna-norm-arith suite|scanpy [suite]
                              arithmetic of the shifted logarithm. suite: log1p(count / total *
                              target) in double precision, rounded to single. scanpy: scanpy's
                              normalize_total and log1p: the total rounded to single precision,
                              count / (total / target) and the logarithm in single precision.
  --rna-gene-min-cells N [0]  genes with counts in fewer than N cells are removed from the RNA
                              modality before the normalization (scanpy's filter_genes(min_cells
                              = N)); counted over the cells that pass the cell filter, before
                              the doublet step removes any. 0: every gene is kept.
  --rna-hvg vst|seurat|seurat-v3|none [vst]  --rna-n-hvg [2000]
                              vst: this command's selection on counts (see --rna-hvg-fit).
                              seurat: scanpy's highly_variable_genes(flavor = "seurat") on the
                              log-normalized values: normalized dispersion within 20 bins of the
                              mean; --rna-n-hvg genes, or with --rna-n-hvg 0 the genes inside the
                              three cut-offs below (scanpy's default, n_top_genes = None).
                              seurat-v3: scanpy's flavor = "seurat_v3" on counts.
  --rna-hvg-min-mean [0.0125]  --rna-hvg-max-mean [3]  --rna-hvg-min-disp [0.5]
                              cut-offs of --rna-hvg seurat with --rna-n-hvg 0.
  --rna-sum-stripes N [1]     the per-gene sums of the scanpy routines (variable genes, scaling,
                              t-test) are added in N partial sums, cells i, i + N, i + 2N, ... in
                              one partial sum: scanpy adds in as many partial sums as numba has
                              threads, so N is the number of numba threads of the run to be
                              reproduced.
  --rna-hvg-fit direct|interpolated [direct]
                              the expected variance of a gene given its mean (vst). direct: the
                              local regression is evaluated at every gene. interpolated: it is
                              evaluated at the cuts of a tree over the means and interpolated
                              between them, as R's loess does by default, and the sums are taken
                              in Seurat's order; the genes are those of Seurat's
                              FindVariableFeatures. The two differ for genes with a mean above
                              about one count per cell.
  --rna-loess-arithmetic native|seurat5 [native]
                              With interpolated vst, Seurat's initial gene/partition order and
                              numerical primitives. seurat5 is set by --rna-compat seurat5.
  --rna-reduction pca|none [pca]  --rna-n-pcs [50]  --rna-pca-clip [10; 0 = no clipping]
  --rna-pca-center yes|no [yes]
                              yes: the clipped z-scores are centred again before the
                              decomposition (scanpy). no: they are decomposed as clipped, so a
                              clipped gene keeps a small negative mean (Seurat's RunPCA).
  --rna-pca-start suite|r [suite]
                              first vector of the iterative decomposition. suite: drawn from
                              --seed by the suite's generator. r: the vector R draws in
                              RunPCA(seed.use = --seed): one normal per variable gene, in the
                              order of the variable genes, from R's generator seeded with --seed
                              (which must be below 2^31).
  --rna-pca-extra-work auto|N [auto]
                              dimensions of the working subspace of the decomposition beyond
                              --rna-n-pcs. auto: the larger of 7 and --rna-n-pcs. R's irlba adds 7.
  --rna-pca-precision single|double [single]
                              precision of the shifted-log values in the scaling and the
                              decomposition. single: the values as the object holds them. double:
                              the same values before they are rounded to single precision (Seurat
                              scales and decomposes double-precision values); the object still
                              holds them, and the embedding, in single precision.
  --rna-pca-scale yes|no [yes]
                              yes: each variable gene is divided by its standard deviation
                              before the decomposition. no: the centred log-normalized values
                              are decomposed (scanpy's pca without scale); needs --rna-pca-clip 0.
  --rna-pca-solver irlba|exact [irlba]
                              irlba: the iterative decomposition, stopped at a tolerance (see
                              --rna-pca-start, --rna-pca-extra-work). exact: the eigenvectors of
                              the smaller cross-product matrix of the dense values in double
                              precision, as scanpy's pca (ARPACK run to machine precision)
                              returns them to rounding after scale; it takes no seed. The
                              per-gene mean and deviation are scanpy's (see --rna-sum-stripes);
                              --rna-pca-clip N sets values above N to N and below -N to -N, as
                              scale(max_value = N) does, and the columns are centred again.
  --rna-embedding-precision double|single [double]
                              the RNA embedding that the neighbours, the joint step and the
                              batch correction read. double: as computed. single: rounded to
                              single precision first (scanpy stores and reads X_pca in single
                              precision). The object holds it in single precision either way.
  --rna-compat none|seurat5|scanpy [none]  seurat5: Seurat 5.3.0's NormalizeData,
                              FindVariableFeatures, ScaleData and RunPCA at the functions' own
                              defaults; sets
                              --rna-norm shifted-log --rna-target-sum 10000 --rna-hvg vst
                              --rna-n-hvg 2000 --rna-pca-clip 10 --rna-reduction pca --rna-n-pcs
                              50 --rna-hvg-fit interpolated --rna-loess-arithmetic seurat5
                              --rna-pca-center no --rna-pca-start r
                              --rna-pca-extra-work 7 --rna-pca-precision double. Each can be
                              overridden.
                              scanpy: the steps of scanpy 1.11.5's tutorial (Preprocessing and
                              clustering), each at the function's own defaults:
                              filter_genes(min_cells = 3) (the tutorial's value; the function
                              has no default), normalize_total, log1p, highly_variable_genes
                              and pca on the log-normalized values of the variable genes (the
                              tutorial does not call scale); sets --rna-gene-min-cells 3
                              --rna-norm shifted-log --rna-target-sum median --rna-norm-arith
                              scanpy --rna-hvg seurat --rna-n-hvg 0 --rna-hvg-min-mean 0.0125
                              --rna-hvg-max-mean 3 --rna-hvg-min-disp 0.5 --rna-sum-stripes 1
                              --rna-pca-scale no --rna-pca-clip 0 --rna-pca-center yes
                              --rna-reduction pca --rna-n-pcs 50 --rna-pca-solver exact
                              --rna-embedding-precision single. Each can be overridden. The
                              tutorial's own arguments are options: --rna-n-hvg 2000
                              (n_top_genes), --rna-hvg seurat-v3 (the flavour on counts);
                              --rna-pca-scale yes is scale() at its defaults, and with
                              --rna-pca-clip 10 the legacy tutorial's scale(max_value = 10).

ATAC matrices
  --tile-matrix auto|yes|no [auto]  --tile-size [500]  --tile-counting paired-insertion|insertion|fragment
  --gene-activity gene-body-promoter|promoter|snapatac2|none [gene-body-promoter]  --gene-activity-upstream [2000]
                              snapatac2: make_gene_matrix of SnapATAC2: one region per transcript
                              record of any gene type (the transcript with --gene-activity-upstream
                              bp upstream), a fragment adds 1 to a region that holds one of its
                              ends, a gene's value is the largest of its transcripts' values, genes
                              by gene name in the order of the annotation.
  --gene-activity-max-width none|N [none]
                              N: a gene whose record is N bases or longer, before the upstream
                              extension, has no gene-activity column (Signac's
                              GeneActivity(max.width = N); its default is 500000).
  --gene-activity-counting paired-insertion|insertion|fragment [paired-insertion]
                              what a fragment adds to a gene region, as --peak-counting defines
                              the three (fragment: Signac's FeatureMatrix, which GeneActivity
                              counts with).
  --gene-activity-min-cells N [0]   a gene with counts in fewer than N cells is left out of the
                              gene matrix (scanpy's filter_genes(min_cells)); 0: every gene
  --gene-activity-norm suite|scanpy [suite]   the values of the gene matrix (its X, which the
                              marker tests read). suite: log1p(count / the cell's total x the
                              target), in double precision, stored in single. scanpy: scanpy
                              1.11.5's normalize_total and log1p on the counts in single
                              precision, the arithmetic of --rna-norm-arith scanpy.
  --gene-activity-target-sum N|median [10000]   the target of that normalization; median: the
                              median of the cells' totals (normalize_total's default; needs
                              --gene-activity-norm scanpy)
                              The Python reference chain prepares the gene matrix for its marker
                              table with the values of SnapATAC2's tutorial: --gene-activity-min-cells
                              5 --gene-activity-norm scanpy --gene-activity-target-sum median. No
                              compatibility value sets these three.
  --peak-calling cluster|all-cells|all-fragments|none [cluster]
  --peak-groups auto|rna-leiden|atac-leiden|file:PATH [auto]
                              atac-leiden: the ATAC clusters of this run, which exist before the
                              peaks with --atac-reduction-input tiles.
                              cluster: one call per cell group, on the fragments of its cells.
                              all-cells: one call on the fragments of the cells of this command.
                              all-fragments: one call on every fragment of the fragment input,
                              whatever its barcode, also barcodes that are not cells of this
                              command; the input is handed to the caller as a BED file of tags
                              (needs --peak-pileup shifted-tag and --peak-mito-fragments include;
                              one fragment input). This is the call Signac's CallPeaks makes
                              without group.by.
  --peak-pvalue [1e-5] --peak-qvalue [off] --peak-min-length [200] --peak-max-gap [30]
  --peak-gsize hs|mm|N|table [hs]
                              table: the sum of the lengths of the sequences of the table.
  --peak-fragment-weight once|duplicate-count [once]
                              what a fragment adds to the pile-up of the peak caller. once: 1,
                              whatever its duplicate count (MACS3 --max-count 1). duplicate-count:
                              its duplicate count, column 5 of a fragment file (MACS3 FRAG input
                              without --max-count), the peaks of earlier builds. Peak calling
                              only: the matrices of this command count a fragment once.
  --peak-half-width [250] --peak-rank group-normalized|pvalue [group-normalized] --peak-min-cells [0]
  --peak-pileup fragment|shifted-tag [fragment]
                              what the caller piles up. fragment: whole fragments (MACS3 -f FRAG).
                              shifted-tag: one tag per fragment at its start coordinate, shifted
                              100 bp upstream and extended to 200 bp (MACS3 -f BED --nomodel
                              --shift -100 --extsize 200 on the group's fragments); the end
                              coordinate and the duplicate count are not used, and tags at one
                              position are counted once, also when they come from different cells
                              (MACS3's default --keep-dup 1).
  --peak-tag-ends start|both [start]
                              with --peak-pileup shifted-tag: which ends of a fragment are tags.
                              both: its start on the forward strand and its last base on the
                              reverse strand, each shifted and extended as above (SnapATAC2's
                              tl.macs3).
  --peak-keep-dup 1|all [1]   with shifted-tag: tags at one position counted once, or all kept.
  --peak-call-summits no|yes [no]
                              with shifted-tag: yes: one call per sub-peak summit of a region
                              (MACS3 --call-summits).
  --peak-min-fold F [0]       with shifted-tag: calls with a fold enrichment below F are left out
                              (SnapATAC2 applies 1); 0 keeps every call.
  --peak-merge fixed-width|union|snapatac2 [fixed-width]
                              how the groups' peaks are combined. fixed-width: summit +/-
                              --peak-half-width, ranked, overlaps removed. union: called intervals
                              that overlap or touch are joined (GenomicRanges reduce). snapatac2:
                              merge_peaks of SnapATAC2: summit - half-width to summit + half-width
                              + 1; windows that overlap or touch form a cluster, in which the
                              window with the highest -log10 P is taken (of equal values the last)
                              and those overlapping it removed, until none is left; rows by
                              cluster, within a cluster by decreasing -log10 P (needs
                              --atac-sequence-order bytes).
  --peak-matrix-order position|merge|signac [position]
                              the columns of the peak matrix: by position, or in the row order of
                              --peak-merge snapatac2 (SnapATAC2's make_peak_matrix), or Signac's
                              caller/combined-group row order; supplied BED rows stay in file order.
  --peak-mito-fragments exclude|include [exclude]  mitochondrial fragments in peak calling
  --peak-compat none|signac|snapatac2 [none]  snapatac2: tl.macs3 per ATAC cluster,
                              merge_peaks, make_peak_matrix and make_gene_matrix of SnapATAC2
                              2.8.0 at the functions' own defaults; sets --atac-sequences primary
                              --atac-sequence-order bytes --peak-calling cluster --peak-groups
                              atac-leiden --peak-pileup shifted-tag --peak-tag-ends both
                              --peak-keep-dup all --peak-call-summits yes --peak-min-fold 1
                              --peak-qvalue 0.05 --peak-gsize table --peak-min-length 200
                              --peak-max-gap 30 --peak-mito-fragments include --peak-merge
                              snapatac2 --peak-half-width 250 --peak-matrix-order merge
                              --peak-counting paired-insertion --gene-activity snapatac2
                              --gene-activity-upstream 2000 --gene-activity-downstream 0
                              --gene-activity-counting paired-insertion --gene-types all. Each can
                              be overridden.
                              signac: Signac 1.15.0's CallPeaks, FeatureMatrix and
                              GeneActivity at the functions' own defaults; sets --peak-calling
                              all-fragments (CallPeaks' group.by = NULL: one MACS call on the
                              fragment file) --peak-gsize 2700000000 --peak-qvalue 0.05 (MACS's
                              own threshold; an explicit --peak-pvalue replaces it)
                              --peak-pileup shifted-tag --peak-merge union --peak-mito-fragments
                              include --peak-min-length 0 --peak-max-gap 0 (0: MACS's defaults
                              with shifted-tag, the extension size and the detected tag size)
                              --peak-counting fragment --gene-activity gene-body-promoter
                              --gene-activity-upstream 2000 --gene-activity-max-width 500000
                              --gene-activity-counting fragment --gene-types protein_coding.
                              Each can be overridden; --peak-calling cluster gives what CallPeaks
                              does with group.by.
  --peak-counting paired-insertion|insertion|fragment [paired-insertion]
                              what a fragment adds to the peak matrix. paired-insertion: 1 to
                              each peak that holds one of its two ends. insertion: 1 per end.
                              fragment: 1 to each peak the fragment overlaps, also a peak that
                              lies between its ends (Signac's FeatureMatrix).

ATAC normalization, features, reduction
  --atac-norm log-tfidf|tf-logidf|logtf-logidf|idf|none [log-tfidf]  --atac-scale-factor [10000]
  --atac-features count-quantile|count-percentile|min-count|top-n|all|snapatac2 [count-quantile]  --atac-feature-value [0.05]
                              snapatac2: select_features of SnapATAC2 on the tile matrix
                              (--atac-reduction-input tiles) of the cells that pass the cell filter,
                              before the doublet step: tiles ranked by their sums in numpy's order
                              of equal sums, those without counts left out, 0.5% of the rest cut at
                              each end, the --atac-feature-value highest of the others selected.
                              count-quantile: peaks whose total is at least the quantile of the
                              totals, none without counts. count-percentile: the rule of Signac's
                              FindTopFeatures(min.cutoff = "qN") itself: a peak is kept when the
                              share of peaks with a total at or below its own is above the value;
                              the two give the same peaks when the totals on the two sides of the
                              quantile are equal, and count-percentile keeps peaks without counts
                              when more than that share of the peaks have none.
  --atac-reduction lsi|spectral|spectral-arpack|none [lsi]  --atac-n-comps [50]  --lsi-depth-cor-max [0.5]
                              spectral-arpack: the embedding of SnapATAC2's tl.spectral (cosine,
                              each vector times the square root of its eigenvalue): the
                              --atac-n-comps eigenpairs of
                              LARGEST MAGNITUDE of its operator, which ARPACK returns for it,
                              computed here by a Lanczos iteration run to machine precision;
                              those not above 0 are dropped, so fewer components can result.
                              spectral: the same operator, the largest eigenvalues by value.
  --atac-reduction-input peaks|tiles [peaks]
                              the matrix the ATAC reduction, neighbours and clusters read. tiles:
                              the selected tiles (--atac-features, on the tile matrix), with
                              --atac-reduction spectral or spectral-arpack, before the peaks are
                              called (SnapATAC2's order); sets --tile-matrix yes.
  --atac-lsi-drop-first rule|N [rule]
                              which LSI components are kept. rule: those whose correlation with
                              log depth is under --lsi-depth-cor-max. N: by position, every
                              component after the first N, whatever its correlation (N = 1 is
                              the dims = 2:n of the Signac vignette; 0 keeps all).
  --atac-lsi-extra-work auto|N [auto]
                              dimensions of the working subspace of the LSI decomposition beyond
                              --atac-n-comps. auto: the larger of 7 and --atac-n-comps. Signac's
                              RunSVD works in three times its components (irlba.work = n * 3),
                              which is N = twice --atac-n-comps.
  --atac-lsi-start suite|r [suite]
                              first vector of the LSI decomposition. suite: drawn from --seed by
                              the suite's generator. r: the vector R draws in Signac's RunSVD
                              right after set.seed(--seed): one normal per kept peak from R's
                              generator (--seed below 2^31), in the order in which Signac holds
                              the kept peaks: by decreasing count, peaks with the same count in
                              the order of the rows of the peak matrix that CallPeaks returns
                              (sequences as its groups bring them in; see METHODS.md).
  --atac-lsi-precision single|double [single]
                              precision of the TF-IDF values in the LSI decomposition. single:
                              the values as the object holds them. double: the same values
                              before they are rounded to single precision (Signac decomposes
                              double-precision values); the object still holds them in single.
  --atac-compat none|signac|snapatac2 [none]  snapatac2: add_tile_matrix, select_features,
                              tl.spectral, pp.knn and tl.leiden of SnapATAC2 2.8.0 at the
                              functions' own defaults; sets --atac-sequences primary
                              --atac-sequence-order bytes --tile-matrix yes --tile-size 500
                              --tile-counting paired-insertion --atac-reduction-input tiles
                              --atac-features snapatac2 --atac-feature-value 500000
                              --atac-reduction spectral-arpack --atac-n-comps 30, and for the
                              ATAC modality's own neighbours and clusters --atac-knn-k 50
                              --atac-knn-method snapatac2 --atac-graph distances
                              --atac-leiden-engine igraph --atac-leiden-iterations until-stable
                              --atac-cluster-weights unit --atac-leiden-generator python
                              --atac-leiden-numbering size --atac-leiden-min-cluster-size 5.
                              Each can be overridden. --resolution and --cluster keep their
                              values (1 and leiden are the function's).
                              signac: Signac 1.15.0's RunTFIDF, FindTopFeatures and RunSVD
                              at the functions' own defaults; sets --atac-norm log-tfidf
                              --atac-scale-factor 10000 --atac-features count-percentile
                              --atac-feature-value 0.05 --atac-reduction lsi --atac-n-comps 50
                              --atac-lsi-extra-work to twice --atac-n-comps --atac-lsi-start r
                              --atac-lsi-precision double, and --atac-lsi-drop-first 1: no
                              default exists for the components a caller reads, and 2:n are
                              those of the 10x Multiome vignette. Each can be overridden
                              (--atac-lsi-drop-first rule for the depth rule).

Joint embedding, graph, clustering, UMAP
  --joint wnn|multi-spectral|none [wnn]  --wnn-k [20]  --wnn-k-range [200]
                              multi-spectral: tl.multi_spectral of SnapATAC2 on an RNA matrix and
                              the tiles of the ATAC reduction (--atac-reduction-input tiles): each
                              matrix weighted and set to unit rows as in tl.spectral, scaled by
                              its norm, the columns joined, the decomposition of spectral-arpack
                              with --joint-n-comps components; then the joint embedding's own
                              neighbours and clusters (the --joint- options below), written as
                              joint_leiden.
  --joint-n-comps [30]  --joint-rna-n-hvg [3000]  --joint-rna-target-sum [10000]
                              for --joint multi-spectral. Its RNA matrix: the counts of the
                              --joint-rna-n-hvg genes of scanpy's highly_variable_genes(flavor =
                              "seurat_v3"), normalize_total(target_sum = --joint-rna-target-sum)
                              over those genes, log1p (the preparation of SnapATAC2's tutorial).
  --wnn-bandwidth knn-mean|snn-far [knn-mean]
                              kernel bandwidth of a cell in a modality. knn-mean: mean distance to
                              its nearest neighbours. snn-far: mean distance to the --wnn-k cells
                              with the lowest non-zero Jaccard index of neighbour sets (Seurat).
  --wnn-scores mean-cross|pairwise [mean-cross]
                              modality weights. mean-cross: softmax of within / (mean cross +
                              1e-4). pairwise: one score per other modality, limited to 200; a
                              weight is the sum of exp(score) of the modality over the sum of all
                              (Seurat). With two modalities they differ only by the limit.
  --wnn-k-counts-self no|yes [no]
                              yes: the cell itself is one of the --wnn-k neighbours and of the
                              --wnn-k-range candidates of a modality, so k - 1 other cells predict
                              and k-range - 1 are candidates (Seurat's k.nn and knn.range). The
                              weighted neighbour list has --wnn-k cells either way.
  --wnn-graph fuzzy|snn [fuzzy]
                              joint graph. fuzzy: fuzzy union of the weighted affinities. snn:
                              shared-neighbour graph of the weighted neighbour lists (Jaccard,
                              edges under 1/15 dropped; a cell is not in its own list), Seurat's
                              wsnn.
  --joint-compat none|seurat5|snapatac2 [none]  snapatac2: tl.multi_spectral, pp.knn and
                              tl.leiden of SnapATAC2 2.8.0 at the functions' own defaults; sets
                              --joint multi-spectral --joint-n-comps 30 --joint-rna-n-hvg 3000
                              --joint-rna-target-sum 10000 (the RNA input has no default: the
                              tutorial's values) --joint-knn-k 50 --joint-knn-method snapatac2
                              --joint-graph distances --joint-leiden-engine igraph
                              --joint-leiden-iterations until-stable --joint-cluster-weights unit
                              --joint-leiden-generator python --joint-leiden-numbering size
                              --joint-leiden-min-cluster-size 5. Each can be overridden.
                              seurat5: Seurat 5.3.0's FindMultiModalNeighbors at its
                              defaults; sets --wnn-k 20 --wnn-k-range 200 --wnn-bandwidth snn-far
                              --wnn-scores pairwise --wnn-k-counts-self yes --wnn-graph snn
                              --knn-method annoy --annoy-trees 50 --annoy-search-k 0. Each can
                              be overridden. --knn-method is one option: it also applies to the
                              neighbours of each modality. The joint step reads every computed
                              RNA and protein component and the kept LSI components (dims.list
                              has no default).
  --knn-method auto|exact|hnsw|annoy|scanpy [auto]  --knn-k [15]  --graph fuzzy|snn|knn [fuzzy]
                              auto: exact up to 100,000 cells, hnsw above. annoy: Annoy's
                              approximate search as Seurat calls it (Euclidean, single precision,
                              Annoy's default seed); its lists do not depend on --threads or
                              --seed. --knn-k does not count the cell itself (Seurat's k.param
                              does: k.param = knn-k + 1; so does scanpy's n_neighbors).
                              scanpy: the search of scanpy's neighbors() on the embedding in
                              single precision: below 8,192 cells exact, ranked by scikit-learn's
                              squared distances; from 8,192 cells pynndescent's approximate
                              search with --seed as its random_state (below 2^32), whose lists
                              depend on the seed and on --pynndescent-threads, not on --threads.
                              It applies to each modality's own neighbours; the joint step and
                              the tile clusters search as with auto.
  --atac-knn-k, --atac-knn-method, --atac-graph, --atac-leiden-engine, --atac-leiden-iterations,
  --atac-leiden-generator, --atac-leiden-numbering, --atac-leiden-min-cluster-size,
  --atac-cluster-weights      the same options for the ATAC modality's own neighbours, graph and
                              Leiden call [each: the run's value]; and with the prefix --joint- for
                              the joint embedding of --joint multi-spectral. Two more values:
                              knn-method snapatac2: the exact search of snap.pp.knn on the
                              embedding in double precision (squared distances summed in the
                              order of the components). graph distances: the neighbour matrix
                              itself, one entry per cell and listed neighbour at a distance above
                              0, not symmetric; with leiden-engine igraph and cluster-weights unit
                              every entry is one edge, as snap.tl.leiden reads the matrix.
  --pynndescent-trees auto|N [auto]  --pynndescent-iters auto|N [auto]  --pynndescent-threads N [1]
                              for --knn-method scanpy from 8,192 cells. auto: scanpy's numbers,
                              min(64, 5 + round(sqrt(n) / 20)) trees and max(5, round(log2 n))
                              iterations. Threads: the number of threads of the package's
                              descent, scanpy.settings.n_jobs of the run to be reproduced (each
                              thread draws from its own generator, so the lists depend on it).
  --graph-fuzzy-arith umappp|umap-learn [umappp]
                              arithmetic of --graph fuzzy on a modality's neighbour lists.
                              umappp: this command's (double precision). umap-learn: that of
                              umap-learn's fuzzy_simplicial_set as scanpy calls it (distances,
                              kernel width and weights in single precision, the search for the
                              width in double), the values scanpy stores as connectivities.
  --annoy-trees [50]  --annoy-search-k [0]
                              for --knn-method annoy. Trees in the index (Seurat's n.trees), and
                              the number of items a query collects from the trees before it
                              ranks them; 0: items asked for x trees (Annoy's default, which
                              Seurat uses).
  --cluster leiden|louvain|kmeans|none [leiden]  --resolution [1.0]  --kmeans-k [10]  --cluster-parallel [no]
  --cluster-weights graph|unit [graph]
                              what Leiden and Louvain read from the graph. graph: its weights.
                              unit: every edge counts 1.
  --cluster-self-loops no|yes [no]
                              yes: each cell also has an edge of weight 1 to itself in the
                              clustering objective (the diagonal of Seurat's SNN matrix); it adds 1
                              to every degree of the null model.
  --cluster-singletons keep|merge [keep]
                              merge: a Leiden or Louvain cluster of one cell is joined to the
                              cluster with the highest mean graph weight to that cell.
  --cluster-singleton-ties largest|r [largest]
                              with merge, the cluster a cell joins when several have the same
                              highest mean weight (a cell without edges ties them all). largest:
                              the largest of them. r: the one Seurat's GroupSingletons draws:
                              R's sample of the tied clusters, in the order in which the clusters
                              first appear among the cells, right after set.seed(1).
  --neighbor-dims all|N [all]
                              components of the RNA and of the protein embedding that the
                              modality's own neighbours, graph, clusters and UMAP read: all
                              computed, or the first N (Seurat's FindNeighbors(dims = 1:N)); N
                              above the number computed reads all. The ATAC neighbours read the
                              kept LSI components (--atac-lsi-drop-first, --lsi-depth-cor-max);
                              the joint step reads every computed component.
  --cluster-compat none|seurat5|scanpy [none]  seurat5: Seurat 5.3.0's FindNeighbors and
                              FindClusters
                              at the functions' own defaults, with Leiden (algorithm = 4; the
                              default is Louvain); sets --knn-k 19 (k.param = 20) --neighbor-dims
                              10 (dims = 1:10) --resolution 0.8 --graph snn --cluster leiden
                              --cluster-weights unit --cluster-self-loops yes
                              --cluster-singletons merge --cluster-singleton-ties r
                              --knn-method annoy --annoy-trees 50
                              --annoy-search-k 0 --leiden-engine seurat5. Each can be
                              overridden. --leiden-rounds keeps its value. The cluster options
                              apply to the joint clustering as well.
                              scanpy: scanpy 1.11.5's neighbors() and leiden() at their
                              defaults; sets --knn-k 14 (n_neighbors = 15)
                              --neighbor-dims all --knn-method scanpy --pynndescent-trees auto
                              --pynndescent-iters auto --pynndescent-threads 1 --graph fuzzy
                              --graph-fuzzy-arith umap-learn, and for leiden() (resolution 1,
                              the graph's weights, n_iterations = -1, the leidenalg backend)
                              --cluster leiden --resolution 1 --leiden-engine leidenalg
                              --leiden-iterations until-stable --cluster-weights graph
                              --cluster-self-loops no --cluster-singletons keep. Each can be
                              overridden. The call of the package's tutorial,
                              leiden(flavor = "igraph", n_iterations = 2), is --leiden-engine
                              igraph --leiden-iterations 2 beside the value. The cluster options
                              apply to the joint clustering as well.
  --leiden-engine gve|reference|seurat5|leidenalg|igraph [gve]
                              gve: GVE-Leiden with the rounds of --leiden-rounds. reference: the
                              Leiden algorithm of the networkanalysis package of the algorithm's
                              authors, translated from Java; 10 iterations, randomness 0.01.
                              seurat5: that package's local moving and aggregation with the
                              refinement, numbering and end of an iteration observed for the
                              Leiden call of Seurat 5.3.0, whose partition it returns for the
                              same seed on the same graph (unit weights; see METHODS.md); 10
                              iterations. reference and seurat5: MT19937 seeded with --seed (0
                              is read as 1, as Seurat does), one thread.
                              leidenalg: the rules observed for leidenalg 0.12.0 as scanpy
                              1.11.5's leiden() calls it at its defaults (an arc each way per
                              stored pair, the weights, the RB configuration objective), whose
                              labels and cluster numbers it returns for the same seed on the same
                              graph; --seed is the library's seed (it reads 0 as 4357).
                              igraph: the rules observed for igraph 1.0.0's community_leiden
                              (objective "modularity") as scanpy's leiden(flavor = "igraph") and
                              SnapATAC2 2.8.0's leiden() call it: every stored entry of the graph
                              is one undirected edge, so a pair stored both ways is joined by
                              two. leidenalg and igraph: one thread, the options
                              --leiden-iterations, --cluster-weights and, for igraph,
                              --leiden-generator, --leiden-numbering, --leiden-min-cluster-size;
                              no self-edges. Applies to every Leiden clustering of the run.
  --leiden-iterations until-stable|N [until-stable]
                              for --leiden-engine leidenalg and igraph: the library's
                              n_iterations. until-stable: iterations until one moves no cell
                              (n_iterations = -1, the default of scanpy's and SnapATAC2's
                              functions). N: N iterations (2 in scanpy's tutorial call).
  --leiden-generator numpy|python [numpy]
                              for --leiden-engine igraph: the generator object the caller hands
                              igraph. numpy: scanpy's wrapper of numpy's RandomState(--seed).
                              python: Python's random module after random.seed(--seed), as
                              SnapATAC2 sets it.
  --leiden-numbering library|size [library]
                              for --leiden-engine igraph: the cluster numbers written. library:
                              the numbers igraph returns, which scanpy keeps. size: by decreasing
                              size, equal sizes by first cell, as SnapATAC2 renumbers them.
  --leiden-min-cluster-size N [0]
                              for --leiden-engine igraph with --leiden-numbering size: clusters
                              under N cells get no label (SnapATAC2's min_cluster_size, 5 there,
                              where the label is -1); their cells are in no marker group and no
                              peak group. 0: every cluster keeps its label.
  --leiden-rounds until-stable|1 [until-stable]
                              until-stable: each Leiden call runs to convergence and restarts from
                              its result until modularity stops improving; the best partition is
                              kept, and one sweep then moves single cells whose move raises
                              modularity. 1: one call with the library's default settings, the
                              labels of earlier builds. Applies to every Leiden clustering of the
                              run, including the tile clusters used for peak calling without RNA.
                              Read by the gve engine only (the engines of the Python packages
                              read --leiden-iterations).
  --umap yes|no [yes]  --umap-min-dist [0.5]

Protein (antibody capture)
  --protein-raw-mex DIR         raw matrix with empty droplets (e.g. outs/raw_feature_bc_matrix)
  --protein-feature-type T      [Antibody Capture]
  --protein-features FILE       Explicit protein names or IDs, one per line, in analysis order
  --protein-norm dsb|clr|none   [dsb when a raw matrix is given, else clr]
  --protein-isotypes auto|LIST  [auto: names containing IgG or isotype]
  --dsb-empty-log10 LO,HI       [1.5,3] protein library size range of empty droplets
  --dsb-input-background no|yes [no; yes with --protein-compat dsb]
                              With not-kept and no raw non-cell barcodes, use removed input
                              barcodes in the same protein library-size range.
  --protein-n-pcs [30]
  --dsb-technical-scale no|yes [no]
                              the technical component of dsb is the first principal component of
                              the isotype controls and the per-cell background mean. no: of the
                              centred columns. yes: of the columns centred and divided by their
                              standard deviations, as the dsb package takes it (prcomp(scale =
                              TRUE)); the background mean, whose spread is small, then weighs as
                              much as an isotype control.
  --dsb-background suite|mclust [suite]
                              the per-cell background mean of dsb. suite: the lower mean of a
                              two-component mixture with unequal variances. mclust: the mean the
                              dsb package takes from mclust's Mclust(x, G = 2): EM from the lower
                              half of the cell's values with a tolerance of 1e-5, equal or
                              unequal variances by BIC, the first component's mean.
  --dsb-empty-droplets not-called|not-kept [not-called]
                              the raw barcodes that can be empty droplets (those with a protein
                              library size in --dsb-empty-log10). not-called: barcodes that are
                              not cells of the input. not-kept: also the input cells that the
                              cell filter or the doublet step removes, so that the background is
                              every barcode in the range that is not an analysed cell (the
                              reference chain's choice). One raw matrix (--protein-raw-mex) only.
  --protein-pca-start suite|r [suite]
                              first vector of the protein decomposition. suite: drawn from --seed
                              by the suite's generator. r: the vector R draws in RunPCA(seed.use
                              = --seed): one normal per protein of the decomposition, in their
                              order, from R's generator seeded with --seed (below 2^31).
  --protein-pca-extra-work auto|N [auto]
                              dimensions of the working subspace of the protein decomposition
                              beyond its components. auto: the larger of 7 and the number of
                              components. R's irlba adds 7.
  --protein-pca-scale no|yes [no]  --protein-pca-clip [0; 0 = no clipping]
                              what the protein decomposition reads. no: the centred values.
                              yes: each protein centred and divided by its standard deviation
                              (n - 1), values above --protein-pca-clip set to it, decomposed
                              without centring again (Seurat's ScaleData, whose defaults are yes
                              and 10, and RunPCA).
  --protein-compat none|dsb [none]  dsb: dsb 2.0.1's DSBNormalizeProtein(denoise.counts = TRUE,
                              use.isotype.control = TRUE), then Seurat 5.3.0's ScaleData and
                              RunPCA at their defaults; sets --dsb-technical-scale yes
                              --dsb-background mclust --dsb-empty-droplets not-kept
                              --protein-pca-scale yes --protein-pca-clip 10 --protein-n-pcs 50
                              (bounded by the proteins less one) --protein-pca-start r
                              --protein-pca-extra-work 7. Each can be overridden. The protein
                              neighbours read --neighbor-dims components.

Batch correction (applied to each embedding before graphs, clustering and WNN)
  --batch-key sample|obs:COLUMN|file:PATH (barcode<TAB>batch)  [sample with --samples of >1 sample]
  --batch-correct harmony|none [harmony when a batch key is given]

Markers (each group vs all other cells)
  --markers wilcoxon|t-test|none [wilcoxon]  --marker-groups auto|rna|atac|protein|wnn|obs:COLUMN|file:PATH [auto]
                              t-test: Welch's t-test as scanpy's rank_genes_groups runs it (its
                              default method): z is the t statistic in single precision, the P
                              value is Student's with real degrees of freedom, padj is
                              Benjamini-Hochberg over all features.
  --marker-top N [100 per group; 0 = all]
  --marker-tie-correct yes|no [yes]
                              no: the Wilcoxon tests of RNA, gene activity and protein as
                              scanpy's rank_genes_groups(method = "wilcoxon", tie_correct =
                              False) runs them: average ranks, no tie term in the variance, z in
                              single precision.
  --marker-order z|numpy [z]  rows of a group. z: by decreasing z, equal values in feature
                              order. numpy: by decreasing z with equal values in the order
                              numpy's sort leaves them in, the order of scanpy's tables (needs
                              --markers t-test or --marker-tie-correct no).
  --atac-markers lr|wilcoxon|none [lr]  --atac-marker-min-pct F [0.05]
    Peak markers: raw-count depth-adjusted LR or normalized-accessibility Wilcoxon;
    top 100 by two-sided P, full tested table gzipped; BH within each group.
  --marker-continuity no|yes [no]
                              yes: the Wilcoxon statistic is moved half a rank towards its
                              expectation before the normal approximation (the continuity
                              correction of R's wilcox.test and of the test Seurat calls).
  --atac-marker-depth log|log1p [log]
                              the depth covariate of the LR test: log(max(d, 1)) or log(1 + d)
                              of a cell's total peak counts d.
  --atac-marker-pct-round none|3 [none]
                              3: the fractions of cells with a count, in the group and outside
                              it, are rounded to three decimals as R's round does before they are
                              compared with --atac-marker-min-pct, and written rounded (Seurat's
                              FindMarkers: 0.0495 passes a minimum of 0.05).
  --marker-min-pct F [0]  --marker-logfc-threshold F [0]  --marker-max-pval none|P [none]
  --marker-min-cells-group N [0]  --marker-pct-round none|3 [none]
                              which rows the Wilcoxon tables list (the peak table too with
                              --atac-markers wilcoxon, whose detection limit is
                              --atac-marker-min-pct). A row needs a detection fraction of at
                              least --marker-min-pct in the group or outside it (rounded to three
                              decimals first with --marker-pct-round 3), |logfc| of at least
                              --marker-logfc-threshold and a P value below --marker-max-pval; a
                              group gets no rows unless it and its complement have
                              --marker-min-cells-group cells. These are min.pct, logfc.threshold,
                              return.thresh and min.cells.group of Seurat's FindAllMarkers.
                              --marker-top counts the rows listed.
  --marker-fold-change suite|seurat5|scanpy [suite]
                              the logfc column. suite: the fold change of earlier builds.
                              scanpy: the logfoldchanges of scanpy's rank_genes_groups,
                              log2((expm1(mean in) + 1e-9) / (expm1(mean out) + 1e-9)) of the
                              normalized values, in single precision (RNA, gene activity,
                              protein; the peak table keeps its own).
                              seurat5: the avg_log2FC of Seurat 5's FindMarkers for the modality:
                              the log2 ratio of (sum(expm1(x)) + 1) / n over the normalized
                              values of RNA, gene activity and protein (of (sum(x) + 1) / n for
                              protein values normalized by CLR), and for peaks the log2 ratio of
                              mean(x) + 1/10000 over the TF-IDF values (Signac's fold change of
                              a peak assay).
  --marker-precision single|double|rank-single [single]
                              precision of the values the Wilcoxon tests of RNA, gene activity
                              and peaks rank and the fold change sums. single: the values as the
                              object holds them. double: the same values before they are rounded
                              to single precision (8 bytes per stored entry of a modality while
                              its table is made). rank-single: as double for the fold change and
                              the means, and the tests rank each double-precision value rounded
                              to the nearest single-precision number, so two cells whose values
                              differ only beyond single precision are tied (how the Wilcoxon
                              function Seurat calls treats them; established on constructed
                              values, validation/package_defaults/).
  --marker-ties all|below-largest [all]
                              the runs of equal values that enter the tie term of the Wilcoxon
                              tests (RNA, gene activity, protein, and peaks with --atac-markers
                              wilcoxon). all: every run (R's wilcox.test). below-largest: every
                              run but that of the largest value among the compared cells, when
                              that value is above zero: the P values Seurat 5.3.0's FindMarkers
                              returns have this form (they differ from wilcox.test only where
                              several cells share the largest value; established on constructed
                              values, validation/package_defaults/).
  --marker-compat none|seurat5|scanpy [none]  scanpy: scanpy 1.11.5's rank_genes_groups at
                              its defaults on the normalized values of RNA, gene activity and
                              protein; sets --markers t-test --marker-tie-correct no (read by
                              --markers wilcoxon, the tutorial's method) --marker-fold-change
                              scanpy --marker-order numpy --marker-top 0 --marker-continuity no
                              --marker-min-pct 0 --marker-logfc-threshold 0
                              --marker-min-cells-group 0 --marker-max-pval none
                              --marker-pct-round none --marker-precision single --marker-ties
                              all. Each can be overridden. The peak table keeps --atac-markers.
                              seurat5: Seurat 5.3.0's FindAllMarkers at its defaults
                              for every modality (RNA, gene activity, peaks, protein); sets
                              --markers wilcoxon --atac-markers wilcoxon (the peaks' TF-IDF
                              values, no covariate) --marker-continuity yes --marker-min-pct 0.01
                              --atac-marker-min-pct 0.01 --marker-logfc-threshold 0.1
                              --marker-min-cells-group 3 --marker-max-pval 0.01
                              --marker-fold-change seurat5 --marker-precision rank-single
                              --marker-ties below-largest
                              --marker-pct-round 3 --atac-marker-pct-round 3 --marker-top 0,
                              and --atac-marker-depth
                              log1p (read by --atac-markers lr only). Each can be overridden;
                              --atac-markers lr is the depth-adjusted test on counts.
  --atac-markers rpkm-zscore  SnapATAC2 2.8.0's tl.marker_regions on the peak matrix: no test of
                              cells. The counts of a peak are summed over the cells of a group,
                              divided by (the group's total / 1e6) and by the peak's length in kb
                              (read from its name chrom:start-end), log2(1 + x) taken, and a
                              z-score of every peak formed over the groups (n in the denominator);
                              a peak is a marker of a group when the upper normal tail of its z is
                              below --atac-marker-pvalue. Groups in natural order (0, 1, 2, ...,
                              10, 11); cells without a cluster label form the group -1, as in
                              SnapATAC2's labels. Writes tables/marker_regions_by_GROUPING.tsv
                              (group, peak, rpkm, z, p_value; a group's peaks in the order of the
                              matrix), one per grouping, and no markers_atac table.
  --atac-marker-pvalue P [0.01]   read by rpkm-zscore: tl.marker_regions' pvalue
  --atac-marker-groups LIST [the grouping of --marker-groups]
                              read by rpkm-zscore: one or more groupings separated by commas,
                              each one of joint|wnn|rna|atac|protein (the clusters of this run) or
                              obs:COLUMN; a table for each
  --atac-marker-compat none|snapatac2 [none]  the peak-marker step has a value of its own, so that
                              one run can hold scanpy's rules for the RNA and gene-matrix tables
                              (--marker-compat scanpy) and SnapATAC2's for the regions. snapatac2:
                              tl.marker_regions(pvalue = 0.01) at its default for the joint
                              clusters and the ATAC clusters (the function requires a grouping;
                              these are the two the reference chain exports); sets --atac-markers
                              rpkm-zscore --atac-marker-pvalue 0.01 --atac-marker-groups joint,atac.
                              Each can be overridden. It is applied after --marker-compat.

Output
  --write-h5ad yes|no [no] (also write each modality as .h5ad, e.g. for snapatac2)  --write-tiles-h5ad yes|no [no]
  --h5-compression 0-9 [0]
  --coverage-tracks yes|no [yes]  With fragments: one bigWig per group of cells and one for all cells, under
                              tracks/, for genome browsers and the report. A bin's value is its number of
                              Tn5 insertions (both ends of every fragment, each fragment once).
  --coverage-groups auto|joint|atac|rna|none [auto]  The groups: this run's joint, ATAC or RNA clusters; auto takes
                              the first of these the run made; none writes the all-cells track only.
  --coverage-min-cells N [20]  A group with fewer kept cells gets no track; its cells stay in the all-cells
                              track, which is always written. 0: a track for every group.
  --coverage-bin N [10]       Bases per bin.
  --coverage-normalize cpm|none [cpm]  cpm: per million insertions of the track outside the mitochondrial
                              chromosome; none: the count.
)";
}

namespace {

// How the neighbours, the graph and the Leiden call of one clustering are made. The run has one such set
// (--knn-k, --knn-method, --graph, --leiden-engine, --leiden-iterations, --leiden-generator, --leiden-numbering,
// --leiden-min-cluster-size, --cluster-weights); the ATAC modality and the joint embedding of --joint
// multi-spectral can each be given their own (the same options with the prefix --atac- or --joint-).
struct ClusterCall {
  int knn_k = 15;
  std::string knn_method = "auto";       // also snapatac2: the exact search of snap.pp.knn
  std::string graph = "fuzzy";           // also distances: the neighbour matrix itself, as snap.tl.leiden reads it
  std::string leiden_engine = "gve";
  int leiden_iterations = -1;
  std::string leiden_generator = "numpy", leiden_numbering = "library";
  int64_t leiden_min_cluster_size = 0;
  std::string cluster_weights = "graph";
  bool own = false;                      // one of its options was given or set by a value
};

struct Params {
  std::string out_dir;
  int threads = 8;
  uint64_t seed = 0;
  bool md5 = false;
  // inputs
  std::string rna_h5, rna_mex, rna_feature_type = "Gene Expression";
  std::string fragments, translate, cells_path, chrom_sizes, gtf, peaks_bed;
  std::vector<std::string> gene_types = {"protein_coding"};
  // filter
  std::string cell_filter = "thresholds";
  std::string dialect = "native", qc_sample_key = "auto";
  double min_rna_counts = 1000, min_rna_genes = 200, max_rna_pct_mito = -1;
  double min_atac_fragments = 1000, min_tsse = 5, max_nucleosome_signal = 2;
  // definitions of the three ATAC metrics the thresholds read; the compatibility value sets them
  std::string qc_compat = "none", qc_fragment_count = "nuclear", qc_tsse = "suite", qc_nucleosome_signal = "suite";
  bool qc_conventions_given = false;  // recorded when given
  // --qc-nucleosome-lines: the records of the fragment input the nucleosome signal reads. "all"; a number of
  // records; or cells:M, M records per input cell (the cells before the filter).
  std::string qc_nucleosome_lines = "all";
  int64_t qc_nucleosome_lines_fixed = 0, qc_nucleosome_lines_per_cell = 0;  // one of them above 0 unless "all"
  // doublets
  std::string doublets = "iterative-xgb", doublet_modality = "auto", doublet_action = "remove";
  std::string doublet_calls;
  std::string doublet_stage = "post-qc";
  std::string doublet_sample_key = "auto";
  int doublet_runs = IterativeDoubletOptions().runs;
  double doublet_rate = -1.0, doublet_sim_ratio = 2.0;  // < 0: from the number of cells per sample
  std::string doublet_compat = "none", doublet_batch_mode = "separate";
  int doublet_min_sample_cells = 100;
  bool scrublet_configured = false;
  ScrubletRnaOptions scrublet_options;
  // --doublets snapatac2: pp.scrublet and pp.filter_doublets of SnapATAC2 on the selected tiles
  snapatac2::ScrubletOptions snapatac2_doublets;
  double doublet_probability = 0.5;            // --doublet-probability: filter_doublets' probability_threshold
  double doublet_score_threshold = -1.0;       // --doublet-threshold NUMBER with this caller: its score_threshold
  std::string doublet_cell_order = "input";    // --doublet-cell-order
  std::string doublet_gene_order = "input";    // DoubletFinder original gene order, before VST ranking
  bool doubletfinder_order_record = false;
  std::vector<std::string> snapatac2_doublets_overridden;  // options given beside --doublet-compat snapatac2 with another value
  DoubletFinderOptions doubletfinder_options;
  // rna
  std::string rna_norm = "shifted-log", rna_hvg = "vst", rna_reduction = "pca";
  double rna_target_sum = 1e4, rna_pca_clip = 10;
  int64_t rna_n_hvg = 2000;
  int rna_n_pcs = 50;
  // variable-gene fit and centring after the clip; the compatibility value sets them
  std::string rna_compat = "none", rna_hvg_fit = "direct", rna_pca_start = "suite", rna_pca_precision = "single";
  std::string rna_loess_arithmetic = "native";
  bool rna_loess_arithmetic_given = false;
  bool rna_pca_center = true;
  int rna_pca_extra_work = 0;          // 0 = auto
  bool rna_conventions_given = false;  // recorded when given
  // The RNA chain as scanpy runs it: single options; --rna-compat scanpy sets them
  bool rna_target_median = false;         // --rna-target-sum median: the median of the cells' totals
  std::string rna_norm_arith = "suite";   // suite | scanpy (normalize_total and log1p in single precision)
  int64_t rna_gene_min_cells = 0;         // filter_genes(min_cells): 0 keeps every gene
  double rna_hvg_min_mean = 0.0125, rna_hvg_max_mean = 3.0, rna_hvg_min_disp = 0.5;  // --rna-hvg seurat, --rna-n-hvg 0
  int rna_sum_stripes = 1;                // partial sums of the per-gene sums (numba's threads)
  bool rna_pca_scale = true;              // divide by the standard deviation before the decomposition
  std::string rna_pca_solver = "irlba";   // irlba | exact
  std::string rna_embedding_precision = "double";  // what the neighbours and the joint step read
  bool rna_scanpy_options_given = false;  // recorded when one of them was given or set by the value
  // atac matrices
  std::string tile_matrix = "auto", tile_counting = "paired-insertion";
  int64_t tile_size = 500;
  std::string gene_activity = "gene-body-promoter";
  int64_t gene_activity_upstream = 2000, gene_activity_downstream = 0;
  // Genes left out for their length and what a fragment adds to a gene region; --peak-compat sets them
  int64_t gene_activity_max_width = 0;  // 0 = no limit
  std::string gene_activity_counting = "paired-insertion";
  bool gene_activity_conventions_given = false;  // recorded when given
  // the gene matrix as scanpy's filter_genes, normalize_total and log1p leave it (single options; no value sets them)
  int64_t gene_activity_min_cells = 0;
  std::string gene_activity_norm = "suite";
  double gene_activity_target_sum = 1e4;
  bool gene_activity_target_median = false, gene_activity_norm_given = false;
  std::string peak_calling = "cluster", peak_groups = "auto", peak_rank = "group-normalized",
              peak_counting = "paired-insertion", peak_gsize = "hs", peak_fragment_weight = "once",
              peak_compat = "none", peak_pileup = "fragment", peak_merge = "fixed-width",
              peak_mito_fragments = "exclude";
  double peak_pvalue = 1e-5, peak_qvalue = 0;
  int64_t peak_min_length = 200, peak_max_gap = 30, peak_half_width = 250, peak_min_cells = 0;
  // atac processing
  std::string atac_norm = "log-tfidf", atac_features = "count-quantile", atac_reduction = "lsi";
  double atac_scale_factor = 1e4, atac_feature_value = 0.05, lsi_depth_cor_max = 0.5;
  int atac_n_comps = 50;
  // working dimension of the LSI decomposition; the compatibility value sets it
  std::string atac_compat = "none", atac_lsi_start = "suite", atac_lsi_precision = "single";
  int atac_lsi_extra_work = 0;          // 0 = auto
  int atac_lsi_drop_first = -1;         // -1 = the depth-correlation rule
  bool atac_conventions_given = false;  // recorded when given
  bool atac_lsi_drop_first_given = false;
  // joint / graph / clustering
  std::string joint = "wnn", knn_method = "auto", graph = "fuzzy", cluster = "leiden", leiden_rounds = "until-stable";
  std::string leiden_engine = "gve";
  // --leiden-engine leidenalg|igraph: the library's n_iterations (-1 = until an iteration moves no cell) and, for
  // igraph, the caller's generator object, the numbering written and the smallest cluster that keeps its label
  int leiden_iterations = -1;
  std::string leiden_generator = "numpy", leiden_numbering = "library";
  int64_t leiden_min_cluster_size = 0;
  int wnn_k = 20, wnn_k_range = 200, knn_k = 15, kmeans_k = 10;
  int64_t annoy_trees = 50, annoy_search_k = 0;  // --knn-method annoy
  bool annoy_options_given = false;              // accepted with --knn-method annoy only
  // --knn-method scanpy from 8,192 cells: pynndescent as scanpy calls it (0 = scanpy's own number)
  int pynndescent_trees = 0, pynndescent_iters = 0, pynndescent_threads = 1;
  bool pynndescent_options_given = false;        // accepted with --knn-method scanpy only
  std::string graph_fuzzy_arith = "umappp";      // umappp | umap-learn
  bool neighbor_scanpy_options_given = false;    // recorded when given or set by the value
  double resolution = 1.0, umap_min_dist = 0.5;
  bool cluster_parallel = false, umap = true;
  // graph, clustering and joint-analysis conventions; the compatibility values set them
  std::string cluster_compat = "none", joint_compat = "none", cluster_weights = "graph", cluster_singletons = "keep",
              cluster_singleton_ties = "largest",
              wnn_bandwidth = "knn-mean", wnn_scores = "mean-cross", wnn_graph = "fuzzy";
  bool cluster_self_loops = false, wnn_k_counts_self = false;
  bool cluster_conventions_given = false, joint_conventions_given = false;  // recorded when given
  // --neighbor-dims: components of the RNA and of the protein embedding that the modality's own neighbours,
  // clusters and UMAP read (0 = all computed); the joint step reads every computed component
  int neighbor_dims = 0;
  bool neighbor_dims_given = false;  // recorded when given or set by a value
  // protein
  std::string protein_raw_mex, protein_feature_type = "Antibody Capture", protein_features,
              protein_norm, protein_isotypes = "auto";
  bool dsb_input_background = false;  // use non-kept input barcodes only if there are no raw non-cell barcodes
  double dsb_empty_lo = 1.5, dsb_empty_hi = 3.0;
  int protein_n_pcs = 30;
  // dsb's technical component and the start of the protein decomposition; the compatibility value sets them
  std::string protein_compat = "none", dsb_background = "suite", protein_pca_start = "suite",
              dsb_empty_droplets = "not-called";
  bool dsb_technical_scale = false;
  int protein_pca_extra_work = 0;          // 0 = auto
  bool protein_conventions_given = false;  // recorded when given
  // What the protein decomposition reads: the centred values, or z-scores clipped from above
  bool protein_pca_scale = false;
  double protein_pca_clip = 0;             // 0 = no clipping; needs protein_pca_scale
  bool protein_scaling_given = false;      // recorded when given or set by the value
  // batch
  std::string batch_key, batch_correct;
  // alternative inputs
  std::string pooled_fragments;
  std::string input_rds;
  std::vector<std::string> rds_assays, rds_modality_names;
  std::string samples, input_h5mu, input_h5ad, rna_mod = "rna", atac_mod = "atac", protein_mod = "protein",
                                                atac_feature_type = "Peaks";
  // doublets / markers
  std::string doublet_threshold = "auto", markers = "wilcoxon", marker_groups = "auto";
  int64_t marker_top = 100;
  std::string atac_markers = "lr";
  // tl.marker_regions of SnapATAC2 as the peak-marker step (--atac-markers rpkm-zscore; --atac-marker-compat snapatac2)
  std::string atac_marker_compat = "none", atac_marker_groups;  // groupings separated by commas; empty: that of --marker-groups
  double atac_marker_pvalue = 0.01;
  double atac_marker_min_pct = 0.05;
  // marker conventions; the compatibility value sets them
  std::string marker_compat = "none", atac_marker_depth = "log", atac_marker_pct_round = "none";
  bool marker_continuity = false;
  bool marker_conventions_given = false;  // recorded when given
  // Which rows a marker table lists and its fold change; the compatibility value sets them
  double marker_min_pct = 0, marker_logfc_threshold = 0, marker_max_pval = 0;  // 0 = no limit
  int64_t marker_min_cells_group = 0;                                           // 0 = the rule of earlier builds
  std::string marker_fold_change = "suite", marker_pct_round = "none", marker_precision = "single";
  std::string marker_ties = "all";
  bool marker_rows_given = false;  // recorded when one of the six was given or set by the value
  // The marker tables as scanpy's rank_genes_groups makes them: single options; --marker-compat scanpy sets them
  bool marker_tie_correct = true;         // the tie term of the Wilcoxon variance
  std::string marker_order = "z";         // z | numpy
  bool marker_scanpy_options_given = false;  // recorded when one of them was given or set by the value
  // The ATAC chain as SnapATAC2 runs it: single options; --qc-compat, --atac-compat, --peak-compat and
  // --joint-compat snapatac2 set them.
  std::string atac_sequences = "all";          // all | primary: which sequences of --chrom-sizes are the table
  std::string atac_sequence_order = "table";   // table | bytes: the order of the table's sequences
  int64_t atac_import_min_fragments = 0;       // import_fragments(min_num_fragments); 0: every cell has ATAC metrics
  bool nucleosome_filter = true;               // --max-nucleosome-signal none: no such criterion
  std::string atac_reduction_input = "peaks";  // peaks | tiles: the matrix the ATAC reduction reads
  std::string peak_tag_ends = "start", peak_keep_dup = "1", peak_matrix_order = "position";
  bool peak_call_summits = false;
  double peak_min_fold = 0;
  int joint_n_comps = 30;                      // --joint multi-spectral
  int64_t joint_rna_n_hvg = 3000;              // its RNA input: seurat_v3 genes,
  double joint_rna_target_sum = 1e4;           //   counts per this total, log1p
  bool snapatac2_options_given = false;        // recorded when one of them was given or set by a value
  ClusterCall atac_call, joint_call;           // resolved in parse(); `own` when they differ from the run's by option
  // The run's own call (every clustering that has no call of its own).
  ClusterCall run_call() const {
    ClusterCall c;
    c.knn_k = knn_k;
    c.knn_method = knn_method;
    c.graph = graph;
    c.leiden_engine = leiden_engine;
    c.leiden_iterations = leiden_iterations;
    c.leiden_generator = leiden_generator;
    c.leiden_numbering = leiden_numbering;
    c.leiden_min_cluster_size = leiden_min_cluster_size;
    c.cluster_weights = cluster_weights;
    return c;
  }
  const ClusterCall& cluster_call(const std::string& name) const {
    return name == "atac" ? atac_call : name == "joint" ? joint_call : run_call_;
  }
  ClusterCall run_call_;
  bool reduction_on_tiles() const { return atac_reduction_input == "tiles"; }
  // The statistic is scanpy's routine: the t-test, or the Wilcoxon test without the tie term.
  bool marker_scanpy_statistic() const { return markers == "t-test" || (markers == "wilcoxon" && !marker_tie_correct); }
  // The table is assembled from scanpy's routine for one of its columns or its order.
  bool marker_scanpy_table() const {
    return markers != "none" && (marker_scanpy_statistic() || marker_fold_change == "scanpy" || marker_order == "numpy");
  }
  // output
  bool write_h5ad = false, write_tiles_h5ad = false;
  int h5_compression = 0;
  bool coverage_tracks = true;
  std::string coverage_groups = "auto", coverage_normalize = "cpm";
  int coverage_bin = 10;
  int64_t coverage_min_cells = 20;

  void parse(const Args& a) {
    out_dir = a.require("out-dir");
    threads = static_cast<int>(a.get_int("threads", threads));
    seed = static_cast<uint64_t>(a.get_int("seed", 0));
    md5 = a.get_bool("md5-inputs", false);
    rna_h5 = a.get("rna-h5", "");
    rna_mex = a.get("rna-mex", "");
    rna_feature_type = a.get("rna-feature-type", rna_feature_type);
    fragments = a.get("fragments", "");
    pooled_fragments = a.get("pooled-fragments", "");
    translate = a.get("barcode-translate", "");
    cells_path = a.get("cells", "");
    chrom_sizes = a.get("chrom-sizes", "");
    gtf = a.get("gtf", "");
    peaks_bed = a.get("peaks", "");
    if (a.has("gene-types")) gene_types = a.get_list("gene-types");
    if (gene_types.size() == 1 && gene_types[0] == "all") gene_types.clear();
    cell_filter = a.get("cell-filter", cell_filter);
    min_rna_counts = a.get_double("min-rna-counts", min_rna_counts);
    min_rna_genes = a.get_double("min-rna-genes", min_rna_genes);
    dialect = a.get("dialect", dialect);
    max_rna_pct_mito = a.get_double("max-rna-pct-mito", max_rna_pct_mito);
    if (a.has("max-rna-pct-mito") && (dialect == "native" || !std::isfinite(max_rna_pct_mito) ||
                                    max_rna_pct_mito < 0 || max_rna_pct_mito > 100))
      fail("--max-rna-pct-mito requires --dialect seurat|snapatac2 and a finite percentage in [0,100]");
    // A compatibility value sets single options; each of them can still be given.
    qc_compat = a.get("qc-compat", qc_compat);
    if (qc_compat == "signac") {
      qc_fragment_count = "all";        // CountFragments: frequency_count
      qc_tsse = "signac";               // TSSEnrichment(fast = TRUE)
      qc_nucleosome_signal = "signac";  // NucleosomeSignal
      qc_nucleosome_lines = "cells:5000";  // its default n = ncol(object) * 5000 lines of the fragment file
      qc_sample_key = "auto-capture";   // the R reference chain computes median + 3 MAD per capture
    } else if (qc_compat == "snapatac2") {
      // import_fragments, metrics.tsse and filter_cells of SnapATAC2 2.8.0 at the functions' own defaults.
      atac_sequences = "primary";       // chrom_sizes = snap.genome.hg38 (no default; the tutorial's value)
      atac_sequence_order = "bytes";    // the object holds the sequences in byte order of their names
      atac_import_min_fragments = 200;  // import_fragments(min_num_fragments = 200)
      qc_fragment_count = "nuclear";    // n_fragment: the lines outside the mitochondrial sequences
      qc_tsse = "snapatac2";            // metrics.tsse(exclude_chroms = ["chrM", "M"])
      min_atac_fragments = 1000;        // filter_cells(min_counts = 1000,
      min_tsse = 5;                     //   min_tsse = 5.0, max_counts = None, max_tsse = None)
      nucleosome_filter = false;        // the package has no nucleosome criterion
    } else if (qc_compat != "none") {
      fail("--qc-compat must be none, signac or snapatac2");
    }
    qc_sample_key = a.get("qc-sample-key", qc_sample_key);
    min_atac_fragments = a.get_double("min-atac-fragments", min_atac_fragments);
    min_tsse = a.get_double("min-tsse", min_tsse);
    if (a.has("max-nucleosome-signal")) {
      // none: the criterion is not applied (new value; a number is read as before).
      nucleosome_filter = a.get("max-nucleosome-signal", "") != "none";
      if (nucleosome_filter) max_nucleosome_signal = a.get_double("max-nucleosome-signal", max_nucleosome_signal);
    }
    atac_import_min_fragments = a.get_int("atac-import-min-fragments", atac_import_min_fragments);
    if (atac_import_min_fragments < 0) fail("--atac-import-min-fragments must be 0 (every cell is imported) or above");
    qc_fragment_count = a.get("qc-fragment-count", qc_fragment_count);
    qc_tsse = a.get("qc-tsse", qc_tsse);
    qc_nucleosome_signal = a.get("qc-nucleosome-signal", qc_nucleosome_signal);
    qc_nucleosome_lines = a.get("qc-nucleosome-lines", qc_nucleosome_lines);
    // The line limit is part of Signac's definition; with the suite's definition a value's limit does not apply.
    if (qc_nucleosome_signal != "signac" && !a.has("qc-nucleosome-lines")) qc_nucleosome_lines = "all";
    if (qc_nucleosome_lines != "all") {
      const bool per_cell = starts_with(qc_nucleosome_lines, "cells:");
      const std::string digits = per_cell ? qc_nucleosome_lines.substr(6) : qc_nucleosome_lines;
      char* end = nullptr;
      const long long value = std::strtoll(digits.c_str(), &end, 10);
      if (digits.empty() || end == digits.c_str() || *end || value < 1 || value > 4000000000000LL)
        fail("--qc-nucleosome-lines must be all, a whole number of lines above 0, or cells:M (M lines per input cell)");
      (per_cell ? qc_nucleosome_lines_per_cell : qc_nucleosome_lines_fixed) = value;
      if (qc_nucleosome_signal != "signac")
        fail("--qc-nucleosome-lines limits the lines Signac's nucleosome signal reads; it needs --qc-nucleosome-signal signac");
    }
    qc_conventions_given = a.has("qc-compat") || a.has("qc-fragment-count") || a.has("qc-tsse") ||
                           a.has("qc-nucleosome-signal") || a.has("qc-nucleosome-lines");
    doublet_compat = a.get("doublet-compat", "none");
    if (doublet_compat == "scrublet") {
      scrublet_options = scrublet_package_defaults();
      doublets = "scrublet"; doublet_action = "flag"; doublet_batch_mode = "pooled";
      doublet_min_sample_cells = 0; doublet_rate = .1; doublet_threshold = "minimum";
      scrublet_configured = true;
    } else if (doublet_compat == "doubletfinder") {
      doublets="doubletfinder";
      doublet_sample_key = "auto-capture";
    } else if (doublet_compat == "snapatac2") {
      // SnapATAC2 2.8.0's pp.scrublet and pp.filter_doublets at their defaults; the options are read below.
      doublets = "snapatac2"; doublet_modality = "atac"; doublet_batch_mode = "pooled";
    } else if (doublet_compat != "none") fail("--doublet-compat must be none, scrublet, doubletfinder or snapatac2");
    doublets = a.get("doublets", doublets);
    doublet_stage = a.get("doublet-stage", doublets == "iterative-xgb" || doublets == "doubletfinder" || (doublets == "scrublet" && doublet_compat == "scrublet") ? "pre-qc" : "post-qc");
    doublet_sample_key = a.get("doublet-sample-key", doublet_sample_key);
    doublet_calls = a.get("doublet-calls", "");
    doublet_runs = static_cast<int>(a.get_int("doublet-runs", doublet_runs));
    doublet_modality = a.get("doublet-modality", doublet_modality);
    doublet_action = a.get("doublet-action", doublet_action);
    {
      const std::string dr = a.get("doublet-rate", doublet_compat == "scrublet" || doublets == "snapatac2" ? "0.1" : "auto");
      if (dr == "auto") doublet_rate = -1.0;
      else {
        char* end = nullptr; doublet_rate = std::strtod(dr.c_str(), &end);
        if (end == dr.c_str() || *end || !std::isfinite(doublet_rate) || doublet_rate <= 0 || doublet_rate >= 1)
          fail("--doublet-rate must be auto or a finite rate strictly between 0 and 1");
      }
    }
    doublet_sim_ratio = a.get_double("doublet-sim-ratio", doublets == "iterative-xgb" ? 1 : doublet_sim_ratio);
    // A compatibility value sets single options; each of them can still be given.
    rna_compat = a.get("rna-compat", rna_compat);
    if (rna_compat == "seurat5") {
      // The functions' own defaults in Seurat 5.3.0, whatever this command's defaults are.
      rna_norm = "shifted-log";      // NormalizeData(normalization.method = "LogNormalize",
      rna_target_sum = 1e4;          //   scale.factor = 10000)
      rna_hvg = "vst";               // FindVariableFeatures(selection.method = "vst",
      rna_n_hvg = 2000;              //   nfeatures = 2000)
      rna_pca_clip = 10;             // ScaleData(scale.max = 10)
      rna_reduction = "pca";         // RunPCA(
      rna_n_pcs = 50;                //   npcs = 50)
      rna_hvg_fit = "interpolated";  // FindVariableFeatures: R's loess with its default surface
      rna_loess_arithmetic = "seurat5";
      rna_pca_center = false;        // RunPCA(approx = TRUE): the clipped matrix is not centred again
      rna_pca_start = "r";           // RunPCA: set.seed(seed.use), then irlba draws its start vector
      rna_pca_extra_work = 7;        // irlba's default: work = nv + 7
      rna_pca_precision = "double";  // NormalizeData's values are doubles; ScaleData and RunPCA read them
    } else if (rna_compat == "scanpy") {
      // The functions' own defaults in scanpy 1.11.5, whatever this command's defaults are.
      rna_gene_min_cells = 3;        // filter_genes(min_cells = 3): no default exists; the value of scanpy's tutorial
      rna_norm = "shifted-log";      // normalize_total(
      rna_target_median = true;      //   target_sum = None): the median of the cells' totals
      rna_norm_arith = "scanpy";     // and log1p(), in single precision
      rna_hvg = "seurat";            // highly_variable_genes(flavor = "seurat",
      rna_n_hvg = 0;                 //   n_top_genes = None,
      rna_hvg_min_mean = 0.0125;     //   min_mean = 0.0125,
      rna_hvg_max_mean = 3.0;        //   max_mean = 3,
      rna_hvg_min_disp = 0.5;        //   min_disp = 0.5)
      rna_sum_stripes = 1;           // one numba thread
      // Which steps exist follows scanpy's current tutorial (Preprocessing and clustering), which does not call
      // scale: pca reads the log-normalized values of the variable genes. scale() without a clip
      // (--rna-pca-scale yes) and with one (--rna-pca-clip 10, the legacy tutorial's call) are explicit options.
      rna_pca_scale = false;
      rna_pca_clip = 0;
      rna_reduction = "pca";         // pca(
      rna_n_pcs = 50;                //   n_comps = None: 50,
      rna_pca_center = true;         //   zero_center = True,
      rna_pca_solver = "exact";      //   svd_solver = None: "arpack", run to machine precision,
      rna_embedding_precision = "single";  // dtype = "float32")
    } else if (rna_compat != "none") {
      fail("--rna-compat must be none, seurat5 or scanpy");
    }
    rna_norm = a.get("rna-norm", rna_norm);
    if (a.has("rna-target-sum") && a.get("rna-target-sum", "") == "median") {
      rna_target_median = true;
    } else {
      if (a.has("rna-target-sum")) rna_target_median = false;  // a number given beside the value replaces the median
      rna_target_sum = a.get_double("rna-target-sum", rna_target_sum);
    }
    rna_norm_arith = a.get("rna-norm-arith", rna_norm_arith);
    rna_gene_min_cells = a.get_int("rna-gene-min-cells", rna_gene_min_cells);
    rna_hvg_min_mean = a.get_double("rna-hvg-min-mean", rna_hvg_min_mean);
    rna_hvg_max_mean = a.get_double("rna-hvg-max-mean", rna_hvg_max_mean);
    rna_hvg_min_disp = a.get_double("rna-hvg-min-disp", rna_hvg_min_disp);
    rna_sum_stripes = static_cast<int>(a.get_int("rna-sum-stripes", rna_sum_stripes));
    rna_pca_scale = a.get_bool("rna-pca-scale", rna_pca_scale);
    rna_pca_solver = a.get("rna-pca-solver", rna_pca_solver);
    rna_embedding_precision = a.get("rna-embedding-precision", rna_embedding_precision);
    rna_hvg = a.get("rna-hvg", rna_hvg);
    rna_n_hvg = a.get_int("rna-n-hvg", rna_n_hvg);
    // The value's 0 (the cut-offs decide) is the default flavour's: flavor = "seurat_v3" takes 2,000 genes when
    // n_top_genes is left out, and so does another selection given beside the value.
    if (rna_hvg != "seurat" && rna_compat == "scanpy" && !a.has("rna-n-hvg")) rna_n_hvg = 2000;
    rna_scanpy_options_given =
        rna_compat == "scanpy" || rna_target_median || rna_hvg == "seurat" || rna_hvg == "seurat-v3" ||
        a.has("rna-norm-arith") || a.has("rna-gene-min-cells") || a.has("rna-hvg-min-mean") || a.has("rna-hvg-max-mean") ||
        a.has("rna-hvg-min-disp") || a.has("rna-sum-stripes") || a.has("rna-pca-scale") || a.has("rna-pca-solver") ||
        a.has("rna-embedding-precision");
    rna_reduction = a.get("rna-reduction", rna_reduction);
    rna_n_pcs = static_cast<int>(a.get_int("rna-n-pcs", rna_n_pcs));
    rna_pca_clip = a.get_double("rna-pca-clip", rna_pca_clip);
    rna_hvg_fit = a.get("rna-hvg-fit", rna_hvg_fit);
    rna_loess_arithmetic = a.get("rna-loess-arithmetic", rna_loess_arithmetic);
    rna_loess_arithmetic_given = a.has("rna-loess-arithmetic");
    rna_pca_center = a.get_bool("rna-pca-center", rna_pca_center);
    rna_pca_start = a.get("rna-pca-start", rna_pca_start);
    rna_pca_precision = a.get("rna-pca-precision", rna_pca_precision);
    if (a.has("rna-pca-extra-work")) {
      const std::string w = a.get("rna-pca-extra-work", "auto");
      if (w == "auto") rna_pca_extra_work = 0;
      else {
        char* end = nullptr;
        const long value = std::strtol(w.c_str(), &end, 10);
        if (end == w.c_str() || *end || value < 1 || value > 100000) fail("--rna-pca-extra-work must be auto or a whole number above 0");
        rna_pca_extra_work = static_cast<int>(value);
      }
    }
    rna_conventions_given = a.has("rna-compat") || a.has("rna-hvg-fit") || rna_loess_arithmetic_given || a.has("rna-pca-center") ||
                            a.has("rna-pca-start") || a.has("rna-pca-extra-work") || a.has("rna-pca-precision");
    tile_matrix = a.get("tile-matrix", tile_matrix);
    tile_size = a.get_int("tile-size", tile_size);
    tile_counting = a.get("tile-counting", tile_counting);
    // A compatibility value sets single options; each of them can still be given.
    peak_compat = a.get("peak-compat", peak_compat);
    if (peak_compat == "signac") {
      // CallPeaks at its defaults (group.by = NULL, effective.genome.size = 2.7e9, additional.args = NULL),
      // FeatureMatrix, and GeneActivity at its defaults, in Signac 1.15.0.
      peak_calling = "all-fragments";  // one MACS call on the assay's fragment file, every barcode
      peak_gsize = "2700000000";       // -g 2.7e9
      peak_qvalue = 0.05;              // no threshold argument: MACS's own, q 0.05
      peak_pileup = "shifted-tag";
      peak_merge = "union";
      peak_matrix_order = "signac"; // CallPeaks rows, also the positional seeds of chromVAR
      peak_mito_fragments = "include";
      peak_min_length = 0;
      peak_max_gap = 0;
      peak_counting = "fragment";  // FeatureMatrix: every peak a fragment overlaps
      gene_activity = "gene-body-promoter";
      gene_activity_upstream = 2000;       // extend.upstream = 2000
      gene_activity_downstream = 0;        // extend.downstream = 0
      gene_activity_max_width = 500000;    // max.width = 5e5
      gene_activity_counting = "fragment"; // GeneActivity counts with FeatureMatrix
      gene_types = {"protein_coding"};     // biotypes = "protein_coding"
    } else if (peak_compat == "snapatac2") {
      // tl.macs3(groupby = the ATAC clusters), tl.merge_peaks, pp.make_peak_matrix and pp.make_gene_matrix of
      // SnapATAC2 2.8.0 at the functions' own defaults.
      atac_sequences = "primary";       // the object's sequences (chrom_sizes = snap.genome.hg38),
      atac_sequence_order = "bytes";    //   in byte order: the order of the tags and of the merged rows
      peak_calling = "cluster";         // macs3(groupby = ...): one call per group
      peak_groups = "atac-leiden";      //   the tutorial's groups: the clusters of tl.leiden
      peak_pileup = "shifted-tag";      // shift = -100, extsize = 200
      peak_tag_ends = "both";           // both ends of every fragment are tags
      peak_keep_dup = "all";            // no duplicate filter
      peak_call_summits = true;         // one row per sub-peak summit
      peak_min_fold = 1.0;              // filter_fc(fc_low = 1.0)
      peak_qvalue = 0.05;               // qvalue = 0.05
      peak_gsize = "table";             // the sum of the object's sequence lengths
      peak_min_length = 200;            // min_len = None: the extension size
      peak_max_gap = 30;                // the maximum gap of the call
      peak_mito_fragments = "include";  // every fragment of the group's cells
      peak_merge = "snapatac2";         // merge_peaks(
      peak_half_width = 250;            //   half_width = 250)
      peak_matrix_order = "merge";      // make_peak_matrix(use_rep = the merged peaks): columns in their row order
      peak_counting = "paired-insertion";  // counting_strategy = "paired-insertion"
      gene_activity = "snapatac2";         // make_gene_matrix(id_type = "gene",
      gene_activity_upstream = 2000;       //   upstream = 2000,
      gene_activity_downstream = 0;        //   downstream = 0, include_gene_body = True,
      gene_activity_counting = "paired-insertion";  // counting_strategy = "paired-insertion")
      gene_activity_max_width = 0;
      gene_types.clear();                  // every transcript record, whatever its gene type
    } else if (peak_compat != "none") {
      fail("--peak-compat must be none, signac or snapatac2");
    }
    if (a.has("gene-types")) {
      gene_types = a.get_list("gene-types");
      if (gene_types.size() == 1 && gene_types[0] == "all") gene_types.clear();
    }
    gene_activity = a.get("gene-activity", gene_activity);
    gene_activity_upstream = a.get_int("gene-activity-upstream", gene_activity_upstream);
    gene_activity_downstream = a.get_int("gene-activity-downstream", gene_activity_downstream);
    if (a.has("gene-activity-max-width")) {
      const std::string w = a.get("gene-activity-max-width", "none");
      if (w == "none") gene_activity_max_width = 0;
      else {
        char* end = nullptr;
        const long long value = std::strtoll(w.c_str(), &end, 10);
        if (end == w.c_str() || *end || value < 1) fail("--gene-activity-max-width must be none or a whole number of bases above 0");
        gene_activity_max_width = value;
      }
    }
    gene_activity_counting = a.get("gene-activity-counting", gene_activity_counting);
    gene_activity_min_cells = a.get_int("gene-activity-min-cells", gene_activity_min_cells);
    if (gene_activity_min_cells < 0) fail("--gene-activity-min-cells must be 0 or above");
    gene_activity_norm = a.get("gene-activity-norm", gene_activity_norm);
    if (gene_activity_norm != "suite" && gene_activity_norm != "scanpy") fail("--gene-activity-norm must be suite or scanpy");
    if (a.get("gene-activity-target-sum", "10000") == "median") {
      gene_activity_target_median = true;
      if (gene_activity_norm != "scanpy")
        fail("--gene-activity-target-sum median is normalize_total's default target: it needs --gene-activity-norm scanpy");
    } else {
      gene_activity_target_sum = a.get_double("gene-activity-target-sum", gene_activity_target_sum);
      if (!std::isfinite(gene_activity_target_sum) || !(gene_activity_target_sum > 0))
        fail("--gene-activity-target-sum must be median or a number above 0");
    }
    gene_activity_norm_given = a.has("gene-activity-min-cells") || a.has("gene-activity-norm") || a.has("gene-activity-target-sum");
    gene_activity_conventions_given = peak_compat == "signac" || a.has("gene-activity-max-width") ||
                                      a.has("gene-activity-counting");
    peak_pileup = a.get("peak-pileup", peak_pileup);
    peak_merge = a.get("peak-merge", peak_merge);
    peak_mito_fragments = a.get("peak-mito-fragments", peak_mito_fragments);
    peak_calling = a.get("peak-calling", peak_calling);
    peak_groups = a.get("peak-groups", peak_groups);
    peak_tag_ends = a.get("peak-tag-ends", peak_tag_ends);
    peak_keep_dup = a.get("peak-keep-dup", peak_keep_dup);
    peak_call_summits = a.get_bool("peak-call-summits", peak_call_summits);
    peak_min_fold = a.get_double("peak-min-fold", peak_min_fold);
    peak_matrix_order = a.get("peak-matrix-order", peak_matrix_order);
    peak_pvalue = a.get_double("peak-pvalue", peak_pvalue);
    // A P threshold given beside the value replaces the q threshold the value sets.
    if (peak_compat != "none" && a.has("peak-pvalue") && !a.has("peak-qvalue")) peak_qvalue = 0;
    peak_qvalue = a.get_double("peak-qvalue", peak_qvalue);
    peak_min_length = a.get_int("peak-min-length", peak_min_length);
    peak_max_gap = a.get_int("peak-max-gap", peak_max_gap);
    peak_gsize = a.get("peak-gsize", peak_gsize);
    peak_fragment_weight = a.get("peak-fragment-weight", peak_fragment_weight);
    peak_half_width = a.get_int("peak-half-width", peak_half_width);
    peak_rank = a.get("peak-rank", peak_rank);
    peak_min_cells = a.get_int("peak-min-cells", peak_min_cells);
    peak_counting = a.get("peak-counting", peak_counting);
    // A compatibility value sets single options; each of them can still be given.
    atac_compat = a.get("atac-compat", atac_compat);
    if (atac_compat == "signac") {
      // The functions' own defaults in Signac 1.15.0, whatever this command's defaults are.
      atac_norm = "log-tfidf";             // RunTFIDF(method = 1,
      atac_scale_factor = 1e4;             //   scale.factor = 1e4)
      atac_features = "count-percentile";  // FindTopFeatures(min.cutoff = "q5"): percentile above 0.05
      atac_feature_value = 0.05;
      atac_reduction = "lsi";              // RunSVD(
      atac_n_comps = 50;                   //   n = 50)
      atac_lsi_drop_first = 1;             // dims 2:n for the neighbours and the joint step (no default; the vignette's)
      atac_lsi_start = "r";                // irlba draws its start vector from R's generator
      atac_lsi_precision = "double";       // RunTFIDF's values are doubles
    } else if (atac_compat == "snapatac2") {
      // add_tile_matrix, select_features, tl.spectral, pp.knn and tl.leiden of SnapATAC2 2.8.0 at the functions'
      // own defaults, whatever this command's defaults are.
      atac_sequences = "primary";          // the object's sequences (chrom_sizes = snap.genome.hg38),
      atac_sequence_order = "bytes";       //   in byte order: the order of the tiles
      tile_matrix = a.get("tile-matrix", "yes");                    // add_tile_matrix(
      tile_size = a.get_int("tile-size", 500);                      //   bin_size = 500,
      tile_counting = a.get("tile-counting", "paired-insertion");   //   counting_strategy = "paired-insertion")
      atac_reduction_input = "tiles";      // the reduction reads the tile matrix
      atac_features = "snapatac2";         // select_features(
      atac_feature_value = 500000;         //   n_features = 500000, both quantiles 0.005)
      atac_reduction = "spectral-arpack";  // tl.spectral(
      atac_n_comps = 30;                   //   n_comps = 30, weighted_by_sd = True)
      // pp.knn and tl.leiden: the ATAC modality's own neighbours and Leiden call, set where the run's are
      // known (snapatac2_cluster_call below).
    } else if (atac_compat != "none") {
      fail("--atac-compat must be none, signac or snapatac2");
    }
    atac_reduction_input = a.get("atac-reduction-input", atac_reduction_input);
    atac_norm = a.get("atac-norm", atac_norm);
    atac_scale_factor = a.get_double("atac-scale-factor", atac_scale_factor);
    atac_features = a.get("atac-features", atac_features);
    atac_feature_value = a.get_double("atac-feature-value", atac_feature_value);
    atac_reduction = a.get("atac-reduction", atac_reduction);
    atac_n_comps = static_cast<int>(a.get_int("atac-n-comps", atac_n_comps));
    lsi_depth_cor_max = a.get_double("lsi-depth-cor-max", lsi_depth_cor_max);
    if (atac_compat == "signac") atac_lsi_extra_work = 2 * atac_n_comps;  // RunSVD: irlba.work = n * 3
    if (a.has("atac-lsi-extra-work")) {
      const std::string w = a.get("atac-lsi-extra-work", "auto");
      if (w == "auto") atac_lsi_extra_work = 0;
      else {
        char* end = nullptr;
        const long value = std::strtol(w.c_str(), &end, 10);
        if (end == w.c_str() || *end || value < 1 || value > 100000) fail("--atac-lsi-extra-work must be auto or a whole number above 0");
        atac_lsi_extra_work = static_cast<int>(value);
      }
    }
    if (a.has("atac-lsi-drop-first")) {
      const std::string w = a.get("atac-lsi-drop-first", "rule");
      if (w == "rule") atac_lsi_drop_first = -1;
      else {
        char* end = nullptr;
        const long value = std::strtol(w.c_str(), &end, 10);
        if (end == w.c_str() || *end || value < 0 || value >= atac_n_comps)
          fail("--atac-lsi-drop-first must be rule or a whole number from 0 to --atac-n-comps - 1");
        atac_lsi_drop_first = static_cast<int>(value);
      }
    }
    if (atac_lsi_drop_first >= atac_n_comps)
      fail("--atac-lsi-drop-first (1 with --atac-compat signac) must be below --atac-n-comps");
    atac_lsi_drop_first_given = a.has("atac-lsi-drop-first") || atac_compat == "signac";
    atac_lsi_start = a.get("atac-lsi-start", atac_lsi_start);
    atac_lsi_precision = a.get("atac-lsi-precision", atac_lsi_precision);
    atac_conventions_given = a.has("atac-compat") || a.has("atac-lsi-extra-work") || a.has("atac-lsi-start") ||
                             a.has("atac-lsi-precision");
    // A compatibility value sets single options; each of them can still be given.
    cluster_compat = a.get("cluster-compat", cluster_compat);
    if (cluster_compat == "seurat5") {
      // The functions' own defaults in Seurat 5.3.0, the algorithm apart (Leiden, where the default is Louvain).
      knn_k = 19;         // FindNeighbors(k.param = 20): the cell and 19 others
      neighbor_dims = 10; // FindNeighbors(dims = 1:10) on the RNA and on the protein embedding
      resolution = 0.8;   // FindClusters(resolution = 0.8)
      graph = "snn";
      cluster = "leiden";
      cluster_weights = "unit";
      cluster_self_loops = true;
      cluster_singletons = "merge";
      cluster_singleton_ties = "r";  // GroupSingletons: set.seed(1), then sample() among the tied clusters
      knn_method = "annoy";  // nn.method = "annoy", n.trees = 50, search.k = -1
      annoy_trees = 50;
      annoy_search_k = 0;
      leiden_engine = "seurat5";
    } else if (cluster_compat == "scanpy") {
      // neighbors() and leiden() at their defaults in scanpy 1.11.5.
      knn_k = 14;                        // n_neighbors = 15: the cell and 14 others
      neighbor_dims = 0;                 // n_pcs = None: every column of X_pca
      knn_method = "scanpy";             // exact below 8,192 cells, pynndescent from there (random_state = --seed)
      pynndescent_trees = 0;             // scanpy's numbers of trees and iterations
      pynndescent_iters = 0;
      pynndescent_threads = 1;           // scanpy.settings.n_jobs
      graph = "fuzzy";                   // method = "umap"
      graph_fuzzy_arith = "umap-learn";  // umap-learn's fuzzy_simplicial_set
      // leiden(resolution = 1, random_state = --seed, use_weights = True, n_iterations = -1, flavor = "leidenalg")
      cluster = "leiden";
      resolution = 1.0;
      leiden_engine = "leidenalg";       // leidenalg 0.12.0 as scanpy calls it
      leiden_iterations = -1;            // n_iterations = -1: until an iteration moves no cell
      cluster_weights = "graph";         // use_weights = True
      cluster_self_loops = false;        // connectivities has no diagonal
      cluster_singletons = "keep";       // scanpy keeps the library's clusters and its numbers
    } else if (cluster_compat != "none") {
      fail("--cluster-compat must be none, seurat5 or scanpy");
    }
    joint_compat = a.get("joint-compat", joint_compat);
    if (joint_compat == "seurat5") {
      joint = "wnn";
      wnn_k = 20;         // FindMultiModalNeighbors(k.nn = 20,
      wnn_k_range = 200;  //   knn.range = 200)
      wnn_bandwidth = "snn-far";
      wnn_scores = "pairwise";
      wnn_k_counts_self = true;
      wnn_graph = "snn";
      knn_method = "annoy";  // both searches of FindMultiModalNeighbors: annoy, 50 trees, search.k = -1
      annoy_trees = 50;
      annoy_search_k = 0;
    } else if (joint_compat == "snapatac2") {
      // tl.multi_spectral, pp.knn and tl.leiden of SnapATAC2 2.8.0 at the functions' own defaults.
      joint = "multi-spectral";    // multi_spectral(
      joint_n_comps = 30;          //   n_comps = 30, weights = None, weighted_by_sd = True)
      // Its RNA input has no default: the values of the package's tutorial, which the reference chain takes.
      joint_rna_n_hvg = 3000;      // highly_variable_genes(flavor = "seurat_v3", n_top_genes = 3000)
      joint_rna_target_sum = 1e4;  // normalize_total(target_sum = 1e4), log1p
      // pp.knn and tl.leiden on the joint embedding: snapatac2_cluster_call below.
    } else if (joint_compat != "none") {
      fail("--joint-compat must be none, seurat5 or snapatac2");
    }
    joint_n_comps = static_cast<int>(a.get_int("joint-n-comps", joint_n_comps));
    joint_rna_n_hvg = a.get_int("joint-rna-n-hvg", joint_rna_n_hvg);
    joint_rna_target_sum = a.get_double("joint-rna-target-sum", joint_rna_target_sum);
    cluster_weights = a.get("cluster-weights", cluster_weights);
    cluster_self_loops = a.get_bool("cluster-self-loops", cluster_self_loops);
    cluster_singletons = a.get("cluster-singletons", cluster_singletons);
    cluster_singleton_ties = a.get("cluster-singleton-ties", cluster_singleton_ties);
    wnn_bandwidth = a.get("wnn-bandwidth", wnn_bandwidth);
    wnn_scores = a.get("wnn-scores", wnn_scores);
    wnn_k_counts_self = a.get_bool("wnn-k-counts-self", wnn_k_counts_self);
    wnn_graph = a.get("wnn-graph", wnn_graph);
    cluster_conventions_given = a.has("cluster-compat") || a.has("cluster-weights") || a.has("cluster-self-loops") ||
                                a.has("cluster-singletons") || a.has("cluster-singleton-ties") || a.has("leiden-engine");
    joint_conventions_given = a.has("joint-compat") || a.has("wnn-bandwidth") || a.has("wnn-scores") ||
                              a.has("wnn-k-counts-self") || a.has("wnn-graph");
    if (a.has("neighbor-dims")) {
      const std::string w = a.get("neighbor-dims", "all");
      if (w == "all") neighbor_dims = 0;
      else {
        char* end = nullptr;
        const long value = std::strtol(w.c_str(), &end, 10);
        if (end == w.c_str() || *end || value < 1 || value > 100000) fail("--neighbor-dims must be all or a whole number above 0");
        neighbor_dims = static_cast<int>(value);
      }
    }
    neighbor_dims_given = a.has("neighbor-dims") || cluster_compat == "seurat5" || cluster_compat == "scanpy";
    joint = a.get("joint", joint);
    wnn_k = static_cast<int>(a.get_int("wnn-k", wnn_k));
    wnn_k_range = static_cast<int>(a.get_int("wnn-k-range", wnn_k_range));
    knn_method = a.get("knn-method", knn_method);
    annoy_trees = a.get_int("annoy-trees", annoy_trees);
    annoy_search_k = a.get_int("annoy-search-k", annoy_search_k);
    annoy_options_given = a.has("annoy-trees") || a.has("annoy-search-k");
    {
      auto count_or_auto = [&](const char* key, int current) {
        if (!a.has(key)) return current;
        const std::string w = a.get(key, "auto");
        if (w == "auto") return 0;
        char* end = nullptr;
        const long value = std::strtol(w.c_str(), &end, 10);
        if (end == w.c_str() || *end || value < 1 || value > 100000)
          fail(std::string("--") + key + " must be auto or a whole number above 0");
        return static_cast<int>(value);
      };
      pynndescent_trees = count_or_auto("pynndescent-trees", pynndescent_trees);
      pynndescent_iters = count_or_auto("pynndescent-iters", pynndescent_iters);
      pynndescent_threads = static_cast<int>(a.get_int("pynndescent-threads", pynndescent_threads));
      pynndescent_options_given = a.has("pynndescent-trees") || a.has("pynndescent-iters") || a.has("pynndescent-threads");
    }
    graph_fuzzy_arith = a.get("graph-fuzzy-arith", graph_fuzzy_arith);
    knn_k = static_cast<int>(a.get_int("knn-k", knn_k));
    graph = a.get("graph", graph);
    cluster = a.get("cluster", cluster);
    resolution = a.get_double("resolution", resolution);
    kmeans_k = static_cast<int>(a.get_int("kmeans-k", kmeans_k));
    cluster_parallel = a.get_bool("cluster-parallel", false);
    leiden_rounds = a.get("leiden-rounds", leiden_rounds);
    leiden_engine = a.get("leiden-engine", leiden_engine);
    if (a.has("leiden-iterations")) {
      const std::string w = a.get("leiden-iterations", "until-stable");
      if (w == "until-stable") leiden_iterations = -1;
      else {
        char* end = nullptr;
        const long value = std::strtol(w.c_str(), &end, 10);
        if (end == w.c_str() || *end || value < 1 || value > 1000000)
          fail("--leiden-iterations must be until-stable or a whole number above 0");
        leiden_iterations = static_cast<int>(value);
      }
    }
    leiden_generator = a.get("leiden-generator", leiden_generator);
    leiden_numbering = a.get("leiden-numbering", leiden_numbering);
    leiden_min_cluster_size = a.get_int("leiden-min-cluster-size", leiden_min_cluster_size);
    {
      // The options of the Python packages' engines are read by those engines only.
      const bool python_engine = leiden_engine == "leidenalg" || leiden_engine == "igraph";
      if (a.has("leiden-iterations") && !python_engine)
        fail("--leiden-iterations is the n_iterations of --leiden-engine leidenalg and igraph (reference and seurat5 run 10 "
             "iterations, gve reads --leiden-rounds)");
      for (const char* key : {"leiden-generator", "leiden-numbering", "leiden-min-cluster-size"})
        if (a.has(key) && leiden_engine != "igraph") fail(std::string("--") + key + " needs --leiden-engine igraph");
    }
    {
      // The ATAC modality's and the joint embedding's own neighbours and Leiden call: the run's, then what a value
      // sets (pp.knn and tl.leiden of SnapATAC2 2.8.0 at their defaults), then the options given with the prefix.
      run_call_ = run_call();
      auto own_call = [&](const std::string& prefix, bool snapatac2_cluster_call) {
        ClusterCall c = run_call_;
        if (snapatac2_cluster_call) {
          c.knn_k = 50;                   // pp.knn(n_neighbors = 50,
          c.knn_method = "snapatac2";     //   method = "kdtree"): the exact search on the double-precision embedding
          c.graph = "distances";          // tl.leiden reads the neighbour matrix: one edge per stored distance above 0
          c.leiden_engine = "igraph";     // tl.leiden(use_leidenalg = False, objective_function = "modularity",
          c.leiden_iterations = -1;       //   n_iterations = -1,
          c.cluster_weights = "unit";     //   weighted = False,
          c.leiden_generator = "python";  //   random_state = --seed: Python's random module,
          c.leiden_numbering = "size";    //   clusters numbered by decreasing size,
          c.leiden_min_cluster_size = 5;  //   min_cluster_size = 5)
          c.own = true;
        }
        auto key = [&](const char* k) { return prefix + "-" + k; };
        auto given = [&](const char* k) {
          if (!a.has(key(k))) return false;
          c.own = true;
          return true;
        };
        if (given("knn-k")) c.knn_k = static_cast<int>(a.get_int(key("knn-k"), c.knn_k));
        if (given("knn-method")) c.knn_method = a.get(key("knn-method"), c.knn_method);
        if (given("graph")) c.graph = a.get(key("graph"), c.graph);
        if (given("leiden-engine")) c.leiden_engine = a.get(key("leiden-engine"), c.leiden_engine);
        if (given("cluster-weights")) c.cluster_weights = a.get(key("cluster-weights"), c.cluster_weights);
        if (given("leiden-iterations")) {
          const std::string w = a.get(key("leiden-iterations"), "until-stable");
          if (w == "until-stable") c.leiden_iterations = -1;
          else {
            char* end = nullptr;
            const long value = std::strtol(w.c_str(), &end, 10);
            if (end == w.c_str() || *end || value < 1 || value > 1000000)
              fail("--" + key("leiden-iterations") + " must be until-stable or a whole number above 0");
            c.leiden_iterations = static_cast<int>(value);
          }
        }
        if (given("leiden-generator")) c.leiden_generator = a.get(key("leiden-generator"), c.leiden_generator);
        if (given("leiden-numbering")) c.leiden_numbering = a.get(key("leiden-numbering"), c.leiden_numbering);
        if (given("leiden-min-cluster-size"))
          c.leiden_min_cluster_size = a.get_int(key("leiden-min-cluster-size"), c.leiden_min_cluster_size);
        if (!c.own) return c;
        // The same rules as for the run's own options.
        const std::string o = "--" + prefix + "-";
        auto one = [&](const std::string& v, std::initializer_list<const char*> ok, const char* k) {
          for (auto* x : ok)
            if (v == x) return;
          fail("invalid value for " + o + k + ": " + v);
        };
        one(c.knn_method, {"auto", "exact", "hnsw", "annoy", "scanpy", "snapatac2"}, "knn-method");
        one(c.graph, {"fuzzy", "snn", "knn", "distances"}, "graph");
        one(c.leiden_engine, {"gve", "reference", "seurat5", "leidenalg", "igraph"}, "leiden-engine");
        one(c.cluster_weights, {"graph", "unit"}, "cluster-weights");
        one(c.leiden_generator, {"numpy", "python"}, "leiden-generator");
        one(c.leiden_numbering, {"library", "size"}, "leiden-numbering");
        if (c.knn_k < 1) fail(o + "knn-k must be above 0");
        const bool python_engine = c.leiden_engine == "leidenalg" || c.leiden_engine == "igraph";
        if (a.has(key("leiden-iterations")) && !python_engine)
          fail(o + "leiden-iterations is the n_iterations of the engines leidenalg and igraph");
        for (const char* k : {"leiden-generator", "leiden-numbering", "leiden-min-cluster-size"})
          if (a.has(key(k)) && c.leiden_engine != "igraph") fail(o + k + " needs " + o + "leiden-engine igraph");
        if (c.leiden_min_cluster_size < 0 || c.leiden_min_cluster_size > 2147483647LL)
          fail(o + "leiden-min-cluster-size must be 0 or a whole number above 0");
        if (c.leiden_engine != "gve" && cluster_parallel) fail("--cluster-parallel yes needs the engine gve for every clustering");
        if (c.graph == "distances" && cluster != "none" && cluster != "kmeans" &&
            (cluster != "leiden" || c.leiden_engine != "igraph" || c.cluster_weights != "unit"))
          fail(o + "graph distances is the neighbour matrix as SnapATAC2's leiden() reads it, which is not symmetric: it "
               "needs --cluster leiden with " + o + "leiden-engine igraph and " + o + "cluster-weights unit");
        return c;
      };
      atac_call = own_call("atac", atac_compat == "snapatac2");
      joint_call = own_call("joint", joint_compat == "snapatac2");
    }
    umap = a.get_bool("umap", true);
    umap_min_dist = a.get_double("umap-min-dist", umap_min_dist);
    protein_raw_mex = a.get("protein-raw-mex", "");
    protein_feature_type = a.get("protein-feature-type", protein_feature_type);
    protein_features = a.get("protein-features", "");
    protein_norm = a.get("protein-norm", protein_raw_mex.empty() ? "clr" : "dsb");
    protein_isotypes = a.get("protein-isotypes", protein_isotypes);
    {
      auto r = a.get_list("dsb-empty-log10");
      if (r.size() == 2) {
        dsb_empty_lo = std::strtod(r[0].c_str(), nullptr);
        dsb_empty_hi = std::strtod(r[1].c_str(), nullptr);
      } else if (!r.empty()) {
        fail("--dsb-empty-log10 expects LO,HI");
      }
    }
    // A compatibility value sets single options; each of them can still be given.
    protein_compat = a.get("protein-compat", protein_compat);
    if (protein_compat == "dsb") {
      dsb_technical_scale = true;    // prcomp(t(noise_matrix), scale = TRUE)
      dsb_background = "mclust";     // Mclust(x, G = 2)$parameters$mean[1]
      dsb_empty_droplets = "not-kept";  // the chain's background: barcodes that are not cells after its QC
      dsb_input_background = true;
      protein_pca_start = "r";       // RunPCA: set.seed(seed.use), then irlba draws its start vector
      protein_pca_extra_work = 7;    // irlba's default: work = nv + 7
      // Seurat 5.3.0's own defaults for the two steps after the normalization.
      protein_pca_scale = true;      // ScaleData(do.scale = TRUE, do.center = TRUE,
      protein_pca_clip = 10;         //   scale.max = 10)
      protein_n_pcs = 50;            // RunPCA(npcs = 50), bounded by the number of proteins less one
    } else if (protein_compat != "none") {
      fail("--protein-compat must be none or dsb");
    }
    protein_n_pcs = static_cast<int>(a.get_int("protein-n-pcs", protein_n_pcs));
    protein_pca_scale = a.get_bool("protein-pca-scale", protein_pca_scale);
    protein_pca_clip = a.get_double("protein-pca-clip", protein_pca_clip);
    if (!std::isfinite(protein_pca_clip) || protein_pca_clip < 0) fail("--protein-pca-clip must be 0 (no clipping) or above");
    // The clip is of z-scores: with --protein-pca-scale no given beside the value, the value's clip does not apply.
    if (!protein_pca_scale && !a.has("protein-pca-clip")) protein_pca_clip = 0;
    if (protein_pca_clip > 0 && !protein_pca_scale)
      fail("--protein-pca-clip clips z-scores; it needs --protein-pca-scale yes");
    protein_scaling_given = protein_compat == "dsb" || a.has("protein-pca-scale") || a.has("protein-pca-clip");
    dsb_technical_scale = a.get_bool("dsb-technical-scale", dsb_technical_scale);
    dsb_background = a.get("dsb-background", dsb_background);
    dsb_empty_droplets = a.get("dsb-empty-droplets", dsb_empty_droplets);
    dsb_input_background = a.get_bool("dsb-input-background", dsb_input_background);
    protein_pca_start = a.get("protein-pca-start", protein_pca_start);
    if (a.has("protein-pca-extra-work")) {
      const std::string w = a.get("protein-pca-extra-work", "auto");
      if (w == "auto") protein_pca_extra_work = 0;
      else {
        char* end = nullptr;
        const long value = std::strtol(w.c_str(), &end, 10);
        if (end == w.c_str() || *end || value < 1 || value > 100000) fail("--protein-pca-extra-work must be auto or a whole number above 0");
        protein_pca_extra_work = static_cast<int>(value);
      }
    }
    protein_conventions_given = a.has("protein-compat") || a.has("dsb-technical-scale") || a.has("dsb-background") ||
                                a.has("dsb-empty-droplets") ||
                                a.has("protein-pca-start") || a.has("protein-pca-extra-work");
    samples = a.get("samples", "");
    input_h5mu = a.get("input-h5mu", "");
    input_h5ad = a.get("input-h5ad", "");
    input_rds = a.get("input-rds", "");
    rds_assays = a.get_list("rds-assays");
    rds_modality_names = a.get_list("rds-modality-names");
    rna_mod = a.get("rna-mod", rna_mod);
    atac_mod = a.get("atac-mod", atac_mod);
    protein_mod = a.get("protein-mod", protein_mod);
    atac_feature_type = a.get("atac-feature-type", atac_feature_type);
    doublet_threshold = a.get("doublet-threshold", doublet_threshold);
    for (const auto* key : {"doublet-gene-selection", "doublet-gene-filter", "doublet-min-counts", "doublet-min-cells",
         "doublet-vscore-percentile", "doublet-n-features", "doublet-normalization-total", "doublet-log-transform",
         "doublet-mean-center", "doublet-normalize-variance", "doublet-variance-ddof", "doublet-n-comps", "doublet-neighbors",
         "doublet-neighbor-rounding", "doublet-simulation-rounding", "doublet-umi-subsampling", "doublet-rate-stdev",
         "doublet-threshold-fallback", "doublet-batch-mode", "doublet-min-sample-cells"})
      if (a.has(key)) scrublet_configured = true;
    auto& so = scrublet_options;
    auto doublet_integer = [&](const char* key, int fallback) {
      const auto value = a.get_int(key, fallback);
      if (value < std::numeric_limits<int>::min() || value > std::numeric_limits<int>::max())
        fail(std::string("--") + key + " is out of range");
      return static_cast<int>(value);
    };
    so.gene_selection = a.get("doublet-gene-selection", so.gene_selection);
    so.gene_filter = a.get("doublet-gene-filter", so.gene_filter);
    so.min_counts = a.get_double("doublet-min-counts", so.min_counts);
    so.min_cells = doublet_integer("doublet-min-cells", so.min_cells);
    so.variability_percentile = a.get_double("doublet-vscore-percentile", so.variability_percentile);
    so.score.n_features = a.get_int("doublet-n-features", so.score.n_features);
    so.normalization_total = a.get_double("doublet-normalization-total", so.normalization_total);
    so.log_transform = a.get_bool("doublet-log-transform", so.log_transform);
    so.mean_center = a.get_bool("doublet-mean-center", so.mean_center);
    so.normalize_variance = a.get_bool("doublet-normalize-variance", so.normalize_variance);
    so.variance_ddof = doublet_integer("doublet-variance-ddof", so.variance_ddof);
    so.score.n_comps = doublet_integer("doublet-n-comps", so.score.n_comps);
    const auto neighbors = a.get("doublet-neighbors", "auto");
    so.score.n_neighbors = neighbors == "auto" ? -1 : doublet_integer("doublet-neighbors", -1);
    so.neighbor_rounding = a.get("doublet-neighbor-rounding", so.neighbor_rounding);
    so.simulation_rounding = a.get("doublet-simulation-rounding", so.simulation_rounding);
    so.umi_subsampling = a.get_double("doublet-umi-subsampling", so.umi_subsampling);
    so.stdev_doublet_rate = a.get_double("doublet-rate-stdev", so.stdev_doublet_rate);
    so.threshold_fallback = a.get("doublet-threshold-fallback", so.threshold_fallback);
    so.score.sim_doublet_ratio = doublet_sim_ratio;
    so.score.expected_doublet_rate = doublet_rate > 0 ? doublet_rate : .1;
    so.score.threshold = doublet_threshold; so.score.seed = seed; so.score.threads = threads;
    doublet_batch_mode = a.get("doublet-batch-mode", doublets == "snapatac2" ? std::string("pooled") : doublet_batch_mode);
    doublet_min_sample_cells = doublet_integer("doublet-min-sample-cells", doublet_min_sample_cells);
    if (doublets == "snapatac2") {
      // pp.scrublet(features = "selected", n_comps = 15, sim_doublet_ratio = 2.0, expected_doublet_rate = 0.1,
      // n_neighbors = None, use_approx_neighbors = False, random_state = --seed) and
      // pp.filter_doublets(probability_threshold = 0.5, score_threshold = None) of SnapATAC2 2.8.0. The caller's
      // parameters default to the functions', with or without the compatibility value.
      scrublet_configured = false;
      auto& o = snapatac2_doublets;
      o.n_comps = doublet_integer("doublet-n-comps", o.n_comps);
      if (o.n_comps < 1 || o.n_comps > 10000) fail("--doublet-n-comps must be above 0");
      o.n_neighbors = a.get("doublet-neighbors", "auto") == "auto" ? 0 : doublet_integer("doublet-neighbors", 0);
      if (a.get("doublet-neighbors", "auto") != "auto" && o.n_neighbors < 1) fail("--doublet-neighbors must be auto or a whole number above 0");
      o.sim_doublet_ratio = doublet_sim_ratio;
      if (!std::isfinite(o.sim_doublet_ratio) || !(o.sim_doublet_ratio > 0)) fail("--doublet-sim-ratio must be above 0");
      if (doublet_rate < 0)
        fail("--doublets snapatac2 takes a rate (pp.scrublet's expected_doublet_rate, 0.1); --doublet-rate auto is the "
             "loading rule of this command's own callers");
      o.expected_doublet_rate = doublet_rate;
      if (seed > 4294967295ull)
        fail("--doublets snapatac2 seeds numpy's legacy generator with --seed, and its seeds end at 4294967295; give a "
             "smaller --seed");
      o.random_state = static_cast<uint32_t>(seed);
      doublet_probability = a.get_double("doublet-probability", doublet_probability);
      if (!std::isfinite(doublet_probability) || doublet_probability < 0 || doublet_probability > 1)
        fail("--doublet-probability must be between 0 and 1");
      if (doublet_threshold == "auto") doublet_threshold = "bayesian-mixture";
      if (doublet_threshold != "bayesian-mixture") {
        char* end = nullptr;
        doublet_score_threshold = std::strtod(doublet_threshold.c_str(), &end);
        if (end == doublet_threshold.c_str() || *end || !std::isfinite(doublet_score_threshold) || doublet_score_threshold < 0)
          fail("--doublet-threshold with --doublets snapatac2 is bayesian-mixture (the probability of scikit-learn's "
               "mixture) or a number (filter_doublets' score_threshold)");
        if (a.has("doublet-probability"))
          fail("--doublet-probability is read with --doublet-threshold bayesian-mixture; a number calls the cells by "
               "their score");
      }
      doublet_cell_order = a.get("doublet-cell-order", doublet_cell_order);
      if (doublet_cell_order != "input" && doublet_cell_order != "barcodes") fail("--doublet-cell-order must be input or barcodes");
      if (doublet_modality == "auto") doublet_modality = "atac";
      if (doublet_modality != "atac")
        fail("--doublets snapatac2 scores the ATAC tiles: it needs --doublet-modality atac");
      if (doublet_batch_mode != "pooled")
        fail("--doublets snapatac2 is one call of pp.scrublet for all cells: it needs --doublet-batch-mode pooled (a call "
             "per capture is not implemented)");
      if (a.get("doublet-neighbor-rounding", "half-even") != "half-even")
        fail("--doublets snapatac2 rounds its neighbour numbers as numpy does (--doublet-neighbor-rounding half-even)");
      if (a.get("doublet-simulation-rounding", "floor") != "floor")
        fail("--doublets snapatac2 simulates int(cells x ratio) doublets (--doublet-simulation-rounding floor)");
      for (const auto* key : {"doublet-gene-selection", "doublet-gene-filter", "doublet-min-counts", "doublet-min-cells",
                              "doublet-vscore-percentile", "doublet-n-features", "doublet-normalization-total",
                              "doublet-log-transform", "doublet-mean-center", "doublet-normalize-variance",
                              "doublet-variance-ddof", "doublet-umi-subsampling", "doublet-rate-stdev",
                              "doublet-threshold-fallback", "doublet-min-sample-cells"})
        if (a.has(key)) fail(std::string("--") + key + " is not read by --doublets snapatac2 (it scores the selected ATAC tiles)");
      if (doublet_compat == "snapatac2") {
        // What was given beside the value with another value than the functions' defaults (listed in the record).
        if (o.n_comps != 15) snapatac2_doublets_overridden.push_back("--doublet-n-comps " + std::to_string(o.n_comps) + " (n_comps = 15)");
        if (o.n_neighbors != 0) snapatac2_doublets_overridden.push_back("--doublet-neighbors " + std::to_string(o.n_neighbors) + " (n_neighbors = None)");
        if (o.sim_doublet_ratio != 2.0) snapatac2_doublets_overridden.push_back("--doublet-sim-ratio " + format_double(o.sim_doublet_ratio, 8) + " (sim_doublet_ratio = 2.0)");
        if (o.expected_doublet_rate != 0.1) snapatac2_doublets_overridden.push_back("--doublet-rate " + format_double(o.expected_doublet_rate, 8) + " (expected_doublet_rate = 0.1)");
        if (doublet_threshold != "bayesian-mixture") snapatac2_doublets_overridden.push_back("--doublet-threshold " + doublet_threshold + " (score_threshold = None)");
        if (doublet_probability != 0.5) snapatac2_doublets_overridden.push_back("--doublet-probability " + format_double(doublet_probability, 8) + " (probability_threshold = 0.5)");
        if (doublet_cell_order != "input") snapatac2_doublets_overridden.push_back("--doublet-cell-order " + doublet_cell_order + " (the reference chain's order is that of the input)");
        if (doublet_action != "remove") snapatac2_doublets_overridden.push_back("--doublet-action " + doublet_action + " (filter_doublets removes the cells)");
      }
    } else {
      if (doublet_threshold == "bayesian-mixture")
        fail("--doublet-threshold bayesian-mixture is the call of --doublets snapatac2");
      if(a.has("doublet-probability")) fail("--doublet-probability is read by --doublets snapatac2");
      if(a.has("doublet-cell-order") && doublets!="doubletfinder")
        fail("--doublet-cell-order is read by --doublets snapatac2 or doubletfinder");
    }
    if (doublets=="doubletfinder") {
      scrublet_configured=false;
      auto& df=doubletfinder_options;
      df.n_features=doublet_integer("doublet-n-features",df.n_features);
      df.n_comps=doublet_integer("doublet-n-comps",df.n_comps);
      df.normalization_total=a.get_double("doublet-normalization-total",df.normalization_total);
      df.loess_span=a.get_double("doublet-loess-span",df.loess_span);
      df.pca_tolerance=a.get_double("doublet-pca-tolerance",df.pca_tolerance);
      {
        // --doublet-compat doubletfinder sets the three rules that are R's: the cut of R's loess, the working
        // subspace of R's irlba, and the search of Seurat's FindNeighbors for the annotation clusters.
        const bool as_r=doublet_compat=="doubletfinder";
        doublet_cell_order=a.get("doublet-cell-order","input");
        doublet_gene_order=a.get("doublet-gene-order","input");
        if(doublet_cell_order.empty() || doublet_gene_order.empty()) fail("DoubletFinder order must be input, barcodes (cells only), or an ordering file");
        doubletfinder_order_record=as_r || a.has("doublet-cell-order") || a.has("doublet-gene-order");
        const std::string arithmetic=a.get("doublet-scale-arithmetic",as_r?"seurat":"dense");
        if(arithmetic!="dense" && arithmetic!="seurat") fail("--doublet-scale-arithmetic must be dense or seurat");
        df.seurat_sparse_scale=arithmetic=="seurat";
        const std::string fit_arithmetic=a.get("doublet-loess-arithmetic",as_r?"seurat5":"native");
        if(fit_arithmetic!="native" && fit_arithmetic!="seurat5") fail("--doublet-loess-arithmetic must be native or seurat5");
        df.seurat_loess_order=fit_arithmetic=="seurat5";
        const std::string cut=a.get("doublet-loess-cut",as_r?"after":"before");
        if(cut!="before" && cut!="after") fail("--doublet-loess-cut must be before or after");
        df.loess_cut_after_run=cut=="after";
        const std::string search=a.get("doublet-cluster-knn",as_r?"annoy":"exact");
        if(search!="exact" && search!="annoy") fail("--doublet-cluster-knn must be exact or annoy");
        df.annotation_annoy=search=="annoy";
        const std::string work=a.get("doublet-pca-extra-work",as_r?"7":"auto");
        if(work=="auto") df.pca_extra_work=0;
        else {
          char* end=nullptr;const long value=std::strtol(work.c_str(),&end,10);
          if(end==work.c_str() || *end || value<1 || value>100000) fail("--doublet-pca-extra-work must be auto or a whole number above 0");
          df.pca_extra_work=static_cast<int>(value);
        }
      }
      df.scale_max=a.get_double("doublet-scale-max",df.scale_max);
      df.center=a.get_bool("doublet-mean-center",df.center);
      df.scale=a.get_bool("doublet-normalize-variance",df.scale);
      df.pN=a.get_double("doublet-pn",df.pN);
      df.pK=a.get("doublet-pk","sweep")=="sweep"?-1:a.get_double("doublet-pk",-1);
      df.sweep_cells=doublet_integer("doublet-sweep-cells",df.sweep_cells);
      df.homotypic=a.get_bool("doublet-homotypic",df.homotypic);
      df.homotypic_proportion=a.get("doublet-homotypic-proportion","auto")=="auto"?-1:a.get_double("doublet-homotypic-proportion",-1);
      df.expected_count=a.get("doublet-expected-count","auto")=="auto"?-1:doublet_integer("doublet-expected-count",-1);
      df.cluster_k=doublet_integer("doublet-cluster-k",df.cluster_k);
      df.cluster_starts=doublet_integer("doublet-cluster-starts",df.cluster_starts);
      df.cluster_iterations=doublet_integer("doublet-cluster-iterations",df.cluster_iterations);
      df.cluster_resolution=a.get_double("doublet-cluster-resolution",df.cluster_resolution);
      auto grid=[&](const char* key,std::vector<double>& values) {
        if(!a.has(key)) return;
        values.clear();std::istringstream in(a.get(key,""));std::string item;
        while(std::getline(in,item,',')) {
          char* end=nullptr;double v=std::strtod(item.c_str(),&end);
          if(end==item.c_str() || *end) fail(std::string("invalid grid for --")+key);
          values.push_back(v);
        }
      };
      grid("doublet-sweep-pn",df.sweep_pN);grid("doublet-sweep-pk",df.sweep_pK);
      df.expected_rate=doublet_rate;df.seed=seed;df.threads=threads;
      validate_doubletfinder_options(df);
      for(const auto* key:{"doublet-gene-selection","doublet-gene-filter","doublet-min-counts",
          "doublet-min-cells","doublet-vscore-percentile","doublet-log-transform","doublet-variance-ddof",
          "doublet-neighbors","doublet-neighbor-rounding","doublet-simulation-rounding",
          "doublet-umi-subsampling","doublet-rate-stdev","doublet-threshold-fallback",
          "doublet-threshold","doublet-sim-ratio","doublet-min-sample-cells"})
        if(a.has(key)) fail(std::string("--")+key+" is not a DoubletFinder option");
    } else if (scrublet_configured) validate_scrublet_options(so);
    for(const auto* key:{"doublet-pn","doublet-pk","doublet-sweep-pn","doublet-sweep-pk",
        "doublet-sweep-cells","doublet-loess-span","doublet-scale-max","doublet-pca-tolerance","doublet-homotypic",
        "doublet-loess-cut","doublet-pca-extra-work","doublet-cluster-knn","doublet-scale-arithmetic","doublet-gene-order","doublet-loess-arithmetic",
        "doublet-homotypic-proportion","doublet-expected-count","doublet-cluster-k","doublet-cluster-resolution",
        "doublet-cluster-starts","doublet-cluster-iterations"})
      if(a.has(key) && doublets!="doubletfinder") fail(std::string("--")+key+" requires --doublets doubletfinder");
    if (doublet_batch_mode != "pooled" && doublet_batch_mode != "separate") fail("--doublet-batch-mode must be pooled or separate");
    if (doublet_min_sample_cells < 0) fail("--doublet-min-sample-cells must be nonnegative");
    // A compatibility value sets single options; each of them can still be given.
    marker_compat = a.get("marker-compat", marker_compat);
    if (marker_compat == "seurat5") {
      // Seurat 5.3.0's FindAllMarkers at its defaults, for every modality: test.use = "wilcox" on the data
      // layer, min.pct = 0.01, logfc.threshold = 0.1, min.cells.group = 3, return.thresh = 0.01.
      markers = "wilcoxon";
      atac_markers = "wilcoxon";      // peaks too: the Wilcoxon test on the TF-IDF values, no covariate
      marker_continuity = true;       // the Wilcoxon test Seurat calls corrects for continuity
      marker_min_pct = 0.01;          // min.pct
      atac_marker_min_pct = 0.01;
      marker_logfc_threshold = 0.1;   // logfc.threshold
      marker_min_cells_group = 3;     // min.cells.group
      marker_max_pval = 0.01;         // return.thresh: rows with p_val at or above it are not returned
      marker_fold_change = "seurat5"; // avg_log2FC from the data layer
      marker_pct_round = "3";         // FoldChange: round(pct, digits = 3) before min.pct
      marker_precision = "rank-single";    // the data layer holds doubles; the test function ranks them as single-precision numbers
      marker_ties = "below-largest";       // the tie term of the test function Seurat calls
      atac_marker_pct_round = "3";
      marker_top = 0;                 // every row that passes
      atac_marker_depth = "log1p";    // read by --atac-markers lr only: the earlier chain's latent variable
    } else if (marker_compat == "scanpy") {
      // scanpy 1.11.5's rank_genes_groups at its defaults, on the normalized values of RNA, gene activity and
      // protein. The peak table keeps --atac-markers.
      markers = "t-test";             // method = None: "t-test", Welch's
      marker_tie_correct = false;     // tie_correct = False (read by method = "wilcoxon")
      marker_fold_change = "scanpy";  // logfoldchanges
      marker_order = "numpy";         // rows by decreasing score, equal scores as numpy's sort leaves them
      marker_top = 0;                 // n_genes = None: every gene
      marker_continuity = false;      // the function has none of these
      marker_min_pct = 0;
      marker_logfc_threshold = 0;
      marker_min_cells_group = 0;
      marker_max_pval = 0;
      marker_pct_round = "none";
      marker_precision = "single";    // the values as the object holds them
      marker_ties = "all";
    } else if (marker_compat != "none") {
      fail("--marker-compat must be none, seurat5 or scanpy");
    }
    // The peak-marker step has a value of its own (applied after --marker-compat), so that one run can hold
    // scanpy's rules for the RNA and gene-matrix tables and SnapATAC2's for the regions.
    atac_marker_compat = a.get("atac-marker-compat", atac_marker_compat);
    if (atac_marker_compat == "snapatac2") {
      // SnapATAC2 2.8.0's tl.marker_regions(data, groupby, pvalue = 0.01). The function requires a grouping: the
      // joint clusters and the ATAC clusters are the two the reference chain exports.
      atac_markers = "rpkm-zscore";
      atac_marker_groups = "joint,atac";
    } else if (atac_marker_compat != "none") {
      fail("--atac-marker-compat must be none or snapatac2");
    }
    markers = a.get("markers", markers);
    marker_tie_correct = a.get_bool("marker-tie-correct", marker_tie_correct);
    marker_order = a.get("marker-order", marker_order);
    atac_markers = a.get("atac-markers", atac_markers);
    atac_marker_pvalue = a.get_double("atac-marker-pvalue", atac_marker_pvalue);
    atac_marker_groups = a.get("atac-marker-groups", atac_marker_groups);
    if (atac_markers == "rpkm-zscore") {
      if (!std::isfinite(atac_marker_pvalue) || !(atac_marker_pvalue > 0) || atac_marker_pvalue > 1)
        fail("--atac-marker-pvalue must be above 0 and at most 1");
      // empty: the grouping of --marker-groups
      for (const std::string& g : atac_marker_groups.empty() ? std::vector<std::string>() : split(atac_marker_groups, ',')) {
        const std::string name = trim(g);
        bool ok = starts_with(name, "obs:") && name.size() > 4;
        for (const char* k : {"joint", "wnn", "rna", "atac", "protein"}) ok = ok || name == k;
        if (!ok) fail("--atac-marker-groups takes joint, wnn, rna, atac, protein or obs:COLUMN, separated by commas: " + name);
      }
      for (const char* key : {"atac-marker-min-pct", "atac-marker-depth", "atac-marker-pct-round"})
        if (a.has(key))
          fail(std::string("--") + key + " is read by the tests of cells (--atac-markers lr and wilcoxon); "
               "--atac-markers rpkm-zscore tests none");
    } else {
      for (const char* key : {"atac-marker-pvalue", "atac-marker-groups"})
        if (a.has(key)) fail(std::string("--") + key + " is read by --atac-markers rpkm-zscore");
    }
    atac_marker_min_pct = a.get_double("atac-marker-min-pct", atac_marker_min_pct);
    marker_continuity = a.get_bool("marker-continuity", marker_continuity);
    atac_marker_depth = a.get("atac-marker-depth", atac_marker_depth);
    atac_marker_pct_round = a.get("atac-marker-pct-round", atac_marker_pct_round);
    marker_min_pct = a.get_double("marker-min-pct", marker_min_pct);
    marker_logfc_threshold = a.get_double("marker-logfc-threshold", marker_logfc_threshold);
    marker_min_cells_group = a.get_int("marker-min-cells-group", marker_min_cells_group);
    if (a.has("marker-max-pval")) {
      const std::string w = a.get("marker-max-pval", "none");
      marker_max_pval = w == "none" ? 0.0 : a.get_double("marker-max-pval", 0.0);
      if (w != "none" && !(marker_max_pval > 0 && marker_max_pval <= 1)) fail("--marker-max-pval must be none or above 0 and at most 1");
    }
    marker_fold_change = a.get("marker-fold-change", marker_fold_change);
    marker_pct_round = a.get("marker-pct-round", marker_pct_round);
    marker_precision = a.get("marker-precision", marker_precision);
    marker_ties = a.get("marker-ties", marker_ties);
    if (!std::isfinite(marker_min_pct) || marker_min_pct < 0 || marker_min_pct > 1) fail("--marker-min-pct must be between 0 and 1");
    if (!std::isfinite(marker_logfc_threshold) || marker_logfc_threshold < 0) fail("--marker-logfc-threshold must be 0 or above");
    if (marker_min_cells_group < 0) fail("--marker-min-cells-group must be 0 or above");
    marker_conventions_given = a.has("marker-compat") || a.has("marker-continuity") || a.has("atac-marker-depth") ||
                               a.has("atac-marker-pct-round");
    marker_rows_given = marker_compat == "seurat5" || marker_compat == "scanpy" || a.has("marker-min-pct") ||
                        a.has("marker-logfc-threshold") ||
                        a.has("marker-min-cells-group") || a.has("marker-max-pval") || a.has("marker-fold-change") ||
                        a.has("marker-pct-round") || a.has("marker-precision") || a.has("marker-ties");
    marker_scanpy_options_given = marker_compat == "scanpy" || a.has("marker-tie-correct") || a.has("marker-order") ||
                                  markers == "t-test" || marker_fold_change == "scanpy";
    marker_groups = a.get("marker-groups", marker_groups);
    marker_top = a.get_int("marker-top", marker_top);
    batch_key = a.get("batch-key", "");
    // With a samplesheet the sample is the batch key unless another is given (resolved once the
    // number of samples is known).
    batch_correct = a.get("batch-correct", batch_key.empty() && samples.empty() ? "none" : "harmony");
    write_h5ad = a.get_bool("write-h5ad", false);
    write_tiles_h5ad = a.get_bool("write-tiles-h5ad", false);
    h5_compression = static_cast<int>(a.get_int("h5-compression", 0));
    coverage_tracks = a.get_bool("coverage-tracks", true);
    coverage_groups = a.get("coverage-groups", "auto");
    coverage_bin = static_cast<int>(a.get_int("coverage-bin", 10));
    coverage_min_cells = a.get_int("coverage-min-cells", 20);
    coverage_normalize = a.get("coverage-normalize", "cpm");
    if (coverage_groups != "auto" && coverage_groups != "joint" && coverage_groups != "atac" && coverage_groups != "rna" &&
        coverage_groups != "none")
      fail("--coverage-groups must be auto, joint, atac, rna or none");
    if (coverage_bin < 1 || coverage_bin > 100000) fail("--coverage-bin must be between 1 and 100000");
    if (coverage_min_cells < 0) fail("--coverage-min-cells must be 0 or more");
    if (coverage_normalize != "cpm" && coverage_normalize != "none") fail("--coverage-normalize must be cpm or none");
    // Validate choices early (fail loudly on typos).
    parse_counting(tile_counting);
    parse_counting(peak_counting);
    parse_peak_rank(peak_rank);
    parse_peak_fragment_weight(peak_fragment_weight);
    if (peak_merge != "snapatac2") parse_peak_merge(peak_merge);
    if (peak_mito_fragments != "exclude" && peak_mito_fragments != "include")
      fail("invalid value for --peak-mito-fragments: " + peak_mito_fragments);
    if (parse_peak_pileup(peak_pileup) == PeakPileup::ShiftedTag) {
      if (peak_fragment_weight != "once")
        fail("--peak-fragment-weight duplicate-count needs --peak-pileup fragment: with shifted-tag every "
             "fragment gives one tag and the duplicate count is not read");
      if (peak_min_length < 0 || peak_max_gap < 0) fail("--peak-min-length and --peak-max-gap cannot be negative");
    } else if (peak_min_length == 0 || peak_max_gap == 0) {
      // 0 means MACS's own default only where the caller reads tags.
      if (peak_compat != "none" || a.has("peak-pileup"))
        fail("--peak-min-length 0 and --peak-max-gap 0 (MACS's own defaults) need --peak-pileup shifted-tag; "
             "give both lengths with --peak-pileup fragment");
    }
    if (atac_norm != "none") parse_tfidf(atac_norm);
    if (atac_features != "snapatac2") parse_atac_select(atac_features);
    if (knn_method != "scanpy") parse_knn_method(knn_method);
    if (annoy_trees < 1 || annoy_trees > 100000) fail("--annoy-trees must be between 1 and 100000");
    if (annoy_search_k < 0 || annoy_search_k > 2000000000) fail("--annoy-search-k must be 0 (items asked for x trees) or a positive number");
    if (annoy_options_given && knn_method != "annoy") fail("--annoy-trees and --annoy-search-k need --knn-method annoy");
    if (pynndescent_options_given && knn_method != "scanpy")
      fail("--pynndescent-trees, --pynndescent-iters and --pynndescent-threads need --knn-method scanpy");
    if (pynndescent_threads < 1 || pynndescent_threads > 4096) fail("--pynndescent-threads must be between 1 and 4096");
    if (knn_method == "scanpy" && seed > 4294967295ull)
      fail("--knn-method scanpy (set by --cluster-compat scanpy) seeds the approximate search as numpy's RandomState(--seed), "
           "whose seeds end at 4294967295; give a smaller --seed");
    if (knn_method == "scanpy" && knn_k < 1) fail("--knn-method scanpy needs --knn-k above 0");
    parse_graph_type(graph);
    if (graph_fuzzy_arith != "umappp" && graph_fuzzy_arith != "umap-learn")
      fail("invalid value for --graph-fuzzy-arith: " + graph_fuzzy_arith);
    if (graph_fuzzy_arith == "umap-learn" && graph != "fuzzy") {
      if (a.has("graph-fuzzy-arith")) fail("--graph-fuzzy-arith umap-learn is the arithmetic of --graph fuzzy");
      graph_fuzzy_arith = "umappp";  // another graph given beside the value: the value's arithmetic does not apply
    }
    neighbor_scanpy_options_given = cluster_compat == "scanpy" || knn_method == "scanpy" || pynndescent_options_given ||
                                    a.has("graph-fuzzy-arith");
    parse_wnn_bandwidth(wnn_bandwidth);
    parse_wnn_scores(wnn_scores);
    parse_wnn_graph(wnn_graph);
    if (cluster_weights != "graph" && cluster_weights != "unit") fail("invalid value for --cluster-weights: " + cluster_weights);
    if (cluster_singletons != "keep" && cluster_singletons != "merge")
      fail("invalid value for --cluster-singletons: " + cluster_singletons);
    if (cluster_singleton_ties != "largest" && cluster_singleton_ties != "r")
      fail("invalid value for --cluster-singleton-ties: " + cluster_singleton_ties);
    if (a.has("cluster-singleton-ties") && cluster_singletons != "merge")
      fail("--cluster-singleton-ties needs --cluster-singletons merge");
    if (wnn_k_counts_self && (wnn_k < 2 || wnn_k_range < 2))
      fail("--wnn-k-counts-self yes needs --wnn-k and --wnn-k-range of at least 2");
    auto one_of = [](const std::string& v, std::initializer_list<const char*> ok, const std::string& flag) {
      for (auto* o : ok)
        if (v == o) return;
      fail("invalid value for --" + flag + ": " + v);
    };
    one_of(cell_filter, {"thresholds", "none"}, "cell-filter");
    one_of(qc_fragment_count, {"nuclear", "all"}, "qc-fragment-count");
    one_of(qc_tsse, {"suite", "signac", "snapatac2"}, "qc-tsse");
    one_of(qc_nucleosome_signal, {"suite", "signac"}, "qc-nucleosome-signal");
    one_of(dialect, {"native", "seurat", "snapatac2"}, "dialect");
    if (qc_sample_key != "auto" && qc_sample_key != "auto-capture" && !starts_with(qc_sample_key, "obs:"))
      fail("--qc-sample-key expects auto, auto-capture or obs:COLUMN");
    one_of(doublets, {"scrublet", "iterative-xgb", "doubletfinder", "snapatac2", "supplied", "none"}, "doublets");
    if (doublets == "snapatac2" && doublet_stage != "post-qc")
      fail("--doublets snapatac2 scores the cells that passed the filters: it needs --doublet-stage post-qc");
    if (doublets == "iterative-xgb") require_iterative_doublets();
    one_of(doublet_stage, {"pre-qc", "post-qc"}, "doublet-stage");
    if (doublet_stage == "pre-qc" && doublets != "iterative-xgb" && doublets != "scrublet" && doublets != "doubletfinder")
      fail("pre-QC doublet scoring requires iterative-xgb, scrublet or doubletfinder");
    if ((doublets == "iterative-xgb" || doublets == "doubletfinder") && doublet_modality == "atac")
      fail("--doublet-modality atac requires --doublets scrublet; " + doublets + " scores RNA counts");
    if (doublet_sample_key != "auto" && doublet_sample_key != "auto-capture" && !starts_with(doublet_sample_key,"obs:"))
      fail("--doublet-sample-key expects auto, auto-capture or obs:COLUMN");
    if (a.has("doublet-sample-key") && doublets != "iterative-xgb" && doublets != "doubletfinder")
      fail("--doublet-sample-key requires iterative-xgb or doubletfinder");
    if (a.has("doublet-runs") && doublets != "iterative-xgb") fail("--doublet-runs requires iterative-xgb");
    if (doublet_runs < 1 || doublet_runs > kMaxIterativeDoubletRuns)
      fail("--doublet-runs must be between 1 and " + std::to_string(kMaxIterativeDoubletRuns));
    if (doublets == "iterative-xgb" && (doublet_threshold == "gmm" || doublet_threshold == "minimum"))
      fail("--doublet-threshold gmm|minimum requires --doublets scrublet; iterative-xgb takes auto or a number");
    if ((doublets == "supplied") != !doublet_calls.empty())
      fail("--doublets supplied requires --doublet-calls, which cannot be used with another doublet method");
    if (doublets == "supplied" && (a.has("doublet-threshold") || a.has("doublet-rate") ||
                                   a.has("doublet-sim-ratio") || a.has("doublet-modality")))
      fail("supplied doublet calls cannot be combined with scoring or threshold options");
    one_of(doublet_modality, {"auto", "rna", "atac"}, "doublet-modality");
    one_of(doublet_action, {"remove", "flag"}, "doublet-action");
    one_of(rna_norm, {"shifted-log", "pearson", "none"}, "rna-norm");
    one_of(rna_hvg, {"vst", "seurat", "seurat-v3", "none"}, "rna-hvg");
    one_of(rna_reduction, {"pca", "none"}, "rna-reduction");
    one_of(rna_hvg_fit, {"direct", "interpolated"}, "rna-hvg-fit");
    one_of(rna_loess_arithmetic, {"native", "seurat5"}, "rna-loess-arithmetic");
    one_of(rna_pca_start, {"suite", "r"}, "rna-pca-start");
    one_of(rna_pca_precision, {"single", "double"}, "rna-pca-precision");
    // The scanpy-style RNA options.
    one_of(rna_norm_arith, {"suite", "scanpy"}, "rna-norm-arith");
    one_of(rna_pca_solver, {"irlba", "exact"}, "rna-pca-solver");
    one_of(rna_embedding_precision, {"double", "single"}, "rna-embedding-precision");
    if (rna_target_median && !a.has("rna-target-sum") && rna_norm == "none") rna_target_median = false;
    if (rna_norm_arith == "scanpy" && rna_norm == "none") {
      if (a.has("rna-norm-arith")) fail("--rna-norm-arith scanpy is the arithmetic of the shifted logarithm: it needs --rna-norm shifted-log");
      rna_norm_arith = "suite";  // --rna-norm none given beside the value: the value's arithmetic does not apply
    }
    if (rna_gene_min_cells < 0) fail("--rna-gene-min-cells must be 0 (every gene) or above");
    if (rna_sum_stripes < 1 || rna_sum_stripes > 4096) fail("--rna-sum-stripes must be between 1 and 4096");
    if (rna_hvg == "seurat") {
      if (rna_norm == "none") fail("--rna-hvg seurat reads the log-normalized values: it needs --rna-norm shifted-log");
      if (rna_n_hvg < 0) fail("--rna-n-hvg must be 0 (the cut-offs of --rna-hvg seurat) or above");
      if (!std::isfinite(rna_hvg_min_mean) || std::isnan(rna_hvg_max_mean) || !std::isfinite(rna_hvg_min_disp))
        fail("--rna-hvg-min-mean, --rna-hvg-max-mean and --rna-hvg-min-disp must be numbers");
    } else {
      if (a.has("rna-hvg-min-mean") || a.has("rna-hvg-max-mean") || a.has("rna-hvg-min-disp"))
        fail("--rna-hvg-min-mean, --rna-hvg-max-mean and --rna-hvg-min-disp are the cut-offs of --rna-hvg seurat");
      if (rna_hvg == "seurat-v3" && rna_n_hvg < 1) fail("--rna-hvg seurat-v3 needs --rna-n-hvg above 0");
    }
    if (!rna_pca_scale) {
      // The clip is of z-scores: with --rna-pca-scale no given beside a value, the value's clip does not apply.
      if (!a.has("rna-pca-clip")) rna_pca_clip = 0;
      if (rna_pca_clip > 0) fail("--rna-pca-clip clips z-scores; it needs --rna-pca-scale yes");
      if (rna_norm == "pearson") fail("--rna-pca-scale no is about the log-normalized values: it needs --rna-norm shifted-log");
    }
    if (rna_pca_solver == "exact") {
      if (rna_norm != "shifted-log" || rna_reduction != "pca") {
        if (a.has("rna-pca-solver"))
          fail("--rna-pca-solver exact decomposes the log-normalized values: it needs --rna-norm shifted-log and --rna-reduction pca");
        rna_pca_solver = "irlba";  // another normalization given beside the value: the value's solver does not apply
      } else {
        if (!rna_pca_center)
          fail("--rna-pca-solver exact centres the columns it decomposes, as scanpy's pca does: it needs --rna-pca-center yes");
        if (a.has("rna-pca-start") || a.has("rna-pca-extra-work"))
          fail("--rna-pca-start and --rna-pca-extra-work are options of the iterative decomposition (--rna-pca-solver irlba)");
        if (a.has("rna-pca-precision") && rna_pca_precision == "double")
          fail("--rna-pca-precision double is read by --rna-pca-solver irlba; the exact solver reads the values the object "
               "holds, as scanpy's scale and pca do");
        rna_pca_precision = "single";
      }
    }
    if (a.has("rna-pca-precision") && (rna_norm != "shifted-log" || rna_reduction != "pca"))
      fail("--rna-pca-precision is about the shifted-log values the PCA reads: it needs --rna-norm shifted-log and --rna-reduction pca");
    // With another normalization given beside the value, the value's precision does not apply.
    if (rna_norm != "shifted-log" || rna_reduction != "pca") rna_pca_precision = "single";
    // The double-precision values of the next two options are those of this command's own arithmetic before rounding.
    if (rna_norm_arith == "scanpy" && (rna_pca_precision == "double" || (markers != "none" && marker_precision != "single")))
      fail("--rna-pca-precision double and --marker-precision double|rank-single read the shifted-log values before they are "
           "rounded to single precision, which --rna-norm-arith scanpy (set by --rna-compat scanpy) computes in single "
           "precision: give --rna-norm-arith suite, or single precision for both");
    if (rna_pca_start == "r" && rna_reduction == "pca" && seed > 2147483647u)
      fail("--rna-pca-start r (set by --rna-compat seurat5) draws as R does for a seed, and R's seeds end at 2147483647; "
           "give a smaller --seed or --rna-pca-start suite");
    if (a.has("rna-hvg-fit") && rna_hvg != "vst") fail("--rna-hvg-fit needs --rna-hvg vst");
    if (rna_loess_arithmetic_given && rna_loess_arithmetic == "seurat5" &&
        (rna_hvg != "vst" || rna_hvg_fit != "interpolated"))
      fail("--rna-loess-arithmetic seurat5 needs --rna-hvg vst --rna-hvg-fit interpolated");
    if (a.has("rna-pca-center") && !rna_pca_center &&
        (rna_norm != "shifted-log" || rna_reduction != "pca" || !(rna_pca_clip > 0)))
      fail("--rna-pca-center no is about the clipped z-scores: it needs --rna-norm shifted-log, --rna-reduction pca "
           "and --rna-pca-clip above 0");
    one_of(tile_matrix, {"auto", "yes", "no"}, "tile-matrix");
    one_of(gene_activity, {"gene-body-promoter", "promoter", "snapatac2", "none"}, "gene-activity");
    one_of(peak_calling, {"cluster", "all-cells", "all-fragments", "none"}, "peak-calling");
    if (peak_calling == "all-fragments") {
      // The fragment input is read as MACS reads a BED file, whole.
      if (parse_peak_pileup(peak_pileup) != PeakPileup::ShiftedTag)
        fail("--peak-calling all-fragments hands the fragment input to the caller as a BED file of tags; it needs "
             "--peak-pileup shifted-tag");
      if (peak_mito_fragments != "include")
        fail("--peak-calling all-fragments hands the whole fragment input to the caller; it needs "
             "--peak-mito-fragments include");
      if (!samples.empty() && pooled_fragments.empty())
        fail("--peak-calling all-fragments (set by --peak-compat signac) needs one fragment input (--fragments); with a "
             "samplesheet give --pooled-fragments, or --peak-calling cluster or all-cells");
    }
    parse_counting(gene_activity_counting);
    one_of(marker_fold_change, {"suite", "seurat5", "scanpy"}, "marker-fold-change");
    one_of(marker_pct_round, {"none", "3"}, "marker-pct-round");
    one_of(marker_precision, {"single", "double", "rank-single"}, "marker-precision");
    one_of(marker_ties, {"all", "below-largest"}, "marker-ties");
    if (qc_nucleosome_lines != "all" && !samples.empty() && pooled_fragments.empty())
      fail("--qc-nucleosome-lines (cells:5000 with --qc-compat signac) needs one fragment input (--fragments); with a "
           "samplesheet give --pooled-fragments, or --qc-nucleosome-lines all");
    one_of(atac_reduction, {"lsi", "spectral", "spectral-arpack", "none"}, "atac-reduction");
    if (a.has("atac-lsi-extra-work") && atac_reduction != "lsi") fail("--atac-lsi-extra-work needs --atac-reduction lsi");
    if (a.has("atac-lsi-drop-first") && atac_reduction != "lsi") fail("--atac-lsi-drop-first needs --atac-reduction lsi");
    if (atac_lsi_drop_first >= 0 && a.has("lsi-depth-cor-max"))
      fail(a.has("atac-lsi-drop-first")
               ? "--atac-lsi-drop-first N keeps components by position; --lsi-depth-cor-max is not applied then, give one of the two"
               : "--atac-compat signac keeps components by position (--atac-lsi-drop-first 1); for the depth rule of "
                 "--lsi-depth-cor-max give --atac-lsi-drop-first rule as well");
    one_of(atac_lsi_start, {"suite", "r"}, "atac-lsi-start");
    one_of(atac_lsi_precision, {"single", "double"}, "atac-lsi-precision");
    if (a.has("atac-lsi-precision") && (atac_reduction != "lsi" || atac_norm == "none"))
      fail("--atac-lsi-precision needs --atac-reduction lsi and an --atac-norm other than none");
    if (a.has("atac-lsi-start") && atac_reduction != "lsi") fail("--atac-lsi-start needs --atac-reduction lsi");
    if (atac_lsi_start == "r" && atac_reduction == "lsi" && seed > 2147483647u)
      fail("--atac-lsi-start r (set by --atac-compat signac) draws as R does for a seed, and R's seeds end at 2147483647; "
           "give a smaller --seed or --atac-lsi-start suite");
    one_of(joint, {"wnn", "multi-spectral", "none"}, "joint");
    one_of(cluster, {"leiden", "louvain", "kmeans", "none"}, "cluster");
    one_of(leiden_rounds, {"until-stable", "1"}, "leiden-rounds");
    one_of(leiden_engine, {"gve", "reference", "seurat5", "leidenalg", "igraph"}, "leiden-engine");
    if (leiden_engine != "gve" && cluster_parallel) fail("--cluster-parallel yes needs --leiden-engine gve");
    one_of(leiden_generator, {"numpy", "python"}, "leiden-generator");
    one_of(leiden_numbering, {"library", "size"}, "leiden-numbering");
    if (leiden_min_cluster_size < 0 || leiden_min_cluster_size > 2147483647LL)
      fail("--leiden-min-cluster-size must be 0 or a whole number above 0");
    if (leiden_engine == "leidenalg" || leiden_engine == "igraph") {
      // What the two libraries were run on: a graph without self-edges (scanpy's connectivities and SnapATAC2's
      // neighbour matrix have no diagonal).
      if (cluster_self_loops)
        fail("--leiden-engine " + leiden_engine + " takes no self-edges: it needs --cluster-self-loops no" +
             (cluster_compat == "seurat5" ? " (--cluster-compat seurat5 sets yes)" : ""));
    }
    if (leiden_engine == "igraph") {
      if (leiden_generator == "numpy" && seed > 4294967295ull)
        fail("--leiden-generator numpy seeds numpy's RandomState(--seed), whose seeds end at 4294967295; give a smaller "
             "--seed or --leiden-generator python");
      if (leiden_min_cluster_size > 0 && leiden_numbering != "size")
        fail("--leiden-min-cluster-size needs --leiden-numbering size (SnapATAC2 drops the labels of small clusters after "
             "numbering the clusters by size)");
      if (leiden_min_cluster_size > 0 && cluster_singletons == "merge")
        fail("--leiden-min-cluster-size leaves the cells of small clusters without a label; it does not combine with "
             "--cluster-singletons merge");
    }
    {
      // The same rules for the ATAC modality's and the joint embedding's own calls.
      auto check_call = [&](const char* prefix, const ClusterCall& c) {
        if (!c.own) return;
        const std::string o = std::string("--") + prefix + "-";
        if ((c.leiden_engine == "leidenalg" || c.leiden_engine == "igraph") && cluster_self_loops)
          fail(o + "leiden-engine " + c.leiden_engine + " takes no self-edges: it needs --cluster-self-loops no");
        if (c.leiden_engine == "igraph") {
          if (c.leiden_generator == "numpy" && seed > 4294967295ull)
            fail(o + "leiden-generator numpy seeds numpy's RandomState(--seed), whose seeds end at 4294967295; give a "
                 "smaller --seed or " + o + "leiden-generator python");
          if (c.leiden_min_cluster_size > 0 && c.leiden_numbering != "size")
            fail(o + "leiden-min-cluster-size needs " + o + "leiden-numbering size (SnapATAC2 drops the labels of small "
                 "clusters after numbering the clusters by size)");
          if (c.leiden_min_cluster_size > 0 && cluster_singletons == "merge")
            fail(o + "leiden-min-cluster-size leaves the cells of small clusters without a label; it does not combine "
                 "with --cluster-singletons merge");
        }
        if (c.knn_method == "scanpy" && seed > 4294967295ull)
          fail(o + "knn-method scanpy seeds the approximate search as numpy's RandomState(--seed), whose seeds end at "
               "4294967295; give a smaller --seed");
      };
      check_call("atac", atac_call);
      check_call("joint", joint_call);
    }
    // The options of the SnapATAC2-style ATAC chain.
    atac_sequences = a.get("atac-sequences", atac_sequences);
    atac_sequence_order = a.get("atac-sequence-order", atac_sequence_order);
    one_of(atac_sequences, {"all", "primary"}, "atac-sequences");
    one_of(atac_sequence_order, {"table", "bytes"}, "atac-sequence-order");
    one_of(atac_reduction_input, {"peaks", "tiles"}, "atac-reduction-input");
    one_of(peak_keep_dup, {"1", "all"}, "peak-keep-dup");
    one_of(peak_matrix_order, {"position", "merge", "signac"}, "peak-matrix-order");
    parse_peak_tag_ends(peak_tag_ends);
    if (!std::isfinite(peak_min_fold) || peak_min_fold < 0) fail("--peak-min-fold must be 0 (every call) or above");
    if (parse_peak_pileup(peak_pileup) != PeakPileup::ShiftedTag) {
      for (const char* key : {"peak-tag-ends", "peak-keep-dup", "peak-call-summits", "peak-min-fold"})
        if (a.has(key)) fail(std::string("--") + key + " is about the tags of the caller: it needs --peak-pileup shifted-tag");
      // --peak-pileup fragment given beside the value: the value's tag rules do not apply
      peak_tag_ends = "start";
      peak_keep_dup = "1";
      peak_call_summits = false;
      peak_min_fold = 0;
    }
    if (peak_calling == "all-fragments" &&
        (peak_tag_ends != "start" || peak_keep_dup != "1" || peak_call_summits || peak_min_fold > 0))
      fail("--peak-tag-ends both, --peak-keep-dup all, --peak-call-summits yes and --peak-min-fold are applied to the calls "
           "on the cells' fragments: they need --peak-calling cluster or all-cells");
    if (qc_tsse == "snapatac2" && atac_sequence_order != "bytes")
      fail("--qc-tsse snapatac2 computes the metrics on SnapATAC2's sequence table: it needs --atac-sequence-order bytes");
    if (peak_merge == "snapatac2" && atac_sequence_order != "bytes")
      fail("--peak-merge snapatac2 orders the merged peaks as SnapATAC2 does, by sequence name in byte order: it needs "
           "--atac-sequence-order bytes");
    if (peak_matrix_order == "merge" && peak_merge != "snapatac2")
      fail("--peak-matrix-order merge is the row order of --peak-merge snapatac2");
    if (reduction_on_tiles()) {
      if (tile_matrix == "no") fail("--atac-reduction-input tiles needs the tile matrix: --tile-matrix yes");
      tile_matrix = "yes";
      if (atac_reduction == "lsi")
        fail("--atac-reduction-input tiles reduces with --atac-reduction spectral or spectral-arpack");
    }
    if (atac_features == "snapatac2") {
      if (!reduction_on_tiles())
        fail("--atac-features snapatac2 is select_features on the tile matrix: it needs --atac-reduction-input tiles");
      if (!(atac_feature_value >= 1)) fail("--atac-features snapatac2 reads --atac-feature-value as the number of features");
    }
    if (doublets == "snapatac2" && atac_features != "snapatac2")
      fail("--doublets snapatac2 is pp.scrublet on the tiles pp.select_features chose on the cells before the doublet "
           "step: it needs --atac-features snapatac2 with --atac-reduction-input tiles (set by --atac-compat snapatac2)");
    if (peak_groups == "atac-leiden" && peak_calling == "cluster" && (!reduction_on_tiles() || cluster == "none"))
      fail("--peak-groups atac-leiden calls peaks on the ATAC clusters, which exist before the peaks only with "
           "--atac-reduction-input tiles and a clustering (--cluster)");
    if (gene_activity == "snapatac2") {
      if (parse_counting(gene_activity_counting) != Counting::PairedInsertion)
        fail("--gene-activity snapatac2 counts as make_gene_matrix does: it needs --gene-activity-counting paired-insertion");
      if (gene_activity_max_width > 0) fail("--gene-activity snapatac2 has no width limit: it needs --gene-activity-max-width none");
      if (!gene_types.empty()) {
        if (a.has("gene-types"))
          fail("--gene-activity snapatac2 reads every transcript record whatever its gene type: it needs --gene-types all");
        gene_types.clear();
      }
    }
    if (joint == "multi-spectral") {
      if (!reduction_on_tiles() || atac_reduction == "none")
        fail("--joint multi-spectral embeds the RNA input and the tiles of the ATAC reduction together: it needs "
             "--atac-reduction-input tiles and an --atac-reduction");
      if (joint_n_comps < 1 || joint_n_comps > 10000) fail("--joint-n-comps must be above 0");
      if (joint_rna_n_hvg < 1) fail("--joint-rna-n-hvg must be above 0");
      if (!(joint_rna_target_sum > 0) || !std::isfinite(joint_rna_target_sum)) fail("--joint-rna-target-sum must be above 0");
    } else {
      for (const char* key : {"joint-n-comps", "joint-rna-n-hvg", "joint-rna-target-sum", "joint-knn-k", "joint-knn-method",
                              "joint-graph", "joint-leiden-engine", "joint-cluster-weights", "joint-leiden-iterations",
                              "joint-leiden-generator", "joint-leiden-numbering", "joint-leiden-min-cluster-size"})
        if (a.has(key)) fail(std::string("--") + key + " is read by --joint multi-spectral");
    }
    snapatac2_options_given =
        qc_compat == "snapatac2" || atac_compat == "snapatac2" || peak_compat == "snapatac2" || joint_compat == "snapatac2" ||
        atac_call.own || joint_call.own || joint == "multi-spectral" || reduction_on_tiles() || atac_sequences != "all" ||
        atac_sequence_order != "table" || atac_import_min_fragments > 0 || !nucleosome_filter || qc_tsse == "snapatac2" ||
        peak_tag_ends != "start" || peak_keep_dup != "1" || peak_call_summits || peak_min_fold > 0 ||
        peak_matrix_order != "position" || peak_merge == "snapatac2" || peak_gsize == "table" ||
        peak_groups == "atac-leiden" || gene_activity == "snapatac2" || atac_features == "snapatac2" ||
        atac_reduction == "spectral-arpack";
    one_of(batch_correct, {"harmony", "none"}, "batch-correct");
    one_of(protein_norm, {"dsb", "clr", "none"}, "protein-norm");
    one_of(dsb_background, {"suite", "mclust"}, "dsb-background");
    one_of(dsb_empty_droplets, {"not-called", "not-kept"}, "dsb-empty-droplets");
    one_of(protein_pca_start, {"suite", "r"}, "protein-pca-start");
    if (protein_pca_start == "r" && seed > 2147483647u)
      fail("--protein-pca-start r (set by --protein-compat dsb) draws as R does for a seed, and R's seeds end at "
           "2147483647; give a smaller --seed or --protein-pca-start suite");
    one_of(markers, {"wilcoxon", "t-test", "none"}, "markers");
    one_of(marker_order, {"z", "numpy"}, "marker-order");
    if (markers != "none") {
      // The statistic, fold change and order of scanpy's rank_genes_groups come from one routine that reads the
      // values the object holds; the rules of the other tables do not combine with them.
      if (marker_order == "numpy" && !marker_scanpy_statistic())
        fail("--marker-order numpy orders the single-precision scores of scanpy's tests: it needs --markers t-test, or "
             "--markers wilcoxon with --marker-tie-correct no");
      if (marker_scanpy_statistic() && (marker_continuity || marker_precision != "single" || marker_ties != "all"))
        fail(std::string(markers == "t-test" ? "--markers t-test" : "--marker-tie-correct no") +
             " is the test of scanpy's rank_genes_groups on the values the object holds: it needs --marker-continuity no, "
             "--marker-precision single and --marker-ties all");
      if (marker_scanpy_table() && (marker_min_pct > 0 || marker_logfc_threshold > 0 || marker_max_pval > 0 ||
                                    marker_min_cells_group > 0 || marker_pct_round != "none"))
        fail("--marker-min-pct, --marker-logfc-threshold, --marker-max-pval, --marker-min-cells-group and --marker-pct-round "
             "are the row rules of the Wilcoxon tables; they are not applied with --markers t-test, --marker-tie-correct no, "
             "--marker-fold-change scanpy or --marker-order numpy");
    }
    one_of(atac_markers, {"lr", "wilcoxon", "rpkm-zscore", "none"}, "atac-markers");
    if (gene_activity_norm_given && gene_activity == "none")
      fail("--gene-activity-min-cells, --gene-activity-norm and --gene-activity-target-sum are about the gene matrix: they need "
           "a --gene-activity other than none");
    if (gene_activity_norm == "scanpy" && markers != "none" && marker_precision != "single")
      fail("--gene-activity-norm scanpy holds the values of the gene matrix in single precision, as scanpy does: its marker "
           "tests need --marker-precision single");
    one_of(atac_marker_depth, {"log", "log1p"}, "atac-marker-depth");
    one_of(atac_marker_pct_round, {"none", "3"}, "atac-marker-pct-round");
    if (!std::isfinite(atac_marker_min_pct) || atac_marker_min_pct < 0 || atac_marker_min_pct > 1)
      fail("--atac-marker-min-pct must be between 0 and 1");
    {
      int n_inputs = (!samples.empty()) + (!input_h5mu.empty()) + (!input_h5ad.empty()) + (!input_rds.empty()) + (!rna_h5.empty() || !rna_mex.empty());
      if (n_inputs > 1) fail("give only one of --samples, --input-h5mu, --input-h5ad, --input-rds, --rna-h5/--rna-mex");
      if (input_rds.empty() && (!rds_assays.empty() || !rds_modality_names.empty())) fail("--rds-assays and --rds-modality-names need --input-rds");
      for (const std::string& pair : rds_modality_names) {
        const size_t eq = pair.find('=');
        if (eq == std::string::npos || eq == 0 || eq + 1 == pair.size()) fail("--rds-modality-names takes ASSAY=modality pairs, got '" + pair + "'");
      }
      if (!samples.empty() && !fragments.empty()) fail("with --samples, give fragments per sample in the samplesheet");
      if (!pooled_fragments.empty() && samples.empty()) fail("--pooled-fragments needs --samples");
      if (!pooled_fragments.empty() && peak_calling != "all-fragments" && qc_nucleosome_lines == "all")
        fail("--pooled-fragments is read by --peak-calling all-fragments and --qc-nucleosome-lines; this run uses neither");
    }
  }

  // The one fragment file of the steps defined on a whole input.
  const std::string& whole_fragment_input() const { return samples.empty() ? fragments : pooled_fragments; }

  ClusterGraphOptions cluster_graph_options() const { return cluster_graph_options(run_call_); }
  ClusterGraphOptions cluster_graph_options(const ClusterCall& c) const {
    ClusterGraphOptions o;
    o.unit_weights = c.cluster_weights == "unit";
    o.self_loops = cluster_self_loops;
    return o;
  }

  // --leiden-engine igraph: the call as the options describe it. What the graph options ask for is passed in
  // (the tile clusters keep the graph's weights whatever --cluster-weights is).
  LeidenIgraphOptions leiden_igraph_options(const ClusterGraphOptions& go, const ClusterCall& c) const {
    LeidenIgraphOptions o;
    o.iterations = c.leiden_iterations;
    o.unit_weights = go.unit_weights;
    o.generator = c.leiden_generator == "python" ? IgraphGenerator::PythonRandom : IgraphGenerator::ScanpyRandomState;
    o.number_by_size = c.leiden_numbering == "size";
    o.min_cluster_size = static_cast<int>(c.leiden_min_cluster_size);
    return o;
  }

  // The library call whose labels the engine returns for the same seed on the same graph (--leiden-engine leidenalg
  // and igraph), with the versions the rules were observed for.
  std::string leiden_call(bool unit) const { return leiden_call(unit, run_call_); }
  std::string leiden_call(bool unit, const ClusterCall& c) const {
    const std::string& leiden_engine = c.leiden_engine;
    const std::string& leiden_generator = c.leiden_generator;
    const std::string& leiden_numbering = c.leiden_numbering;
    const int64_t leiden_min_cluster_size = c.leiden_min_cluster_size;
    const int leiden_iterations = c.leiden_iterations;
    const std::string iterations = leiden_iterations > 0 ? std::to_string(leiden_iterations) : std::string("-1");
    if (leiden_engine == "leidenalg")
      return "scanpy 1.11.5 sc.tl.leiden(resolution = " + format_double(resolution, 6) + ", random_state = --seed, use_weights = " +
             (unit ? "False" : "True") + ", n_iterations = " + iterations +
             ", flavor = \"leidenalg\"): leidenalg 0.12.0's find_partition with RBConfigurationVertexPartition on a directed "
             "graph with one arc per stored entry of the graph (an arc each way per pair)";
    if (leiden_engine != "igraph") return std::string();
    std::string call = "igraph 1.0.0 Graph.community_leiden(objective_function = \"modularity\", weights = " +
                       std::string(unit ? "None" : "the stored values") + ", resolution = " + format_double(resolution, 6) +
                       ", beta = 0.01, n_iterations = " + iterations +
                       ") on an undirected graph with one edge per stored entry of the graph (two per pair stored both ways), "
                       "drawing from " +
                       (leiden_generator == "python" ? "Python's random module after random.seed(--seed)"
                                                     : "scanpy's wrapper of numpy's RandomState(--seed)");
    if (leiden_generator == "numpy" && leiden_numbering == "library" && leiden_min_cluster_size == 0)
      call += ": scanpy 1.11.5 sc.tl.leiden(resolution = " + format_double(resolution, 6) + ", random_state = --seed, use_weights = " +
              (unit ? "False" : "True") + ", n_iterations = " + iterations + ", flavor = \"igraph\")";
    else if (leiden_generator == "python" && leiden_numbering == "size" && unit)
      call += ": SnapATAC2 2.8.0 snap.tl.leiden(resolution = " + format_double(resolution, 6) +
              ", objective_function = \"modularity\", min_cluster_size = " + std::to_string(leiden_min_cluster_size) +
              ", n_iterations = " + iterations +
              ", random_state = --seed, weighted = False) where the graph handed over is the neighbour matrix of snap.pp.knn; " +
              (c.graph == "distances"
                   ? std::string("this command hands over the neighbour matrix of this clustering (the graph `distances`), which is "
                                 "that matrix when the search is SnapATAC2's (knn-method snapatac2) on the same embedding")
                   : std::string("this command hands over its own graph (--graph), which is not that matrix"));
    else
      call += "; with these options it is the call of neither scanpy's leiden(flavor = \"igraph\") (numpy, library, no "
              "smallest cluster) nor SnapATAC2's leiden() (python, size, --cluster-weights unit)";
    return call;
  }

  AnnoyOptions annoy_options() const {
    AnnoyOptions o;
    o.n_trees = static_cast<int>(annoy_trees);
    o.search_k = annoy_search_k;
    return o;
  }

  // The search of the steps that take one of this command's own methods (the joint step, the tile clusters):
  // --knn-method scanpy is the search of a modality's own neighbours, and these steps then search as with auto.
  KnnMethod knn_method_of_other_steps() const {
    return knn_method == "scanpy" ? KnnMethod::Auto : parse_knn_method(knn_method);
  }

  // --peak-gsize table (the sum of the sequence lengths of the table) is resolved when the table is read: 0 here.
  int64_t genome_size() const {
    if (peak_gsize == "hs") return 2913022398LL;
    if (peak_gsize == "mm") return 2654621783LL;
    if (peak_gsize == "table") return 0;
    return std::strtoll(peak_gsize.c_str(), nullptr, 10);
  }
};

std::vector<int64_t> keep_indices(const std::vector<bool>& keep) {
  std::vector<int64_t> out;
  for (size_t i = 0; i < keep.size(); ++i)
    if (keep[i]) out.push_back(static_cast<int64_t>(i));
  return out;
}

template <typename T>
std::vector<T> take(const std::vector<T>& v, const std::vector<int64_t>& idx) {
  std::vector<T> out(idx.size());
  for (size_t i = 0; i < idx.size(); ++i) out[i] = v[idx[i]];
  return out;
}

// Re-index the fragment store to a subset of cells (drops the others).
void subset_store(FragmentStore& store, const std::vector<int64_t>& keep, int threads) {
  std::vector<int32_t> map(store.n_cells, -1);
  for (size_t i = 0; i < keep.size(); ++i) map[keep[i]] = static_cast<int32_t>(i);
#pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, threads))
  for (size_t c = 0; c < store.by_chrom.size(); ++c) {
    auto& v = store.by_chrom[c];
    size_t w = 0;
    for (size_t r = 0; r < v.size(); ++r) {
      const int32_t m = map[v[r].cell];
      if (m < 0) continue;
      v[w] = v[r];
      v[w].cell = static_cast<uint32_t>(m);
      ++w;
    }
    v.resize(w);
    v.shrink_to_fit();
  }
  store.n_cells = static_cast<int64_t>(keep.size());
}

void write_vector_tsv(const std::string& path, const std::string& h1, const std::string& h2,
                      const std::vector<int64_t>& v, int64_t offset) {
  std::ofstream out(path);
  out << h1 << '\t' << h2 << '\n';
  for (size_t i = 0; i < v.size(); ++i) out << static_cast<int64_t>(i) + offset << '\t' << v[i] << '\n';
}

class Pipeline {
 public:
  Pipeline(const Params& p, const Args& args, const Value& spec)
      : p_(p), args_(args), spec_(spec), protein_norm_(p.protein_norm) {}

  int run() {
    make_dirs(p_.out_dir);
    make_dirs(join_path(p_.out_dir, "tables"));
    set_num_threads(p_.threads);
    rec_.params()["command_line_options"] = args_.as_value();
    rec_.params()["resolved"] = resolved_params();
    if (spec_.is_dict()) {
      rec_.params()["compatibility_spec"] = spec_;
      rec_.add_input("compatibility_spec", spec_.find("path")->as_string(), true);
      rec_.add_input("compatibility_mappings", spec_.find("mapping_catalog")->as_string(), true);
    }
    load_inputs();
    // Record the effective key; a single capture retains the previous auto record.
    if (p_.qc_sample_key == "auto-capture")
      rec_.params()["resolved"]["qc_sample_key"] = capture_sample_key(p_.qc_sample_key);
    if (p_.doublet_sample_key == "auto-capture")
      rec_.params()["resolved"]["doublet_sample_key"] = capture_sample_key(p_.doublet_sample_key);
    if(p_.doublets=="doubletfinder" && p_.doubletfinder_order_record) initialize_doubletfinder_order();
    if (p_.scrublet_configured)
      rec_.params()["resolved"]["doublet_compat_applied_to_RNA"] =
          p_.doublets == "scrublet" && has_rna_ && p_.doublet_modality != "atac";
    if (p_.doublets == "iterative-xgb" || p_.doublets == "doubletfinder") {
      if (!has_rna_)
        fail(p_.doublets + " scores RNA counts and this input has no RNA modality; select --doublets scrublet "
             "(ATAC scores, flags only) or --doublets none");
      resolve_doublet_samples();
    }
    compute_qc();
    if (p_.doublets == "iterative-xgb" && p_.doublet_stage == "pre-qc") score_iterative_doublets();
    if (p_.doublets == "scrublet" && p_.doublet_stage == "pre-qc" && has_rna_ && p_.doublet_modality != "atac")
      score_scrublet_rna();
    if (p_.doublets == "doubletfinder" && p_.doublet_stage == "pre-qc") score_doubletfinder();
    filter_cells();
    filter_genes();
    // SnapATAC2 selects its features on the cells that pass the filter, before its doublet step removes any.
    if (p_.atac_features == "snapatac2") select_tile_features();
    // The doublet step. SnapATAC2's own (--doublets snapatac2: pp.scrublet on the selected tiles, filter_doublets)
    // reads tiles_ and tile_features_ as select_tile_features leaves them, on the cells that passed the filters, and
    // removes its cells through apply_doublet_filter, after which the rows of the tile matrix are the kept cells.
    if (p_.doublets == "snapatac2") detect_doublets_snapatac2();
    else detect_doublets_rna();
    process_rna();
    process_protein();
    compute_tiles();
    // The reduction on the tile matrix comes before the peaks, which can then be called on the ATAC clusters.
    if (p_.reduction_on_tiles()) process_atac_tiles();
    call_peaks();
    count_features();
    release_fragments();
    process_atac();
    if (p_.joint == "multi-spectral") joint_multi_spectral();
    joint_embedding();
    write_coverage();
    compute_markers();
    compute_marker_regions();
    write_outputs();
    return 0;
  }

 private:
  Value resolved_params() const {
    Value v = Value::dict();
    v["seed"] = static_cast<int64_t>(p_.seed);
    v["threads"] = static_cast<int64_t>(p_.threads);
    v["cell_filter"] = p_.cell_filter;
    v["dialect"] = p_.dialect;
    v["qc_sample_key"] = p_.qc_sample_key;
    v["mitochondrial_filter"] = p_.max_rna_pct_mito < 0 ? "median-plus-3mad" : "fixed";
    // Recorded when one of the options was given; without them the record is that of earlier builds.
    if (p_.qc_conventions_given) {
      v["qc_compat"] = p_.qc_compat;
      v["qc_fragment_count"] = p_.qc_fragment_count;
      v["qc_tsse"] = p_.qc_tsse;
      v["qc_nucleosome_signal"] = p_.qc_nucleosome_signal;
      v["qc_nucleosome_lines"] = p_.qc_nucleosome_lines;
      if (p_.qc_compat == "signac") {
        v["qc_compat_reference"] =
            "Signac 1.15.0: CountFragments (frequency_count), TSSEnrichment(fast = TRUE), NucleosomeSignal(n = ncol(object) * 5000)";
        std::vector<std::string> not_reproduced;
        if (p_.qc_nucleosome_lines != "cells:5000")
          not_reproduced.push_back(
              "nucleosome signal lines: NucleosomeSignal reads the first ncol(object) * 5000 lines of the fragment file by default; this run was given --qc-nucleosome-lines " +
              p_.qc_nucleosome_lines + (p_.qc_nucleosome_lines == "all" ? " (its n = NULL)" : ""));
        else
          not_reproduced.push_back(
              "nucleosome signal lines: the limit is 5,000 times the cells of this command before the filter, as ncol(object) counts the cells of the object at the call; a command given another cell list than that object's has another limit. Which lines Signac's reader counts (data lines in the order of the file, comment lines not counted, every barcode) was established by running it on constructed files, its R code having been read; the lines of a sidecar are its records in their order");
        if (p_.qc_fragment_count != "all")
          not_reproduced.push_back(
              "fragment count: CountFragments counts every fragment of a cell, the mitochondrial ones included; this run was given --qc-fragment-count nuclear");
        if (p_.qc_tsse != "signac")
          not_reproduced.push_back("TSS enrichment: this run was given --qc-tsse suite, another definition than TSSEnrichment");
        if (p_.qc_nucleosome_signal != "signac")
          not_reproduced.push_back(
              "nucleosome signal: NucleosomeSignal counts lengths above 147 and below 294 over lengths below 147 on every chromosome; this run was given --qc-nucleosome-signal suite");
        for (const char* item : {
            "fragments: the store holds the fragments of the cells of this command on the chromosomes of --chrom-sizes, up to 65,535 bp long; Signac reads every row of the fragment file (so does the nucleosome signal here when --qc-nucleosome-lines sets a limit: it reads the input itself)",
            "TSS positions: the gene records of --gtf with gene type protein_coding (start on +, end on -); Signac takes the extent of all records of a gene, which is the gene record in a GTF that has one",
            "TSS enrichment of a cell without fragment ends in the flank windows: divided by the mean flank value of the cells of this run (the cells before the filter), as Signac divides by the mean over the cells of its object; with other cells in the run the value of such a cell is another",
            "TSS.percentile and nucleosome_percentile are not computed",
            "the thresholds, the RNA criteria and the mitochondrial limit are this command's; Signac sets none"})
          not_reproduced.push_back(item);
        v["qc_compat_not_reproduced"] = not_reproduced;
      } else if (p_.qc_compat == "snapatac2") {
        v["qc_compat_reference"] =
            "SnapATAC2 2.8.0 at its defaults: pp.import_fragments(min_num_fragments = 200, chrM = [\"chrM\", \"M\"]) with "
            "chrom_sizes = snap.genome.hg38 (no default exists: the tutorial's value), metrics.tsse(exclude_chroms = "
            "[\"chrM\", \"M\"]), pp.filter_cells(min_counts = 1000, min_tsse = 5.0, max_counts = None, max_tsse = None)";
        std::vector<std::string> not_reproduced;
        if (p_.atac_sequences != "primary" || p_.atac_sequence_order != "bytes")
          not_reproduced.push_back(
              "sequences: the tutorial's chrom_sizes are the chromosomes 1 to 22, X, Y and M, which the object holds in byte "
              "order of their names; this run was given --atac-sequences " + p_.atac_sequences + " --atac-sequence-order " +
              p_.atac_sequence_order);
        if (p_.atac_import_min_fragments != 200)
          not_reproduced.push_back("import: the function's default is min_num_fragments = 200; this run was given "
                                   "--atac-import-min-fragments " + std::to_string(p_.atac_import_min_fragments));
        if (p_.qc_tsse != "snapatac2" || p_.qc_fragment_count != "nuclear")
          not_reproduced.push_back("metrics: this run was given --qc-tsse " + p_.qc_tsse + " --qc-fragment-count " +
                                   p_.qc_fragment_count + ", other definitions than metrics.tsse and n_fragment");
        if (p_.min_atac_fragments != 1000 || p_.min_tsse != 5 || p_.nucleosome_filter)
          not_reproduced.push_back(
              "filter: filter_cells' defaults are n_fragment >= 1000 and tsse >= 5 and SnapATAC2 has no nucleosome "
              "criterion; this run was given --min-atac-fragments " + format_double(p_.min_atac_fragments, 8) + " --min-tsse " +
              format_double(p_.min_tsse, 8) + " --max-nucleosome-signal " +
              (p_.nucleosome_filter ? format_double(p_.max_nucleosome_signal, 8) : std::string("none")));
        for (const char* item : {
            "sequences: --atac-sequences primary takes the sequences of --chrom-sizes named chr1, chr2, ... by number, chrX, chrY and chrM (or the same without the prefix); for GRCh38 these are the 25 sequences of snap.genome.hg38 with the lengths of the reference index. Another dictionary of the package, or another assembly's lengths, is not read",
            "import: with sorted_by_barcode = False (the tutorial's value for a file sorted by position) the package first counts a barcode's lines on every sequence and keeps the barcodes with at least min_num_fragments; a barcode with that many fragments outside the mitochondrial sequences of the table has that many lines, so the rule applied here (n_fragment >= the minimum) gives the same cells and the lines are not counted a second time",
            "import: a cell below the minimum is not in SnapATAC2's object; here it stays in the tables with atac_imported False, without a TSS enrichment, and fails the filter",
            "fragments: the store holds fragments up to 65,535 bp and duplicate counts up to 65,535 (SnapATAC2 keeps longer fragments and larger counts); a file with a strand column (single-ended fragments) is not read as SnapATAC2 reads it",
            "order of the cells: the object of import_fragments holds its cells in byte order of the barcodes; here the cells stay in the order of the input, as the reference chain reorders them",
            "the RNA criteria (--min-rna-counts, --min-rna-genes, the mitochondrial limit) are this command's; filter_cells sets none",
            "the atac_nucleosome_signal column and the other ATAC columns of the cell table are this command's; SnapATAC2 computes none of them"})
          not_reproduced.push_back(item);
        v["qc_compat_not_reproduced"] = not_reproduced;
      }
    }
    // The options of the SnapATAC2-style chain: recorded when one of them was given or set by a value.
    if (p_.snapatac2_options_given) {
      v["atac_sequences"] = p_.atac_sequences;
      v["atac_sequence_order"] = p_.atac_sequence_order;
      v["atac_import_min_fragments"] = p_.atac_import_min_fragments;
      v["max_nucleosome_signal"] = p_.nucleosome_filter ? Value(p_.max_nucleosome_signal) : Value("none");
      v["atac_reduction_input"] = p_.atac_reduction_input;
      v["peak_tag_ends"] = p_.peak_tag_ends;
      v["peak_keep_dup"] = p_.peak_keep_dup;
      v["peak_call_summits"] = p_.peak_call_summits;
      v["peak_min_fold"] = p_.peak_min_fold;
      v["peak_gsize"] = p_.peak_gsize;
      v["peak_matrix_order"] = p_.peak_matrix_order;
      auto call_value = [&](const ClusterCall& c) {
        Value x = Value::dict();
        x["knn_k"] = static_cast<int64_t>(c.knn_k);
        x["knn_method"] = c.knn_method;
        x["graph"] = c.graph;
        x["leiden_engine"] = c.leiden_engine;
        x["cluster_weights"] = c.cluster_weights;
        if (c.leiden_engine == "leidenalg" || c.leiden_engine == "igraph") {
          x["leiden_iterations"] = c.leiden_iterations > 0 ? Value(static_cast<int64_t>(c.leiden_iterations)) : Value("until-stable");
          if (c.leiden_engine == "igraph") {
            x["leiden_generator"] = c.leiden_generator;
            x["leiden_numbering"] = c.leiden_numbering;
            x["leiden_min_cluster_size"] = c.leiden_min_cluster_size;
          }
          x["leiden_call"] = p_.leiden_call(c.cluster_weights == "unit", c);
        }
        return x;
      };
      if (p_.atac_call.own) v["atac_cluster_call"] = call_value(p_.atac_call);
      if (p_.joint == "multi-spectral") {
        v["joint_cluster_call"] = call_value(p_.joint_call);
        v["joint_n_comps"] = static_cast<int64_t>(p_.joint_n_comps);
        v["joint_rna_n_hvg"] = p_.joint_rna_n_hvg;
        v["joint_rna_target_sum"] = p_.joint_rna_target_sum;
      }
    }
    v["doublets"] = p_.doublets;
    v["doublet_stage"] = p_.doublet_stage;
    v["doublet_sample_key"] = p_.doublet_sample_key;
    if (p_.doublets == "iterative-xgb") v["doublet_runs"] = p_.doublet_runs;
    if (!p_.doublet_calls.empty()) v["doublet_calls"] = p_.doublet_calls;
    v["doublet_action"] = p_.doublet_action;
    if (p_.scrublet_configured || p_.doublet_compat == "scrublet") {
      v["doublet_compat"] = p_.doublet_compat;
      v["doublet_scrublet_options"] = scrublet_resolved_options(p_.scrublet_options);
      v["doublet_scrublet_options"]["expected_doublet_rate"] = p_.doublet_rate > 0 ? Value(p_.doublet_rate) : Value("auto, resolved per group");
      v["doublet_batch_mode"] = p_.doublet_batch_mode;
      v["doublet_min_sample_cells"] = p_.doublet_min_sample_cells;
    }
    if (p_.doublets == "snapatac2" || p_.doublet_compat == "snapatac2") {
      v["doublet_compat"] = p_.doublet_compat;
      v["doublet_modality"] = p_.doublet_modality;
      v["doublet_batch_mode"] = p_.doublet_batch_mode;
      Value o = Value::dict();
      o["n_comps"] = static_cast<int64_t>(p_.snapatac2_doublets.n_comps);
      o["sim_doublet_ratio"] = p_.snapatac2_doublets.sim_doublet_ratio;
      o["expected_doublet_rate"] = p_.snapatac2_doublets.expected_doublet_rate;
      o["n_neighbors"] = p_.snapatac2_doublets.n_neighbors > 0 ? Value(static_cast<int64_t>(p_.snapatac2_doublets.n_neighbors))
                                                                : Value("auto: round(0.5 sqrt(cells)), halves to the even number");
      o["random_state"] = static_cast<int64_t>(p_.snapatac2_doublets.random_state);
      o["threshold"] = p_.doublet_threshold;
      if (p_.doublet_threshold == "bayesian-mixture") o["probability_threshold"] = p_.doublet_probability;
      else o["score_threshold"] = p_.doublet_score_threshold;
      o["cell_order"] = p_.doublet_cell_order;
      o["mixture_n_init"] = static_cast<int64_t>(p_.snapatac2_doublets.mixture_n_init);
      o["mixture_max_iter"] = static_cast<int64_t>(p_.snapatac2_doublets.mixture_max_iter);
      v["doublet_snapatac2_options"] = o;
      if (p_.doublet_compat == "snapatac2") {
        v["doublet_compat_reference"] =
            "SnapATAC2 2.8.0 at its defaults: pp.scrublet(features = \"selected\", n_comps = 15, sim_doublet_ratio = 2.0, "
            "expected_doublet_rate = 0.1, n_neighbors = None, use_approx_neighbors = False, random_state = --seed), whose "
            "mixture is scikit-learn 1.9.1's BayesianGaussianMixture(n_components = 2, n_init = 10, max_iter = 1000, "
            "random_state = --seed), and pp.filter_doublets(probability_threshold = 0.5, score_threshold = None)";
        std::vector<std::string> not_reproduced;
        for (const std::string& item : p_.snapatac2_doublets_overridden)
          not_reproduced.push_back("given beside the value: " + item);
        for (const char* item : {
            "order of the cells: the pairs are drawn by position, so the result depends on the order of the cells in the object. --doublet-cell-order input is the order of the input of this command (the RNA count matrix of the input object), which is the order the reference chain gives its objects before the step; the object pp.import_fragments makes holds its cells in byte order of the barcodes (--doublet-cell-order barcodes), and another order draws other pairs",
            "cells: the step reads the cells that passed the cell filter of this run (both modalities' criteria) and the tiles pp.select_features chose on them; with another filter or other input cells the cells, the tiles and the pairs are others",
            "embedding: pp.scrublet embeds the cells and the simulated doublets by tl.spectral, which takes its eigenpairs from ARPACK started at a random vector (always seed 0 inside pp.scrublet); here they come from a Lanczos iteration of this command run to machine precision. The two agree to the rounding of a converged decomposition, not bit for bit",
            "a cell paired with itself: such a simulated doublet has the cell's own position up to that rounding, so which of the two is the last neighbour of a third row, and with it one count of simulated neighbours of that row, is decided below rounding; 0 to 3 rows of a run differ from SnapATAC2's in this way, as SnapATAC2's own differ under another BLAS kernel (results.doublets.pairs_of_a_cell_with_itself counts the pairs)",
            "rows at exactly the same distance at the last place of a neighbour list are settled by the layout of SnapATAC2's k-d tree, which is not reproduced; the lower index is kept here (results.doublets.rows_with_a_tie_at_the_last_place counts them)",
            "mixture: scikit-learn takes three sums of every iteration from the BLAS, whose order depends on the kernel; here they are added in the order of the samples. The fitted parameters and the probabilities agree to about 1e-13, not bit for bit",
            "not implemented: use_approx_neighbors = True, a list of objects (one call per capture: --doublet-batch-mode separate), and features other than the selected tiles",
            "seed: --seed is random_state of the pairs and of the mixture; the embedding reads none"})
          not_reproduced.push_back(item);
        v["doublet_compat_not_reproduced"] = not_reproduced;
      }
    }
    if(p_.doublets=="doubletfinder" || p_.doublet_compat=="doubletfinder") {
      v["doublet_compat"]=p_.doublet_compat;
      v["doublet_doubletfinder_options"]=doubletfinder_resolved_options(p_.doubletfinder_options);
      if(p_.doubletfinder_order_record) {
        v["doublet_cell_order"]=p_.doublet_cell_order;
        v["doublet_gene_order"]=p_.doublet_gene_order;
      }
      v["doublet_batch_mode"]=p_.doublet_batch_mode;
      v["doublet_compat_applied_to_RNA"]=p_.doublets=="doubletfinder";
    }
    v["rna_norm"] = p_.rna_norm;
    v["rna_target_sum"] = p_.rna_target_median ? Value("median") : Value(p_.rna_target_sum);
    v["rna_hvg"] = p_.rna_hvg;
    v["rna_n_hvg"] = p_.rna_n_hvg;
    v["rna_reduction"] = p_.rna_reduction;
    v["rna_n_pcs"] = static_cast<int64_t>(p_.rna_n_pcs);
    v["rna_pca_clip"] = p_.rna_pca_clip;
    // Recorded when one of the options was given; without them the record is that of earlier builds.
    if (p_.rna_conventions_given) {
      v["rna_compat"] = p_.rna_compat;
      v["rna_hvg_fit"] = p_.rna_hvg_fit;
      if (p_.rna_compat == "seurat5" || p_.rna_loess_arithmetic_given)
        v["rna_loess_arithmetic"] = p_.rna_loess_arithmetic;
      v["rna_pca_center"] = p_.rna_pca_center;
      v["rna_pca_start"] = p_.rna_pca_start;
      v["rna_pca_extra_work"] = p_.rna_pca_extra_work > 0 ? Value(static_cast<int64_t>(p_.rna_pca_extra_work)) : Value("auto");
      v["rna_pca_precision"] = p_.rna_pca_precision;
      if (p_.rna_compat == "seurat5") {
        v["rna_compat_reference"] =
            "Seurat 5.3.0 at its defaults: NormalizeData(normalization.method = \"LogNormalize\", scale.factor = 10000), "
            "FindVariableFeatures(selection.method = \"vst\", nfeatures = 2000), ScaleData(scale.max = 10), RunPCA(npcs = 50, approx = TRUE)";
        std::vector<std::string> not_reproduced;
        if (p_.rna_n_hvg != 2000 || p_.rna_n_pcs != 50 || p_.rna_pca_clip != 10 || p_.rna_target_sum != 1e4)
          not_reproduced.push_back(
              "numbers: the functions' defaults are 10,000 (scale.factor), 2,000 variable genes, a clip at 10 and 50 components; this run was given --rna-target-sum " +
              format_double(p_.rna_target_sum, 8) + ", --rna-n-hvg " + std::to_string(p_.rna_n_hvg) + ", --rna-pca-clip " +
              format_double(p_.rna_pca_clip, 6) + ", --rna-n-pcs " + std::to_string(p_.rna_n_pcs));
        if (p_.rna_hvg != "vst" || p_.rna_hvg_fit != "interpolated")
          not_reproduced.push_back(
              "variable genes: Seurat's expected variance is R's loess with its interpolated surface; this run was given --rna-hvg-fit direct or --rna-hvg none");
        if (p_.rna_loess_arithmetic != "seurat5")
          not_reproduced.push_back(
              "variable-gene order: --rna-loess-arithmetic native uses the earlier fit arithmetic; tiny score differences can reorder near-tied genes and assign PCA's starting draws to different genes");
        if (p_.rna_pca_center)
          not_reproduced.push_back(
              "centring: Seurat's RunPCA decomposes the clipped matrix without centring it again; this run was given --rna-pca-center yes");
        if (p_.rna_pca_start != "r" || p_.rna_pca_extra_work != 7)
          not_reproduced.push_back(
              "decomposition: R's irlba starts from the vector R draws for seed.use and works in --rna-n-pcs + 7 dimensions; this run was given another --rna-pca-start or --rna-pca-extra-work");
        if (p_.rna_norm != "shifted-log" || p_.rna_reduction != "pca")
          not_reproduced.push_back(
              "this run was given another --rna-norm or --rna-reduction than Seurat's LogNormalize and PCA");
        for (const char* item : {
            "decomposition: from R's start vector and in R's working dimension the iterations follow those of the irlba library R calls closely, not exactly; both stop at a tolerance of 1e-5, which leaves the last component short of convergence, so the last component can differ by up to about 3e-4 of a coordinate (two values of RunPCA's seed.use differ by about 1e-3 there) and a few cells' neighbours can differ; the other components agree to about 1e-6",
            "seed: --seed is RunPCA's seed.use (Seurat's default is 42)",
            p_.rna_pca_precision == "double"
                ? "precision: the object holds the normalized values, and the embedding, in single precision; the scaling and the decomposition read the normalized values in double precision, as Seurat's"
                : "precision: this run was given --rna-pca-precision single: the scaling and the decomposition read the normalized values in single precision, Seurat's in double; the leading components then differ from Seurat's at about the last digit of single precision",
            "signs: each component is given the sign that makes its largest loading positive; Seurat keeps the sign the decomposition returns",
            "a gene whose mean is more than --rna-pca-clip standard deviations above zero is also clipped from below here (Seurat clips from above only); the record of the embedding names the dense path when that happens"})
          not_reproduced.push_back(item);
        v["rna_compat_not_reproduced"] = not_reproduced;
      }
    }
    // The scanpy-style options: recorded when one of them was given or set by the value.
    if (p_.rna_scanpy_options_given) {
      v["rna_norm_arith"] = p_.rna_norm_arith;
      v["rna_gene_min_cells"] = p_.rna_gene_min_cells;
      if (p_.rna_hvg == "seurat") {
        v["rna_hvg_min_mean"] = p_.rna_hvg_min_mean;
        v["rna_hvg_max_mean"] = p_.rna_hvg_max_mean;
        v["rna_hvg_min_disp"] = p_.rna_hvg_min_disp;
      }
      v["rna_sum_stripes"] = static_cast<int64_t>(p_.rna_sum_stripes);
      v["rna_pca_scale"] = p_.rna_pca_scale;
      v["rna_pca_solver"] = p_.rna_pca_solver;
      v["rna_embedding_precision"] = p_.rna_embedding_precision;
      if (p_.rna_compat == "scanpy") {
        v["rna_compat_reference"] =
            "scanpy 1.11.5: the steps of the package's tutorial (Preprocessing and clustering), each with the function's own "
            "defaults: filter_genes(min_cells = 3) (the tutorial's value; the function has no default), "
            "normalize_total(target_sum = None), log1p(), highly_variable_genes(flavor = \"seurat\", n_top_genes = None, "
            "min_mean = 0.0125, max_mean = 3, min_disp = 0.5, n_bins = 20), pca(n_comps = None, svd_solver = None, dtype = "
            "\"float32\", random_state = --seed) on the log-normalized values of the variable genes; the tutorial does not "
            "call scale()";
        std::vector<std::string> not_reproduced;
        if (p_.rna_gene_min_cells != 3)
          not_reproduced.push_back("gene filter: the tutorial's call is filter_genes(min_cells = 3); this run was given --rna-gene-min-cells " +
                                   std::to_string(p_.rna_gene_min_cells) +
                                   (p_.rna_gene_min_cells == 0 ? " (every gene of the input is kept, as for an input that holds the filtered genes)" : ""));
        if (p_.rna_norm != "shifted-log" || !p_.rna_target_median || p_.rna_norm_arith != "scanpy")
          not_reproduced.push_back(
              "normalization: normalize_total's default target is the median of the cells' totals and its arithmetic is single precision; this run was given --rna-norm " +
              p_.rna_norm + ", --rna-target-sum " + (p_.rna_target_median ? std::string("median") : format_double(p_.rna_target_sum, 8)) +
              ", --rna-norm-arith " + p_.rna_norm_arith);
        if (p_.rna_hvg != "seurat" || p_.rna_n_hvg != 0 || p_.rna_hvg_min_mean != 0.0125 || p_.rna_hvg_max_mean != 3.0 ||
            p_.rna_hvg_min_disp != 0.5)
          not_reproduced.push_back(
              "variable genes: the function's default is flavor \"seurat\" with the cut-offs 0.0125 < mean < 3 and normalized dispersion above 0.5, which give a variable number of genes; this run was given --rna-hvg " +
              p_.rna_hvg + ", --rna-n-hvg " + std::to_string(p_.rna_n_hvg) +
              (p_.rna_hvg == "seurat" ? ", --rna-hvg-min-mean " + format_double(p_.rna_hvg_min_mean, 8) + ", --rna-hvg-max-mean " +
                                            format_double(p_.rna_hvg_max_mean, 8) + ", --rna-hvg-min-disp " + format_double(p_.rna_hvg_min_disp, 8)
                                      : std::string()) +
              (p_.rna_hvg == "seurat" && p_.rna_n_hvg == 2000 ? " (n_top_genes = 2000 is the call of scanpy's tutorial)" : "") +
              (p_.rna_hvg == "seurat-v3" ? " (scanpy's flavor \"seurat_v3\" on counts)" : ""));
        if (p_.rna_pca_scale)
          not_reproduced.push_back(
              std::string("scaling: the current tutorial does not call scale; this run was given --rna-pca-scale yes") +
              (p_.rna_pca_clip > 0 ? " --rna-pca-clip " + format_double(p_.rna_pca_clip, 6) +
                                         ", scale(max_value = " + format_double(p_.rna_pca_clip, 6) + ") (10 is the legacy tutorial's call)"
                                   : std::string(", scale() at its defaults (no clip)")) +
              ". The matrix is then dense double precision, scanpy's embedding does not depend on the seed beyond rounding, and the embedding here is scanpy's to a few single-precision values in the last place");
        if (p_.rna_n_pcs != 50 || p_.rna_pca_solver != "exact" || p_.rna_embedding_precision != "single" || p_.rna_reduction != "pca")
          not_reproduced.push_back(
              "decomposition: the defaults are 50 components, ARPACK run to machine precision and an embedding in single precision; this run was given --rna-n-pcs " +
              std::to_string(p_.rna_n_pcs) + ", --rna-pca-solver " + p_.rna_pca_solver +
              ", --rna-embedding-precision " + p_.rna_embedding_precision + ", --rna-reduction " + p_.rna_reduction);
        if (p_.rna_sum_stripes != 1)
          not_reproduced.push_back("sums: this run was given --rna-sum-stripes " + std::to_string(p_.rna_sum_stripes) +
                                   ", the partial sums of a scanpy process with that many numba threads");
        for (const char* item : {
            "gene filter: the genes are counted over the cells that pass this command's cell filter, before its doublet step removes any (the order of scanpy's tutorial: filter_cells, filter_genes, scrublet); given a list of cells that another chain kept after its own filters, the count is over those cells, and a gene at the limit can be kept there and removed here or the reverse",
            "decomposition without scale (the value): scanpy hands the sparse single-precision matrix of the variable genes to scikit-learn's PCA(svd_solver = \"arpack\"), which subtracts the column means implicitly and runs ARPACK (scipy's svds, tolerance 0) in single precision from the start vector uniform(-1, 1) of RandomState(seed); the embedding U x S is single precision and moves with the seed in nearly every value. Here the centred values are decomposed in double precision (the eigenvectors of the smaller cross-product matrix), without a seed, and the embedding is rounded to single precision: it agrees with scanpy's for a seed as closely as scanpy's own embeddings of two seeds agree, not value for value",
            "decomposition with scale (--rna-pca-scale yes): scanpy's matrix is dense double precision and ARPACK runs to machine precision, so its embedding does not depend on the seed beyond rounding; the embedding here is scanpy's to rounding (a few single-precision values differ in the last place, as scanpy's own embeddings of two seeds do)",
            "seed: --seed is pca's random_state; the embedding here does not depend on it",
            "sums: scanpy adds each gene's values in as many partial sums as numba has threads (--rna-sum-stripes; 1 here unless given), so the last digits of its means and deviations can depend on the machine's thread count",
            "highly_variable_genes(batch_key = ...), the per-sample selection of scanpy's tutorial, is not implemented: the genes are selected once over all cells; normalize_total(exclude_highly_expressed = True) is not reproduced",
            "the output object holds the log-normalized values in X and the counts in a layer; with --rna-pca-scale yes the scaled matrix scanpy leaves in X is not stored (its mean and deviation per gene are, in var); var holds the normalized dispersion before scanpy rounds it to single precision"})
          not_reproduced.push_back(item);
        v["rna_compat_not_reproduced"] = not_reproduced;
      }
    }
    v["tile_matrix"] = p_.tile_matrix;
    v["tile_size"] = p_.tile_size;
    v["tile_counting"] = p_.tile_counting;
    v["gene_activity"] = p_.gene_activity;
    v["gene_activity_upstream"] = p_.gene_activity_upstream;
    if (p_.gene_activity_conventions_given) {
      v["gene_activity_max_width"] = p_.gene_activity_max_width > 0 ? Value(p_.gene_activity_max_width) : Value("none");
      v["gene_activity_counting"] = p_.gene_activity_counting;
    }
    if (p_.gene_activity_norm_given) {
      v["gene_activity_min_cells"] = p_.gene_activity_min_cells;
      v["gene_activity_norm"] = p_.gene_activity_norm;
      v["gene_activity_target_sum"] = p_.gene_activity_target_median ? Value("median") : Value(p_.gene_activity_target_sum);
    }
    v["gene_types"] = p_.gene_types;
    v["peak_calling"] = p_.peak_calling;
    v["peak_groups"] = p_.peak_groups;
    v["peak_pvalue"] = p_.peak_pvalue;
    v["peak_qvalue"] = p_.peak_qvalue;
    v["peak_min_length"] = p_.peak_min_length;
    v["peak_max_gap"] = p_.peak_max_gap;
    v["peak_genome_size"] = p_.peak_gsize == "table" ? Value("the sum of the sequence lengths of the table (results.peaks.genome_size)")
                                                     : Value(p_.genome_size());
    v["peak_fragment_weight"] = p_.peak_fragment_weight;
    v["peak_compat"] = p_.peak_compat;
    v["peak_pileup"] = p_.peak_pileup;
    v["peak_merge"] = p_.peak_merge;
    v["peak_mito_fragments"] = p_.peak_mito_fragments;
    v["peak_half_width"] = p_.peak_half_width;
    v["peak_rank"] = p_.peak_rank;
    v["peak_counting"] = p_.peak_counting;
    if (p_.peak_compat == "signac") {
      v["peak_compat_reference"] =
          "Signac 1.15.0 at its defaults: CallPeaks(group.by = NULL, effective.genome.size = 2.7e9, additional.args = NULL) "
          "with MACS3 and Signac's command (one call on the assay's fragment file), FeatureMatrix on that set, "
          "GeneActivity(extend.upstream = 2000, extend.downstream = 0, biotypes = \"protein_coding\", max.width = 5e5)";
      std::vector<std::string> not_reproduced;
      if (p_.peak_calling != "all-fragments")
        not_reproduced.push_back(
            "peak calling: CallPeaks without group.by makes one MACS call on the assay's fragment file, every barcode in it; this run was given --peak-calling " +
            p_.peak_calling + " (with groups this is CallPeaks(group.by): one call per group on the group's cells, the intervals that overlap or touch joined)");
      if (p_.genome_size() != 2700000000LL || !(p_.peak_qvalue == 0.05))
        not_reproduced.push_back(
            "threshold and genome size: CallPeaks' own are MACS3's q 0.05 and -g 2.7e9; this run was given " +
            std::string(p_.peak_qvalue > 0 ? "--peak-qvalue " + format_double(p_.peak_qvalue, 6) : "--peak-pvalue " + format_double(p_.peak_pvalue, 6)) +
            " and a genome size of " + std::to_string(p_.genome_size()));
      if (p_.gene_activity_max_width != 500000 || p_.gene_activity_counting != "fragment" || p_.gene_activity != "gene-body-promoter" ||
          p_.gene_activity_upstream != 2000 || p_.gene_activity_downstream != 0)
        not_reproduced.push_back(
            "gene activity: GeneActivity's defaults are the gene body with 2,000 bp upstream, genes under 500,000 bp, counted with FeatureMatrix (every region a fragment overlaps); this run was given another --gene-activity, --gene-activity-upstream, --gene-activity-max-width or --gene-activity-counting");
      if (p_.peak_pileup != "shifted-tag" || p_.peak_min_length != 0 || p_.peak_max_gap != 0)
        not_reproduced.push_back(
            "pile-up: CallPeaks hands MACS one tag per fragment (-f BED --nomodel --shift -100 --extsize 200) with MACS's own minimum length and gap; this run was given another --peak-pileup, --peak-min-length or --peak-max-gap");
      if (p_.peak_merge != "union")
        not_reproduced.push_back("merge: CallPeaks joins the groups' intervals that overlap or touch; this run was given --peak-merge fixed-width");
      if (p_.peak_mito_fragments != "include")
        not_reproduced.push_back("mitochondrial fragments: CallPeaks hands every fragment of a group to MACS; this run was given --peak-mito-fragments exclude");
      if (p_.peak_counting != "fragment")
        not_reproduced.push_back(
            "peak matrix: FeatureMatrix adds 1 for every peak a fragment overlaps, also a peak between its ends; this run was given another --peak-counting");
      if (p_.peak_matrix_order != "signac")
        not_reproduced.push_back("peak row order: Signac keeps CallPeaks rows; this run was given --peak-matrix-order " + p_.peak_matrix_order);
      for (const char* item : {
          "peak names: chrom:start-end with the 0-based start here; Signac names the same interval chrom-start-end with the 1-based start",
          "sequences and lengths: the caller is handed every fragment of the input whatever its sequence and length, as MACS reads the file; peaks on a sequence that --chrom-sizes does not hold are left out (results.peaks counts them), and the matrices count the fragments of the store (the cells of this command, up to 65,535 bp)",
          "one call (--peak-calling all-fragments): its intervals are the peak set, as CallPeaks returns them; intervals that touch would be joined here (--peak-merge union) and MACS's own minimum gap leaves none",
          "gene extents: the gene records of --gtf with the gene types of --gene-types; GeneActivity takes the extent of all records of a gene in the annotation of the object, which is the gene record in a GTF that has one, and the gene_biotype of its first record"})
        not_reproduced.push_back(item);
      v["peak_compat_not_reproduced"] = not_reproduced;
    } else if (p_.peak_compat == "snapatac2") {
      v["peak_compat_reference"] =
          "SnapATAC2 2.8.0 at its defaults: tl.macs3(groupby = the clusters of tl.leiden, qvalue = 0.05, shift = -100, "
          "extsize = 200, call_broad_peaks = False, nolambda = False) through MACS3 3.0.4, tl.merge_peaks(half_width = 250), "
          "pp.make_peak_matrix(counting_strategy = \"paired-insertion\"), pp.make_gene_matrix(id_type = \"gene\", upstream = "
          "2000, downstream = 0, include_gene_body = True, counting_strategy = \"paired-insertion\")";
      std::vector<std::string> not_reproduced;
      if (p_.peak_calling != "cluster" || p_.peak_groups != "atac-leiden")
        not_reproduced.push_back("groups: the tutorial calls peaks per ATAC cluster (groupby = \"leiden\"; the argument has no "
                                 "default); this run was given --peak-calling " + p_.peak_calling + " --peak-groups " + p_.peak_groups);
      if (p_.peak_pileup != "shifted-tag" || p_.peak_tag_ends != "both" || p_.peak_keep_dup != "all" || !p_.peak_call_summits ||
          p_.peak_min_fold != 1.0 || p_.peak_mito_fragments != "include")
        not_reproduced.push_back(
            "tags and calls: SnapATAC2 hands MACS3 both ends of every fragment of the group's cells as tags (mitochondrial "
            "ones included, no duplicate filter), asks for sub-peak summits and drops calls with a fold enrichment below 1; "
            "this run was given another --peak-pileup, --peak-tag-ends, --peak-keep-dup, --peak-call-summits, --peak-min-fold "
            "or --peak-mito-fragments");
      if (!(p_.peak_qvalue == 0.05) || p_.peak_gsize != "table" || p_.peak_min_length != 200 || p_.peak_max_gap != 30)
        not_reproduced.push_back(
            "threshold, genome size and lengths: the call's are q 0.05, the sum of the object's sequence lengths, a minimum "
            "length of 200 and a maximum gap of 30; this run was given " +
            std::string(p_.peak_qvalue > 0 ? "--peak-qvalue " + format_double(p_.peak_qvalue, 6) : "--peak-pvalue " + format_double(p_.peak_pvalue, 6)) +
            " --peak-gsize " + p_.peak_gsize + " --peak-min-length " + std::to_string(p_.peak_min_length) + " --peak-max-gap " +
            std::to_string(p_.peak_max_gap));
      if (p_.peak_merge != "snapatac2" || p_.peak_half_width != 250 || p_.peak_matrix_order != "merge")
        not_reproduced.push_back("merge: merge_peaks(half_width = 250) and the peak matrix in its row order; this run was given "
                                 "--peak-merge " + p_.peak_merge + " --peak-half-width " + std::to_string(p_.peak_half_width) +
                                 " --peak-matrix-order " + p_.peak_matrix_order);
      if (p_.peak_counting != "paired-insertion")
        not_reproduced.push_back("peak matrix: make_peak_matrix counts paired insertions; this run was given --peak-counting " + p_.peak_counting);
      if (p_.gene_activity != "snapatac2" || p_.gene_activity_upstream != 2000 || p_.gene_activity_downstream != 0)
        not_reproduced.push_back(
            "gene matrix: make_gene_matrix counts over one region per transcript (2,000 bp upstream, the gene body) and takes "
            "the largest transcript value per gene name; this run was given --gene-activity " + p_.gene_activity +
            " --gene-activity-upstream " + std::to_string(p_.gene_activity_upstream) + " --gene-activity-downstream " +
            std::to_string(p_.gene_activity_downstream));
      for (const char* item : {
          "sub-peak summits: the caller linked here (RapidMACS) and MACS3 3.0.4 evaluate the smoothed slope of the pile-up with different orders of the same sums; where the slope is zero in exact arithmetic the two report summits one base apart. About one call in ten thousand has its summit one base later than SnapATAC2's, the number of calls of a group can differ by one or two, and a few merged peaks are then one base apart (in rare cases farther). Every other call has SnapATAC2's interval, summit and score; fold, -log10 P and -log10 q are read from the caller's file, which has six digits",
          "groups: the ATAC clusters of this run. With another partition than SnapATAC2's the calls are those of other groups",
          "cells without a label (clusters under --atac-leiden-min-cluster-size): they are in no peak group here; tl.macs3(groupby) would call one more group on the cells SnapATAC2 labels -1",
          "the order of the groups: SnapATAC2 returns the groups in the order of a hash map, which changes from process to process; here they stand by cluster number. The merged peaks do not depend on it",
          "merged peaks: named chrom:start-end; the group columns of merge_peaks are written to peaks/merged_peaks_groups.tsv, not to the object",
          "gene matrix: the object's X holds the shifted logarithm of counts per 10,000 (this command's); make_gene_matrix returns counts, which are in the layer `counts`. Gene names that the annotation gives to several records are one gene, as in SnapATAC2",
          "not implemented: replicates, broad peaks, max_frag_size, nolambda and a blacklist of tl.macs3; id_type = \"transcript\" and use_x of make_gene_matrix"})
        not_reproduced.push_back(item);
      v["peak_compat_not_reproduced"] = not_reproduced;
    }
    v["atac_norm"] = p_.atac_norm;
    v["atac_scale_factor"] = p_.atac_scale_factor;
    v["atac_features"] = p_.atac_features;
    v["atac_feature_value"] = p_.atac_feature_value;
    v["atac_reduction"] = p_.atac_reduction;
    v["atac_n_comps"] = static_cast<int64_t>(p_.atac_n_comps);
    v["lsi_depth_cor_max"] = p_.lsi_depth_cor_max;
    if (p_.atac_lsi_drop_first_given)
      v["atac_lsi_drop_first"] = p_.atac_lsi_drop_first >= 0 ? Value(static_cast<int64_t>(p_.atac_lsi_drop_first)) : Value("rule");
    // Recorded when one of the options was given; without them the record is that of earlier builds.
    if (p_.atac_conventions_given) {
      v["atac_compat"] = p_.atac_compat;
      v["atac_lsi_extra_work"] = p_.atac_lsi_extra_work > 0 ? Value(static_cast<int64_t>(p_.atac_lsi_extra_work)) : Value("auto");
      v["atac_lsi_start"] = p_.atac_lsi_start;
      v["atac_lsi_precision"] = p_.atac_lsi_precision;
      if (p_.atac_compat == "signac") {
        v["atac_compat_reference"] =
            "Signac 1.15.0 at its defaults: RunTFIDF(method = 1, scale.factor = 1e4), FindTopFeatures(min.cutoff = \"q5\"), "
            "RunSVD(n = 50, irlba.work = n * 3, tol = 1e-5, scale.embeddings = TRUE) called right after set.seed(--seed); "
            "components 2 to n for the neighbours and the joint step (no default exists: the dims of the 10x Multiome vignette)";
        std::vector<std::string> not_reproduced;
        if (p_.atac_norm != "log-tfidf" || p_.atac_scale_factor != 1e4 || p_.atac_features != "count-percentile" ||
            p_.atac_feature_value != 0.05 || p_.atac_n_comps != 50)
          not_reproduced.push_back(
              "normalization, kept peaks and components: the defaults are RunTFIDF(method = 1, scale.factor = 1e4), FindTopFeatures' percentile rule at 0.05 and 50 components; this run was given --atac-norm " +
              p_.atac_norm + ", --atac-scale-factor " + format_double(p_.atac_scale_factor, 8) + ", --atac-features " + p_.atac_features +
              ", --atac-feature-value " + format_double(p_.atac_feature_value, 6) + ", --atac-n-comps " + std::to_string(p_.atac_n_comps) +
              (p_.atac_features == "count-quantile"
                   ? " (count-quantile keeps the peaks at or above the quantile and none without counts; it gives the percentile rule's peaks when the totals on the two sides of the quantile are equal)"
                   : ""));
        if (p_.atac_lsi_extra_work != 2 * p_.atac_n_comps)
          not_reproduced.push_back(
              "working dimension: RunSVD's decomposition works in three times its components; this run was given another --atac-lsi-extra-work");
        if (p_.atac_reduction != "lsi")
          not_reproduced.push_back("this run was given another --atac-reduction than the LSI");
        if (p_.atac_lsi_start != "r")
          not_reproduced.push_back(
              "start vector: R's decomposition starts from normals drawn from the session's generator, one per kept peak; this run was given --atac-lsi-start suite, a start drawn from --seed by the suite's generator. Both stop at a tolerance of 1e-5; in the working dimension of RunSVD the components then agree to about 3e-6 of a standardized coordinate");
        else
          not_reproduced.push_back(
              "start vector: the draws are R's for set.seed(--seed); a peak gets the draw of its place in Signac's order of the kept peaks, which for peaks with the same count is the order of the rows of the peak matrix. That order is reproduced when the peaks are called by groups in this run (the sequences as CallPeaks' groups bring them in, for sequence names of the forms listed in METHODS.md); with supplied peaks or a supplied peak matrix it is the order of the matrix given (results.atac.reduction.start_vector_order)");
        if (p_.atac_lsi_precision != "double")
          not_reproduced.push_back("precision: this run was given --atac-lsi-precision single: the decomposition reads the TF-IDF values in single precision, Signac's in double");
        else
          not_reproduced.push_back("precision: the decomposition reads the TF-IDF values in double precision, as Signac's; the object holds them, and the embedding, in single precision");
        not_reproduced.push_back("signs: each component is given the sign that makes its largest loading positive; Signac keeps the sign the decomposition returns");
        if (p_.atac_lsi_drop_first >= 0)
          not_reproduced.push_back("components are kept by position in this run (--atac-lsi-drop-first): every component "
                                   "after the first " + std::to_string(p_.atac_lsi_drop_first) +
                                   ", as a caller of RunSVD chooses its dims");
        else
          not_reproduced.push_back("components left out for their correlation with depth (--lsi-depth-cor-max) are this command's rule: |r| with log(peak counts) of the limit or more; RunSVD keeps every component and leaves the choice to the caller");
        not_reproduced.push_back("the object holds the TF-IDF values in single precision; a peak without counts that the percentile rule keeps is a zero column of the decomposed matrix, as in Signac");
        v["atac_compat_not_reproduced"] = not_reproduced;
      } else if (p_.atac_compat == "snapatac2") {
        v["atac_compat_reference"] =
            "SnapATAC2 2.8.0 at its defaults: pp.add_tile_matrix(bin_size = 500, counting_strategy = \"paired-insertion\"), "
            "pp.select_features(n_features = 500000, filter_lower_quantile = 0.005, filter_upper_quantile = 0.005) on the "
            "cells that pass the filter, tl.spectral(n_comps = 30, features = \"selected\", distance_metric = \"cosine\", "
            "weighted_by_sd = True, random_state = --seed) on the cells after the doublet step, pp.knn(n_neighbors = 50, "
            "method = \"kdtree\"), tl.leiden(resolution = 1, objective_function = \"modularity\", min_cluster_size = 5, "
            "n_iterations = -1, random_state = --seed, weighted = False) through igraph 1.0.0";
        std::vector<std::string> not_reproduced;
        const ClusterCall& c = p_.atac_call;
        if (p_.atac_reduction_input != "tiles" || p_.tile_size != 500 || p_.tile_counting != "paired-insertion")
          not_reproduced.push_back("matrix: SnapATAC2 reduces the matrix of 500-bp tiles counted by paired insertions; this run was "
                                   "given --atac-reduction-input " + p_.atac_reduction_input + " --tile-size " +
                                   std::to_string(p_.tile_size) + " --tile-counting " + p_.tile_counting);
        if (p_.atac_features != "snapatac2" || p_.atac_feature_value != 500000)
          not_reproduced.push_back("features: select_features' defaults are 500,000 features after the two quantile cuts; this "
                                   "run was given --atac-features " + p_.atac_features + " --atac-feature-value " +
                                   format_double(p_.atac_feature_value, 8));
        if (p_.atac_reduction != "spectral-arpack" || p_.atac_n_comps != 30)
          not_reproduced.push_back("reduction: tl.spectral's default is 30 components of largest magnitude; this run was given "
                                   "--atac-reduction " + p_.atac_reduction + " --atac-n-comps " + std::to_string(p_.atac_n_comps));
        if (c.knn_k != 50 || c.knn_method != "snapatac2")
          not_reproduced.push_back("neighbours: pp.knn's defaults are 50 neighbours by exact search on the double-precision "
                                   "embedding; this run was given --atac-knn-k " + std::to_string(c.knn_k) +
                                   " --atac-knn-method " + c.knn_method);
        if (p_.cluster != "leiden" || c.graph != "distances" || c.leiden_engine != "igraph" || c.cluster_weights != "unit" ||
            c.leiden_generator != "python" || c.leiden_numbering != "size" || c.leiden_min_cluster_size != 5 ||
            c.leiden_iterations > 0 || p_.resolution != 1.0)
          not_reproduced.push_back(
              "clustering: tl.leiden's call is igraph's Leiden on the neighbour matrix without weights, Python's generator, "
              "clusters numbered by size, a smallest cluster of 5, n_iterations = -1 and resolution 1; this run was given "
              "another --cluster, --atac-graph, --atac-leiden-engine, --atac-cluster-weights, --atac-leiden-generator, "
              "--atac-leiden-numbering, --atac-leiden-min-cluster-size, --atac-leiden-iterations or --resolution");
        for (const char* item : {
            "embedding: SnapATAC2 takes the eigenpairs from ARPACK (scipy's eigsh, tolerance 0) started at numpy.random.rand(n) after numpy.random.seed(random_state); here they come from a Lanczos iteration of this command run to machine precision, without a seed. The two agree to the rounding of a converged decomposition (about 1e-14 of a coordinate), not bit for bit",
            "signs: the sign of a component follows ARPACK's start vector in SnapATAC2, hence its seed and the BLAS kernel; here the entry of largest absolute value of each eigenvector is positive. No distance and no neighbour depends on a sign",
            "neighbours: cells at exactly the same distance at the last place of a list are settled by the layout of SnapATAC2's k-d tree, which is not reproduced; the lower index is kept here (results.atac.neighbors.cells_with_a_tie_at_the_last_place counts them). The search here compares every pair of cells",
            "same labels for the same seed need the same neighbour matrix entry for entry; the engine follows the rules observed for igraph 1.0.0's community_leiden as SnapATAC2 2.8.0 calls it, and other versions of the library were not run",
            "cells of a cluster under the smallest size have no label here (SnapATAC2's label -1) and are in no marker group and no peak group; if no cluster reaches the size the command stops",
            "feature selection needs the cells before the doublet step: it is made on the cells that pass the cell filter of this run, before its doublet step removes any (SnapATAC2's order); with another filter or other input cells the column sums, hence the selected tiles, are others",
            "not implemented: sample_size (the Nystrom approximation), distance_metric = \"jaccard\" and feature_weights of tl.spectral; whitelist, blacklist and max_iter > 1 of select_features; method = \"pynndescent\" of pp.knn; weighted = True, use_leidenalg = True and the other objective functions of tl.leiden",
            "seed: --seed is random_state of tl.spectral (not read here) and of tl.leiden; pp.knn's exact search reads none",
            "the SnapATAC2 doublet step (pp.scrublet, filter_doublets) is not part of this value: the doublet step is this command's (--doublets)",
            "the UMAP layout is this command's"})
          not_reproduced.push_back(item);
        v["atac_compat_not_reproduced"] = not_reproduced;
      }
    }
    v["joint"] = p_.joint;
    v["knn_method"] = p_.knn_method;
    if (p_.knn_method == "annoy") {
      v["annoy_trees"] = p_.annoy_trees;
      v["annoy_search_k"] = p_.annoy_search_k;
      v["annoy_search_k_rule"] = p_.annoy_search_k > 0 ? "as given" : "items asked for x trees (Annoy's default)";
      v["annoy_seed"] = "Annoy's default; --seed does not change the lists";
    }
    // The scanpy-style neighbour options: recorded when one of them was given or set by the value.
    if (p_.neighbor_scanpy_options_given) {
      v["graph_fuzzy_arith"] = p_.graph_fuzzy_arith;
      if (p_.knn_method == "scanpy") {
        v["knn_method_rule"] =
            "scanpy's neighbors() on the embedding in single precision: below 8,192 cells the exact search ranked by "
            "scikit-learn's squared distances; from 8,192 cells pynndescent with random_state = --seed";
        v["pynndescent_trees"] = p_.pynndescent_trees > 0 ? Value(static_cast<int64_t>(p_.pynndescent_trees)) : Value("auto");
        v["pynndescent_iters"] = p_.pynndescent_iters > 0 ? Value(static_cast<int64_t>(p_.pynndescent_iters)) : Value("auto");
        v["pynndescent_threads"] = static_cast<int64_t>(p_.pynndescent_threads);
        v["pynndescent_processor_class"] =
            "the single-precision arithmetic of the two kernels is that of the machine code numba generates on x86-64 "
            "processors with AVX2 and FMA and without AVX-512, whatever processor this command runs on";
        v["knn_method_of_other_steps"] = "auto: the joint step and the tile clusters search with this command's own methods";
      }
    }
    v["knn_k"] = static_cast<int64_t>(p_.knn_k);
    if (p_.neighbor_dims_given)
      v["neighbor_dims"] = p_.neighbor_dims > 0 ? Value(static_cast<int64_t>(p_.neighbor_dims)) : Value("all");
    v["graph"] = p_.graph;
    v["cluster"] = p_.cluster;
    v["resolution"] = p_.resolution;
    v["leiden_rounds"] = p_.leiden_rounds;
    // The conventions below are recorded when one of their options was given; without them the
    // record is that of earlier builds.
    if (p_.cluster_conventions_given) {
      v["cluster_compat"] = p_.cluster_compat;
      v["cluster_weights"] = p_.cluster_weights;
      v["cluster_self_loops"] = p_.cluster_self_loops;
      v["cluster_singletons"] = p_.cluster_singletons;
      if (p_.cluster_singletons == "merge") v["cluster_singleton_ties"] = p_.cluster_singleton_ties;
      v["leiden_engine"] = p_.leiden_engine;
      if (p_.leiden_engine == "leidenalg" || p_.leiden_engine == "igraph") {
        v["leiden_iterations"] = p_.leiden_iterations > 0 ? Value(static_cast<int64_t>(p_.leiden_iterations)) : Value("until-stable");
        if (p_.leiden_engine == "igraph") {
          v["leiden_generator"] = p_.leiden_generator;
          v["leiden_numbering"] = p_.leiden_numbering;
          v["leiden_min_cluster_size"] = p_.leiden_min_cluster_size;
        }
        v["leiden_call"] = p_.leiden_call(p_.cluster_weights == "unit");
        v["leiden_labels"] = p_.leiden_engine == "igraph" && p_.leiden_numbering == "size"
                                 ? "by decreasing size, equal sizes by first cell (SnapATAC2's numbering)"
                                 : "the cluster numbers the library returns (scanpy's labels)";
      }
      if (p_.cluster_compat == "seurat5") {
        v["cluster_compat_reference"] =
            "Seurat 5.3.0 at its defaults, the algorithm apart: FindNeighbors(dims = 1:10, k.param = 20, prune.SNN = 1/15), "
            "FindClusters(resolution = 0.8, algorithm = 4) through leidenbase (the default algorithm is 1, Louvain; Leiden is this command's choice)";
        std::vector<std::string> not_reproduced;
        if (p_.knn_k != 19 || p_.resolution != 0.8 || p_.neighbor_dims != 10)
          not_reproduced.push_back(
              "numbers: the functions' defaults are k.param = 20 (the cell and 19 others), dims = 1:10 and resolution 0.8; this run was given --knn-k " +
              std::to_string(p_.knn_k) + ", --neighbor-dims " + (p_.neighbor_dims > 0 ? std::to_string(p_.neighbor_dims) : std::string("all")) +
              ", --resolution " + format_double(p_.resolution, 6));
        not_reproduced.push_back(
            "components: --neighbor-dims applies to the RNA and the protein embedding; the ATAC neighbours read the LSI components kept by --atac-lsi-drop-first or --lsi-depth-cor-max (a caller of FindNeighbors gives the LSI dims; the function's 1:10 is not used for them), and the joint step reads every computed component");
        if (p_.knn_method != "annoy" || p_.annoy_trees != 50 || p_.annoy_search_k != 0)
          not_reproduced.push_back(
              "nearest neighbours: Seurat's are annoy with 50 trees and its default search-k; this run was given another --knn-method, --annoy-trees or --annoy-search-k");
        const bool python_leiden_engine = p_.leiden_engine == "leidenalg" || p_.leiden_engine == "igraph";
        for (const char* item : {
            p_.leiden_engine == "seurat5"
                ? "Leiden moves: the engine follows the rules observed for Seurat 5.3.0's Leiden call (leidenbase 0.1.35) and returned its partition for the same seed on every neighbour graph checked; on small graphs with exactly tied gains it can differ, clusters of equal size can be numbered in another order, and other versions of the library return other partitions"
                : p_.leiden_engine == "reference"
                ? "Leiden moves: the engine is the Leiden algorithm of the networkanalysis package (the Java program of the algorithm's authors), translated, on the same objective; the library Seurat calls is another implementation. For one seed the two make the same first local-moving pass and differ from the refinement on, so the labels for a seed can differ between the tools"
                : python_leiden_engine
                ? "Leiden moves: this run was given --leiden-engine leidenalg or igraph, the rules observed for the libraries the Python packages call (leidenalg 0.12.0, igraph 1.0.0); the library Seurat calls returns other partitions for the same seed"
                : "Leiden moves: the library Seurat calls has its own vertex order, refinement and random stream; the suite maximizes the same objective with its own Leiden, so labels differ between the tools as they differ between seeds",
            p_.leiden_engine != "gve"
                ? "seed: --seed seeds the engine's generator (MT19937) as random.seed seeds the library's; R's own random stream takes no part in either"
                : "seed: R's random stream is not reproduced; --seed sets the suite's vertex order",
            python_leiden_engine
                ? "iterations: Seurat runs the library for n.iter = 10 iterations; this run's engine reads --leiden-iterations"
                : p_.leiden_engine != "gve"
                ? "iterations: 10 in both (Seurat's n.iter)"
                : "iterations: Seurat runs the library for n.iter = 10 iterations; the suite's rounds end when modularity stops rising (--leiden-rounds)",
            p_.cluster_singletons == "merge" && p_.cluster_singleton_ties == "r"
                ? "one-cell clusters: a tie between clusters (a cell without edges ties them all) is settled as Seurat's GroupSingletons settles it, by R's sample right after set.seed(1); the mean weights are sums of the single-precision weights of the graph, so clusters whose means are equal in Seurat's double precision without being zero can fail to tie here, and the reverse"
                : "one-cell clusters: a tie between clusters (a cell without edges ties them all) is drawn by R's sample after set.seed(1) in Seurat; this run was given --cluster-singletons keep or --cluster-singleton-ties largest",
            "the tile clusters used for peak calling without RNA keep the fuzzy graph and its weights",
            "identical cells: a cell that has as many identical cells before it as its neighbour list is long is not in the list Seurat reads; here it stays in its own neighbour set"})
          not_reproduced.push_back(item);
        v["cluster_compat_not_reproduced"] = not_reproduced;
      } else if (p_.cluster_compat == "scanpy") {
        v["cluster_compat_reference"] =
            "scanpy 1.11.5 at its defaults: neighbors(n_neighbors = 15, n_pcs = None, "
            "metric = \"euclidean\", method = \"umap\", random_state = --seed) with scikit-learn's exact search below 8,192 "
            "cells and pynndescent 0.6.0 from there, connectivities by umap-learn 0.5.12's fuzzy_simplicial_set; "
            "leiden(resolution = 1, random_state = --seed, use_weights = True, n_iterations = -1, flavor = \"leidenalg\") "
            "through leidenalg 0.12.0";
        std::vector<std::string> not_reproduced;
        const bool python_engine = p_.leiden_engine == "leidenalg" || p_.leiden_engine == "igraph";
        if (p_.cluster != "leiden" || !python_engine) {
          not_reproduced.push_back(
              "clustering: scanpy's leiden() at its function defaults is --cluster leiden --leiden-engine leidenalg (the package's tutorial calls the igraph backend, --leiden-engine igraph --leiden-iterations 2). The clusters of this run are this command's: --cluster " +
              p_.cluster + (p_.cluster == "leiden" ? " with --leiden-engine " + p_.leiden_engine : std::string()) + " at --resolution " +
              format_double(p_.resolution, 6) +
              ", so for one seed the labels differ from scanpy's as the labels of two seeds of scanpy differ");
        } else {
          if (p_.leiden_engine == "leidenalg")
            not_reproduced.push_back(
                "Leiden moves: the engine follows the rules observed for leidenalg 0.12.0 as scanpy 1.11.5's leiden() calls it and returned the library's labels, cluster numbers included, for the same seed on every graph checked; with real-valued weights two gains that are equal as real numbers could be decided differently, and other versions of the library return other labels");
          else
            not_reproduced.push_back(
                "clustering: this run was given --leiden-engine igraph, the backend of scanpy's leiden(flavor = \"igraph\") through igraph 1.0.0 (the call of the package's tutorial with --leiden-iterations 2), not the backend of the function's defaults. The engine follows the rules observed for igraph 1.0.0's community_leiden and returned its labels for the same seed on every graph checked; other versions of the library were not run" +
                std::string(p_.leiden_generator != "numpy" || p_.leiden_numbering != "library" || p_.leiden_min_cluster_size > 0
                                ? "; --leiden-generator, --leiden-numbering or --leiden-min-cluster-size was given a value that is not scanpy's (numpy, library, 0)"
                                : ""));
          if (p_.resolution != 1.0 || p_.leiden_iterations > 0 || p_.cluster_weights != "graph")
            not_reproduced.push_back(
                "leiden() arguments: the function's defaults are resolution 1, n_iterations = -1 and the graph's weights; this run was given --resolution " +
                format_double(p_.resolution, 6) + ", --leiden-iterations " +
                (p_.leiden_iterations > 0 ? std::to_string(p_.leiden_iterations) : std::string("until-stable")) + ", --cluster-weights " +
                p_.cluster_weights + " (the function's resolution, n_iterations and use_weights)");
          if (p_.cluster_singletons == "merge")
            not_reproduced.push_back(
                "one-cell clusters: scanpy keeps the library's clusters and their numbers; this run was given --cluster-singletons merge, which joins them to other clusters and numbers the clusters by size");
          not_reproduced.push_back(
              "same labels for the same seed need the same graph entry for entry: on scanpy's own graphs the library returned another partition in 21 of 40 cases when one stored pair was removed. With --rna-pca-scale no the embedding agrees with scanpy's only as closely as scanpy's own embeddings of two seeds agree, the graph is then not scanpy's in every entry and weight, and the labels of a seed can differ from scanpy's, by up to what the labels of two seeds of scanpy differ");
        }
        if (p_.knn_k != 14 || p_.neighbor_dims != 0)
          not_reproduced.push_back("numbers: the function's defaults are n_neighbors = 15 (the cell and 14 others) and every column of the embedding; this run was given --knn-k " +
                                   std::to_string(p_.knn_k) + ", --neighbor-dims " +
                                   (p_.neighbor_dims > 0 ? std::to_string(p_.neighbor_dims) : std::string("all")));
        if (p_.knn_method != "scanpy")
          not_reproduced.push_back("nearest neighbours: this run was given --knn-method " + p_.knn_method + ", another search than scanpy's");
        else if (p_.pynndescent_trees != 0 || p_.pynndescent_iters != 0 || p_.pynndescent_threads != 1)
          not_reproduced.push_back(
              "approximate search: scanpy's numbers are min(64, 5 + round(sqrt(n) / 20)) trees, max(5, round(log2 n)) iterations and scanpy.settings.n_jobs = 1 thread; this run was given another --pynndescent-trees, --pynndescent-iters or --pynndescent-threads");
        if (p_.graph != "fuzzy" || p_.graph_fuzzy_arith != "umap-learn")
          not_reproduced.push_back("graph: this run was given --graph " + p_.graph + " --graph-fuzzy-arith " + p_.graph_fuzzy_arith +
                                   ", not the connectivities umap-learn computes");
        for (const char* item : {
            "approximate search (8,192 cells and more): the lists depend on single-precision rounding in two kernels that numba compiles for the processor it runs on. The arithmetic here is that of x86-64 processors with AVX2 and FMA and without AVX-512; on a processor of another class scanpy itself can return other lists, and that case is not reproduced",
            "approximate search: the lists depend on the seed and on the number of threads of the package's descent (scanpy.settings.n_jobs; --pynndescent-threads), not on --threads",
            "exact search (below 8,192 cells): for cells with identical embeddings scikit-learn's order among cells at exactly the same distance is not reproduced (the lower index comes first here), and scanpy drops the first item of each list as the cell itself, which for a cell with an identical twin can be the twin",
            "the object holds, as distances, each cell's --knn-k other cells; after the approximate search scanpy stores one item more per cell",
            "every modality's own neighbours are searched this way, on its embedding read in single precision (scanpy's neighbors(use_rep = ...)); the joint step and the tile clusters used for peak calling without RNA search with this command's own methods",
            "every Leiden clustering of the run takes the same engine: the joint clusters on this command's joint graph and the tile clusters used for peak calling without RNA on their fuzzy graph, which are not graphs scanpy builds",
            "seed: --seed is random_state of neighbors() and of leiden(); leidenalg reads a seed of 0 (the functions' default) as 4357, as the engine does",
            "UMAP layouts are this command's"})
          not_reproduced.push_back(item);
        v["cluster_compat_not_reproduced"] = not_reproduced;
      }
    }
    if (p_.joint_conventions_given) {
      v["joint_compat"] = p_.joint_compat;
      v["wnn_bandwidth"] = p_.wnn_bandwidth;
      v["wnn_scores"] = p_.wnn_scores;
      v["wnn_k_counts_self"] = p_.wnn_k_counts_self;
      v["wnn_graph"] = p_.wnn_graph;
      v["wnn_k"] = static_cast<int64_t>(p_.wnn_k);
      v["wnn_k_range"] = static_cast<int64_t>(p_.wnn_k_range);
      if (p_.joint_compat == "seurat5") {
        v["joint_compat_reference"] = "Seurat 5.3.0: FindMultiModalNeighbors(k.nn = 20, knn.range = 200, prune.SNN = 1/15)";
        std::vector<std::string> not_reproduced;
        if (p_.knn_method != "annoy" || p_.annoy_trees != 50 || p_.annoy_search_k != 0)
          not_reproduced.push_back(
              "nearest neighbours: both searches of FindMultiModalNeighbors are annoy with 50 trees and its default search-k, and the distance to the first neighbour is annoy's single-precision one; this run was given another --knn-method, --annoy-trees or --annoy-search-k");
        if (p_.wnn_k != 20 || p_.wnn_k_range != 200)
          not_reproduced.push_back("numbers: the function's defaults are k.nn = 20 and knn.range = 200; this run was given --wnn-k " +
                                   std::to_string(p_.wnn_k) + " and --wnn-k-range " + std::to_string(p_.wnn_k_range));
        not_reproduced.push_back("components: the joint step reads every computed RNA and protein component and the kept LSI components (dims.list has no default; the 10x Multiome vignette gives RNA 1:50 and LSI 2:50)");
        for (const char* item : {
            "the distance stored with a weighted neighbour is 1 - affinity, not Seurat's sqrt((1 - affinity) / 2); the joint UMAP reads it",
            "the joint clusters follow the cluster options (--cluster-compat)",
            "identical cells: the first item of each annoy list is left out as the cell itself, and a cell is never its own weighted neighbour; Seurat keeps the whole list for predictions when one of 50 cells it samples is not first in its own list, and can list a cell among its own weighted neighbours"})
          not_reproduced.push_back(item);
        v["joint_compat_not_reproduced"] = not_reproduced;
      } else if (p_.joint_compat == "snapatac2") {
        v["joint_compat_reference"] =
            "SnapATAC2 2.8.0 at its defaults: tl.multi_spectral(adatas = [RNA, ATAC], n_comps = 30, weights = None, "
            "weighted_by_sd = True, random_state = --seed) with features = None on matrices already cut to their features "
            "(the tutorial's call), pp.knn(n_neighbors = 50, method = \"kdtree\") and tl.leiden(resolution = 1, "
            "min_cluster_size = 5, n_iterations = -1, random_state = --seed, weighted = False) on the joint embedding. The RNA "
            "input has no default; the tutorial's, which the reference chain takes: scanpy 1.11.5's highly_variable_genes("
            "flavor = \"seurat_v3\", n_top_genes = 3000) on the counts, those genes, normalize_total(target_sum = 1e4), log1p";
        std::vector<std::string> not_reproduced;
        const ClusterCall& c = p_.joint_call;
        if (p_.joint != "multi-spectral" || p_.joint_n_comps != 30)
          not_reproduced.push_back("embedding: multi_spectral with 30 components; this run was given --joint " + p_.joint +
                                   " --joint-n-comps " + std::to_string(p_.joint_n_comps));
        if (p_.joint_rna_n_hvg != 3000 || p_.joint_rna_target_sum != 1e4)
          not_reproduced.push_back("RNA input: the tutorial's values are 3,000 genes and a total of 10,000; this run was given "
                                   "--joint-rna-n-hvg " + std::to_string(p_.joint_rna_n_hvg) + " --joint-rna-target-sum " +
                                   format_double(p_.joint_rna_target_sum, 8));
        if (p_.atac_features != "snapatac2" || p_.atac_reduction_input != "tiles")
          not_reproduced.push_back("ATAC input: the tutorial hands over the tiles select_features chose; this run was given "
                                   "--atac-features " + p_.atac_features + " --atac-reduction-input " + p_.atac_reduction_input);
        if (p_.joint == "multi-spectral" &&
            (c.knn_k != 50 || c.knn_method != "snapatac2" || c.graph != "distances" || c.leiden_engine != "igraph" ||
             c.cluster_weights != "unit" || c.leiden_generator != "python" || c.leiden_numbering != "size" ||
             c.leiden_min_cluster_size != 5 || c.leiden_iterations > 0 || p_.cluster != "leiden" || p_.resolution != 1.0))
          not_reproduced.push_back(
              "neighbours and clustering: pp.knn's 50 neighbours by exact search and tl.leiden's call (igraph on the "
              "neighbour matrix, no weights, Python's generator, numbering by size, a smallest cluster of 5); this run was "
              "given another --joint-knn-k, --joint-knn-method, --joint-graph, a --joint-leiden option, --cluster or --resolution");
        for (const char* item : {
            "RNA input: the genes are selected on the counts of the cells of the embedding, of the genes this run holds (after --rna-gene-min-cells); the totals of normalize_total are over the selected genes only, as in the tutorial. With other cells or genes than the reference chain's the selected genes are others",
            "embedding: as for the ATAC embedding, the eigenpairs come from this command's own iteration run to machine precision; they agree with SnapATAC2's to rounding, and the sign of a component is this command's (the entry of largest absolute value is positive)",
            "the cells multi_spectral samples for the norm of a modality (2,000 of them above 2,000 cells): Rust's generator seeded with 2023, the package's fixed seed, whatever --seed is; from 500,000 cells rand draws them by another routine, which is written from its source and was not run against SnapATAC2",
            "modalities: RNA and ATAC, in that order; a protein modality takes no part; weights are not implemented",
            "seed: --seed is random_state of tl.multi_spectral (not read here) and of tl.leiden",
            "the joint clusters are written as joint_leiden; the joint UMAP layout is this command's"})
          not_reproduced.push_back(item);
        v["joint_compat_not_reproduced"] = not_reproduced;
      }
    }
    v["umap"] = p_.umap;
    v["umap_min_dist"] = p_.umap_min_dist;
    v["batch_correct"] = p_.batch_correct;
    v["protein_norm"] = p_.protein_norm;
    v["protein_isotypes"] = p_.protein_isotypes;
    v["dsb_empty_log10"] = std::vector<double>{p_.dsb_empty_lo, p_.dsb_empty_hi};
    v["protein_n_pcs"] = static_cast<int64_t>(p_.protein_n_pcs);
    if (p_.protein_scaling_given) {
      v["protein_pca_scale"] = p_.protein_pca_scale;
      v["protein_pca_clip"] = p_.protein_pca_clip;
    }
    // Recorded when one of the options was given; without them the record is that of earlier builds.
    if (p_.protein_conventions_given) {
      v["protein_compat"] = p_.protein_compat;
      v["dsb_technical_scale"] = p_.dsb_technical_scale;
      v["dsb_background"] = p_.dsb_background;
      v["dsb_empty_droplets"] = p_.dsb_empty_droplets;
      v["protein_pca_start"] = p_.protein_pca_start;
      v["protein_pca_extra_work"] = p_.protein_pca_extra_work > 0 ? Value(static_cast<int64_t>(p_.protein_pca_extra_work)) : Value("auto");
      if (p_.protein_compat == "dsb") {
        v["protein_compat_reference"] =
            "dsb 2.0.1: DSBNormalizeProtein(denoise.counts = TRUE, use.isotype.control = TRUE, quantile.clipping = FALSE); Seurat 5.3.0 at its defaults: ScaleData(do.scale = TRUE, do.center = TRUE, scale.max = 10), RunPCA(npcs = 50, approx = TRUE) on the proteins that are not isotype controls";
        std::vector<std::string> not_reproduced;
        if (!p_.protein_pca_scale || p_.protein_pca_clip != 10 || p_.protein_n_pcs != 50)
          not_reproduced.push_back(
              std::string("scaling and components: ScaleData's defaults divide each protein by its standard deviation and set values above 10 to 10, and RunPCA's default is 50 components (bounded by the proteins less one); this run was given --protein-pca-scale ") +
              (p_.protein_pca_scale ? "yes" : "no") + ", --protein-pca-clip " + format_double(p_.protein_pca_clip, 6) + ", --protein-n-pcs " +
              std::to_string(p_.protein_n_pcs));
        if (!p_.dsb_technical_scale)
          not_reproduced.push_back("technical component: dsb takes the first principal component of the scaled columns; this run was given --dsb-technical-scale no");
        if (p_.dsb_background != "mclust")
          not_reproduced.push_back("background mean: dsb takes it from mclust; this run was given --dsb-background suite");
        if (p_.dsb_empty_droplets != "not-kept")
          not_reproduced.push_back("empty droplets: the reference chain's background is every raw barcode in the range that is not a cell after its QC; this run was given --dsb-empty-droplets not-called, which leaves out the input cells the filter removes");
        if (p_.protein_pca_start != "r" || p_.protein_pca_extra_work != 7)
          not_reproduced.push_back("decomposition: R's irlba starts from the vector R draws for seed.use and works in its components + 7 dimensions; this run was given another --protein-pca-start or --protein-pca-extra-work");
        for (const char* item : {
            "background mean: the mixture fit follows what mclust's documented calls return (start, stopping rule, the last M-step, model choice by BIC), established on those calls and not on the package's source; a cell whose values admit no fit (a component without weight or spread) takes the suite's own fit, and the record counts such cells",
            "empty droplets: the choice of the background (raw barcodes with a protein library size in --dsb-empty-log10 that are not cells after QC) is the reference chain's, not a default of dsb; with a samplesheet of captures the background stays the barcodes that are not input cells",
            "proteins whose background has no spread: the reference chain leaves them out before dsb; here every protein is normalized (a floor keeps the division finite)",
            "sign of the technical component: oriented here to rise with the background mean; the normalized values do not depend on it",
            "decomposition: from R's start vector and in R's working dimension the iterations follow those of the irlba library R calls closely, not exactly; both stop at a tolerance of 1e-5",
            "precision: the output object holds the normalized values in single precision; the decomposition reads them in double precision",
            "signs: each component is given the sign that makes its largest loading positive"})
          not_reproduced.push_back(item);
        v["protein_compat_not_reproduced"] = not_reproduced;
      }
    }
    v["batch_key"] = p_.batch_key;
    v["doublet_threshold"] = p_.doublet_threshold;
    v["doublet_rate"] = p_.doublet_rate > 0 ? Value(p_.doublet_rate) : Value("auto");
    v["markers"] = p_.markers;
    v["atac_markers"] = p_.atac_markers;
    v["atac_marker_min_pct"] = p_.atac_marker_min_pct;
    if (p_.atac_markers == "rpkm-zscore" || p_.atac_marker_compat != "none") {
      v["atac_marker_compat"] = p_.atac_marker_compat;
      v["atac_marker_pvalue"] = p_.atac_marker_pvalue;
      v["atac_marker_groups"] = p_.atac_marker_groups.empty() ? std::string("the grouping of --marker-groups") : p_.atac_marker_groups;
      if (p_.atac_marker_compat == "snapatac2") {
        v["atac_marker_compat_reference"] =
            "SnapATAC2 2.8.0 at its defaults: tl.marker_regions(data = the peak matrix, groupby, pvalue = 0.01), for the "
            "joint clusters and for the ATAC clusters";
        std::vector<std::string> not_reproduced;
        if (p_.atac_markers != "rpkm-zscore")
          not_reproduced.push_back("this run was given --atac-markers " + p_.atac_markers + ", another peak-marker step than tl.marker_regions");
        if (p_.atac_marker_pvalue != 0.01)
          not_reproduced.push_back("the function's default is pvalue = 0.01; this run was given --atac-marker-pvalue " +
                                   format_double(p_.atac_marker_pvalue, 8));
        if (p_.atac_marker_groups != "joint,atac")
          not_reproduced.push_back("groupings: this run was given --atac-marker-groups " + p_.atac_marker_groups);
        for (const char* item : {
            "groupings: the function requires groupby and has no default; the joint clusters and the ATAC clusters are the two groupings the reference chain exports (the package's tutorial groups by an annotation of cell types, which a run does not have)",
            "peak matrix: the function reads the matrix it is given; here that is the peak matrix of this run, whose columns are SnapATAC2's with --peak-compat snapatac2 (the row order of tl.merge_peaks, peaks named chrom:start-end)",
            "tail probability: scipy's norm.sf is replaced by the C library's erfc; the two agree to 2e-15 (relative), so a z-score within that of the threshold could fall on the other side",
            "the function returns the groups that have a marker; the table has the rows of those groups, in natural order of the group names",
            "cells without a cluster label (a cluster under --atac-leiden-min-cluster-size or --joint-leiden-min-cluster-size) form the group -1, as SnapATAC2's labels have them; this case was not compared with the package (no reference run has one)"})
          not_reproduced.push_back(item);
        v["atac_marker_compat_not_reproduced"] = not_reproduced;
      }
    }
    // Recorded when one of the options was given; without them the record is that of earlier builds.
    if (p_.marker_conventions_given) {
      v["marker_compat"] = p_.marker_compat;
      v["marker_continuity"] = p_.marker_continuity;
      v["atac_marker_depth"] = p_.atac_marker_depth;
      v["atac_marker_pct_round"] = p_.atac_marker_pct_round;
      if (p_.marker_compat == "seurat5") {
        v["marker_compat_reference"] =
            "Seurat 5.3.0 FindAllMarkers at its defaults for every modality (RNA, gene activity, peaks, protein): test.use = \"wilcox\" on the data layer, min.pct = 0.01, logfc.threshold = 0.1, min.cells.group = 3, return.thresh = 0.01, avg_log2FC from the data layer";
        std::vector<std::string> not_reproduced;
        if (!p_.marker_continuity)
          not_reproduced.push_back("Wilcoxon P values: the test Seurat calls corrects for continuity; this run was given --marker-continuity no");
        if (p_.atac_markers != "wilcoxon" || p_.markers != "wilcoxon")
          not_reproduced.push_back("test: FindAllMarkers' default is the Wilcoxon test for every assay, peaks included (on their TF-IDF values, without a covariate); this run was given --markers " +
                                   p_.markers + " and --atac-markers " + p_.atac_markers);
        if (p_.marker_min_pct != 0.01 || p_.atac_marker_min_pct != 0.01 || p_.marker_logfc_threshold != 0.1 || p_.marker_min_cells_group != 3 ||
            p_.marker_max_pval != 0.01 || p_.marker_top != 0)
          not_reproduced.push_back(
              "rows: FindAllMarkers returns the features with a detection fraction of at least 0.01 in the group or outside it, |avg_log2FC| of at least 0.1 and p_val below 0.01, for groups of at least 3 cells on each side; this run was given other values of --marker-min-pct, --atac-marker-min-pct, --marker-logfc-threshold, --marker-min-cells-group, --marker-max-pval or --marker-top");
        if (p_.marker_pct_round != "3" || p_.atac_marker_pct_round != "3")
          not_reproduced.push_back("detection fractions: FindMarkers rounds them to three decimals before min.pct; this run was given --marker-pct-round " +
                                   p_.marker_pct_round + " and --atac-marker-pct-round " + p_.atac_marker_pct_round);
        if (p_.marker_fold_change != "seurat5")
          not_reproduced.push_back("fold change: this run was given --marker-fold-change suite; logfc is then not Seurat's avg_log2FC");
        if (p_.marker_precision == "single")
          not_reproduced.push_back("precision: this run was given --marker-precision single: the tests rank and the fold change sums the normalized values as this command computes them in single precision, where Seurat's are computed in double precision (and then ranked as single-precision numbers)");
        if (p_.marker_ties != "below-largest")
          not_reproduced.push_back("ties: this run was given --marker-ties all: the tie term has every run of equal values (the P value of R's wilcox.test(exact = FALSE, correct = TRUE)), where the test Seurat calls leaves out the cells that share a feature's largest value");
        if (p_.marker_precision == "double")
          not_reproduced.push_back("precision: this run was given --marker-precision double: the tests rank the normalized values in double precision, so two cells whose values differ only beyond single precision are not tied here; the Wilcoxon function Seurat calls ranks them as single-precision numbers");
        if (p_.atac_markers == "lr")
          for (const char* item : {
              "peak markers (--atac-markers lr): the likelihood-ratio test on counts with a depth covariate is the earlier reference chain's call, not a default of Seurat; its covariate is --atac-marker-depth",
              "peak markers (--atac-markers lr): a peak with counts in one group only gets the likelihood-ratio statistic of the limit here (fit_status separation_limit); R's glm stops after its iterations and reports the deviance it reached, and a group or its complement needs two cells here"})
            not_reproduced.push_back(item);
        for (const char* item : {
            "columns: pval is Seurat's p_val and logfc its avg_log2FC; padj is this command's Benjamini-Hochberg value within a group (over every feature of the modality; over the tested peaks in the peak table), where Seurat's p_val_adj is p_val times the number of features; z, mean_in and mean_out are this command's",
            "fold change: avg_log2FC is the log2 ratio of (sum(expm1(x)) + 1) / n over the data layer for RNA and gene activity (LogNormalize) and for protein values without a normalization command (dsb), which is what Seurat computes for them; for peaks it is the log2 ratio of mean(x) + 1/10000 over the TF-IDF values, the fold change Signac defines for a peak assay; for protein values normalized by this command's CLR it is the log2 ratio of (sum(x) + 1) / n, Seurat's rule for another normalization method",
            "precision: with --marker-precision rank-single the RNA, gene-activity and peak tests compute the normalized values in double precision, rank them rounded to single precision and sum them in double precision for the fold change; the protein table reads the values the object holds, in single precision",
            "ties: with --marker-ties below-largest the tie term leaves out the cells that share a feature's largest value when that value is above zero, the form the P values of Seurat's Wilcoxon test have on constructed values (validation/package_defaults/wilcoxon_precision_probe.out.txt); for a feature whose largest value is zero or below (protein values can be) every tie term is kept, and what Seurat's test returns there was not characterised",
            "a fold change at the threshold, or a P value at the limit, to within the precision of the values can fall on the other side",
            "rows are ordered by z (Wilcoxon) or by P (peaks), not as Seurat orders them; groups are named by this command"})
          not_reproduced.push_back(item);
        v["marker_compat_not_reproduced"] = not_reproduced;
      }
    }
    if (p_.marker_rows_given) {
      v["marker_min_pct"] = p_.marker_min_pct;
      v["marker_logfc_threshold"] = p_.marker_logfc_threshold;
      v["marker_min_cells_group"] = p_.marker_min_cells_group;
      v["marker_max_pval"] = p_.marker_max_pval > 0 ? Value(p_.marker_max_pval) : Value("none");
      v["marker_fold_change"] = p_.marker_fold_change;
      v["marker_pct_round"] = p_.marker_pct_round;
      v["marker_precision"] = p_.marker_precision;
      v["marker_ties"] = p_.marker_ties;
    }
    // The scanpy-style marker options: recorded when one of them was given or set by the value.
    if (p_.marker_scanpy_options_given) {
      v["marker_tie_correct"] = p_.marker_tie_correct;
      v["marker_order"] = p_.marker_order;
      if (p_.marker_compat == "scanpy") {
        v["marker_compat_reference"] =
            "scanpy 1.11.5 rank_genes_groups at its defaults (method = None: \"t-test\", reference = \"rest\", n_genes = None, "
            "corr_method = \"benjamini-hochberg\", tie_correct = False, rankby_abs = False, pts = False) on the normalized "
            "values of RNA, gene activity and protein";
        std::vector<std::string> not_reproduced;
        if (p_.markers != "t-test")
          not_reproduced.push_back("test: the function's default is Welch's t-test; this run was given --markers " + p_.markers +
                                   (p_.markers == "wilcoxon" ? " (method = \"wilcoxon\", the call of scanpy's tutorial)" : ""));
        if (p_.marker_tie_correct)
          not_reproduced.push_back("ties: the function's default is tie_correct = False; this run was given --marker-tie-correct yes, this command's own Wilcoxon test");
        if (p_.marker_fold_change != "scanpy")
          not_reproduced.push_back("fold change: this run was given --marker-fold-change " + p_.marker_fold_change + "; logfc is then not scanpy's logfoldchanges");
        if (p_.marker_order != "numpy" || p_.marker_top != 0)
          not_reproduced.push_back("rows: the function returns every gene by decreasing score, equal scores in the order numpy's sort leaves them; this run was given --marker-order " +
                                   p_.marker_order + " and --marker-top " + std::to_string(p_.marker_top));
        for (const char* item : {
            "columns: z is scanpy's scores, logfc its logfoldchanges, pval its pvals and padj its pvals_adj; pct_in, pct_out, mean_in and mean_out are this command's (rank_genes_groups returns no detection fractions unless pts = True)",
            "P values: Student's t distribution with real degrees of freedom and the normal distribution are computed by other routines than scipy's; they agree with scipy's to about 1e-13 relative, not bit for bit",
            "order of equal scores: that of numpy's default sort as numpy 1.26 runs it on processors without AVX-512; on a processor with AVX-512 numpy sorts by another routine, and scanpy's own order of equal scores can be another one there",
            "values: the tests read the values the object holds in X, the normalized values of every feature; rank_genes_groups reads .raw when the object has one",
            "groups: named and ordered by this command; a group of one cell gets rows here",
            "the peak table is made by --atac-markers, which this value does not set"})
          not_reproduced.push_back(item);
        v["marker_compat_not_reproduced"] = not_reproduced;
      }
    }
    v["marker_groups"] = p_.marker_groups;
    v["marker_top"] = p_.marker_top;
    v["coverage_tracks"] = p_.coverage_tracks;
    if (p_.coverage_tracks) {
      v["coverage_groups"] = p_.coverage_groups;
      v["coverage_bin"] = static_cast<int64_t>(p_.coverage_bin);
      v["coverage_min_cells"] = p_.coverage_min_cells;
      v["coverage_normalize"] = p_.coverage_normalize;
    }
    return v;
  }

  // ---------------------------------------------------------------------------
  void load_inputs() {
    rec_.begin_stage("load_inputs");
    if (!p_.samples.empty()) {
      load_samplesheet();
    } else if (!p_.input_h5mu.empty()) {
      load_h5mu();
    } else if (!p_.input_h5ad.empty()) {
      load_h5ad();
    } else if (!p_.input_rds.empty()) {
      load_rds();
    } else {
      load_10x();
    }
    if (p_.samples.empty() && !p_.fragments.empty()) load_single_fragments();
    if (!p_.pooled_fragments.empty()) rec_.add_input("pooled_fragments", p_.pooled_fragments, p_.md5);
    rec_.results()["n_cells_input"] = static_cast<int64_t>(cells_.size());
    load_protein();
    resolve_batches();
    if (!p_.peaks_bed.empty()) rec_.add_input("peaks", p_.peaks_bed, true);
    rec_.end_stage();
  }

  void load_genome() {
    if (!chroms_.names.empty()) return;
    if (p_.chrom_sizes.empty() || p_.gtf.empty()) fail("fragments need --chrom-sizes and --gtf");
    chroms_ = read_chrom_sizes(p_.chrom_sizes);
    rec_.add_input("chrom_sizes", p_.chrom_sizes, p_.md5);
    if (p_.atac_sequences == "primary" || p_.atac_sequence_order == "bytes") {
      // --atac-sequences primary: the chromosomes by number, X, Y and M (the sequences of the dictionaries SnapATAC2
      // ships, e.g. snap.genome.hg38, the chrom_sizes of its tutorial). --atac-sequence-order bytes: in byte
      // order of their names, as SnapATAC2's object holds them; tiles, tags and merged peaks follow that order.
      const size_t in_file = chroms_.size();
      if (p_.atac_sequences == "primary") {
        ChromSizes kept;
        for (size_t c = 0; c < chroms_.size(); ++c) {
          const std::string& name = chroms_.names[c];
          const std::string core = starts_with(name, "chr") ? name.substr(3) : name;
          const bool number = !core.empty() && core.find_first_not_of("0123456789") == std::string::npos;
          if (number || core == "X" || core == "Y" || core == "M" || (core == "MT" && core == name))
            kept.add(name, chroms_.lengths[c]);
        }
        if (kept.size() == 0) fail("--atac-sequences primary: --chrom-sizes has no sequence named as a chromosome (chr1, chrX, chrM)");
        chroms_ = kept;
      }
      if (p_.atac_sequence_order == "bytes") chroms_ = snapatac2::byte_ordered(chroms_);
      Value& sv = rec_.results()["atac_sequences"];
      sv["rule"] = p_.atac_sequences == "primary"
                       ? "the sequences of --chrom-sizes named as chromosomes: a number, X, Y or M after an optional chr"
                       : "every sequence of --chrom-sizes";
      sv["order"] = p_.atac_sequence_order == "bytes" ? "byte order of the names" : "the order of --chrom-sizes";
      sv["n_in_chrom_sizes"] = static_cast<int64_t>(in_file);
      sv["n"] = static_cast<int64_t>(chroms_.size());
      sv["names"] = chroms_.names;
      int64_t total = 0;
      for (int64_t l : chroms_.lengths) total += l;
      sv["total_length"] = total;
    }
    anno_ = read_gtf(p_.gtf, chroms_, {});
    rec_.add_input("gtf", p_.gtf, p_.md5);
  }

  // Keep the listed cells (in order) of an RNA AnnData; returns the cells found.
  std::vector<std::string> restrict_rna(AnnData& r, const std::vector<std::string>& wanted, int64_t* missing) {
    std::map<std::string, int64_t> pos;
    for (size_t i = 0; i < r.obs.index.size(); ++i) pos[r.obs.index[i]] = static_cast<int64_t>(i);
    std::vector<int64_t> rows;
    std::vector<std::string> kept;
    *missing = 0;
    for (const auto& c : wanted) {
      auto it = pos.find(c);
      if (it == pos.end()) {
        ++*missing;
        continue;
      }
      rows.push_back(it->second);
      kept.push_back(c);
    }
    r = subset_obs(r, rows);
    return kept;
  }

  void load_10x() {
    if (!p_.rna_h5.empty() || !p_.rna_mex.empty()) {
      FeatureMatrix fm;
      if (!p_.rna_h5.empty()) {
        fm = read_10x_h5(p_.rna_h5);
        rec_.add_input("rna_h5", p_.rna_h5, p_.md5);
      } else {
        fm = read_mex(p_.rna_mex);
        rec_.inputs()["rna_mex"] = p_.rna_mex;
      }
      FeatureMatrix g = select_feature_type(fm, p_.rna_feature_type);
      if (g.counts.n_cols == 0) fail("no features of type '" + p_.rna_feature_type + "' in the RNA matrix");
      FeatureMatrix prot = select_feature_type(fm, p_.protein_feature_type);
      if (prot.counts.n_cols > 0) cell_protein_ = std::move(prot);
      rna_ = feature_matrix_to_anndata(g, "rna");
      rna_.X = CsrMatrix();
      rna_.has_x = false;
      has_rna_ = true;
    }
    if (!p_.cells_path.empty()) {
      cells_ = read_barcode_list(p_.cells_path);
      rec_.add_input("cells", p_.cells_path, true);
    } else if (has_rna_) {
      cells_ = rna_.obs.index;
    } else {
      fail("no cell list: give --cells or an RNA matrix of called cells");
    }
    if (has_rna_) {
      int64_t missing = 0;
      cells_ = restrict_rna(rna_, cells_, &missing);
      if (missing) log_warn(std::to_string(missing) + " listed cells are absent from the RNA matrix and are dropped");
      rec_.results()["cells_missing_from_rna"] = missing;
    }
  }

  void load_single_fragments() {
    load_genome();
    rec_.add_input("fragments", p_.fragments, p_.md5);
    FragmentInputOptions fo;
    fo.path = p_.fragments;
    fo.translate = p_.translate;
    fo.threads = p_.threads;
    store_ = load_fragments(fo, cells_, chroms_);
    rec_.results()["fragments"] = store_.summary();
    has_atac_ = true;
  }

  struct SampleRow {
    std::string sample, h5, mex, frag, cells, tr, h5mu, praw;
  };

  // Samplesheet of packaged captures: each row's MuData gives RNA, protein, the per-cell labels
  // and the other modalities; its fragments give ATAC (peaks are called once, on the pooled
  // cells); its raw matrix gives the empty droplets for dsb within the capture. Cells are named
  // <sample>_<barcode>, in sheet order.
  void load_capture_objects(const std::vector<SampleRow>& rows) {
    bool any_frag = false, any_raw = false;
    {
      std::set<std::string> names;
      for (const auto& row : rows) {
        if (row.sample.empty()) fail("samplesheet: a row has no sample name");
        if (!names.insert(row.sample).second) fail("samplesheet: sample " + row.sample + " is listed twice");
        if (row.h5mu.empty()) fail("sample " + row.sample + " has no h5mu while others do");
        if (!row.h5.empty() || !row.mex.empty() || !row.cells.empty())
          fail("sample " + row.sample + ": rna_h5, rna_mex and cells are not used together with h5mu");
        any_frag |= !row.frag.empty();
        any_raw |= !row.praw.empty();
      }
      for (const auto& row : rows) {
        if (any_frag && row.frag.empty()) fail("sample " + row.sample + " has no fragments while others do");
        if (any_raw && row.praw.empty()) fail("sample " + row.sample + " has no protein_raw_mex while others do");
      }
    }
    if (!p_.cells_path.empty()) fail("--cells is not used with a samplesheet of h5mu objects");
    if (!p_.protein_raw_mex.empty())
      fail("with h5mu rows, give each sample's raw matrix in the samplesheet column protein_raw_mex");
    if (any_frag) load_genome();
    H5ReadOptions ro;
    ro.skip_x_if_counts_layer = true;
    ro.skip_obsp = true;
    ro.skip_varm = true;
    // Each capture's own peak counts are not pooled, so they are not read either.
    if (any_frag) ro.skip_mods = {p_.atac_mod};
    std::vector<std::string> samples;
    std::vector<MuData> objects;
    Value per_sample = Value::dict();
    for (const auto& row : rows) {
      Timer t;
      objects.push_back(read_h5mu(row.h5mu, ro));
      rec_.add_input("h5mu:" + row.sample, row.h5mu, p_.md5);
      samples.push_back(row.sample);
      Value v = Value::dict();
      v["h5mu"] = row.h5mu;
      v["n_cells_object"] = static_cast<int64_t>(objects.back().obs.index.size());
      v["read_seconds"] = t.seconds();
      per_sample[row.sample] = v;
    }
    PoolOptions po;
    po.required_mods = {p_.rna_mod, p_.protein_mod};
    // A cell's guides are carried whole: the guide counts and the per-cell guide calls (the full
    // guide list, not only a single-target label) of every capture, or the run stops.
    po.strict_mods = {"guide"};
    po.strict_obs_prefixes = {"guide_"};
    if (any_frag) {
      po.skipped_mods = {p_.atac_mod};
      po.skipped_reason = "each capture's own peak counts; peaks are called once on the pooled fragments";
    }
    PooledObjects pooled = pool_objects(samples, objects, po);
    std::map<std::string, int32_t> sample_of;
    for (size_t i = 0; i < pooled.mu.obs.index.size(); ++i) sample_of[pooled.mu.obs.index[i]] = pooled.sample_of_cell[i];
    take_input_modalities(pooled.mu.mods, pooled.mu.obs, p_.samples);
    sample_names_ = samples;
    sample_of_cell_.clear();
    for (const auto& c : cells_) sample_of_cell_.push_back(sample_of.at(c));
    // The analysed cells of each sample, by their own barcodes: a contiguous run of cells_.
    std::vector<std::vector<std::string>> own(rows.size());
    std::vector<int64_t> first(rows.size(), -1);
    for (size_t i = 0; i < cells_.size(); ++i) {
      const int32_t s = sample_of_cell_[i];
      if (i > 0 && s < sample_of_cell_[i - 1]) fail("pooled cells are not in samplesheet order");
      if (first[s] < 0) first[s] = static_cast<int64_t>(i);
      own[s].push_back(cells_[i].substr(samples[s].size() + 1));
    }
    for (size_t si = 0; si < rows.size(); ++si) {
      const SampleRow& row = rows[si];
      Value& v = per_sample[row.sample];
      v["n_cells"] = static_cast<int64_t>(own[si].size());
      if (!row.frag.empty()) {
        Timer t;
        FragmentInputOptions fo;
        fo.path = row.frag;
        fo.translate = row.tr;
        fo.threads = p_.threads;
        FragmentStore fs = load_fragments(fo, own[si], chroms_);
        v["fragments"] = fs.summary();
        v["fragments_path"] = row.frag;
        v["fragments_seconds"] = t.seconds();
        append_fragment_store(store_, fs, static_cast<uint32_t>(first[si] < 0 ? cells_.size() : first[si]));
      }
      log_info("sample " + row.sample + ": " + std::to_string(own[si].size()) + " cells");
    }
    if (any_frag) {
      store_.n_cells = static_cast<int64_t>(cells_.size());
      finalize_merged_store(store_, p_.threads);
      has_atac_ = true;
      rec_.results()["fragments"] = store_.summary();
    }
    if (any_raw) load_protein_raw_by_sample(rows, own, first, per_sample);
    rec_.results()["samples"] = per_sample;
    pooled.record["source"] = "samplesheet column h5mu";
    rec_.results()["pooled_captures"] = pooled.record;
    pooled_objects_ = true;
    cells_input_per_sample_.assign(rows.size(), 0);
    for (int32_t s : sample_of_cell_) ++cells_input_per_sample_[s];
  }

  // Protein counts and empty droplets from each capture's raw matrix, as --protein-raw-mex reads
  // one capture's: the cells' rows are their counts, and the uncalled barcodes in the dsb range
  // are that capture's empty droplets.
  void load_protein_raw_by_sample(const std::vector<SampleRow>& rows, const std::vector<std::vector<std::string>>& own,
                                  const std::vector<int64_t>& first, Value& per_sample) {
    std::vector<Triplet> t;
    int64_t absent = 0, n_empty = 0, n_cols = 0;
    for (size_t si = 0; si < rows.size(); ++si) {
      const SampleRow& row = rows[si];
      FeatureMatrix src = select_feature_type(read_mex(row.praw), p_.protein_feature_type);
      select_protein_features(src);
      rec_.inputs()["protein_raw_mex:" + row.sample] = row.praw;
      if (src.counts.n_cols == 0) fail("sample " + row.sample + ": no '" + p_.protein_feature_type + "' features in " + row.praw);
      if (si == 0) {
        protein_names_ = src.feature_names;
        n_cols = src.counts.n_cols;
      } else if (src.feature_names != protein_names_) {
        fail("sample " + row.sample + ": protein features differ from the first sample's");
      }
      std::map<std::string, int64_t> cell_pos;
      for (size_t k = 0; k < own[si].size(); ++k) cell_pos[own[si][k]] = static_cast<int64_t>(k);
      // Barcodes may differ by a "-1" suffix between the raw matrix and the cell list.
      auto find_cell = [&](const std::string& b) {
        auto it = cell_pos.find(b);
        if (it != cell_pos.end()) return it;
        if (ends_with(b, "-1")) return cell_pos.find(b.substr(0, b.size() - 2));
        return cell_pos.find(b + "-1");
      };
      std::vector<int64_t> src_row(own[si].size(), -1);
      std::vector<bool> is_cell(src.barcodes.size(), false);
      for (size_t r = 0; r < src.barcodes.size(); ++r) {
        auto it = find_cell(src.barcodes[r]);
        if (it != cell_pos.end()) {
          src_row[it->second] = static_cast<int64_t>(r);
          is_cell[r] = true;
        }
      }
      int64_t absent_here = 0;
      for (size_t k = 0; k < own[si].size(); ++k) {
        const int64_t r = src_row[k];
        if (r < 0) {
          ++absent_here;
          continue;
        }
        for (int64_t q = src.counts.indptr[r]; q < src.counts.indptr[r + 1]; ++q)
          t.push_back({first[si] + static_cast<int64_t>(k), src.counts.indices[q], src.counts.data[q]});
      }
      auto tot = row_sums(src.counts);
      std::vector<int64_t> empties;
      for (size_t r = 0; r < src.barcodes.size(); ++r) {
        if (is_cell[r] || tot[r] <= 0) continue;
        const double l = std::log10(tot[r]);
        if (l >= p_.dsb_empty_lo && l <= p_.dsb_empty_hi) empties.push_back(static_cast<int64_t>(r));
      }
      protein_empty_by_sample_.push_back(select_rows(src.counts, empties));
      per_sample[row.sample]["protein_raw_mex"] = row.praw;
      per_sample[row.sample]["n_empty_droplets"] = static_cast<int64_t>(empties.size());
      per_sample[row.sample]["cells_absent_from_protein_matrix"] = absent_here;
      absent += absent_here;
      n_empty += static_cast<int64_t>(empties.size());
    }
    protein_counts_ = csr_from_triplets(static_cast<int64_t>(cells_.size()), n_cols, std::move(t));
    // The packaged objects were built from the same matrices: their protein counts must agree.
    if (cell_protein_.counts.n_cols > 0) {
      select_protein_features(cell_protein_);
      double packaged = 0, raw = 0;
      for (float x : cell_protein_.counts.data) packaged += x;
      for (float x : protein_counts_.data) raw += x;
      if (cell_protein_.counts.n_cols != n_cols || packaged != raw)
        fail("the protein counts of the packaged objects differ from those of the raw matrices (" +
             format_double(packaged, 12) + " vs " + format_double(raw, 12) + " counts in the analysed cells)");
    }
    has_protein_ = true;
    protein_loaded_ = true;
    if (!args_.has("protein-norm")) {
      protein_norm_ = "dsb";
      rec_.params()["resolved"]["protein_norm"] = protein_norm_;
    }
    Value& pv = rec_.results()["protein"];
    pv["n_features"] = n_cols;
    pv["cells_absent_from_protein_matrix"] = absent;
    pv["n_empty_droplets"] = n_empty;
    pv["empty_droplet_rule"] = "within each sample: raw barcodes not called as cells with log10 protein counts in [" +
                               format_double(p_.dsb_empty_lo, 4) + ", " + format_double(p_.dsb_empty_hi, 4) + "]";
  }

  // Samplesheet: one RNA matrix and/or fragment file per sample, cells named <sample>_<barcode>.
  void load_samplesheet() {
    LineReader r(p_.samples);
    rec_.add_input("samples", p_.samples, true);
    std::string line;
    if (!r.next(line)) fail("empty samplesheet " + p_.samples);
    const auto header = split(trim(line), '\t');
    auto col = [&](const std::string& name) {
      for (size_t i = 0; i < header.size(); ++i)
        if (trim(header[i]) == name) return static_cast<int>(i);
      return -1;
    };
    const int c_sample = col("sample"), c_h5 = col("rna_h5"), c_mex = col("rna_mex"), c_frag = col("fragments"),
              c_cells = col("cells"), c_tr = col("barcode_translate");
    const int c_h5mu = col("h5mu"), c_praw = col("protein_raw_mex");
    if (c_sample < 0) fail("samplesheet needs a 'sample' column");
    using Row = SampleRow;
    std::vector<Row> rows;
    while (r.next(line)) {
      if (trim(line).empty() || line[0] == '#') continue;
      auto f = split(line, '\t');
      auto get = [&](int c) { return c >= 0 && c < static_cast<int>(f.size()) ? trim(f[c]) : std::string(); };
      rows.push_back({get(c_sample), get(c_h5), get(c_mex), get(c_frag), get(c_cells), get(c_tr), get(c_h5mu), get(c_praw)});
    }
    if (rows.empty()) fail("no samples in " + p_.samples);
    // A sheet with h5mu values pools packaged captures; any other sheet is read as before.
    {
      bool any_h5mu = false, any_raw = false;
      for (const auto& row : rows) {
        any_h5mu |= !row.h5mu.empty();
        any_raw |= !row.praw.empty();
      }
      if (any_raw && !any_h5mu) fail("samplesheet: protein_raw_mex is given together with h5mu");
      if (any_h5mu) {
        load_capture_objects(rows);
        return;
      }
    }
    std::vector<CsrMatrix> rna_blocks;
    Frame rna_var;
    bool any_rna = false, any_frag = false;
    for (const auto& row : rows) {
      any_rna |= !row.h5.empty() || !row.mex.empty();
      any_frag |= !row.frag.empty();
    }
    if (any_frag) load_genome();
    Value per_sample = Value::dict();
    for (size_t si = 0; si < rows.size(); ++si) {
      const Row& row = rows[si];
      Timer t;
      std::vector<std::string> cells_s;
      AnnData r_s;
      if (any_rna) {
        if (row.h5.empty() && row.mex.empty()) fail("sample " + row.sample + " has no RNA matrix while others do");
        FeatureMatrix fm = !row.h5.empty() ? read_10x_h5(row.h5) : read_mex(row.mex);
        FeatureMatrix g = select_feature_type(fm, p_.rna_feature_type);
        r_s = feature_matrix_to_anndata(g, "rna");
        if (rna_var.index.empty()) {
          rna_var = r_s.var;
        } else if (r_s.var.find("gene_ids")->str != rna_var.find("gene_ids")->str) {
          fail("sample " + row.sample + ": RNA features differ from the first sample (same reference needed)");
        }
      }
      if (!row.cells.empty()) {
        cells_s = read_barcode_list(row.cells);
      } else if (any_rna) {
        cells_s = r_s.obs.index;
      } else {
        fail("sample " + row.sample + " needs a cells file or an RNA matrix");
      }
      int64_t missing = 0;
      if (any_rna) {
        cells_s = restrict_rna(r_s, cells_s, &missing);
        rna_blocks.push_back(std::move(*find_named(r_s.layers, std::string("counts"))));
      }
      const uint32_t offset = static_cast<uint32_t>(cells_.size());
      for (const auto& c : cells_s) {
        cells_.push_back(row.sample + "_" + c);
        sample_of_cell_.push_back(static_cast<int32_t>(si));
      }
      sample_names_.push_back(row.sample);
      Value v = Value::dict();
      v["n_cells"] = static_cast<int64_t>(cells_s.size());
      v["cells_missing_from_rna"] = missing;
      if (!row.h5.empty()) v["rna_h5"] = row.h5;
      if (!row.mex.empty()) v["rna_mex"] = row.mex;
      if (!row.frag.empty()) {
        if (any_frag && row.frag.empty()) fail("sample " + row.sample + " has no fragments while others do");
        FragmentInputOptions fo;
        fo.path = row.frag;
        fo.translate = row.tr;
        fo.threads = p_.threads;
        FragmentStore fs = load_fragments(fo, cells_s, chroms_);
        v["fragments"] = fs.summary();
        v["fragments_path"] = row.frag;
        append_fragment_store(store_, fs, offset);
      }
      v["seconds"] = t.seconds();
      per_sample[row.sample] = v;
      log_info("sample " + row.sample + ": " + std::to_string(cells_s.size()) + " cells");
    }
    if (any_frag) {
      store_.n_cells = static_cast<int64_t>(cells_.size());
      finalize_merged_store(store_, p_.threads);
      has_atac_ = true;
      rec_.results()["fragments"] = store_.summary();
    }
    if (any_rna) {
      std::vector<const CsrMatrix*> ptrs;
      for (const auto& b : rna_blocks) ptrs.push_back(&b);
      rna_ = AnnData();
      rna_.obs.index = cells_;
      rna_.var = rna_var;
      rna_.layers.emplace_back("counts", vstack(ptrs));
      rna_.has_x = false;
      has_rna_ = true;
    }
    rec_.results()["samples"] = per_sample;
  }

  // Counts of an input modality: the 'counts' layer if present, else X (checked for integers).
  void as_counts(AnnData& a, const std::string& name) {
    if (find_named(a.layers, std::string("counts")) == nullptr) {
      if (!a.has_x) fail("modality " + name + " has neither X nor a counts layer");
      int64_t non_integer = 0;
      for (size_t k = 0; k < std::min<size_t>(a.X.data.size(), 1000000); ++k)
        non_integer += a.X.data[k] != std::floor(a.X.data[k]);
      if (non_integer) log_warn("modality " + name + ": X has non-integer values and no counts layer; using X as counts");
      a.layers.emplace_back("counts", std::move(a.X));
    }
    a.X = CsrMatrix();
    a.has_x = false;
    a.obsm.clear();
    a.obsp.clear();
    a.varm.clear();
    a.uns = Value::dict();
  }

  // Subset an input modality to the analysed cells (all must be present).
  bool align_mod(AnnData& a, const std::vector<std::string>& cells) {
    std::map<std::string, int64_t> pos;
    for (size_t i = 0; i < a.obs.index.size(); ++i) pos[a.obs.index[i]] = static_cast<int64_t>(i);
    std::vector<int64_t> rows;
    for (const auto& c : cells) {
      auto it = pos.find(c);
      if (it == pos.end()) return false;
      rows.push_back(it->second);
    }
    a = subset_obs(a, rows);
    return true;
  }

  // Cells present in every used modality, in the order of `order`.
  std::vector<std::string> common_cells(const std::vector<std::string>& order, const std::vector<const AnnData*>& mods) {
    std::vector<std::string> out;
    std::vector<std::set<std::string>> sets;
    for (auto* m : mods) sets.emplace_back(m->obs.index.begin(), m->obs.index.end());
    for (const auto& c : order) {
      bool ok = true;
      for (const auto& st : sets) ok &= st.count(c) > 0;
      if (ok) out.push_back(c);
    }
    return out;
  }

  void take_input_modalities(Named<AnnData>& mods, const Frame& obs, const std::string& source) {
    AnnData* r = find_named(mods, p_.rna_mod);
    AnnData* a = find_named(mods, p_.atac_mod);
    AnnData* pr = find_named(mods, p_.protein_mod);
    std::vector<const AnnData*> used;
    for (auto* m : {r, a, pr})
      if (m) used.push_back(m);
    if (used.empty()) fail(source + ": none of the modalities " + p_.rna_mod + ", " + p_.atac_mod + ", " + p_.protein_mod);
    std::vector<std::string> order = !p_.cells_path.empty() ? read_barcode_list(p_.cells_path)
                                     : (obs.index.empty() ? used[0]->obs.index : obs.index);
    cells_ = common_cells(order, used);
    rec_.results()["cells_in_all_used_modalities"] = static_cast<int64_t>(cells_.size());
    if (cells_.empty()) fail(source + ": no cells shared by the used modalities");
    for (auto& kv : mods) {
      AnnData& m = kv.second;
      const std::string& name = kv.first;
      const bool used_mod = name == p_.rna_mod || name == p_.atac_mod || name == p_.protein_mod;
      if (!align_mod(m, cells_)) {
        log_warn("modality " + name + " lacks some analysed cells; it is not carried to the output");
        continue;
      }
      if (!used_mod) {
        carried_.emplace_back(name, std::move(m));
        continue;
      }
      as_counts(m, name);
      if (name == p_.rna_mod) {
        // Gene symbols as feature names when the index holds Ensembl ids (QC and markers use names).
        // String or categorical columns both qualify (anndata stores such columns as categoricals).
        auto textual = [](const Column* c) {
          return c && (c->type == Column::Type::String || c->type == Column::Type::Categorical);
        };
        std::string sym_key = "gene_symbols";
        const Column* sym = m.var.find(sym_key);
        if (!textual(sym)) sym = m.var.find(sym_key = "feature_names");
        if (textual(sym) && !m.var.index.empty() && starts_with(m.var.index[0], "ENS")) {
          const std::vector<std::string> names = sym->labels();
          std::vector<std::string> ids = m.var.index;
          std::map<std::string, int> seen;
          for (size_t j = 0; j < ids.size(); ++j) {
            int& k = seen[names[j]];
            m.var.index[j] = k == 0 ? names[j] : names[j] + "-" + std::to_string(k);
            ++k;
          }
          if (!m.var.find("gene_ids")) m.var.add_str("gene_ids", ids);
          rec_.results()["rna_feature_names_from"] = "var['" + sym_key + "'] (the index holds Ensembl ids)";
        }
        rna_ = std::move(m);
        has_rna_ = true;
      } else if (name == p_.atac_mod) {
        atac_input_ = std::move(m);
        has_atac_counts_ = true;
      } else {
        const CsrMatrix& cm = *find_named(m.layers, std::string("counts"));
        cell_protein_.counts = cm;
        cell_protein_.barcodes = cells_;
        const Column* fn = m.var.find("feature_names");
        cell_protein_.feature_names = fn && fn->type == Column::Type::String ? fn->str : m.var.index;
        cell_protein_.feature_ids = m.var.index;
      }
    }
    // Global obs columns (labels, batches, guide calls) are carried.
    if (!obs.index.empty()) {
      std::map<std::string, int64_t> pos;
      for (size_t i = 0; i < obs.index.size(); ++i) pos[obs.index[i]] = static_cast<int64_t>(i);
      std::vector<int64_t> rows;
      bool all = true;
      for (const auto& c : cells_) {
        auto it = pos.find(c);
        if (it == pos.end()) {
          all = false;
          break;
        }
        rows.push_back(it->second);
      }
      if (all) input_obs_ = subset_frame(obs, rows);
    }
  }

  void load_h5mu() {
    H5ReadOptions ro;
    ro.skip_x_if_counts_layer = true;
    ro.skip_obsp = true;
    ro.skip_varm = true;
    MuData m = read_h5mu(p_.input_h5mu, ro);
    rec_.add_input("input_h5mu", p_.input_h5mu, p_.md5);
    take_input_modalities(m.mods, m.obs, p_.input_h5mu);
  }

  // A Seurat object: the counts of its assays, as the modalities of a MuData (seurat_rds.hpp).
  void load_rds() {
    SeuratRdsOptions so;
    so.assays = p_.rds_assays;
    for (const std::string& pair : p_.rds_modality_names) {
      const size_t eq = pair.find('=');
      so.modality_names.emplace_back(pair.substr(0, eq), pair.substr(eq + 1));
    }
    so.counts_only = true;
    so.reductions = false;
    MuData m = read_seurat_rds(p_.input_rds, so);
    rec_.add_input("input_rds", p_.input_rds, p_.md5);
    rec_.results()["input_rds"] = m.uns["seurat_rds"];
    take_input_modalities(m.mods, m.obs, p_.input_rds);
  }

  void load_h5ad() {
    H5ReadOptions ro;
    ro.skip_x_if_counts_layer = true;
    ro.skip_obsp = true;
    ro.skip_varm = true;
    AnnData a = read_h5ad(p_.input_h5ad, ro);
    rec_.add_input("input_h5ad", p_.input_h5ad, p_.md5);
    // Preserve labels before the single-modality path moves a into mods.
    Frame obs = a.obs;
    const Column* ft = a.var.find("feature_types");
    Named<AnnData> mods;
    if (ft == nullptr) {
      mods.emplace_back(p_.rna_mod, std::move(a));
    } else {
      auto labels = ft->labels();
      for (const auto& pr : {std::make_pair(p_.rna_feature_type, p_.rna_mod), std::make_pair(p_.atac_feature_type, p_.atac_mod),
                             std::make_pair(p_.protein_feature_type, p_.protein_mod)}) {
        std::vector<int64_t> cols;
        for (size_t j = 0; j < labels.size(); ++j)
          if (labels[j] == pr.first) cols.push_back(static_cast<int64_t>(j));
        if (!cols.empty()) mods.emplace_back(pr.second, subset_var(a, cols));
      }
    }
    take_input_modalities(mods, obs, p_.input_h5ad);
  }

  // Batch labels: sample (samplesheet), an input obs column, or a barcode table.
  void resolve_batches() {
    std::string key = p_.batch_key;
    if (key.empty() && sample_names_.size() > 1) key = "sample";
    std::vector<std::string> labels;
    if (key == "sample") {
      if (sample_names_.empty()) fail("--batch-key sample needs --samples");
      for (int32_t s : sample_of_cell_) labels.push_back(sample_names_[s]);
    } else if (starts_with(key, "obs:")) {
      const Column* c = input_obs_.find(key.substr(4));
      if (!c) fail("batch column " + key.substr(4) + " not found in the input obs");
      labels = c->labels();
    } else if (!key.empty()) {
      const std::string path = starts_with(key, "file:") ? key.substr(5) : key;
      std::map<std::string, std::string> b;
      for (const auto& pr : read_pairs(path)) b[pr.first] = pr.second;
      for (const auto& c : cells_) {
        auto it = b.find(c);
        if (it == b.end()) fail("batch key missing for cell " + c);
        labels.push_back(it->second);
      }
      rec_.add_input("batch_key", path, true);
    }
    batch_.clear();
    batch_names_.clear();
    if (!labels.empty()) {
      std::map<std::string, int32_t> ids;
      for (const auto& l : labels) {
        auto ins = ids.emplace(l, static_cast<int32_t>(ids.size()));
        batch_.push_back(ins.first->second);
      }
      batch_names_.assign(ids.size(), "");
      for (const auto& kv : ids) batch_names_[kv.second] = kv.first;
    }
    harmony_on_ = p_.batch_correct == "harmony" && batch_names_.size() > 1;
    Value& v = rec_.results()["batches"];
    v["key"] = key.empty() ? std::string("none") : key;
    v["n_batches"] = static_cast<int64_t>(batch_names_.size());
    v["names"] = batch_names_;
    v["harmony"] = harmony_on_;
    if (p_.batch_correct == "harmony" && !harmony_on_) v["note"] = "Harmony requested but fewer than two batches";
  }

  // ---------------------------------------------------------------------------
  void compute_qc() {
    rec_.begin_stage("qc_metrics");
    qc_.index = cells_;
    if (has_rna_) {
      const CsrMatrix& c = rna_.counts();
      auto tot = row_sums(c);
      auto ng = row_nnz(c);
      std::vector<bool> mito_gene(c.n_cols);
      int64_t n_mito_genes = 0;
      for (int64_t j = 0; j < c.n_cols; ++j) {
        const std::string& n = rna_.var.index[j];
        mito_gene[j] = starts_with(n, "MT-") || starts_with(n, "mt-");
        n_mito_genes += mito_gene[j];
      }
      rec_.results()["rna_qc"]["n_mitochondrial_genes"] = n_mito_genes;
      if (n_mito_genes == 0) {
        const std::string w = "no mitochondrial genes (names starting MT- or mt-) among the RNA features; "
                              "rna_pct_mito is 0 and the mitochondrial filter has no effect";
        rec_.results()["rna_qc"]["warning"] = w;
        log_warn(w);
      }
      std::vector<double> pct(c.n_rows, 0.0);
      for (int64_t i = 0; i < c.n_rows; ++i) {
        double m = 0;
        for (int64_t k = c.indptr[i]; k < c.indptr[i + 1]; ++k)
          if (mito_gene[c.indices[k]]) m += c.data[k];
        pct[i] = tot[i] > 0 ? 100.0 * m / tot[i] : 0.0;
      }
      qc_.add_f64("rna_total_counts", tot);
      qc_.add_i64("rna_n_genes", ng);
      qc_.add_f64("rna_pct_mito", pct);
    }
    if (has_atac_counts_ && !has_atac_) {
      const CsrMatrix& c = *find_named(atac_input_.layers, std::string("counts"));
      qc_.add_f64("atac_total_counts", row_sums(c));
      qc_.add_i64("atac_n_peaks", row_nnz(c));
    }
    if (has_atac_) {
      AtacQcOptions o;
      AtacQcColumns columns;
      columns.fragments_all = p_.qc_fragment_count == "all";
      columns.signac_tss = o.signac_tss = p_.qc_tsse == "signac";
      columns.signac_nucleosome = o.signac_nucleosome = p_.qc_nucleosome_signal == "signac";
      atac_qc_ = compute_atac_qc(store_, anno_, o, p_.threads);
      Value nucleosome_lines;
      if (p_.qc_nucleosome_lines != "all") {
        // NucleosomeSignal(n = ...): Signac's reader stops after n data lines of the fragment file, whatever
        // their barcodes; a cell's signal is taken from its lines among them. The lines are read from the
        // input itself: the store holds the cells' fragments by position, not in the order of the file.
        const uint64_t limit = p_.qc_nucleosome_lines_per_cell > 0
                                   ? static_cast<uint64_t>(p_.qc_nucleosome_lines_per_cell) * cells_.size()
                                   : static_cast<uint64_t>(p_.qc_nucleosome_lines_fixed);
        FragmentInputOptions fo;
        fo.path = p_.whole_fragment_input();
        // A pooled file holds the cell names themselves.
        if (p_.samples.empty()) fo.translate = p_.translate;
        else fo.barcodes_may_carry_suffix = true;
        const FragmentLengthCounts c = count_fragment_lengths(fo, cells_, limit);
        int64_t without = 0;
        for (size_t i = 0; i < cells_.size(); ++i) {
          // mononucleosomal / nucleosome_free as R divides: 0/0 is NaN, n/0 infinite.
          atac_qc_.signac_nucleosome_signal[i] =
              static_cast<double>(c.mononucleosomal[i]) / static_cast<double>(c.nucleosome_free[i]);
          atac_qc_.signac_n_mono[i] = c.mononucleosomal[i];
          atac_qc_.signac_n_nfr[i] = c.nucleosome_free[i];
          without += c.records[i] == 0;
        }
        nucleosome_lines = Value::dict();
        nucleosome_lines["option"] = p_.qc_nucleosome_lines;
        nucleosome_lines["limit"] = static_cast<int64_t>(limit);
        if (p_.qc_nucleosome_lines_per_cell > 0) {
          nucleosome_lines["rule"] = std::to_string(p_.qc_nucleosome_lines_per_cell) + " lines per cell of the input (" +
                                     std::to_string(cells_.size()) + " cells before the filter); Signac's default n = ncol(object) * 5000";
        }
        nucleosome_lines["lines_read"] = static_cast<int64_t>(c.records_read);
        nucleosome_lines["lines_of_the_cells"] = static_cast<int64_t>(c.records_in_cells);
        nucleosome_lines["input_ended_within_the_limit"] = c.input_ended;
        nucleosome_lines["cells_without_a_line_among_them"] = without;
        nucleosome_lines["definition"] =
            "the first lines of the fragment input in the order of the file (data lines of a fragments TSV, comment lines "
            "not counted; records of a sidecar), whatever their barcode, chromosome and length; a cell's signal is "
            "its lines among them with a length above 147 and below 294 over those below 147; a cell without a line "
            "below 147 among them has no finite value and fails the threshold";
        nucleosome_lines["input_format"] = c.input_format;
      }
      if (columns.fragments_all) {
        std::vector<int64_t> all = atac_qc_.n_fragment;
        for (size_t i = 0; i < all.size(); ++i) all[i] += atac_qc_.n_mito[i];
        qc_.add_i64("atac_n_fragment", all);
      } else {
        qc_.add_i64("atac_n_fragment", atac_qc_.n_fragment);
      }
      qc_.add_i64("atac_n_reads", atac_qc_.n_reads);
      qc_.add_f64("atac_frac_dup", atac_qc_.frac_dup);
      qc_.add_f64("atac_frac_mito", atac_qc_.frac_mito);
      qc_.add_f64("atac_tsse", columns.signac_tss ? atac_qc_.signac_tsse : atac_qc_.tsse);
      qc_.add_f64("atac_nucleosome_signal",
                  columns.signac_nucleosome ? atac_qc_.signac_nucleosome_signal : atac_qc_.nucleosome_signal);
      qc_.add_i64("atac_tss_center_insertions", columns.signac_tss ? atac_qc_.signac_tss_center : atac_qc_.tss_center);
      qc_.add_i64("atac_tss_flank_insertions", columns.signac_tss ? atac_qc_.signac_tss_flank : atac_qc_.tss_flank);
      Value q = Value::dict();
      q["definitions"] = p_.qc_conventions_given ? atac_qc_.definition(columns) : atac_qc_.definition();
      if (columns.signac_tss) q["n_gene_tss"] = static_cast<int64_t>(atac_qc_.signac_n_tss);
      q["library_tsse"] = atac_qc_.library_tsse;
      q["frac_insertions_within_2kb_of_tss"] = atac_qc_.frac_insertions_near_tss;
      q["n_unique_tss"] = static_cast<int64_t>(atac_qc_.n_tss);
      if (p_.qc_tsse == "snapatac2" || p_.atac_import_min_fragments > 0) snapatac2_qc(q);
      if (nucleosome_lines.is_dict()) q["nucleosome_signal_lines"] = nucleosome_lines;
      rec_.results()["atac_qc"] = q;
      write_vector_tsv(join_path(p_.out_dir, "tables/fragment_size_histogram.tsv"), "length", "fragments",
                       atac_qc_.size_hist, 0);
      write_vector_tsv(join_path(p_.out_dir, "tables/tss_profile.tsv"), "offset", "insertions", atac_qc_.tss_profile,
                       -2000);
    }
    rec_.end_stage();
  }

  // --qc-tsse snapatac2 and --atac-import-min-fragments: the cells SnapATAC2's import_fragments takes into its
  // object and the TSS enrichment of metrics.tsse (msa::snapatac2::qc), on the run's sequence table. A cell below
  // the import minimum has no TSS enrichment and fails the filter.
  void snapatac2_qc(Value& q) {
    const size_t n = cells_.size();
    std::vector<bool> imported(n, true);
    Value v = Value::dict();
    v["import_min_fragments"] = p_.atac_import_min_fragments;
    if (p_.qc_tsse == "snapatac2") {
      if (transcripts_.empty()) transcripts_ = snapatac2::read_transcripts(p_.gtf);
      snapatac2::QcOptions o;
      o.min_num_fragments = p_.atac_import_min_fragments;
      const snapatac2::Qc s = snapatac2::qc(store_, cells_, {}, transcripts_, o, p_.threads);
      int64_t n_imported = 0;
      for (size_t i = 0; i < n; ++i) {
        imported[i] = s.imported[i] != 0;
        n_imported += s.imported[i];
      }
      qc_.find("atac_tsse")->f64 = s.tsse;
      v["tsse"] = "metrics.tsse of SnapATAC2 2.8.0: both ends of every fragment of an imported cell, the distinct (sequence, "
                  "position, strand) of the transcript records outside chrM and M, 2,000 bp either side; (the 11 centre "
                  "positions / 11) / ((the first 100 + the last 100 positions) / 200 + 0.1)";
      v["n_tss"] = static_cast<int64_t>(s.n_tss);
      v["transcripts"] = static_cast<int64_t>(transcripts_.size());
      v["cells_imported"] = n_imported;
      v["library_tsse"] = s.library_tsse;
      v["frac_overlap_TSS"] = s.frac_overlap_tss;
      // The values as computed (the cell tables round to eight digits).
      {
        std::ofstream f(join_path(p_.out_dir, "tables/atac_qc_snapatac2.tsv"));
        f << "barcode\tn_fragment\tn_mito\tn_total\tfrac_dup\tfrac_mito\ttsse\timported\n";
        for (size_t i = 0; i < n; ++i)
          f << cells_[i] << '\t' << s.n_fragment[i] << '\t' << s.n_mito[i] << '\t' << s.n_total[i] << '\t'
            << format_double(s.frac_dup[i], 17) << '\t' << format_double(s.frac_mito[i], 17) << '\t' << format_double(s.tsse[i], 17)
            << '\t' << (s.imported[i] ? "True" : "False") << '\n';
        std::ofstream l(join_path(p_.out_dir, "tables/atac_qc_snapatac2_library.tsv"));
        l << "library_tsse\t" << format_double(s.library_tsse, 17) << "\nfrac_overlap_TSS\t" << format_double(s.frac_overlap_tss, 17)
          << '\n';
      }
      write_vector_tsv(join_path(p_.out_dir, "tables/tss_profile_snapatac2.tsv"), "position", "insertions", s.tss_profile, 0);
      write_vector_tsv(join_path(p_.out_dir, "tables/fragment_size_distribution_snapatac2.tsv"), "length", "fragments",
                       s.frag_size_distr, 0);
    } else {
      // The import minimum beside this command's own metrics: n_fragment is the count outside the mitochondrial
      // sequences, whatever atac_n_fragment holds.
      Column* tsse = qc_.find("atac_tsse");
      int64_t n_imported = 0;
      for (size_t i = 0; i < n; ++i) {
        imported[i] = atac_qc_.n_fragment[i] >= p_.atac_import_min_fragments;
        n_imported += imported[i];
        if (!imported[i] && tsse) tsse->f64[i] = std::numeric_limits<double>::quiet_NaN();
      }
      v["cells_imported"] = n_imported;
    }
    qc_.add_bool("atac_imported", imported);
    v["rule"] = "a cell is imported when it has at least the minimum of fragments outside the mitochondrial sequences "
                "(import_fragments(min_num_fragments)); a cell that is not has no TSS enrichment and fails the filter";
    q["snapatac2"] = v;
  }

  void apply_cell_subset(const std::vector<int64_t>& keep) {
    cells_ = take(cells_, keep);
    qc_ = subset_frame(qc_, keep);
    if (has_tiles_) tiles_ = subset_obs(tiles_, keep);  // the tile matrix of --atac-features snapatac2, made before the doublet step
    if (has_rna_) rna_ = subset_obs(rna_, keep);
    if (has_protein_ && p_.dsb_empty_droplets == "not-kept" && protein_empty_.n_rows > 0) {
      // --dsb-empty-droplets not-kept: a cell that is removed here joins the empty droplets when its
      // protein library size is in their range.
      std::vector<bool> kept(static_cast<size_t>(protein_counts_.n_rows), false);
      for (int64_t i : keep) kept[static_cast<size_t>(i)] = true;
      const auto totals = row_sums(protein_counts_);
      std::vector<int64_t> add;
      for (int64_t i = 0; i < protein_counts_.n_rows; ++i) {
        if (kept[static_cast<size_t>(i)] || totals[i] <= 0) continue;
        const double l = std::log10(totals[i]);
        if (l >= p_.dsb_empty_lo && l <= p_.dsb_empty_hi) add.push_back(i);
      }
      if (!add.empty()) {
        const CsrMatrix extra = select_rows(protein_counts_, add);
        protein_empty_ = vstack({&protein_empty_, &extra});
        protein_empty_from_removed_cells_ += static_cast<int64_t>(add.size());
      }
    }
    if (has_protein_) protein_counts_ = select_rows(protein_counts_, keep);
    if (has_atac_counts_) atac_input_ = subset_obs(atac_input_, keep);
    for (auto& kv : carried_) kv.second = subset_obs(kv.second, keep);
    if (!input_obs_.index.empty()) input_obs_ = subset_frame(input_obs_, keep);
    if (!batch_.empty()) batch_ = take(batch_, keep);
    if (!sample_of_cell_.empty()) sample_of_cell_ = take(sample_of_cell_, keep);
    if (!doublet_samples_.empty()) doublet_samples_ = take(doublet_samples_, keep);
    if (has_atac_) {
      subset_store(store_, keep, p_.threads);
      atac_qc_.per_chrom = select_rows(atac_qc_.per_chrom, keep);
    }
  }

  void filter_cells() {
    rec_.begin_stage("cell_filter");
    const size_t n = cells_.size();
    // Cells per batch as called upstream, before QC: doublets form when the droplets are loaded,
    // so the expected doublet rate follows this number, not the number passing QC.
    cells_called_per_batch_.assign(std::max<size_t>(1, batch_names_.size()), 0);
    for (size_t i = 0; i < n; ++i) cells_called_per_batch_[batch_.empty() ? 0 : batch_[i]]++;
    std::vector<bool> keep(n, true);
    Value v = Value::dict();
    v["method"] = p_.cell_filter;
    if (p_.cell_filter == "thresholds") {
      auto apply = [&](const char* col, double lo, double hi, const char* name) {
        const Column* c = qc_.find(col);
        if (!c) return;
        int64_t removed = 0;
        for (size_t i = 0; i < n; ++i) {
          double x = c->type == Column::Type::Int64 ? static_cast<double>(c->i64[i]) : c->f64[i];
          // A value that is not a number (Signac's nucleosome signal of a cell without short fragments)
          // fails its threshold, as a missing value does in R.
          if (x < lo || x > hi || std::isnan(x)) {
            if (keep[i]) ++removed;
            keep[i] = false;
          }
        }
        v["removed_by"][name] = removed;
      };
      const double inf = std::numeric_limits<double>::infinity();
      apply("rna_total_counts", p_.min_rna_counts, inf, "min_rna_counts");
      apply("rna_n_genes", p_.min_rna_genes, inf, "min_rna_genes");
      if (const Column* mito = qc_.find("rna_pct_mito")) {
        std::vector<std::string> samples(n, "all");
        std::string source = "single sample";
        const Column* sample = input_obs_.find("sample");
        const auto key = capture_sample_key(p_.qc_sample_key);
        if (starts_with(key, "obs:")) {
          sample = input_obs_.find(key.substr(4));
          if (!sample) fail("QC sample column not found: " + key.substr(4));
          samples = sample->labels();
          source = key;
        } else if (!sample_of_cell_.empty()) {
          for (size_t i = 0; i < n; ++i) samples[i] = sample_names_[sample_of_cell_[i]];
          source = "samplesheet";
        } else if (sample) {
          samples = sample->labels();
          source = "obs:sample";
        } else if (!batch_.empty()) {
          for (size_t i = 0; i < n; ++i) samples[i] = batch_names_[batch_[i]];
          source = "batch key";
        }
        auto m = mitochondrial_filter(mito->f64, samples, p_.max_rna_pct_mito);
        m.record["sample_key"] = source;
        m.record["dialect"] = p_.dialect;
        int64_t removed = 0;
        std::map<std::string, int64_t> by_sample;
        for (size_t i = 0; i < n; ++i) {
          by_sample.emplace(samples[i], 0);
          if (m.remove[i] && keep[i]) { ++removed; ++by_sample[samples[i]]; }
          if (m.remove[i]) keep[i] = false;
        }
        for (const auto& kv : by_sample)
          m.record["per_sample"][kv.first]["n_removed_after_prior_filters"] = kv.second;
        m.record["n_removed_after_prior_filters"] = removed;
        v["mitochondrial"] = m.record;
        v["removed_by"]["max_rna_pct_mito"] = removed;
      }
      apply("atac_n_fragment", p_.min_atac_fragments, inf, "min_atac_fragments");
      apply("atac_tsse", p_.min_tsse, inf, "min_tsse");
      if (p_.nucleosome_filter) apply("atac_nucleosome_signal", -inf, p_.max_nucleosome_signal, "max_nucleosome_signal");
      v["thresholds"]["min_rna_counts"] = p_.min_rna_counts;
      v["thresholds"]["min_rna_genes"] = p_.min_rna_genes;
      if (p_.max_rna_pct_mito >= 0) v["thresholds"]["max_rna_pct_mito"] = p_.max_rna_pct_mito;
      v["thresholds"]["min_atac_fragments"] = p_.min_atac_fragments;
      v["thresholds"]["min_tsse"] = p_.min_tsse;
      if (p_.nucleosome_filter) v["thresholds"]["max_nucleosome_signal"] = p_.max_nucleosome_signal;
      else v["thresholds"]["max_nucleosome_signal"] = "none";
    }
    auto idx = keep_indices(keep);
    v["n_before"] = static_cast<int64_t>(n);
    v["n_after"] = static_cast<int64_t>(idx.size());
    rec_.results()["cell_filter"] = v;
    qc_.add_bool("pass_qc", keep);
    write_frame_tsv(qc_, "barcode", join_path(p_.out_dir, "tables/cells_before_qc.tsv"));
    if (idx.size() != n) apply_cell_subset(idx);
    if (cells_.size() < 10) fail("fewer than 10 cells pass the filter");
    rec_.end_stage();
  }

  // Scrublet within each batch (sample), with the chosen threshold rule.
  ScrubletResult scrublet_by_batch(const CsrMatrix& counts, bool atac) {
    const int64_t n = counts.n_rows;
    const bool configured = p_.scrublet_configured && !atac;
    const bool pooled = configured && p_.doublet_batch_mode == "pooled";
    ScrubletResult all;
    all.score.assign(n, 0.0);
    all.probability.assign(n, 0.0);
    all.predicted.assign(n, false);
    if (configured) {
      all.error.assign(n, std::numeric_limits<double>::quiet_NaN());
      all.z_score = all.error; all.score = all.error; all.probability = all.error;
      all.call_available.assign(n, false);
    }
    std::vector<std::vector<int64_t>> groups(pooled ? 1 : std::max<size_t>(1, batch_names_.size()));
    for (int64_t i = 0; i < n; ++i) groups[pooled || batch_.empty() ? 0 : batch_[i]].push_back(i);
    Value per = Value::dict();
    int64_t called = 0;
    for (size_t b = 0; b < groups.size(); ++b) {
      const std::string name = pooled || batch_names_.empty() ? std::string("all") : batch_names_[b];
      const int min_cells = configured ? p_.doublet_min_sample_cells : 100;
      if (groups[b].empty() || groups[b].size() < static_cast<size_t>(min_cells)) {
        per[name]["skipped"] = "fewer than " + std::to_string(min_cells) + " cells";
        continue;
      }
      ScrubletOptions o;
      const int64_t pooled_called = std::accumulate(cells_called_per_batch_.begin(), cells_called_per_batch_.end(), int64_t{0});
      const int64_t n_called_cells = pooled ? (pooled_called > 0 ? pooled_called : n) : b < cells_called_per_batch_.size() && cells_called_per_batch_[b] > 0
                                         ? cells_called_per_batch_[b] : static_cast<int64_t>(groups[b].size());
      o.expected_doublet_rate = p_.doublet_rate > 0 ? p_.doublet_rate
                                : std::min(0.3, std::max(0.01, 0.008 * n_called_cells / 1000.0));
      o.sim_doublet_ratio = p_.doublet_sim_ratio;
      o.seed = pooled ? p_.seed : derive_seed(p_.seed, "scrublet_" + name);
      o.threads = p_.threads;
      o.threshold = p_.doublet_threshold;
      o.n_comps = atac ? 15 : 30;  // SnapATAC2's ATAC setting; Scrublet's RNA default
      CsrMatrix sub = select_rows(counts, groups[b]);
      ScrubletResult r;
      if (configured) {
        auto options = p_.scrublet_options;
        options.score.expected_doublet_rate = o.expected_doublet_rate;
        options.score.seed = o.seed;
        r = scrublet_rna_configured(sub, options);
      } else {
        r = atac ? scrublet_atac(sub, o) : scrublet_rna(sub, o);
      }
      r.record["expected_doublet_rate_source"] =
          p_.doublet_rate > 0 ? "given" : "0.008 per 1,000 cells called in the sample before QC (10x Chromium guideline)";
      r.record["n_cells_called_before_qc"] = n_called_cells;
      r.record["n_cells_scored"] = static_cast<int64_t>(groups[b].size());
      for (size_t k = 0; k < groups[b].size(); ++k) {
        const int64_t i = groups[b][k];
        all.score[i] = r.score[k];
        all.probability[i] = r.probability[k];
        all.predicted[i] = r.predicted[k];
        if (configured) {
          all.error[i] = r.error[k]; all.z_score[i] = r.z_score[k];
          all.call_available[i] = r.call_available[k];
        }
        called += r.predicted[k];
      }
      per[name] = r.record;
    }
    all.record["per_batch"] = per;
    all.record["modality"] = atac ? "atac" : "rna";
    all.record["threshold_rule"] = p_.doublet_threshold;
    all.record["n_predicted_doublets"] = called;
    all.record["detected_rate"] = n ? static_cast<double>(called) / n : 0.0;
    if (configured) {
      all.record["compatibility"] = p_.doublet_compat;
      all.record["batch_mode"] = p_.doublet_batch_mode;
      all.record["stage"] = p_.doublet_stage;
      all.record["n_unclassified"] = static_cast<int64_t>(std::count(all.call_available.begin(), all.call_available.end(), false));
      const auto classified = std::count(all.call_available.begin(), all.call_available.end(), true);
      all.record["n_classified"] = static_cast<int64_t>(classified);
      all.record["n_predicted_doublets"] = classified ? Value(called) : Value();
      all.record["detected_rate"] = classified ? Value(static_cast<double>(called) / classified) : Value();
    }
    return all;
  }

  bool scrublet_scored_ = false;
  void score_scrublet_rna() {
    rec_.begin_stage("doublets_scrublet_rna");
    ScrubletResult r = scrublet_by_batch(rna_.counts(), false);
    clear_previous_doublets();
    qc_.add_f64("doublet_score", r.score);
    if (p_.scrublet_configured) {
      qc_.add_f64("doublet_score_error", r.error);
      qc_.add_f64("doublet_z_score", r.z_score);
      qc_.add_bool("doublet_call_available", r.call_available);
      std::vector<std::string> labels(r.score.size());
      for (size_t i=0; i<labels.size(); ++i)
        labels[i] = !r.call_available[i] ? "unclassified" : r.predicted[i] ? "doublet" : "singlet";
      qc_.add_str("doublet_class", std::move(labels));
      if (p_.doublet_threshold == "gmm" || p_.doublet_threshold == "auto")
        qc_.add_f64("doublet_probability", r.probability);
    } else qc_.add_f64("doublet_probability", r.probability);
    qc_.add_bool("predicted_doublet", r.predicted);
    rec_.results()["doublets"] = r.record;
    rec_.results()["doublets"]["action"] = p_.doublet_action;
    write_frame_tsv(qc_, "barcode", join_path(p_.out_dir, "tables/cells_doublet_scoring.tsv"));
    scrublet_scored_ = true;
    rec_.end_stage();
  }

  void apply_doublet_filter(const std::vector<bool>& predicted) {
    rec_.results()["doublets"]["action"] = p_.doublet_action;
    rec_.results()["doublets"]["n_removed"] = int64_t{0};
    write_frame_tsv(qc_, "barcode", join_path(p_.out_dir, "tables/cells_before_doublet_removal.tsv"));
    if (p_.doublet_action == "remove") {
      std::vector<bool> keep(predicted.size());
      for (size_t i = 0; i < keep.size(); ++i) keep[i] = !predicted[i];
      auto idx = keep_indices(keep);
      if (idx.empty()) fail("doublet calls remove every remaining cell");
      rec_.results()["doublets"]["n_removed"] = static_cast<int64_t>(keep.size() - idx.size());
      apply_cell_subset(idx);
    }
  }

  void use_supplied_doublets() {
    rec_.begin_stage("doublets_supplied");
    rec_.add_input("doublet_calls", p_.doublet_calls, true);
    LineReader reader(p_.doublet_calls);
    std::string line;
    if (!reader.next(line)) fail("empty doublet calls table");
    auto header = split(trim(line), '\t');
    auto column = [&](const std::string& a, const std::string& b) {
      int found = -1;
      for (size_t j = 0; j < header.size(); ++j) if (header[j] == a || header[j] == b) {
        if (found >= 0) fail("ambiguous doublet calls column: " + a);
        found = static_cast<int>(j);
      }
      if (found < 0) fail("doublet calls table requires column " + a + " or " + b);
      return found;
    };
    int bc = column("Barcode", "barcode"), cl = column("Classification", "class"), sc = column("Score", "score");
    std::map<std::string, std::pair<bool, double>> calls;
    while (reader.next(line)) {
      if (trim(line).empty()) continue;
      auto fields = split(trim(line), '\t');
      if (fields.size() != header.size()) fail("doublet calls row has the wrong number of columns");
      if (fields[bc].empty()) fail("empty barcode in doublet calls table");
      auto label = to_lower(fields[cl]);
      if (label != "singlet" && label != "doublet") fail("doublet classification must be singlet or doublet: " + fields[cl]);
      char* end = nullptr;
      double score = std::strtod(fields[sc].c_str(), &end);
      if (end == fields[sc].c_str() || *end || !std::isfinite(score) || score < 0 || score > 1)
        fail("supplied doublet score must be finite and in [0,1]");
      if (!calls.emplace(fields[bc], std::make_pair(label == "doublet", score)).second)
        fail("duplicate barcode in doublet calls table: " + fields[bc]);
    }
    std::vector<double> scores;
    std::vector<bool> predicted;
    std::vector<std::string> classes;
    int64_t called = 0;
    for (const auto& cell : cells_) {
      auto it = calls.find(cell);
      if (it == calls.end()) fail("no supplied doublet call for post-QC barcode: " + cell);
      scores.push_back(it->second.second); predicted.push_back(it->second.first);
      classes.push_back(it->second.first ? "doublet" : "singlet");
      called += it->second.first;
    }
    // A previously analysed input may carry stale Scrublet scores/posteriors in
    // several obs tables. Replace the old decision, including its metadata.
    clear_previous_doublets();
    qc_.add_f64("doublet_score", std::move(scores));
    qc_.add_str("doublet_class", std::move(classes));
    qc_.add_bool("predicted_doublet", predicted);
    auto& r = rec_.results()["doublets"];
    r["method"] = "supplied classifications; no re-scoring or re-thresholding";
    r["n_table_rows"] = static_cast<int64_t>(calls.size());
    r["n_matched_post_qc_cells"] = static_cast<int64_t>(cells_.size());
    r["n_table_rows_outside_post_qc_cells"] = static_cast<int64_t>(calls.size() - cells_.size());
    r["n_predicted_doublets"] = called;
    r["barcode_mapping"] = "exact barcode match; namespaced sample prefixes must already agree";
    r["score_interpretation"] = "source score retained; no claim of calibrated probability";
    r["previous_doublet_obs_annotations"] = "replaced; stale scores, calls and mixture probabilities removed";
    apply_doublet_filter(predicted);
    rec_.end_stage();
  }

  bool doubletfinder_scored_=false;
  // Save the order before QC or gene filtering. A supplied file is the full
  // input order, not a list of cells to retain or of selected variable genes.
  void initialize_doubletfinder_order() {
    auto ranks=[&](const std::vector<std::string>& names,const std::string& rule,const char* kind) {
      std::vector<std::string> order=names;
      if(rule=="barcodes" && std::string(kind)=="cell") std::sort(order.begin(),order.end());
      else if(rule!="input") {
        order=read_barcode_list(rule);
        rec_.add_input(std::string("doublet_")+kind+"_order",rule,true);
      }
      std::set<std::string> expected(names.begin(),names.end());
      if(expected.size()!=names.size()) fail(std::string("DoubletFinder ")+kind+" identifiers must be unique");
      std::map<std::string,int64_t> out;
      for(size_t i=0;i<order.size();++i) {
        if(!expected.count(order[i])) fail(std::string("unknown ")+kind+" in DoubletFinder ordering: "+order[i]);
        if(!out.emplace(order[i],i).second) fail(std::string("duplicate ")+kind+" in DoubletFinder ordering: "+order[i]);
      }
      if(out.size()!=names.size()) fail(std::string("DoubletFinder ")+kind+" ordering must contain every input identifier exactly once");
      return out;
    };
    doubletfinder_cell_rank_=ranks(cells_,p_.doublet_cell_order,"cell");
    doubletfinder_gene_rank_=ranks(rna_.var.index,p_.doublet_gene_order,"gene");
  }

  void score_doubletfinder() {
    rec_.begin_stage("doublets_doubletfinder_rna");
    std::map<std::string,std::vector<int64_t>> groups;
    for(size_t i=0;i<cells_.size();++i)
      groups[p_.doublet_batch_mode=="pooled"?"all":doublet_samples_[i]].push_back(i);
    std::vector<double> scores(cells_.size());std::vector<bool> predicted(cells_.size());
    std::vector<std::string> classes(cells_.size());int64_t called=0;
    auto& result=rec_.results()["doublets"];
    // The annotation clusters behind the homotypic share and the variable genes of the step, per
    // capture: what the share and the scores were computed from.
    std::ofstream cluster_table(join_path(p_.out_dir,"tables/doublet_clusters.tsv"));
    std::ofstream feature_table(join_path(p_.out_dir,"tables/doublet_features.tsv"));
    cluster_table<<"barcode\tcapture\tcluster\n";feature_table<<"capture\trank\tgene\n";
    std::ofstream cell_order_table,gene_order_table;
    std::vector<int64_t> gene_order(rna_.counts().n_cols);std::iota(gene_order.begin(),gene_order.end(),0);
    if(p_.doubletfinder_order_record) {
      cell_order_table.open(join_path(p_.out_dir,"tables/doublet_input_order.tsv"));
      gene_order_table.open(join_path(p_.out_dir,"tables/doublet_gene_order.tsv"));
      cell_order_table<<"capture\tposition\tbarcode\tinitial_position\n";
      gene_order_table<<"position\tgene\tinitial_position\n";
      std::sort(gene_order.begin(),gene_order.end(),[&](int64_t a,int64_t b){return doubletfinder_gene_rank_.at(rna_.var.index[a])<doubletfinder_gene_rank_.at(rna_.var.index[b]);});
      for(size_t j=0;j<gene_order.size();++j) {
        const auto& gene=rna_.var.index[gene_order[j]];
        gene_order_table<<j<<'\t'<<gene<<'\t'<<doubletfinder_gene_rank_.at(gene)<<'\n';
      }
    }
    std::string gene_order_bytes;
    if(p_.doubletfinder_order_record) for(auto j:gene_order) gene_order_bytes+=rna_.var.index[j]+"\n";
    for(const auto& entry:groups) {
      auto cell_order=entry.second;
      if(p_.doubletfinder_order_record) std::sort(cell_order.begin(),cell_order.end(),[&](int64_t a,int64_t b){return doubletfinder_cell_rank_.at(cells_[a])<doubletfinder_cell_rank_.at(cells_[b]);});
      auto opt=p_.doubletfinder_options;
      opt.seed=groups.size()==1?p_.seed:(derive_seed(p_.seed,"doubletfinder_"+entry.first)&0x7fffffffu);
      const int64_t n_loading=p_.doublet_batch_mode=="pooled"?
        std::accumulate(doublet_loading_counts_.begin(),doublet_loading_counts_.end(),int64_t{0},
          [](int64_t a,const auto& b){return a+b.second;}):doublet_loading_counts_.at(entry.first);
      if(opt.expected_rate<0) opt.expected_rate=.008*n_loading/1000;
      auto counts=select_rows(rna_.counts(),cell_order);
      if(p_.doublet_gene_order!="input") counts=select_cols(counts,gene_order);
      auto r=doubletfinder(counts,opt);
      if(p_.doubletfinder_order_record) {
        std::string bytes;
        for(size_t j=0;j<cell_order.size();++j) {
          const auto& cell=cells_[cell_order[j]];bytes+=cell+"\n";
          cell_order_table<<entry.first<<'\t'<<j<<'\t'<<cell<<'\t'<<doubletfinder_cell_rank_.at(cell)<<'\n';
        }
        r.record["cell_order"]=p_.doublet_cell_order;r.record["gene_order"]=p_.doublet_gene_order;
        r.record["scoring_cell_order_sha256"]=sha256_bytes(bytes);
        r.record["scoring_gene_order_sha256"]=sha256_bytes(gene_order_bytes);
        r.record["order_contract"]="Original input order, restricted to scoring cells/genes; draws, distance and score ties use that order";
      }
      r.record["n_upstream_called_cells"]=n_loading;
      r.record["expected_rate_source"]=p_.doublet_rate>0?"given":"0.008 per 1000 upstream-called cells";
      result["per_capture"][entry.first]=r.record;
      for(size_t j=0;j<r.annotations.size();++j)
        cluster_table<<cells_[cell_order[j]]<<'\t'<<entry.first<<'\t'<<r.annotations[j]<<'\n';
      for(size_t j=0;j<r.features.size();++j)
        feature_table<<entry.first<<'\t'<<j+1<<'\t'<<rna_.var.index[gene_order[static_cast<size_t>(r.features[j])]]<<'\n';
      for(size_t j=0;j<cell_order.size();++j) {
        auto i=cell_order[j];scores[i]=r.score[j];predicted[i]=r.predicted[j];
        classes[i]=r.predicted[j]?"doublet":"singlet";called+=r.predicted[j];
      }
    }
    clear_previous_doublets();qc_.add_f64("doublet_score",scores);
    qc_.add_str("doublet_class",classes);qc_.add_bool("predicted_doublet",predicted);
    result["method"]="doubletfinder";result["compatibility"]=p_.doublet_compat;
    result["stage"]=p_.doublet_stage;result["modality"]="rna";
    result["n_predicted_doublets"]=called;result["n_scoring_input_cells"]=static_cast<int64_t>(cells_.size());
    result["score_interpretation"]="pANN: fraction of artificial neighbors; not a calibrated probability";
    write_frame_tsv(qc_,"barcode",join_path(p_.out_dir,"tables/cells_doublet_scoring.tsv"));
    doubletfinder_scored_=true;rec_.end_stage();
  }

  // --doublets snapatac2: pp.scrublet and pp.filter_doublets of SnapATAC2 2.8.0 on the tiles select_features
  // chose, on the cells that passed the filters (msa/snapatac2_doublets.hpp). The pairs are drawn by position:
  // the cells are in the order of the input (--doublet-cell-order input) or in byte order of their barcodes.
  void detect_doublets_snapatac2() {
    if (!has_atac_ || !has_tiles_ || tile_features_.empty())
      fail("--doublets snapatac2 needs fragments and the tiles of --atac-features snapatac2");
    rec_.begin_stage("doublets_snapatac2");
    const int64_t n = static_cast<int64_t>(cells_.size());
    std::vector<int64_t> order(static_cast<size_t>(n));
    std::iota(order.begin(), order.end(), 0);
    if (p_.doublet_cell_order == "barcodes")
      std::stable_sort(order.begin(), order.end(),
                       [&](int64_t a, int64_t b) { return cells_[static_cast<size_t>(a)] < cells_[static_cast<size_t>(b)]; });
    CsrMatrix x = select_cols(tiles_.X, tile_features_);
    if (p_.doublet_cell_order == "barcodes") x = select_rows(x, order);
    const snapatac2::Scrublet s = snapatac2::scrublet(x, p_.snapatac2_doublets, p_.threads);
    x = CsrMatrix();
    const bool by_score = p_.doublet_threshold != "bayesian-mixture";
    const snapatac2::DoubletFilter f =
        by_score ? snapatac2::filter_doublets(s.scores.score_obs, p_.doublet_score_threshold)
                 : snapatac2::filter_doublets(s.probability(), p_.doublet_probability);
    // back to the order of the cells of this run
    std::vector<double> score(static_cast<size_t>(n)), probability(static_cast<size_t>(n));
    std::vector<int32_t> sim_neighbours(static_cast<size_t>(n));
    std::vector<int64_t> position(static_cast<size_t>(n));
    std::vector<bool> predicted(static_cast<size_t>(n));
    for (int64_t r = 0; r < n; ++r) {
      const size_t i = static_cast<size_t>(order[static_cast<size_t>(r)]);
      score[i] = s.scores.score_obs[static_cast<size_t>(r)];
      probability[i] = s.probability()[static_cast<size_t>(r)];
      sim_neighbours[i] = s.scores.sim_neighbours[static_cast<size_t>(r)];
      position[i] = r;
      predicted[i] = f.keep[static_cast<size_t>(r)] == 0;
    }
    int64_t self_pairs = 0;
    for (int64_t d = 0; d < s.n_sim; ++d) self_pairs += s.pairs[static_cast<size_t>(2 * d)] == s.pairs[static_cast<size_t>(2 * d + 1)];
    {
      // The values as computed (the cell tables round to eight digits).
      std::ofstream t(join_path(p_.out_dir, "tables/doublets_snapatac2.tsv"));
      t << "barcode\tposition\tsimulated_neighbours\tdoublet_score\tdoublet_probability\tpredicted_doublet\n";
      for (int64_t i = 0; i < n; ++i)
        t << cells_[static_cast<size_t>(i)] << '\t' << position[static_cast<size_t>(i)] << '\t' << sim_neighbours[static_cast<size_t>(i)]
          << '\t' << format_double(score[static_cast<size_t>(i)], 17) << '\t' << format_double(probability[static_cast<size_t>(i)], 17)
          << '\t' << (predicted[static_cast<size_t>(i)] ? "True" : "False") << '\n';
      std::ofstream d(join_path(p_.out_dir, "tables/doublets_snapatac2_simulated.tsv"));
      d << "doublet\tposition_1\tposition_2\tsimulated_neighbours\tdoublet_score\n";
      for (int64_t k = 0; k < s.n_sim; ++k)
        d << k << '\t' << s.pairs[static_cast<size_t>(2 * k)] << '\t' << s.pairs[static_cast<size_t>(2 * k + 1)] << '\t'
          << s.scores.sim_neighbours[static_cast<size_t>(n + k)] << '\t' << format_double(s.scores.score_sim[static_cast<size_t>(k)], 17) << '\n';
    }
    clear_previous_doublets();
    qc_.add_f64("doublet_score", score);
    qc_.add_f64("doublet_probability", probability);
    qc_.add_bool("predicted_doublet", predicted);
    Value v = Value::dict();
    v["method"] = "snapatac2";
    v["call"] =
        "SnapATAC2 2.8.0 pp.scrublet(features = the selected tiles, n_comps, sim_doublet_ratio, expected_doublet_rate, "
        "n_neighbors, use_approx_neighbors = False, random_state = --seed) and pp.filter_doublets";
    v["compatibility"] = p_.doublet_compat;
    v["modality"] = "atac";
    v["stage"] = p_.doublet_stage;
    v["input"] = "the tile matrix of the cells that passed the cell filter, cut to the tiles of --atac-features snapatac2";
    v["cell_order"] = p_.doublet_cell_order == "input"
                          ? "input: the cells in the order of the input of this command (the RNA count matrix of the input "
                            "object); the pairs are drawn by position in this order"
                          : "barcodes: the cells in byte order of their barcodes (the object of pp.import_fragments); the pairs "
                            "are drawn by position in this order";
    v["n_cells"] = n;
    v["n_tiles"] = static_cast<int64_t>(tile_features_.size());
    v["n_simulated"] = s.n_sim;
    v["pairs_of_a_cell_with_itself"] = self_pairs;
    v["random_state"] = static_cast<int64_t>(p_.snapatac2_doublets.random_state);
    v["n_comps_asked"] = static_cast<int64_t>(p_.snapatac2_doublets.n_comps);
    v["n_comps"] = s.spectral.embedding.cols;
    v["embedding_converged"] = s.spectral.converged;
    v["n_neighbors"] = static_cast<int64_t>(s.scores.n_neighbors);
    v["k_adj"] = static_cast<int64_t>(s.scores.k_adj);
    v["rows_with_a_tie_at_the_last_place"] = s.scores.ties_at_cut;
    v["of_these_between_a_cell_and_a_simulated_doublet"] = s.scores.ties_between_kinds;
    v["expected_doublet_rate"] = p_.snapatac2_doublets.expected_doublet_rate;
    v["sim_doublet_ratio"] = p_.snapatac2_doublets.sim_doublet_ratio;
    {
      const sklearn::BayesianMixture& m = s.mixture.mixture;
      Value mx = Value::dict();
      mx["call"] = "scikit-learn 1.9.1 BayesianGaussianMixture(n_components = 2, n_init = 10, max_iter = 1000, random_state = "
                   "--seed).fit(the simulated scores); a cell's probability is predict_proba of the component with the larger mean";
      mx["mean_prior"] = m.mean_prior;
      mx["covariance_prior"] = m.covariance_prior;
      mx["kept_start"] = static_cast<int64_t>(m.kept_start);
      mx["iterations"] = static_cast<int64_t>(m.n_iter);
      mx["converged"] = m.converged;
      mx["lower_bound"] = m.lower_bound;
      mx["weights"] = m.weights;
      mx["means"] = m.parameters.means;
      mx["covariances"] = m.parameters.covariances;
      mx["component_of_the_larger_mean"] = static_cast<int64_t>(s.mixture.doublet_component);
      v["mixture"] = mx;
    }
    v["threshold_rule"] = by_score ? "score above --doublet-threshold (filter_doublets' score_threshold)"
                                   : "probability above --doublet-probability (filter_doublets' probability_threshold)";
    v["threshold"] = by_score ? p_.doublet_score_threshold : p_.doublet_probability;
    v["n_predicted_doublets"] = f.removed;
    v["doublet_rate"] = f.doublet_rate;
    v["tables"] = "tables/doublets_snapatac2.tsv (per cell: its position in the order of the pairs, the simulated rows among "
                  "its neighbours, score, probability, call; 17 significant digits) and tables/doublets_snapatac2_simulated.tsv "
                  "(per simulated doublet: the positions of its two cells, its simulated neighbours, its score)";
    rec_.results()["doublets"] = v;
    apply_doublet_filter(predicted);
    rec_.end_stage();
  }

  void detect_doublets_rna() {
    if (p_.doublets == "none") return;
    if (p_.doublets == "snapatac2") return;  // detect_doublets_snapatac2
    if (p_.doublets == "supplied") { use_supplied_doublets(); return; }
    if (p_.doublets == "doubletfinder") {
      if(!doubletfinder_scored_) score_doubletfinder();
      const auto* col=qc_.find("predicted_doublet");
      if(!col) fail("missing retained DoubletFinder calls");
      std::vector<bool> calls(col->b.begin(),col->b.end());apply_doublet_filter(calls);return;
    }
    if (p_.doublets == "iterative-xgb") {
      if (!iterative_scored_) score_iterative_doublets();
      const auto* column = qc_.find("predicted_doublet");
      if (!column) fail("missing retained native doublet calls");
      std::vector<bool> predicted(column->b.begin(),column->b.end());
      rec_.results()["doublets"]["n_calls_after_qc"] = static_cast<int64_t>(std::count(predicted.begin(),predicted.end(),true));
      apply_doublet_filter(predicted);
      return;
    }
    const bool use_rna = p_.doublet_modality == "rna" || (p_.doublet_modality == "auto" && has_rna_);
    if (!use_rna) return;  // ATAC-based scoring runs after the peak matrix
    if (!has_rna_) fail("--doublet-modality rna without RNA input");
    if (p_.scrublet_configured || scrublet_scored_) {
      if (!scrublet_scored_) score_scrublet_rna();
      const auto* column = qc_.find("predicted_doublet");
      if (!column) fail("missing retained Scrublet calls");
      std::vector<bool> predicted(column->b.begin(),column->b.end());
      rec_.results()["doublets"]["n_calls_after_qc"] = static_cast<int64_t>(std::count(predicted.begin(),predicted.end(),true));
      apply_doublet_filter(predicted);
      return;
    }
    rec_.begin_stage("doublets_scrublet_rna");
    ScrubletResult r = scrublet_by_batch(rna_.counts(), false);
    qc_.add_f64("doublet_score", r.score);
    qc_.add_f64("doublet_probability", r.probability);
    qc_.add_bool("predicted_doublet", r.predicted);
    Value v = r.record;
    v["action"] = p_.doublet_action;
    rec_.results()["doublets"] = v;
    apply_doublet_filter(r.predicted);
    rec_.end_stage();
  }

  void clear_previous_doublets() {
    auto clear = [](Frame& f) {
      for (const auto& key : {"doublet_score", "doublet_probability", "doublet_class", "predicted_doublet",
                              "doublet_score_error", "doublet_z_score", "doublet_call_available"}) f.remove(key);
    };
    clear(input_obs_);clear(qc_);
    for (auto* mod : {&rna_, &atac_, &protein_, &atac_input_, &tiles_, &gene_act_}) clear(mod->obs);
    for (auto& kv : carried_) clear(kv.second.obs);
  }

  bool iterative_scored_ = false;
  std::vector<std::string> doublet_samples_;
  std::map<std::string,int64_t> doublet_loading_counts_;
  // Select the capture column without changing the existing grouping or seed rules.
  // A single capture follows the old auto path, including its group name and run seed.
  std::string capture_sample_key(const std::string& key) const {
    if (key != "auto-capture") return key;
    if (const auto* column = input_obs_.find("capture")) {
      const auto labels = column->labels();
      std::set<std::string> captures(labels.begin(), labels.end());
      if (captures.count("")) fail("empty capture label in obs:capture");
      if (captures.size() > 1) return "obs:capture";
    }
    return "auto";
  }
  void resolve_doublet_samples() {
    auto key=capture_sample_key(p_.doublet_sample_key);
    if (starts_with(key,"obs:")) {
      const auto* column=input_obs_.find(key.substr(4));
      if (!column) fail("missing doublet capture column: "+key.substr(4));
      doublet_samples_=column->labels();
    } else if (!sample_of_cell_.empty()) {
      for (auto s:sample_of_cell_) doublet_samples_.push_back(sample_names_[s]);
      key="samplesheet";
    } else if (const auto* column=input_obs_.find("sample")) {
      doublet_samples_=column->labels();key="obs:sample";
    } else if (!batch_.empty()) {
      for (auto b:batch_) doublet_samples_.push_back(batch_names_[b]);
      key="batch key";
    } else { doublet_samples_.assign(cells_.size(),"all");key="one capture"; }
    if (doublet_samples_.size()!=cells_.size()) fail("doublet capture labels are not aligned with input cells");
    for (const auto& sample:doublet_samples_) {
      if (sample.empty()) fail("empty doublet capture label");
      ++doublet_loading_counts_[sample];
    }
    rec_.results()["doublets"]["capture_key"]=key;
  }
  void score_iterative_doublets() {
    rec_.begin_stage("doublets_iterative_xgb_rna");
    const auto& counts = rna_.counts();
    const int64_t n = counts.n_rows;
    std::map<std::string,std::vector<int64_t>> groups;
    for (int64_t i=0;i<n;++i) groups[doublet_samples_[i]].push_back(i);
    // A cell with no RNA counts is not scored and takes no part in the scoring of the others.
    std::vector<bool> has_counts(n,false);
    for (auto i:iterative_doublet_rows(counts)) has_counts[i]=true;
    std::vector<double> score(n,std::numeric_limits<double>::quiet_NaN());
    std::vector<bool> predicted(n,false);
    std::vector<std::string> classes(n,"unscored");
    auto& result=rec_.results()["doublets"];
    int64_t called=0,unscored=0,unscored_captures=0,capture_cells=0,zero_count=0;
    for (const auto& entry:groups) {
      const auto& name=entry.first;
      std::vector<int64_t> rows;
      for (auto i:entry.second) if (has_counts[i]) rows.push_back(i);
      const int64_t cells=entry.second.size(),empty=cells-rows.size();
      zero_count+=empty;
      if (rows.size()<100) {
        result["per_capture"][name]["skipped"]=std::string(empty?"fewer than 100 cells with RNA counts":"fewer than 100 cells")+
                                               "; retained with unscored class and NaN score";
        result["per_capture"][name]["n_cells"]=cells;
        result["per_capture"][name]["n_unscored_zero_count_cells"]=empty;
        unscored+=cells;capture_cells+=cells;++unscored_captures;continue;
      }
      unscored+=empty;
      IterativeDoubletOptions o;o.seed=derive_seed(p_.seed,"iterative_xgb_"+name);o.threads=p_.threads;
      o.sim_ratio=p_.doublet_sim_ratio;o.runs=p_.doublet_runs;
      const int64_t ncalled=doublet_loading_counts_.at(name);
      o.expected_rate=p_.doublet_rate>0?p_.doublet_rate:std::clamp(.008*ncalled/1000.,.01,.3);
      if (p_.doublet_threshold!="auto") {
        char* end=nullptr;o.fixed_threshold=std::strtod(p_.doublet_threshold.c_str(),&end);
        if (end==p_.doublet_threshold.c_str()||*end||!std::isfinite(o.fixed_threshold)||o.fixed_threshold<0||o.fixed_threshold>1)
          fail("iterative-xgb threshold must be auto or a finite number in [0,1]");
      }
      auto r=iterative_doublets(select_rows(counts,rows),o);
      r.record["n_upstream_called_cells"]=ncalled;r.record["n_unscored_zero_count_cells"]=empty;
      r.record["expected_rate_source"]=p_.doublet_rate>0?"given":"upstream called cells; 0.008 per thousand, bounded 0.01-0.3";
      for (size_t j=0;j<rows.size();++j) {
        auto i=rows[j];score[i]=r.score[j];predicted[i]=r.predicted[j];
        classes[i]=predicted[i]?"doublet":"singlet";called+=predicted[i];
      }
      result["per_capture"][name]=r.record;
    }
    clear_previous_doublets();
    qc_.add_f64("doublet_score",score);qc_.add_bool("predicted_doublet",predicted);qc_.add_str("doublet_class",classes);
    result["method"]="iterative-xgb; independent scDblFinder-method GEX implementation";
    result["stage"]=p_.doublet_stage;result["n_predicted_doublets"]=called;result["n_unscored_cells"]=unscored;
    result["n_unscored_captures"]=unscored_captures;result["n_unscored_zero_count_cells"]=zero_count;
    if (unscored_captures) {
      const std::string few=zero_count?"fewer than 100 cells with RNA counts":"fewer than 100 cells";
      result["unscored"]="captures with "+few+" are not scored; their cells are kept, with class "
                         "unscored and a NaN score, and none is removed as a doublet";
      log_warn("doublets: "+std::to_string(capture_cells)+" cells in "+std::to_string(unscored_captures)+
               " capture(s) with "+few+" are not scored; they are kept (class unscored)");
    }
    if (zero_count) {
      result["unscored_zero_count"]="cells with no RNA counts are not scored and take no part in scoring the other "
                                    "cells; they are kept, with class unscored and a NaN score, and none is removed "
                                    "as a doublet";
      log_warn("doublets: "+std::to_string(zero_count)+" cell(s) with no RNA counts are not scored; they are kept "
               "(class unscored)");
    }
    result["n_scoring_input_cells"]=n;result["modality"]="rna";
    result["score_interpretation"]="classifier output; no calibrated biological probability claim";
    write_frame_tsv(qc_,"barcode",join_path(p_.out_dir,"tables/cells_doublet_scoring.tsv"));
    iterative_scored_=true;
    rec_.end_stage();
  }

  // Harmony on an embedding when there are batches; the result feeds graphs, clustering and WNN.
  DenseMatrix batch_corrected(const DenseMatrix& emb, const std::string& name, AnnData& mod, const std::string& key) {
    if (!harmony_on_) return emb;
    rec_.begin_stage("harmony_" + name);
    HarmonyOptions ho;
    ho.seed = derive_seed(p_.seed, "harmony_" + name);
    ho.threads = p_.threads;
    HarmonyResult h = harmony(emb, batch_, ho);
    set_named(mod.obsm, key + "_harmony", h.corrected);
    rec_.results()["harmony"][name] = h.record;
    rec_.end_stage();
    return h.corrected;
  }

  // --rna-gene-min-cells N: scanpy's filter_genes(min_cells = N). A gene stays when at least N of the cells that
  // passed the cell filter have a count above 0; the others leave the RNA modality (counts, tables, output).
  // The rule (cells with a value above 0, at least N) was written from scanpy's public source (BSD-3-Clause).
  void filter_genes() {
    if (!has_rna_ || p_.rna_gene_min_cells <= 0) return;
    rec_.begin_stage("rna_gene_filter");
    const CsrMatrix& counts = rna_.counts();
    std::vector<int64_t> cells_with(static_cast<size_t>(counts.n_cols), 0);
    for (int64_t e = 0; e < counts.nnz(); ++e)
      if (counts.data[e] > 0) ++cells_with[counts.indices[e]];
    std::vector<int64_t> keep;
    for (int64_t j = 0; j < counts.n_cols; ++j)
      if (cells_with[j] >= p_.rna_gene_min_cells) keep.push_back(j);
    Value gv = Value::dict();
    gv["rule"] = "a gene is kept when at least min_cells cells have a count above 0 (scanpy's filter_genes(min_cells)); "
                 "counted over the cells that passed the cell filter, before the doublet step removes any";
    gv["min_cells"] = p_.rna_gene_min_cells;
    gv["n_cells"] = counts.n_rows;
    gv["n_genes_input"] = counts.n_cols;
    gv["n_genes_kept"] = static_cast<int64_t>(keep.size());
    if (keep.empty()) fail("--rna-gene-min-cells " + std::to_string(p_.rna_gene_min_cells) + " leaves no gene");
    if (static_cast<int64_t>(keep.size()) < counts.n_cols) rna_ = subset_var(rna_, keep);
    rec_.results()["rna"]["gene_filter"] = gv;
    rec_.end_stage();
  }

  // ---------------------------------------------------------------------------
  void process_rna() {
    if (!has_rna_) return;
    rec_.begin_stage("rna_normalize");
    const CsrMatrix& counts = rna_.counts();
    Value& rv = rec_.results()["rna"];
    rna_target_sum_ = p_.rna_target_sum;
    if ((p_.rna_norm == "shifted-log" || p_.rna_norm == "pearson") && p_.rna_norm_arith == "scanpy") {
      // normalize_total and log1p in scanpy's single-precision arithmetic; target 0 is the median of the totals.
      scanpy::NormalizeTotal nt = scanpy::normalize_total(counts, p_.rna_target_median ? 0.0 : p_.rna_target_sum);
      scanpy::log1p_inplace(nt.x);
      rna_target_sum_ = static_cast<double>(nt.target);
      rna_.X = std::move(nt.x);
      rna_.has_x = true;
      rv["X"] = "shifted log as scanpy's normalize_total and log1p compute it, in single precision: log1p(count / (total / " +
                format_double(rna_target_sum_, 9) + "))";
      rv["normalize_target"] = rna_target_sum_;
      rv["normalize_target_rule"] = p_.rna_target_median
                                        ? "the median of the cells' totals, every cell included (normalize_total(target_sum = None))"
                                        : "as given";
    } else if (p_.rna_norm == "shifted-log" || p_.rna_norm == "pearson") {
      if (p_.rna_target_median) {
        std::vector<double> totals = row_sums(counts);
        if (totals.empty()) fail("--rna-target-sum median needs cells");
        std::sort(totals.begin(), totals.end());
        const size_t half = totals.size() / 2;
        rna_target_sum_ = totals.size() % 2 ? totals[half] : 0.5 * (totals[half - 1] + totals[half]);
        rv["normalize_target"] = rna_target_sum_;
        rv["normalize_target_rule"] = "the median of the cells' totals, every cell included";
      }
      rna_.X = shifted_log(counts, rna_target_sum_);
      rna_.has_x = true;
      rv["X"] = "shifted log: log1p(counts / total * " + format_double(rna_target_sum_, 8) + ")";
    }
    rec_.end_stage();
    rec_.begin_stage("rna_hvg");
    std::vector<int64_t> hvg;
    std::vector<int64_t> hvg_by_rank;  // --rna-hvg seurat-v3: the selected genes by decreasing variability
    if (p_.rna_hvg == "seurat") {
      // scanpy's highly_variable_genes(flavor = "seurat") on the log-normalized values.
      scanpy::HvgSeuratOptions ho;
      ho.n_top_genes = p_.rna_n_hvg;
      ho.min_mean = p_.rna_hvg_min_mean;
      ho.max_mean = p_.rna_hvg_max_mean;
      ho.min_disp = p_.rna_hvg_min_disp;
      ho.stripes = p_.rna_sum_stripes;
      const scanpy::HvgSeurat h = scanpy::highly_variable_genes_seurat(rna_.X, ho);
      std::vector<bool> is_hvg(static_cast<size_t>(counts.n_cols), false);
      for (int64_t j = 0; j < counts.n_cols; ++j)
        if (h.highly_variable[static_cast<size_t>(j)]) {
          is_hvg[static_cast<size_t>(j)] = true;
          hvg.push_back(j);
        }
      rna_.var.add_bool("highly_variable", is_hvg);
      rna_.var.add_f64("means", h.means);
      rna_.var.add_f64("dispersions", h.dispersions);
      rna_.var.add_f64("dispersions_norm", h.dispersions_norm);
      rv["hvg"]["method"] =
          "scanpy's highly_variable_genes(flavor = \"seurat\") on the log-normalized values: dispersion (variance / mean of "
          "expm1 of the values) normalized within 20 bins of the mean";
      rv["hvg"]["n_top"] = p_.rna_n_hvg;
      rv["hvg"]["rule"] = p_.rna_n_hvg > 0
                              ? "every gene at or above the n_top-th highest normalized dispersion"
                              : "mean in (" + format_double(p_.rna_hvg_min_mean, 8) + ", " + format_double(p_.rna_hvg_max_mean, 8) +
                                    ") and normalized dispersion above " + format_double(p_.rna_hvg_min_disp, 8);
      rv["hvg"]["sum_stripes"] = static_cast<int64_t>(p_.rna_sum_stripes);
      rv["hvg"]["n_selected"] = static_cast<int64_t>(hvg.size());
      if (hvg.empty()) fail("--rna-hvg seurat selected no gene");
    } else if (p_.rna_hvg == "seurat-v3") {
      // scanpy's highly_variable_genes(flavor = "seurat_v3") on the counts, which this command holds in single precision.
      scanpy::HvgSeuratV3Options vo;
      vo.n_top_genes = p_.rna_n_hvg;
      vo.stripes = p_.rna_sum_stripes;
      const scanpy::HvgSeuratV3 h = scanpy::highly_variable_genes_seurat_v3(counts, vo);
      std::vector<bool> is_hvg(static_cast<size_t>(counts.n_cols), false);
      std::vector<int64_t> rank(static_cast<size_t>(counts.n_cols), -1);
      for (int64_t j = 0; j < counts.n_cols; ++j) {
        const size_t s = static_cast<size_t>(j);
        if (!std::isnan(h.rank[s])) rank[s] = static_cast<int64_t>(h.rank[s]);
        if (h.highly_variable[s]) {
          is_hvg[s] = true;
          hvg.push_back(j);
        }
      }
      hvg_by_rank = hvg;
      std::stable_sort(hvg_by_rank.begin(), hvg_by_rank.end(), [&](int64_t a, int64_t b) { return rank[a] < rank[b]; });
      rna_.var.add_bool("highly_variable", is_hvg);
      rna_.var.add_f64("means", h.means);
      rna_.var.add_f64("variances", h.variances);
      rna_.var.add_f64("variances_norm", h.variances_norm);
      rna_.var.add_i64("highly_variable_rank", rank);
      rv["hvg"]["method"] =
          "scanpy's highly_variable_genes(flavor = \"seurat_v3\") on counts: loess (span 0.3, interpolated surface) of log10 "
          "variance on log10 mean; clipped standardized variance; equal values in the order numpy's sort leaves them";
      rv["hvg"]["n_top"] = p_.rna_n_hvg;
      rv["hvg"]["sum_stripes"] = static_cast<int64_t>(p_.rna_sum_stripes);
      rv["hvg"]["n_selected"] = static_cast<int64_t>(hvg.size());
    } else if (p_.rna_hvg == "vst") {
      HvgResult h = p_.rna_hvg_fit == "interpolated"
                        ? hvg_vst_seurat(counts, p_.rna_n_hvg, 0.3, LoessRunTie::Upper,
                                         p_.rna_loess_arithmetic == "seurat5")
                        : hvg_vst(counts, p_.rna_n_hvg);
      hvg = h.selected;
      std::vector<bool> is_hvg(counts.n_cols, false);
      for (int64_t j : hvg) is_hvg[j] = true;
      rna_.var.add_bool("highly_variable", is_hvg);
      rna_.var.add_f64("means", h.mean);
      rna_.var.add_f64("variances", h.variance);
      rna_.var.add_f64("variances_norm", h.variance_standardized);
      rna_.var.add_i64("highly_variable_rank", h.rank);
      rv["hvg"]["method"] = "vst (loess span 0.3 on log10 variance vs log10 mean; clipped standardized variance)";
      rv["hvg"]["n_top"] = p_.rna_n_hvg;
      if (p_.rna_conventions_given) {
        if (p_.rna_compat == "seurat5" || p_.rna_loess_arithmetic_given)
          rv["hvg"]["loess_arithmetic"] = p_.rna_loess_arithmetic;
        rv["hvg"]["fit"] = p_.rna_hvg_fit == "interpolated"
                               ? "interpolated between the cuts of a tree over log10 mean (R's loess default surface); Seurat's order of sums; genes without counts left out"
                               : "direct: evaluated at every gene";
        rv["hvg"]["n_selected"] = static_cast<int64_t>(hvg.size());
      }
    } else {
      for (int64_t j = 0; j < counts.n_cols; ++j) hvg.push_back(j);
    }
    // in decreasing variability (gene order for --rna-hvg seurat, which has no order); the matrix below is in gene order
    const std::vector<int64_t> hvg_ranked = hvg_by_rank.empty() ? hvg : hvg_by_rank;
    std::sort(hvg.begin(), hvg.end());
    rec_.end_stage();
    if (p_.rna_reduction == "none" || !rna_.has_x) return;
    rec_.begin_stage("rna_pca");
    if (p_.rna_pca_solver == "exact") {
      // scanpy's scale() and pca() on the variable genes: the dense values in double precision, centred, each
      // divided by its standard deviation (n - 1) unless --rna-pca-scale no, not clipped; the decomposition taken
      // to rounding, without a seed.
      DenseMatrix x;
      if (p_.rna_pca_scale) {
        const scanpy::Scale sc = scanpy::scale_parameters(rna_.X, p_.rna_sum_stripes);
        rna_.var.add_f64("mean", sc.mean);
        rna_.var.add_f64("std", sc.std);
        x = scanpy::scaled_columns(rna_.X, sc, hvg);
        if (p_.rna_pca_clip > 0) {
          // scale(max_value = c) with zero_center: values above c become c and values below -c become -c; pca then
          // centres the clipped columns again. Written from scanpy's public source (BSD-3-Clause; its clip of a
          // dense matrix) and checked against scanpy on a constructed matrix and on PBMC.
          const double c = p_.rna_pca_clip;
          for (double& value : x.values) {
            if (value > c) value = c;
            else if (value < -c) value = -c;
          }
        }
      } else {
        x = scanpy::dense_columns(rna_.X, hvg);
      }
      // pca(n_comps = None): one fewer than the smaller of cells and genes when that does not exceed the number asked for.
      const int64_t limit = std::min(x.rows, x.cols) - 1;
      if (limit < 1) fail("--rna-pca-solver exact needs at least two cells and two variable genes");
      const int n_comps = static_cast<int>(std::min<int64_t>(p_.rna_n_pcs, limit));
      scanpy::Pca sp = scanpy::pca(x, n_comps, p_.rna_embedding_precision == "single", p_.threads);
      x = DenseMatrix();
      DenseMatrix load(counts.n_cols, sp.components.cols, 0.0);
      for (size_t j = 0; j < hvg.size(); ++j)
        for (int64_t c = 0; c < sp.components.cols; ++c) load.at(hvg[j], c) = sp.components.at(static_cast<int64_t>(j), c);
      set_named(rna_.obsm, std::string("X_pca"), sp.embedding);
      set_named(rna_.varm, std::string("PCs"), load);
      rv["pca_input"] = !p_.rna_pca_scale
                            ? std::string("log-normalized values of the variable genes, centred (scanpy's pca without scale)")
                            : p_.rna_pca_clip > 0
                                  ? "log-normalized values of the variable genes, centred and divided by the standard deviation (n - 1), "
                                    "clipped at +/-" + format_double(p_.rna_pca_clip, 4) + " and centred again (scanpy's scale(max_value) and pca)"
                                  : std::string("log-normalized values of the variable genes, centred and divided by the standard deviation "
                                                "(n - 1), not clipped (scanpy's scale)");
      Value pv = Value::dict();
      pv["method"] = "exact: eigenvectors of the smaller cross-product matrix in double precision; each component's sign makes "
                     "its loading of largest absolute value positive (scanpy's pca with ARPACK, to rounding)";
      pv["n_comps"] = static_cast<int64_t>(n_comps);
      pv["n_features"] = static_cast<int64_t>(hvg.size());
      pv["centered"] = true;
      pv["scaled"] = p_.rna_pca_scale;
      pv["clip"] = p_.rna_pca_clip;
      pv["seed"] = "none: the decomposition takes no start vector";
      pv["embedding_precision"] = p_.rna_embedding_precision;
      pv["sum_stripes"] = static_cast<int64_t>(p_.rna_sum_stripes);
      pv["singular_values"] = sp.singular_values;
      pv["variance"] = sp.variance;
      rv["pca"] = pv;
      rv["pca"]["variance_ratio"] = sp.variance_ratio;
      rec_.end_stage();
      rna_pca_ = batch_corrected(sp.embedding, "rna", rna_, "X_pca");
      cluster_modality(neighbor_embedding(rna_pca_, "rna"), "rna", rna_);
      return;
    }
    PcaOptions po;
    po.n_comps = p_.rna_n_pcs;
    if (!p_.rna_pca_scale) po.scale = false;  // --rna-pca-scale no: the centred values
    po.seed = derive_seed(p_.seed, "rna_pca");
    po.threads = p_.threads;
    po.clip = p_.rna_pca_clip;
    po.clip_recenter = p_.rna_pca_center;
    po.extra_work = p_.rna_pca_extra_work;
    if (p_.rna_pca_start == "r") {
      // RunPCA(seed.use = seed): R's generator is seeded and the decomposition draws one normal per gene
      // of its matrix, whose genes stand in the order of the variable genes. The stream is the
      // R-compatible one of the DoubletFinder caller.
      DoubletFinderRng rng(p_.seed);
      po.start.assign(hvg.size(), 0.0);
      for (int64_t gene : hvg_ranked)
        po.start[static_cast<size_t>(std::lower_bound(hvg.begin(), hvg.end(), gene) - hvg.begin())] = rng.normal();
    }
    Embedding pe;
    if (p_.rna_norm == "pearson") {
      DenseMatrix pr = pearson_residuals(counts, hvg, 100.0, -1.0);
      po.center = true;
      po.scale = false;
      pe = pca_dense(pr, po);
      rv["pca_input"] = "analytic Pearson residuals (theta 100, clip sqrt(n)) of HVGs";
    } else {
      CsrMatrix xh = select_cols(rna_.X, hvg);
      std::vector<double> xh_double;
      if (p_.rna_pca_precision == "double") {
        // hvg is ascending, so the entries are those of xh in its order.
        xh_double = shifted_log_values(counts, rna_target_sum_, hvg);
        po.values = &xh_double;
      }
      pe = pca(xh, po);
      rv["pca_input"] = !p_.rna_pca_scale ? std::string("shifted-log values of HVGs, centred")
                        : p_.rna_pca_clip > 0 ? "shifted-log values of HVGs, z-scored, clipped at +/-" + format_double(p_.rna_pca_clip, 4)
                                            : "shifted-log values of HVGs, z-scored";
    }
    if (p_.rna_embedding_precision == "single") {
      // --rna-embedding-precision single: every later step reads the embedding as the object holds it.
      for (double& value : pe.cells.values) value = static_cast<double>(static_cast<float>(value));
      pe.record["embedding_precision"] = "single";
    }
    DenseMatrix load(counts.n_cols, pe.loadings.cols, 0.0);
    for (size_t j = 0; j < hvg.size(); ++j)
      for (int64_t c = 0; c < pe.loadings.cols; ++c) load.at(hvg[j], c) = pe.loadings.at(static_cast<int64_t>(j), c);
    set_named(rna_.obsm, std::string("X_pca"), pe.cells);
    set_named(rna_.varm, std::string("PCs"), load);
    rv["pca"] = pe.record;
    rv["pca"]["variance_ratio"] = pe.variance_ratio;
    rec_.end_stage();
    rna_pca_ = batch_corrected(pe.cells, "rna", rna_, "X_pca");
    cluster_modality(neighbor_embedding(rna_pca_, "rna"), "rna", rna_);
  }

  // --neighbor-dims: the components of an RNA or protein embedding that the modality's own neighbours, clusters
  // and UMAP read (Seurat's FindNeighbors(dims = 1:N)). The joint step reads the whole embedding.
  DenseMatrix neighbor_embedding(const DenseMatrix& emb, const std::string& name) {
    const int64_t n = p_.neighbor_dims > 0 ? std::min<int64_t>(p_.neighbor_dims, emb.cols) : emb.cols;
    if (p_.neighbor_dims_given) {
      Value& gv = rec_.results()[name]["neighbors"];
      gv["components_read"] = n;
      gv["components_computed"] = emb.cols;
    }
    if (n == emb.cols) return emb;
    DenseMatrix sub(emb.rows, n);
    for (int64_t i = 0; i < emb.rows; ++i) std::copy(emb.row(i), emb.row(i) + n, sub.row(i));
    return sub;
  }

  // --knn-method scanpy: the lists of scanpy's neighbors() for an embedding, the cell itself first. The embedding is
  // read in single precision. Below 8,192 cells the exact search with scikit-learn's ranking; from there
  // pynndescent as scanpy calls it, seeded with the run's seed itself (neighbors(random_state = seed)).
  scanpy::Neighbors scanpy_neighbor_lists(const DenseMatrix& emb, Value* record, int knn_k) const {
    const int64_t n = emb.rows;
    const int d = static_cast<int>(emb.cols);
    std::vector<float> x(emb.values.size());
    for (size_t i = 0; i < x.size(); ++i) x[i] = static_cast<float>(emb.values[i]);
    const int items = knn_k + 1;  // n_neighbors counts the cell itself
    Value& r = *record;
    r["n_neighbors"] = static_cast<int64_t>(items);
    r["embedding_precision"] = "single";
    if (n < scanpy::kApproximateFrom) {
      r["search"] = "exact (fewer than 8,192 cells): brute force ranked by the double-precision squared distance "
                    "|x|^2 + |y|^2 - 2 x.y, distances in single precision (scikit-learn, as scanpy calls it)";
      return scanpy::neighbors_exact(x, n, d, items, p_.threads);
    }
    PynndescentOptions po = pynndescent_scanpy_defaults(n);
    po.seed = static_cast<uint32_t>(p_.seed);
    if (p_.pynndescent_trees > 0) po.n_trees = p_.pynndescent_trees;
    if (p_.pynndescent_iters > 0) po.n_iters = p_.pynndescent_iters;
    po.descent_threads = p_.pynndescent_threads;
    PynndescentTrace trace;
    scanpy::Neighbors nb = pynndescent_neighbors(x, n, d, items, po, &trace);
    r["search"] = "approximate (8,192 cells or more): pynndescent as scanpy calls it, a forest of random-projection trees "
                  "and nearest-neighbour descent for n_neighbors + 1 items";
    r["random_state"] = static_cast<int64_t>(po.seed);
    r["n_trees"] = static_cast<int64_t>(po.n_trees);
    r["n_iters"] = static_cast<int64_t>(po.n_iters);
    r["descent_threads"] = static_cast<int64_t>(po.descent_threads);
    r["descent_iterations_run"] = static_cast<int64_t>(trace.iterations);
    r["random_fills"] = trace.random_fills;
    r["processor_class"] = "kernel arithmetic of x86-64 with AVX2 and FMA, without AVX-512 (the machine code numba "
                           "generates there); on another class of processor the package can return other lists";
    return nb;
  }

  // Lists that hold the cell itself as the lists of the other searches of this command: each cell's other cells.
  static KnnResult lists_without_self(const scanpy::Neighbors& nb) {
    KnnResult r;
    r.n = nb.n;
    r.k = nb.k - 1;
    r.method = nb.method;
    if (r.k < 1) fail("--knn-method scanpy: too few cells for a neighbour list");
    r.index.resize(static_cast<size_t>(r.n) * r.k);
    r.dist.resize(static_cast<size_t>(r.n) * r.k);
    for (int64_t i = 0; i < nb.n; ++i) {
      int kept = 0;
      for (int j = 0; j < nb.k && kept < r.k; ++j) {
        const int32_t other = nb.index[i * nb.k + j];
        if (other == i) continue;  // the cell itself, wherever it stands
        if (other < 0) fail("--knn-method scanpy: a cell has fewer neighbours than --knn-k (fewer cells than the lists are long)");
        r.index[i * r.k + kept] = other;
        r.dist[i * r.k + kept] = static_cast<float>(nb.dist[i * nb.k + j]);
        ++kept;
      }
      if (kept < r.k) fail("--knn-method scanpy: a cell has fewer neighbours than --knn-k (fewer cells than the lists are long)");
    }
    return r;
  }

  // The lists of another search with the cell itself in front at distance 0, as umap-learn's graph reads them.
  static scanpy::Neighbors lists_with_self(const KnnResult& nn) {
    scanpy::Neighbors nb;
    nb.n = nn.n;
    nb.k = nn.k + 1;
    nb.method = nn.method;
    nb.index.resize(static_cast<size_t>(nb.n) * nb.k);
    nb.dist.resize(static_cast<size_t>(nb.n) * nb.k);
    for (int64_t i = 0; i < nn.n; ++i) {
      nb.index[i * nb.k] = static_cast<int32_t>(i);
      nb.dist[i * nb.k] = 0.0;
      for (int j = 0; j < nn.k; ++j) {
        nb.index[i * nb.k + j + 1] = nn.index[i * nn.k + j];
        nb.dist[i * nb.k + j + 1] = static_cast<double>(nn.dist[i * nn.k + j]);
      }
    }
    return nb;
  }

  // kNN graph, clustering and UMAP for one embedding.
  void cluster_modality(const DenseMatrix& emb, const std::string& name, AnnData& mod) {
    // The run's neighbours, graph and Leiden call, or the modality's own (--atac-knn-k and the like).
    const ClusterCall& call = p_.cluster_call(name);
    rec_.begin_stage(name + "_neighbors");
    const bool scanpy_search = call.knn_method == "scanpy";
    const bool snapatac2_search = call.knn_method == "snapatac2";
    const bool neighbour_matrix = call.graph == "distances";
    const bool umap_learn_graph = call.graph == "fuzzy" && p_.graph_fuzzy_arith == "umap-learn";
    Value search_record = Value::dict();
    scanpy::Neighbors with_self;
    snapatac2::Knn exact;
    if (scanpy_search) with_self = scanpy_neighbor_lists(emb, &search_record, call.knn_k);
    if (snapatac2_search) exact = snapatac2_neighbors(emb, name, call.knn_k);
    KnnResult nn = scanpy_search ? lists_without_self(with_self)
                   : snapatac2_search ? lists_nearest_first(exact)
                                      : knn(emb, call.knn_k, parse_knn_method(call.knn_method), p_.threads, 100000, p_.annoy_options());
    if (umap_learn_graph && !scanpy_search) with_self = lists_with_self(nn);
    CsrMatrix g = neighbour_matrix ? (snapatac2_search ? neighbour_matrix_of(exact) : without_zeros(knn_distance_matrix(nn)))
                  : umap_learn_graph ? scanpy::connectivities(with_self)
                                     : build_graph(nn, parse_graph_type(call.graph), p_.threads);
    with_self = scanpy::Neighbors();
    // --atac-graph distances: the object holds the neighbour matrix only, as SnapATAC2's does.
    if (!neighbour_matrix) set_named(mod.obsp, std::string("connectivities"), g);
    set_named(mod.obsp, std::string("distances"), neighbour_matrix ? g : knn_distance_matrix(nn));
    Value& gv = rec_.results()[name]["neighbors"];
    gv["knn_method"] = nn.method;
    gv["k"] = static_cast<int64_t>(nn.k);
    gv["graph"] = neighbour_matrix ? std::string("distances") : graph_type_name(parse_graph_type(call.graph));
    if (snapatac2_search) {
      gv["search"] = "snap.pp.knn(method = \"kdtree\") of SnapATAC2 2.8.0: each cell's nearest other cells by the squared "
                     "Euclidean distance summed in the order of the components, on the embedding in double precision";
      gv["cells_with_a_tie_at_the_last_place"] = exact.ties_at_cut;
    }
    if (neighbour_matrix) {
      gv["graph_definition"] = "the neighbour matrix itself: one stored entry per cell and listed neighbour at a distance above "
                               "0, not symmetric; each entry is one edge for the clustering (two between cells that list each "
                               "other), as snap.tl.leiden reads obsp['distances']";
      gv["entries"] = g.nnz();
    }
    if (scanpy_search) gv["scanpy_search"] = search_record;
    if (umap_learn_graph)
      gv["graph_arithmetic"] = "umap-learn's fuzzy_simplicial_set (local_connectivity 1, set_op_mix_ratio 1): distances, kernel "
                               "width and weights in single precision, the search for the width in double precision";
    rec_.end_stage();
    if (p_.cluster != "none") {
      rec_.begin_stage(name + "_cluster");
      ClusterResult c = run_clustering(g, emb, name);
      mod.obs.add_categorical_codes(p_.cluster, c.labels);
      clusters_[name] = c.labels;
      rec_.results()[name]["clusters"] = c.record;
      rec_.end_stage();
    }
    if (p_.umap) {
      rec_.begin_stage(name + "_umap");
      UmapOptions uo;
      uo.min_dist = p_.umap_min_dist;
      uo.seed = derive_seed(p_.seed, name + "_umap");
      uo.threads = p_.threads;
      Value uv = Value::dict();
      DenseMatrix u = umap(nn, uo, &uv);
      set_named(mod.obsm, std::string("X_umap"), u);
      rec_.results()[name]["umap"] = uv;
      rec_.end_stage();
    }
  }

  ClusterResult run_clustering(const CsrMatrix& g, const DenseMatrix& emb, const std::string& name) {
    const ClusterCall& call = p_.cluster_call(name);
    const uint64_t s = derive_seed(p_.seed, name + "_cluster");
    if (p_.cluster == "kmeans") return kmeans(emb, p_.kmeans_k, s, p_.threads);
    return merge_singletons(
        g, p_.cluster == "louvain"
               ? louvain(g, p_.resolution, s, p_.cluster_parallel, p_.threads, p_.cluster_graph_options(call))
               : run_leiden(g, s, p_.cluster_parallel, p_.cluster_graph_options(call), &call));
  }
  // Every Leiden clustering of the run (--leiden-engine). The reference engine is seeded with the run's seed
  // itself, as Seurat hands random.seed to its library (0 is read as 1 there).
  // The engines of the Python packages take the run's seed as the packages hand random_state over (leidenalg reads 0
  // as 4357; that is the engine's rule) and read the stored graph as the packages' callers read a matrix: `g` is
  // symmetric with every pair stored both ways, which for leidenalg is an arc each way with the stored weight and for
  // igraph two undirected edges per pair. Their labels are the libraries' numbers (igraph: or by size), not
  // renumbered here.
  // `call`: the clustering's own engine and its options (the ATAC modality's or the joint embedding's); the run's
  // when it is not given.
  ClusterResult run_leiden(const CsrMatrix& g, uint64_t step_seed, bool parallel,
                           const ClusterGraphOptions& go = ClusterGraphOptions(), const ClusterCall* call = nullptr) const {
    const ClusterCall& cc = call ? *call : p_.run_call_;
    if (cc.leiden_engine == "igraph") {
      ClusterResult c = leiden_igraph(g, p_.resolution, p_.seed, p_.leiden_igraph_options(go, cc));
      // SnapATAC2 would label every cell -1; the steps that read cell groups need at least one.
      if (c.n_clusters == 0 && g.n_rows > 0)
        fail("--leiden-min-cluster-size " + std::to_string(cc.leiden_min_cluster_size) +
             " leaves no cluster: every cluster of this clustering has fewer cells");
      c.record["call"] = p_.leiden_call(go.unit_weights, cc);
      return c;
    }
    if (cc.leiden_engine == "leidenalg") {
      LeidenReferenceOptions eo;
      eo.scheme = LeidenScheme::Leidenalg;
      eo.iterations = cc.leiden_iterations;
      ClusterResult c = leiden_reference(g, p_.resolution, p_.seed, go, eo);
      c.record["call"] = p_.leiden_call(go.unit_weights, cc);
      c.record["labels"] = "as the library numbers them (by decreasing size, its own order among equal sizes)";
      return c;
    }
    if (cc.leiden_engine != "gve") {
      LeidenReferenceOptions eo;
      if (cc.leiden_engine == "seurat5") eo.scheme = LeidenScheme::Seurat5;
      return leiden_reference(g, p_.resolution, p_.seed == 0 ? 1 : p_.seed, go, eo);
    }
    return leiden(g, p_.resolution, step_seed, parallel, p_.threads, leiden_rounds(), go);
  }
  // snap.pp.knn's exact search on an embedding, with its lists and distances as computed in a table
  // (tables/<name>_neighbors.tsv: the object holds single precision).
  snapatac2::Knn snapatac2_neighbors(const DenseMatrix& emb, const std::string& name, int k) {
    if (emb.rows <= k) fail("--" + name + "-knn-method snapatac2 needs more cells than --" + name + "-knn-k");
    const snapatac2::Knn r = snapatac2::knn(emb, k, p_.threads);
    std::ofstream f(join_path(p_.out_dir, "tables/" + name + "_neighbors.tsv"));
    f << "cell\tneighbor\tdistance\n";
    for (int64_t i = 0; i < r.n; ++i)
      for (int64_t e = r.indptr[i]; e < r.indptr[i + 1]; ++e)
        f << i << '\t' << r.indices[e] << '\t' << format_double(r.dist[e], 17) << '\n';
    return r;
  }
  // The lists of that search nearest first (equal distances by cell index), for the steps that read lists.
  static KnnResult lists_nearest_first(const snapatac2::Knn& s) {
    KnnResult r;
    r.n = s.n;
    r.k = s.k;
    r.method = "exact (snap.pp.knn)";
    r.index.resize(static_cast<size_t>(r.n) * r.k);
    r.dist.resize(static_cast<size_t>(r.n) * r.k);
    std::vector<std::pair<double, int32_t>> row;
    for (int64_t i = 0; i < s.n; ++i) {
      row.clear();
      for (int64_t e = s.indptr[i]; e < s.indptr[i + 1]; ++e) row.emplace_back(s.dist[e], s.indices[e]);
      if (static_cast<int>(row.size()) != r.k) fail("snap.pp.knn: a cell has fewer neighbours than asked for");
      std::sort(row.begin(), row.end());
      for (int j = 0; j < r.k; ++j) {
        r.index[i * r.k + j] = row[static_cast<size_t>(j)].second;
        r.dist[i * r.k + j] = static_cast<float>(row[static_cast<size_t>(j)].first);
      }
    }
    return r;
  }
  // The matrix snap.pp.knn stores and snap.tl.leiden reads: one entry per cell and listed neighbour, columns
  // ascending; a neighbour at distance exactly 0 has no entry (scipy's nonzero() leaves it out).
  static CsrMatrix neighbour_matrix_of(const snapatac2::Knn& s) {
    CsrMatrix m;
    m.n_rows = m.n_cols = s.n;
    m.indptr.assign(static_cast<size_t>(s.n) + 1, 0);
    for (int64_t i = 0; i < s.n; ++i) {
      for (int64_t e = s.indptr[i]; e < s.indptr[i + 1]; ++e) {
        if (s.dist[e] == 0.0) continue;
        m.indices.push_back(s.indices[e]);
        // a distance above 0 stays above 0 in single precision
        m.data.push_back(std::max(static_cast<float>(s.dist[e]), std::numeric_limits<float>::denorm_min()));
      }
      m.indptr[static_cast<size_t>(i) + 1] = static_cast<int64_t>(m.indices.size());
    }
    return m;
  }
  static CsrMatrix without_zeros(const CsrMatrix& in) {
    CsrMatrix m;
    m.n_rows = in.n_rows;
    m.n_cols = in.n_cols;
    m.indptr.assign(static_cast<size_t>(in.n_rows) + 1, 0);
    for (int64_t i = 0; i < in.n_rows; ++i) {
      for (int64_t e = in.indptr[i]; e < in.indptr[i + 1]; ++e) {
        if (in.data[e] == 0.0f) continue;
        m.indices.push_back(in.indices[e]);
        m.data.push_back(in.data[e]);
      }
      m.indptr[static_cast<size_t>(i) + 1] = static_cast<int64_t>(m.indices.size());
    }
    return m;
  }
  // --cluster-singletons merge: one-cell clusters join a neighbouring cluster (weights of `g`).
  ClusterResult merge_singletons(const CsrMatrix& g, ClusterResult c) const {
    if (p_.cluster_singletons != "merge") return c;
    const int64_t before = c.n_clusters;
    const bool r_draw = p_.cluster_singleton_ties == "r";
    int tied = 0;
    const int moved = group_singletons(g, c.labels, &c.n_clusters, r_draw ? SingletonTies::RDraw : SingletonTies::Largest, &tied);
    Value& sv = c.record["singletons"];
    sv["rule"] = "merge";
    if (r_draw) {
      sv["ties"] = "the tied clusters in the order of their first cell; R's sample of them after set.seed(1) (Seurat's GroupSingletons)";
      sv["cells_with_tied_clusters"] = static_cast<int64_t>(tied);
    }
    sv["cells_moved"] = static_cast<int64_t>(moved);
    sv["n_clusters_before"] = before;
    sv["n_clusters_after"] = static_cast<int64_t>(c.n_clusters);
    return c;
  }
  int leiden_rounds() const { return p_.leiden_rounds == "1" ? 1 : kLeidenUntilStable; }

  // ---------------------------------------------------------------------------
  // Explicit feature lists are matched before library-size selection. Names and stable IDs
  // are accepted only when they identify exactly one row; order follows the list.
  void select_protein_features(FeatureMatrix& src) {
    if (p_.protein_features.empty()) return;
    std::vector<std::string> wanted;
    LineReader reader(p_.protein_features);
    std::string line;
    while (reader.next(line)) {
      line = trim(line);
      if (!line.empty() && line[0] != '#') wanted.push_back(line);
    }
    if (wanted.empty()) fail("--protein-features must contain at least one name or ID");
    std::map<std::string, std::set<int64_t>> matches;
    for (int64_t j = 0; j < src.counts.n_cols; ++j) {
      matches[src.feature_names[j]].insert(j);
      if (!src.feature_ids.empty()) matches[src.feature_ids[j]].insert(j);
    }
    std::set<int64_t> seen;
    std::vector<int64_t> cols;
    for (const auto& name : wanted) {
      const auto it = matches.find(name);
      if (it == matches.end()) fail("--protein-features: missing feature " + name);
      if (it->second.size() != 1) fail("--protein-features: ambiguous feature " + name);
      const int64_t j = *it->second.begin();
      if (!seen.insert(j).second) fail("--protein-features: duplicate feature " + name);
      cols.push_back(j);
    }
    src.counts = select_cols(src.counts, cols);
    for (auto* values : {&src.feature_ids, &src.feature_names, &src.feature_types, &src.genomes, &src.intervals})
      if (!values->empty()) *values = take(*values, cols);
    rec_.add_input("protein_features", p_.protein_features, true);
  }

  // Protein counts for the current cells, plus empty droplets for dsb when a raw matrix is given.
  void load_protein() {
    if (protein_loaded_) return;  // from each sample's raw matrix (a samplesheet of packaged captures)
    std::map<std::string, int64_t> cell_pos;
    for (size_t i = 0; i < cells_.size(); ++i) cell_pos[cells_[i]] = static_cast<int64_t>(i);
    FeatureMatrix src;
    if (!p_.protein_raw_mex.empty()) {
      src = select_feature_type(read_mex(p_.protein_raw_mex), p_.protein_feature_type);
      rec_.inputs()["protein_raw_mex"] = p_.protein_raw_mex;
    } else if (cell_protein_.counts.n_cols > 0) {
      src = cell_protein_;
    } else {
      if (!p_.protein_features.empty()) fail("--protein-features requires a protein matrix");
      return;
    }
    select_protein_features(src);
    if (src.counts.n_cols == 0) fail("no '" + p_.protein_feature_type + "' features found");
    // Rows for the cells (absent cells get zero rows).
    std::vector<int64_t> src_row(cells_.size(), -1);
    std::vector<bool> is_cell(src.barcodes.size(), false);
    // Barcodes may differ by a "-1" suffix between the raw matrix and the cell list.
    auto find_cell = [&](const std::string& b) {
      auto it = cell_pos.find(b);
      if (it != cell_pos.end()) return it;
      if (ends_with(b, "-1")) return cell_pos.find(b.substr(0, b.size() - 2));
      return cell_pos.find(b + "-1");
    };
    for (size_t r = 0; r < src.barcodes.size(); ++r) {
      auto it = find_cell(src.barcodes[r]);
      if (it != cell_pos.end()) {
        src_row[it->second] = static_cast<int64_t>(r);
        is_cell[r] = true;
      }
    }
    std::vector<Triplet> t;
    int64_t absent = 0;
    for (size_t i = 0; i < cells_.size(); ++i) {
      const int64_t r = src_row[i];
      if (r < 0) {
        ++absent;
        continue;
      }
      for (int64_t k = src.counts.indptr[r]; k < src.counts.indptr[r + 1]; ++k)
        t.push_back({static_cast<int64_t>(i), src.counts.indices[k], src.counts.data[k]});
    }
    protein_counts_ = csr_from_triplets(static_cast<int64_t>(cells_.size()), src.counts.n_cols, std::move(t));
    protein_names_ = src.feature_names;
    has_protein_ = true;
    Value& pv = rec_.results()["protein"];
    pv["n_features"] = src.counts.n_cols;
    pv["cells_absent_from_protein_matrix"] = absent;
    if (!p_.protein_raw_mex.empty()) {
      auto tot = row_sums(src.counts);
      std::vector<int64_t> empties;
      for (size_t r = 0; r < src.barcodes.size(); ++r) {
        if (is_cell[r] || tot[r] <= 0) continue;
        const double l = std::log10(tot[r]);
        if (l >= p_.dsb_empty_lo && l <= p_.dsb_empty_hi) empties.push_back(static_cast<int64_t>(r));
      }
      protein_empty_ = select_rows(src.counts, empties);
      pv["n_empty_droplets"] = static_cast<int64_t>(empties.size());
      pv["empty_droplet_rule"] = "raw barcodes not called as cells with log10 protein counts in [" +
                                 format_double(p_.dsb_empty_lo, 4) + ", " + format_double(p_.dsb_empty_hi, 4) + "]";
    }
    if (p_.dsb_input_background && p_.dsb_empty_droplets == "not-kept" &&
        std::all_of(is_cell.begin(), is_cell.end(), [](bool v) { return v; })) {
      // Save eligible input rows in source order. The final kept set is known only after
      // both QC and doublet removal, which can remove cells in different orders.
      const auto totals = row_sums(src.counts);
      std::vector<int64_t> candidates;
      for (size_t r = 0; r < src.barcodes.size(); ++r) {
        const double l = totals[r] > 0 ? std::log10(totals[r]) : -INFINITY;
        if (std::isfinite(l) && l >= p_.dsb_empty_lo && l <= p_.dsb_empty_hi) {
          candidates.push_back(static_cast<int64_t>(r));
          protein_background_cells_.push_back(find_cell(src.barcodes[r])->first);
          protein_background_barcodes_.push_back(src.barcodes[r]);
        }
      }
      protein_input_background_ = select_rows(src.counts, candidates);
      protein_input_background_available_ = true;
    }
  }

  void process_protein() {
    if (!has_protein_) return;
    rec_.begin_stage("protein_normalize");
    Value& pv = rec_.results()["protein"];
    if (protein_input_background_available_) {
      const std::set<std::string> kept(cells_.begin(), cells_.end());
      std::vector<int64_t> background;
      std::vector<std::string> barcodes;
      for (size_t i = 0; i < protein_background_cells_.size(); ++i)
        if (!kept.count(protein_background_cells_[i])) {
          background.push_back(static_cast<int64_t>(i));
          barcodes.push_back(protein_background_barcodes_[i]);
        }
      protein_empty_ = select_rows(protein_input_background_, background);
      protein_empty_from_removed_cells_ = static_cast<int64_t>(background.size());
      pv["n_empty_droplets"] = protein_empty_from_removed_cells_;
      pv["input_background_barcodes"] = barcodes;
      pv["input_background_used"] = true;
    }
    std::vector<int64_t> iso;
    if (p_.protein_isotypes == "auto") {
      for (size_t j = 0; j < protein_names_.size(); ++j) {
        const std::string l = to_lower(protein_names_[j]);
        if (l.find("igg") != std::string::npos || l.find("isotype") != std::string::npos) iso.push_back(static_cast<int64_t>(j));
      }
    } else {
      std::set<std::string> want;
      for (const auto& x : split(p_.protein_isotypes, ',')) want.insert(trim(x));
      for (size_t j = 0; j < protein_names_.size(); ++j)
        if (want.count(protein_names_[j])) iso.push_back(static_cast<int64_t>(j));
    }
    std::vector<std::string> iso_names;
    for (auto j : iso) iso_names.push_back(protein_names_[j]);
    pv["isotypes"] = iso_names;
    if (p_.dsb_empty_droplets == "not-kept") {
      pv["empty_droplets_from_removed_cells"] = protein_empty_from_removed_cells_;
      if (!protein_empty_by_sample_.empty())
        log_warn("--dsb-empty-droplets not-kept applies to one raw matrix; with a samplesheet of captures the "
                 "background stays the barcodes that are not input cells");
      else if (protein_empty_.n_rows > 0)
        pv["empty_droplet_rule"] = "raw barcodes that are not cells after the cell filter and the doublet step, with log10 "
                                   "protein counts in [" + format_double(p_.dsb_empty_lo, 4) + ", " +
                                   format_double(p_.dsb_empty_hi, 4) + "]";
    }
    protein_.obs.index = cells_;
    std::map<std::string, int> seen;
    for (const auto& n : protein_names_) {
      int& k = seen[n];
      protein_.var.index.push_back(k == 0 ? n : n + "-" + std::to_string(k));
      ++k;
    }
    std::vector<bool> is_iso(protein_names_.size(), false);
    for (auto j : iso) is_iso[j] = true;
    protein_.var.add_bool("isotype_control", is_iso);
    protein_.layers.emplace_back("counts", protein_counts_);
    std::string method = protein_norm_;
    if (method == "none") {
      // Disabling normalization must not discard an aligned input modality.
      // Keep raw counts and skip protein PCA/graphs, as RNA reduction=none does.
      protein_.X = protein_counts_;
      protein_.has_x = true;
      pv["normalization_used"] = "none";
      qc_.add_f64("protein_total_counts", row_sums(protein_counts_));
      rec_.end_stage();
      return;
    }
    const bool by_sample = !protein_empty_by_sample_.empty();
    if (method == "dsb" && by_sample) {
      for (const auto& empty : protein_empty_by_sample_)
        if (empty.n_rows < 2 && method == "dsb") {
          log_warn("dsb needs empty droplets in every sample's raw matrix; using CLR");
          method = "clr";
        }
    } else if (method == "dsb" && protein_empty_.n_rows < 2) {
      log_warn("dsb needs empty droplets (--protein-raw-mex); using CLR");
      method = "clr";
    }
    DenseMatrix norm;
    if (method == "dsb" && by_sample) {
      // Within each sample, against that sample's own empty droplets; the results are stacked.
      DsbOptions o;
      o.scale_noise = p_.dsb_technical_scale;
      o.mixture_background = p_.dsb_background == "mclust";
      norm = DenseMatrix(protein_counts_.n_rows, protein_counts_.n_cols, 0.0);
      std::vector<double> technical(cells_.size(), 0.0);
      Value per = Value::dict();
      for (size_t s = 0; s < sample_names_.size(); ++s) {
        std::vector<int64_t> rows;
        for (size_t i = 0; i < sample_of_cell_.size(); ++i)
          if (sample_of_cell_[i] == static_cast<int32_t>(s)) rows.push_back(static_cast<int64_t>(i));
        if (rows.empty()) continue;
        DsbResult r = dsb(select_rows(protein_counts_, rows), protein_empty_by_sample_[s], iso, o);
        for (size_t k = 0; k < rows.size(); ++k) {
          std::copy(r.normalized.row(static_cast<int64_t>(k)), r.normalized.row(static_cast<int64_t>(k)) + norm.cols,
                    norm.row(rows[k]));
          if (k < r.technical_component.size()) technical[rows[k]] = r.technical_component[k];
        }
        r.record["n_cells"] = static_cast<int64_t>(rows.size());
        per[sample_names_[s]] = r.record;
      }
      pv["normalization"]["method"] = "dsb";
      pv["normalization"]["scope"] = "within each sample, against that sample's own empty droplets";
      pv["normalization"]["per_sample"] = per;
      qc_.add_f64("protein_dsb_technical_component", technical);
    } else if (method == "dsb") {
      DsbOptions o;
      o.scale_noise = p_.dsb_technical_scale;
      o.mixture_background = p_.dsb_background == "mclust";
      DsbResult r = dsb(protein_counts_, protein_empty_, iso, o);
      norm = r.normalized;
      pv["normalization"] = r.record;
      qc_.add_f64("protein_dsb_technical_component", r.technical_component);
    } else if (method == "clr") {
      CsrMatrix c = clr_per_cell(protein_counts_);
      norm = DenseMatrix(c.n_rows, c.n_cols, 0.0);
      for (int64_t i = 0; i < c.n_rows; ++i)
        for (int64_t k = c.indptr[i]; k < c.indptr[i + 1]; ++k) norm.at(i, c.indices[k]) = c.data[k];
      pv["normalization"]["method"] = "clr (per cell)";
    }
    qc_.add_f64("protein_total_counts", row_sums(protein_counts_));
    if (norm.rows) {
      CsrMatrix x;
      x.n_rows = norm.rows;
      x.n_cols = norm.cols;
      x.indptr.assign(norm.rows + 1, 0);
      for (int64_t i = 0; i < norm.rows; ++i) {
        for (int64_t j = 0; j < norm.cols; ++j) {
          x.indices.push_back(static_cast<int32_t>(j));
          x.data.push_back(static_cast<float>(norm.at(i, j)));
        }
        x.indptr[i + 1] = static_cast<int64_t>(x.indices.size());
      }
      protein_.X = std::move(x);
      protein_.has_x = true;
      pv["normalization_used"] = method;
    }
    rec_.end_stage();
    if (!protein_.has_x) return;
    rec_.begin_stage("protein_pca");
    std::vector<int64_t> keep;
    for (size_t j = 0; j < protein_names_.size(); ++j)
      if (!is_iso[j]) keep.push_back(static_cast<int64_t>(j));
    DenseMatrix sub(norm.rows, static_cast<int64_t>(keep.size()));
    for (int64_t i = 0; i < norm.rows; ++i)
      for (size_t j = 0; j < keep.size(); ++j) sub.at(i, static_cast<int64_t>(j)) = norm.at(i, keep[j]);
    PcaOptions po;
    po.n_comps = std::min<int>(p_.protein_n_pcs, static_cast<int>(keep.size()) - 1);
    po.seed = derive_seed(p_.seed, "protein_pca");
    po.threads = p_.threads;
    po.center = true;
    po.scale = false;
    po.extra_work = p_.protein_pca_extra_work;
    int64_t n_clipped = 0;
    if (p_.protein_pca_scale) {
      // Seurat's ScaleData at its defaults, then RunPCA(approx = TRUE): each protein is centred and divided by
      // its standard deviation (n - 1), values above the clip are set to it, and the result is decomposed as it
      // is, without centring again. The components are bounded by the cells less one as well.
      po.n_comps = std::min<int>(po.n_comps, static_cast<int>(sub.rows) - 1);
      const double n = static_cast<double>(sub.rows);
      for (int64_t j = 0; j < sub.cols; ++j) {
        double sum = 0;
        for (int64_t i = 0; i < sub.rows; ++i) sum += sub.at(i, j);
        const double mean = sum / n;
        double ss = 0;
        for (int64_t i = 0; i < sub.rows; ++i) ss += (sub.at(i, j) - mean) * (sub.at(i, j) - mean);
        const double sd = std::sqrt(ss / (n - 1.0));
        for (int64_t i = 0; i < sub.rows; ++i) {
          double z = sd > 0 ? (sub.at(i, j) - mean) / sd : 0.0;
          if (p_.protein_pca_clip > 0 && z > p_.protein_pca_clip) {
            z = p_.protein_pca_clip;
            ++n_clipped;
          }
          sub.at(i, j) = z;
        }
      }
      po.center = false;
    }
    if (p_.protein_pca_start == "r") {
      // RunPCA(seed.use = seed): R's generator is seeded and the decomposition draws one normal per
      // feature of its matrix, the proteins in their order. The stream is the R-compatible one of
      // the DoubletFinder caller.
      DoubletFinderRng rng(p_.seed);
      po.start.assign(keep.size(), 0.0);
      for (auto& x : po.start) x = rng.normal();
    }
    Embedding pe = pca_dense(sub, po);
    set_named(protein_.obsm, std::string("X_pca"), pe.cells);
    pv["pca"] = pe.record;
    pv["pca"]["input"] = "normalized values of non-isotype proteins, centered";
    if (p_.protein_scaling_given) {
      if (p_.protein_pca_scale) {
        pv["pca"]["input"] = "normalized values of non-isotype proteins, centred and divided by the standard deviation (n - 1)" +
                             (p_.protein_pca_clip > 0 ? ", values above " + format_double(p_.protein_pca_clip, 4) + " set to it" : std::string()) +
                             ", not centred again";
        if (p_.protein_pca_clip > 0) pv["pca"]["n_values_clipped"] = n_clipped;
      }
      pv["pca"]["n_comps_asked"] = static_cast<int64_t>(p_.protein_n_pcs);
    }
    rec_.end_stage();
    protein_pca_ = batch_corrected(pe.cells, "protein", protein_, "X_pca");
    cluster_modality(neighbor_embedding(protein_pca_, "protein"), "protein", protein_);
  }

  // ---------------------------------------------------------------------------
  // --atac-features snapatac2: select_features of SnapATAC2 on the tile matrix of the cells that passed the cell
  // filter, before the doublet step removes any (the package's order: add_tile_matrix, select_features, scrublet,
  // filter_doublets, spectral). The tile matrix made here is kept, and its rows follow the cells from here on.
  void select_tile_features() {
    if (!has_atac_) fail("--atac-features snapatac2 needs fragments (the tile matrix)");
    compute_tiles();
    rec_.begin_stage("atac_tile_features");
    snapatac2::SelectFeaturesOptions so;
    so.n_features = static_cast<int64_t>(p_.atac_feature_value);
    const snapatac2::SelectFeatures sel = snapatac2::select_features(tiles_.X, so);
    tile_features_.clear();
    std::vector<bool> mask(sel.selected.size(), false);
    for (size_t j = 0; j < sel.selected.size(); ++j)
      if (sel.selected[j]) {
        tile_features_.push_back(static_cast<int64_t>(j));
        mask[j] = true;
      }
    tiles_.var.add_bool("selected", mask);
    tiles_.var.add_f64("count", sel.count);
    Value& fv = rec_.results()["atac"]["features"];
    fv["method"] = "snapatac2";
    fv["definition"] =
        "pp.select_features of SnapATAC2 2.8.0 on the tile matrix: tiles ranked by their column sums (numpy.argsort's order of "
        "equal sums), tiles without counts left out, int(0.005 x the rest) cut at each end, the highest of the others selected";
    fv["matrix"] = "tiles";
    fv["n_features_asked"] = so.n_features;
    fv["filter_lower_quantile"] = so.filter_lower_quantile;
    fv["filter_upper_quantile"] = so.filter_upper_quantile;
    fv["cells"] = tiles_.X.n_rows;
    fv["cells_definition"] = "the cells that passed the cell filter, before the doublet step";
    fv["n_tiles"] = tiles_.X.n_cols;
    fv["n_tiles_with_counts"] = sel.n_nonzero;
    fv["n_selected"] = sel.n_selected;
    write_tile_features();
    rec_.end_stage();
  }

  // The tiles of the reduction, in the order of the tile matrix (tables/atac_tile_features.tsv).
  void write_tile_features() const {
    std::ofstream f(join_path(p_.out_dir, "tables/atac_tile_features.tsv"));
    f << "index\ttile\n";
    for (int64_t j : tile_features_) f << j << '\t' << tiles_.var.index[static_cast<size_t>(j)] << '\n';
  }

  // --atac-reduction-input tiles: the ATAC reduction, neighbours and clusters on the tile matrix, before the
  // peaks (SnapATAC2's order), so that the peaks can be called on the ATAC clusters.
  void process_atac_tiles() {
    if (!has_atac_ || !has_tiles_) fail("--atac-reduction-input tiles needs fragments and the tile matrix");
    Value& av = rec_.results()["atac"];
    if (p_.atac_features != "snapatac2") {
      // this command's own selection rules, on the cells of the reduction
      rec_.begin_stage("atac_tile_features");
      tile_features_ = select_atac_features(tiles_.X, parse_atac_select(p_.atac_features), p_.atac_feature_value);
      std::vector<bool> mask(static_cast<size_t>(tiles_.X.n_cols), false);
      for (int64_t j : tile_features_) mask[static_cast<size_t>(j)] = true;
      tiles_.var.add_bool("selected", mask);
      av["features"]["method"] = p_.atac_features;
      av["features"]["value"] = p_.atac_feature_value;
      av["features"]["matrix"] = "tiles";
      av["features"]["n_selected"] = static_cast<int64_t>(tile_features_.size());
      write_tile_features();
      rec_.end_stage();
    }
    av["reduction_input"] = "the tile matrix (counts of the selected tiles)";
    // the cells of the embedding x the selected tiles; the joint step of --joint multi-spectral reads it again
    tile_selected_ = select_cols(tiles_.X, tile_features_);
    atac_.obs.index = cells_;
    if (p_.atac_reduction == "none") return;
    rec_.begin_stage("atac_" + p_.atac_reduction);
    if (p_.atac_reduction == "spectral-arpack") {
      snapatac2::SpectralOptions so;
      so.n_comps = p_.atac_n_comps;
      so.n_vars = tiles_.X.n_cols;  // tl.spectral bounds the components by the object's features, not the selected ones
      const snapatac2::Spectral sp = snapatac2::spectral(tile_selected_, so, p_.threads);
      if (sp.embedding.cols < 1) fail("--atac-reduction spectral-arpack: no component has an eigenvalue above 0");
      atac_emb_ = sp.embedding;
      av["reduction"] = snapatac2_spectral_record(sp, "atac_spectral", cells_);
      av["reduction"]["method"] =
          "tl.spectral of SnapATAC2 2.8.0 (cosine, weighted_by_sd): counts times ln(cells / cells with the feature), rows to "
          "unit length, the eigenpairs of largest magnitude of D^-1/2 (X X' - I) D^-1/2 by a Lanczos iteration run to machine "
          "precision, those not above 0 dropped, vectors times sqrt(eigenvalue); no seed is read";
      av["reduction"]["n_comps_asked"] = static_cast<int64_t>(p_.atac_n_comps);
    } else {
      SpectralOptions so;
      so.n_comps = std::min(p_.atac_n_comps, 30);
      so.seed = derive_seed(p_.seed, "atac_spectral");
      so.threads = p_.threads;
      Embedding e = spectral(tile_selected_, so);
      atac_emb_ = e.cells;
      av["reduction"] = e.record;
    }
    set_named(atac_.obsm, std::string("X_spectral"), atac_emb_);
    rec_.end_stage();
    atac_emb_ = batch_corrected(atac_emb_, "atac", atac_, "X_spectral");
    cluster_modality(atac_emb_, "atac", atac_);
    atac_reduced_on_tiles_ = true;
  }

  // The record of an embedding of msa::snapatac2::spectral, and the embedding as computed in a table
  // (tables/<name>.tsv; the object holds single precision).
  Value snapatac2_spectral_record(const snapatac2::Spectral& sp, const std::string& name, const std::vector<std::string>& cells) const {
    Value v = Value::dict();
    v["n_comps"] = sp.embedding.cols;
    v["components_computed"] = static_cast<int64_t>(sp.all_eigenvalues.size());
    v["eigenvalues"] = sp.eigenvalues;
    v["converged"] = sp.converged;
    v["restarts"] = static_cast<int64_t>(sp.restarts);
    double worst = 0.0;
    for (double x : sp.residual) worst = std::max(worst, x);
    v["largest_residual"] = worst;
    v["signs"] = "the entry of largest absolute value of each eigenvector is positive";
    v["table"] = "tables/" + name + ".tsv: the embedding and tables/" + name + "_eigenvalues.tsv: the eigenvalues, with 17 "
                 "significant digits";
    {
      std::ofstream f(join_path(p_.out_dir, "tables/" + name + ".tsv"));
      f << "barcode";
      for (int64_t c = 0; c < sp.embedding.cols; ++c) f << "\tS_" << c + 1;
      f << '\n';
      for (int64_t i = 0; i < sp.embedding.rows; ++i) {
        f << cells[static_cast<size_t>(i)];
        for (int64_t c = 0; c < sp.embedding.cols; ++c) f << '\t' << format_double(sp.embedding.at(i, c), 17);
        f << '\n';
      }
      std::ofstream e(join_path(p_.out_dir, "tables/" + name + "_eigenvalues.tsv"));
      for (double x : sp.eigenvalues) e << format_double(x, 17) << '\n';
    }
    return v;
  }

  void compute_tiles() {
    if (!has_atac_ || has_tiles_) return;  // has_tiles_: made earlier for --atac-features snapatac2
    const int64_t est_nnz = static_cast<int64_t>(1.7 * store_.size());
    const bool tiles = p_.tile_matrix == "yes" || (p_.tile_matrix == "auto" && est_nnz <= 1000000000LL);
    rec_.results()["tile_matrix"]["computed"] = tiles;
    rec_.results()["tile_matrix"]["rule"] = "auto: computed when the estimated nnz (1.7 x fragments) is <= 1e9";
    if (tiles) {
      rec_.begin_stage("tile_matrix");
      TileOptions to;
      to.bin_size = p_.tile_size;
      to.counting = parse_counting(p_.tile_counting);
      RegionMatrix tm = tile_matrix(store_, to, p_.threads);
      tiles_.obs.index = cells_;
      tiles_.var.index = tm.names;
      tiles_.has_x = true;
      tiles_.X = std::move(tm.counts);
      rec_.results()["tile_matrix"]["bin_size"] = p_.tile_size;
      rec_.results()["tile_matrix"]["counting"] = p_.tile_counting;
      rec_.results()["tile_matrix"]["excluded_chromosomes"] = std::vector<std::string>{"chrM", "chrY", "M", "Y", "MT"};
      rec_.results()["tile_matrix"]["n_tiles"] = tiles_.X.n_cols;
      rec_.results()["tile_matrix"]["nnz"] = tiles_.X.nnz();
      has_tiles_ = true;
      rec_.end_stage();
    }
  }

  // Every fragment-derived matrix is built by now; the store (12 bytes per fragment) is freed.
  void release_fragments() {
    if (!has_atac_) return;
    if (!p_.write_tiles_h5ad) tiles_ = AnnData();
    if (p_.coverage_tracks) return;  // the coverage tracks are written once the clusters exist
    rec_.results()["fragments"]["store_released_after"] = "peak, tile and gene-activity matrices";
    store_ = FragmentStore();
  }

  // Coverage tracks (bigWig) of the kept cells: one per group of at least --coverage-min-cells cells
  // and one for all cells. The groups are clusters of this run, so the tracks come after the joint
  // step; the fragment store is freed here.
  void write_coverage() {
    if (!has_atac_ || !p_.coverage_tracks) return;
    rec_.begin_stage("coverage_tracks");
    std::string key, column;
    for (const auto& candidate : std::vector<std::pair<std::string, std::string>>{{"wnn", "joint"}, {"joint", "joint"}, {"atac", "atac"}, {"rna", "rna"}}) {
      if (p_.coverage_groups == "none") break;
      if (p_.coverage_groups != "auto" && p_.coverage_groups != candidate.second) continue;
      if (!clusters_.count(candidate.first)) continue;
      key = candidate.first;
      column = candidate.first == "wnn" ? "wnn_leiden" : candidate.first + "_leiden";
      break;
    }
    if (key.empty() && p_.coverage_groups != "auto" && p_.coverage_groups != "none")
      fail("--coverage-groups " + p_.coverage_groups + ": this run made no such clusters");
    std::vector<int32_t> group(cells_.size(), -1);
    std::vector<CoverageTrack> tracks;
    const std::string dir = join_path(p_.out_dir, "tracks");
    make_dirs(dir);
    std::vector<std::string> small_groups;
    std::vector<int64_t> small_cells;
    if (!key.empty()) {
      group = clusters_[key];
      const CoverageGroups groups = coverage_groups(group, p_.coverage_min_cells);
      for (int32_t g : groups.without_track) {
        small_groups.push_back(std::to_string(g));
        small_cells.push_back(groups.cells[static_cast<size_t>(g)]);
      }
      for (int32_t g : groups.with_track) {
        CoverageTrack t;
        t.name = column + "_" + std::to_string(g);
        t.path = join_path(dir, t.name + ".bw");
        t.group = g;
        tracks.push_back(t);
      }
    }
    CoverageTrack all;
    all.name = "all_cells";
    all.path = join_path(dir, "all_cells.bw");
    all.group = -1;
    tracks.push_back(all);
    CoverageOptions co;
    co.bin = p_.coverage_bin;
    co.normalize = p_.coverage_normalize;
    co.threads = p_.threads;
    write_coverage_tracks(store_, group, &tracks, co);
    Value v = coverage_record(tracks, co);
    v["groups"] = key.empty() ? std::string("none: all cells only") : column;
    v["directory"] = "tracks";
    v["min_cells"] = p_.coverage_min_cells;
    v["groups_without_track"] = small_groups;  // under min_cells: their cells are in the all-cells track only
    v["cells_of_groups_without_track"] = small_cells;
    rec_.results()["coverage_tracks"] = v;
    std::ofstream t(join_path(p_.out_dir, "tables/coverage_tracks.tsv"));
    t << "track\tfile\tgroup_column\tgroup\tcells\tfragments\tinsertions_in_scale\tscale\tbin\tnormalization\tintervals\tbytes\tsha256\n";
    for (const auto& tr : tracks)
      t << tr.name << '\t' << "tracks/" << tr.name << ".bw" << '\t' << (tr.group < 0 ? "" : column) << '\t'
        << (tr.group < 0 ? "" : std::to_string(tr.group)) << '\t' << tr.cells << '\t' << tr.fragments << '\t' << tr.insertions
        << '\t' << format_double(tr.scale, 9) << '\t' << co.bin << '\t' << co.normalize << '\t' << tr.intervals << '\t'
        << file_size(tr.path) << '\t' << sha256_file(tr.path) << '\n';
    rec_.results()["fragments"]["store_released_after"] = "the coverage tracks";
    store_ = FragmentStore();
    rec_.end_stage();
  }

  // ATAC-only input: a first clustering on the tile matrix (top tiles, log-tfidf, LSI, kNN,
  // Leiden) provides the groups for cluster-aware peak calling, as ArchR and SnapATAC2 do.
  bool tile_first_pass(std::vector<int32_t>* group, std::vector<std::string>* names) {
    if (!has_tiles_) return false;
    rec_.begin_stage("tile_first_pass_clusters");
    auto feats = select_atac_features(tiles_.X, AtacSelect::TopN, 500000);
    CsrMatrix x = tfidf(select_cols(tiles_.X, feats), TfIdf::LogTfIdf, 1e4);
    LsiOptions lo;
    lo.n_comps = 30;
    lo.seed = derive_seed(p_.seed, "tile_lsi");
    lo.threads = p_.threads;
    LsiResult lr = lsi(x, row_sums(tiles_.X), lo);
    DenseMatrix emb = batch_corrected(lr.embedding.cells, "tiles", tiles_, "X_lsi");
    KnnResult nn = knn(emb, p_.knn_k, p_.knn_method_of_other_steps(), p_.threads, 100000, p_.annoy_options());
    ClusterResult c = run_leiden(fuzzy_graph(nn, p_.threads), derive_seed(p_.seed, "tile_cluster"), false);
    *group = c.labels;
    names->clear();
    for (int i = 0; i < c.n_clusters; ++i) names->push_back("tile_cluster_" + std::to_string(i));
    Value& v = rec_.results()["tile_first_pass"];
    v["features"] = "top 500,000 tiles by count (after dropping the top and bottom 0.5%)";
    v["n_features"] = static_cast<int64_t>(feats.size());
    v["lsi"] = lr.embedding.record;
    v["clusters"] = c.record;
    clusters_["tiles"] = c.labels;
    rec_.end_stage();
    return true;
  }

  void call_peaks() {
    if (!has_atac_) return;
    if (!p_.peaks_bed.empty()) {
      rec_.begin_stage("peaks_supplied");
      size_t dropped = 0;
      peaks_ = read_bed(p_.peaks_bed, chroms_, &dropped, p_.peak_matrix_order == "signac");
      rec_.results()["peaks"]["source"] = "supplied: " + p_.peaks_bed;
      rec_.results()["peaks"]["n_peaks"] = static_cast<int64_t>(peaks_.size());
      rec_.results()["peaks"]["dropped_unknown_chromosome"] = static_cast<int64_t>(dropped);
      rec_.end_stage();
      return;
    }
    if (p_.peak_calling == "none") return;
    rec_.begin_stage("peaks_rapidmacs");
    std::vector<int32_t> group(cells_.size(), 0);
    std::vector<std::string> names = {"all"};
    std::string source = "all cells";
    if (p_.peak_calling == "cluster") {
      if (starts_with(p_.peak_groups, "file:")) {
        const std::string path = p_.peak_groups.substr(5);
        std::map<std::string, std::string> g;
        for (const auto& pr : read_pairs(path)) g[pr.first] = pr.second;
        std::map<std::string, int32_t> gid;
        for (size_t i = 0; i < cells_.size(); ++i) {
          auto it = g.find(cells_[i]);
          if (it == g.end()) {
            group[i] = -1;
            continue;
          }
          auto ins = gid.emplace(it->second, static_cast<int32_t>(gid.size()));
          group[i] = ins.first->second;
        }
        names.assign(gid.size(), "");
        for (const auto& kv : gid) names[kv.second] = kv.first;
        source = "groups from " + path;
        rec_.add_input("peak_groups", path, true);
      } else if (p_.peak_groups == "atac-leiden") {
        // The ATAC clusters of this run (tl.macs3(groupby = "leiden") of SnapATAC2's tutorial). A cell without a
        // label is in no group.
        if (!clusters_.count("atac")) fail("--peak-groups atac-leiden needs the ATAC clusters (--atac-reduction-input tiles)");
        group = clusters_["atac"];
        int k = 0;
        for (int32_t g : group) k = std::max(k, g + 1);
        names.clear();
        for (int i = 0; i < k; ++i) names.push_back("atac_cluster_" + std::to_string(i));
        source = "ATAC clusters (" + p_.cluster + ")";
      } else if ((p_.peak_groups == "auto" || p_.peak_groups == "rna-leiden") && clusters_.count("rna")) {
        group = clusters_["rna"];
        int k = 0;
        for (int32_t g : group) k = std::max(k, g + 1);
        names.clear();
        for (int i = 0; i < k; ++i) names.push_back("rna_cluster_" + std::to_string(i));
        source = "RNA clusters (" + p_.cluster + ")";
      } else if (p_.peak_groups == "rna-leiden") {
        fail("--peak-groups rna-leiden needs RNA clustering");
      } else if (p_.peak_groups == "auto" && tile_first_pass(&group, &names)) {
        source = "first-pass Leiden clusters of the tile matrix (no RNA)";
      } else {
        log_warn("no cell groups available for cluster-aware peak calling; calling on all cells");
        source = "all cells (no groups available)";
      }
    }
    PeakCallOptions po;
    po.pileup = parse_peak_pileup(p_.peak_pileup);
    po.exclude_mito = p_.peak_mito_fragments == "exclude";
    const bool tags = po.pileup == PeakPileup::ShiftedTag;
    const bool snapatac2_merge = p_.peak_merge == "snapatac2";
    const PeakMerge merge = snapatac2_merge ? PeakMerge::FixedWidth : parse_peak_merge(p_.peak_merge);
    po.fragment_weight = parse_peak_fragment_weight(p_.peak_fragment_weight);
    po.pvalue = p_.peak_pvalue;
    po.qvalue = p_.peak_qvalue;
    po.min_length = static_cast<int32_t>(p_.peak_min_length);
    po.max_gap = static_cast<int32_t>(p_.peak_max_gap);
    po.genome_size = p_.genome_size();
    if (p_.peak_gsize == "table") {
      // --peak-gsize table: the sum of the lengths of the table's sequences (what SnapATAC2 hands MACS3)
      po.genome_size = 0;
      for (int64_t l : chroms_.lengths) po.genome_size += l;
    }
    // The tag rules of SnapATAC2's call; at their defaults the call is the earlier one.
    po.tag_ends = parse_peak_tag_ends(p_.peak_tag_ends);
    po.tag_keep_duplicates = p_.peak_keep_dup == "all";
    po.call_summits = p_.peak_call_summits;
    po.min_fold = p_.peak_min_fold;
    const bool snapatac2_tags = po.tag_ends != PeakTagEnds::Start || po.tag_keep_duplicates || po.call_summits || po.min_fold > 0;
    po.min_cells_per_group = p_.peak_min_cells;
    po.threads = p_.threads;
    po.out_dir = join_path(p_.out_dir, "peaks/groups");
    po.temp_dir = join_path(p_.out_dir, "peaks/tmp");
    const bool whole_input = p_.peak_calling == "all-fragments";
    int64_t calls_on_unknown_sequences = 0;
    std::vector<GroupPeaks> groups;
    if (whole_input) {
      // One call on the fragment input as it is, every barcode: CallPeaks(group.by = NULL).
      if (p_.whole_fragment_input().empty())
        fail("--peak-calling all-fragments needs the fragment input of --fragments or --pooled-fragments");
      groups.push_back(call_peaks_all_fragments(p_.whole_fragment_input(), chroms_, po, &calls_on_unknown_sequences));
      source = "every fragment of the fragment input, whatever its barcode (also barcodes that are not cells of this run)";
    } else {
      groups = call_peaks_by_group(store_, group, names, po);
    }
    MergeOptions mo;
    mo.half_width = p_.peak_half_width;
    mo.rank = parse_peak_rank(p_.peak_rank);
    MergedPeaks merged;
    if (snapatac2_merge) {
      // tl.merge_peaks of SnapATAC2: the rows in its order (clusters of touching windows by position, within a
      // cluster by decreasing -log10 P), not by position.
      const snapatac2::MergedPeaks sm = snapatac2::merge_peaks(groups, chroms_, p_.peak_half_width);
      merged.peaks = sm.peaks;
      merged.n_candidates = sm.n_candidates;
      for (const Interval& iv : sm.peaks) merged.neglog10p.push_back(iv.score);
      // The table merge_peaks returns: a peak and, per group, whether one of the group's own calls overlaps it.
      std::ofstream f(join_path(p_.out_dir, "peaks/merged_peaks_groups.tsv"));
      f << "Peaks";
      for (const std::string& g : names) f << '\t' << g;
      f << '\n';
      for (size_t i = 0; i < sm.peaks.size(); ++i) {
        f << sm.peaks[i].name;
        for (size_t g = 0; g < names.size(); ++g) f << '\t' << (sm.in_group[g][i] ? "True" : "False");
        f << '\n';
      }
    } else {
      merged = merge == PeakMerge::Union ? merge_union(groups, chroms_) : merge_fixed_width(groups, chroms_, mo);
    }
    if (snapatac2_tags && !whole_input) {
      // The calls of each group as tl.macs3 returns them (the score cut at 1,000; summit as an offset).
      make_dirs(join_path(p_.out_dir, "peaks/calls"));
      for (const GroupPeaks& g : groups) {
        std::ofstream f(join_path(p_.out_dir, "peaks/calls/" + g.group + ".tsv"));
        f << "chrom\tstart\tend\tscore\tsignal_value\tp_value\tq_value\tpeak\n";
        for (const NarrowPeak& pk : g.peaks)
          f << chroms_.names[static_cast<size_t>(pk.chrom)] << '\t' << pk.start << '\t' << pk.end << '\t' << std::min(pk.score, 1000)
            << '\t' << format_double(pk.fold, 9) << '\t' << format_double(pk.neglog10p, 9) << '\t' << format_double(pk.neglog10q, 9)
            << '\t' << (pk.summit - pk.start) << '\n';
      }
    }
    peaks_ = merged.peaks;
    peak_group_ = merged.source_group;
    peak_p_ = merged.neglog10p;
    // The rows of Signac's peak matrix: with groups, sequences as the groups bring them in; without, the
    // order of the one peak file.
    peak_sequence_position_ = whole_input ? sequence_positions_in_file_order(groups[0], chroms_)
                                          : signac_sequence_positions(groups, group, chroms_);
    peak_rows_in_file_order_ = whole_input;
    if (p_.peak_matrix_order == "signac") {
      // CallPeaks without groups imports MACS rows unchanged. With groups, reduce keeps
      // sequence levels in first-appearance order and ranges by start on each sequence.
      // Keep all parallel peak metadata in the same permutation before any consumer runs.
      std::vector<size_t> order(peaks_.size());
      std::iota(order.begin(), order.end(), size_t{0});
      std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        const auto& x = peaks_[a];
        const auto& y = peaks_[b];
        const int px = peak_sequence_position_[x.chrom], py = peak_sequence_position_[y.chrom];
        return px != py ? px < py : x.start < y.start;
      });
      auto reorder = [&](auto& values) {
        if (values.empty()) return;
        auto original = values;
        for (size_t i = 0; i < order.size(); ++i) values[i] = original[order[i]];
      };
      reorder(peaks_);
      reorder(peak_group_);
      reorder(peak_p_);
    }
    write_bed(join_path(p_.out_dir, "peaks/merged_peaks.bed"), peaks_, chroms_);
    Value v = Value::dict();
    v["source"] = tags ? "RapidMACS single-end BED path (MACS3 callpeak -f BED --nomodel --shift " +
                             std::to_string(po.tag_shift) + " --extsize " + std::to_string(po.tag_extsize) +
                             " semantics, --keep-dup " + (po.tag_keep_duplicates ? "all" : "1") +
                             (po.call_summits ? " --call-summits" : "") + "), " +
                             (whole_input ? "one call on the whole fragment input" : "per group")
                       : "RapidMACS FRAG pipeline (MACS3 callpeak -f FRAG semantics), per group";
    v["groups_from"] = source;
    if (whole_input) {
      v["calling"] = "all-fragments";
      v["calls"] = static_cast<int64_t>(groups[0].peaks.size());
      v["calls_on_sequences_absent_from_chrom_sizes"] = calls_on_unknown_sequences;
      v["genome_size"] = p_.genome_size();
    }
    v["rapidmacs_revision"] = build_info().find("dependencies")->find("rapidmacs")->as_string();
    v["threshold"] = p_.peak_qvalue > 0 ? "q " + format_double(p_.peak_qvalue, 4) : "p " + format_double(p_.peak_pvalue, 4);
    v["mitochondrial_fragments_excluded"] = po.exclude_mito;
    v["fragment_weight"] = p_.peak_fragment_weight;
    v["fragment_weight_definition"] =
        tags ? "each fragment gives one tag; its duplicate count is not read"
        : po.fragment_weight == PeakFragmentWeight::Once
            ? "each fragment is handed to the caller with a count of 1, whatever its duplicate count "
              "(MACS3 callpeak -f FRAG --max-count 1)"
            : "each fragment is handed to the caller with its duplicate count (MACS3 callpeak -f FRAG "
              "without --max-count)";
    v["compat"] = p_.peak_compat;
    v["pileup"] = p_.peak_pileup;
    v["merge_method"] = p_.peak_merge;
    if (p_.peak_gsize == "table") v["genome_size"] = po.genome_size;
    if (tags && snapatac2_tags) {
      v["pileup_definition"] =
          std::string(po.tag_ends == PeakTagEnds::Both
                          ? "two tags per fragment, its start coordinate on the forward strand and its last base (end - 1) on the "
                            "reverse strand (SnapATAC2's tl.macs3)"
                          : "one tag per fragment at its start coordinate") +
          ", each shifted by " + std::to_string(po.tag_shift) + " and extended to " + std::to_string(po.tag_extsize) + " bp; " +
          (po.tag_keep_duplicates ? "every tag is kept (no duplicate filter)"
                                  : "tags at one position are counted once (MACS3 --keep-dup 1)");
      v["tag_ends"] = p_.peak_tag_ends;
      v["tag_keep_dup"] = p_.peak_keep_dup;
      v["call_summits"] = po.call_summits;
      v["min_fold"] = po.min_fold;
      v["tag_shift"] = static_cast<int64_t>(po.tag_shift);
      v["tag_extsize"] = static_cast<int64_t>(po.tag_extsize);
      v["min_length"] = po.min_length > 0 ? std::to_string(po.min_length) : "MACS default: the extension size";
      v["max_gap"] = po.max_gap > 0 ? std::to_string(po.max_gap)
                                    : "MACS default: the tag size detected from the group's first ten fragments";
      v["calls_table"] = "peaks/calls/<group>.tsv: the calls of a group in the columns of the table tl.macs3 returns";
    } else if (tags) {
      v["pileup_definition"] =
          "one tag per fragment at its start coordinate, covering start" + std::to_string(po.tag_shift) + " to start+" +
          std::to_string(po.tag_shift + po.tag_extsize) + "; the end coordinate is not used; tags at one position are "
          "counted once, whether they come from one cell or several (MACS3 --keep-dup 1)";
      v["tag_shift"] = static_cast<int64_t>(po.tag_shift);
      v["tag_extsize"] = static_cast<int64_t>(po.tag_extsize);
      v["tag_duplicates_kept_per_position"] = static_cast<int64_t>(1);
      v["min_length"] = po.min_length > 0 ? std::to_string(po.min_length) : "MACS default: the extension size";
      v["max_gap"] = po.max_gap > 0 ? std::to_string(po.max_gap)
                                    : "MACS default: the tag size detected from the group's first ten fragments";
    }
    v["merge"] = snapatac2_merge
                     ? std::string("tl.merge_peaks of SnapATAC2 2.8.0: summit - ") + std::to_string(p_.peak_half_width) + " to summit + " +
                           std::to_string(p_.peak_half_width + 1) + ", windows that overlap or touch form a cluster, in a cluster "
                           "the window with the highest -log10 P is taken (of equal values the last) and those overlapping it "
                           "removed, until none is left; rows by cluster, then by decreasing -log10 P "
                           "(peaks/merged_peaks_groups.tsv)"
                     : merge == PeakMerge::Union
                     ? std::string("union of the groups' called intervals: intervals that overlap or touch are joined "
                                   "(GenomicRanges reduce), clipped to the chromosome")
                     : "summit +/- " + std::to_string(p_.peak_half_width) + " bp, iterative overlap removal ranked by " + p_.peak_rank;
    v["scheduling"] = tags ? "largest group first; one thread per group"
                           : "largest group first; threads per group proportional to its share of the remaining fragments";
    v["n_candidates"] = static_cast<int64_t>(merged.n_candidates);
    v["n_peaks"] = static_cast<int64_t>(peaks_.size());
    Value gl = Value::dict();
    for (const auto& g : groups) {
      Value x = Value::dict();
      x["n_cells"] = g.n_cells;
      x["n_fragments"] = static_cast<int64_t>(g.n_fragments);
      x["pileup_count_sum"] = static_cast<int64_t>(g.pileup_count_sum);
      x["duplicate_count_sum"] = static_cast<int64_t>(g.duplicate_count_sum);
      if (tags && !g.skipped) {
        x["n_tags"] = static_cast<int64_t>(g.n_tags);
        x["n_tags_after_duplicate_rule"] = static_cast<int64_t>(g.n_tags_after_duplicates);
        x["tag_size"] = static_cast<int64_t>(g.tag_size);
        x["min_length"] = static_cast<int64_t>(g.resolved_min_length);
        x["max_gap"] = static_cast<int64_t>(g.resolved_max_gap);
      }
      x["n_peaks"] = static_cast<int64_t>(g.peaks.size());
      if (snapatac2_tags) x["n_calls_below_min_fold"] = static_cast<int64_t>(g.n_calls_below_min_fold);
      x["seconds"] = g.seconds;
      x["threads"] = static_cast<int64_t>(g.threads);
      x["skipped"] = g.skipped;
      if (!g.skip_reason.empty()) x["skip_reason"] = g.skip_reason;
      gl[g.group] = x;
    }
    v["groups"] = gl;
    rec_.results()["peaks"] = v;
    rec_.end_stage();
  }

  // ---------------------------------------------------------------------------
  void count_features() {
    if (has_atac_counts_ && !has_atac_) {
      // Peak counts supplied with the input (no fragments): used as the ATAC modality.
      atac_ = std::move(atac_input_);
      has_atac_counts_ = false;
      std::vector<std::string> chrom;
      std::vector<int64_t> st, en;
      bool parsed = true;
      for (const auto& name : atac_.var.index) {
        std::string n = name;
        const auto c1 = n.find(':');
        std::string rest;
        if (c1 != std::string::npos) {
          chrom.push_back(n.substr(0, c1));
          rest = n.substr(c1 + 1);
        } else {
          const auto d1 = n.rfind('-', n.rfind('-') - 1);
          if (d1 == std::string::npos) {
            parsed = false;
            break;
          }
          chrom.push_back(n.substr(0, d1));
          rest = n.substr(d1 + 1);
        }
        const auto d = rest.find('-');
        if (d == std::string::npos) {
          parsed = false;
          break;
        }
        st.push_back(std::strtoll(rest.substr(0, d).c_str(), nullptr, 10));
        en.push_back(std::strtoll(rest.substr(d + 1).c_str(), nullptr, 10));
      }
      if (parsed) {
        atac_.var.add_str("chrom", chrom);
        atac_.var.add_i64("chromStart", st);
        atac_.var.add_i64("chromEnd", en);
      }
      has_peaks_ = true;
      rec_.results()["peaks"]["source"] = "peak counts supplied with the input";
      rec_.results()["peaks"]["n_peaks"] = atac_.n_vars();
      return;
    }
    if (!has_atac_) return;
    if (has_atac_counts_) {
      // Fragments given as well: peaks are recomputed; the input peak counts are carried.
      carried_.emplace_back(p_.atac_mod + "_input_peaks", std::move(atac_input_));
      has_atac_counts_ = false;
    }
    if (!peaks_.empty()) {
      rec_.begin_stage("peak_matrix");
      RegionMatrix pm = region_matrix(store_, peaks_, parse_counting(p_.peak_counting), p_.threads);
      if (p_.peak_matrix_order == "merge" || p_.peak_matrix_order == "signac" || p_.peak_merge == "snapatac2") {
        // region_matrix returns its columns by position; peaks_ is in the row order of merge_peaks.
        // The counting routine stably sorts by chromosome/start. Invert that
        // permutation directly; a supplied BED may omit names or repeat them.
        std::vector<int64_t> by_position(peaks_.size());
        std::iota(by_position.begin(), by_position.end(), int64_t{0});
        std::stable_sort(by_position.begin(), by_position.end(), [&](int64_t a, int64_t b) {
          const auto& x = peaks_[a];
          const auto& y = peaks_[b];
          return x.chrom != y.chrom ? x.chrom < y.chrom : x.start < y.start;
        });
        std::vector<int64_t> in_merge_order(peaks_.size());
        for (size_t j = 0; j < by_position.size(); ++j) in_merge_order[by_position[j]] = static_cast<int64_t>(j);
        if (p_.peak_matrix_order != "position") {
          RegionMatrix ordered;
          ordered.counts = select_cols(pm.counts, in_merge_order);
          for (int64_t j : in_merge_order) {
            const size_t k = static_cast<size_t>(j);
            ordered.names.push_back(pm.names[k]);
            ordered.chrom.push_back(pm.chrom[k]);
            ordered.start.push_back(pm.start[k]);
            ordered.end.push_back(pm.end[k]);
          }
          pm = std::move(ordered);
          rec_.results()["peak_matrix"]["column_order"] = p_.peak_matrix_order == "signac"
              ? "Signac CallPeaks rows (supplied BED: input rows; one call: caller rows; groups: first-seen sequence, then start)"
              : "the row order of merge_peaks (SnapATAC2's make_peak_matrix)";
        } else {
          // columns by position: the P values follow the columns
          std::vector<double> by_position(peak_p_.size());
          std::vector<Interval> sorted(peaks_.size());
          for (size_t i = 0; i < in_merge_order.size(); ++i) {
            by_position[static_cast<size_t>(in_merge_order[i])] = peak_p_[i];
            sorted[static_cast<size_t>(in_merge_order[i])] = peaks_[i];
          }
          peak_p_ = by_position;
          peaks_ = sorted;
          rec_.results()["peak_matrix"]["column_order"] = "by position";
        }
      }
      atac_.obs.index = cells_;
      atac_.var.index = pm.names;
      std::vector<std::string> chrom;
      for (int c : pm.chrom) chrom.push_back(chroms_.names[c]);
      atac_.var.add_str("chrom", chrom);
      atac_.var.add_i64("chromStart", pm.start);
      atac_.var.add_i64("chromEnd", pm.end);
      if (!peak_group_.empty()) {
        atac_.var.add_str("source_group", peak_group_);
        atac_.var.add_f64("neglog10_pvalue", peak_p_);
      } else if (p_.peak_merge == "snapatac2" && peak_p_.size() == pm.names.size()) {
        atac_.var.add_f64("neglog10_pvalue", peak_p_);
      }
      atac_.layers.emplace_back("counts", pm.counts);
      has_peaks_ = true;
      rec_.results()["peak_matrix"]["counting"] = p_.peak_counting;
      if (p_.peak_compat == "signac")
        rec_.results()["peak_matrix"]["counting_definition"] =
            p_.peak_counting == "fragment"
                ? "1 for each peak a fragment overlaps, also a peak that lies between its two ends (Signac's FeatureMatrix)"
                : p_.peak_counting == "insertion" ? "1 for each fragment end inside the peak"
                                                  : "1 for each peak that holds one of the fragment's two ends";
      rec_.results()["peak_matrix"]["nnz"] = pm.counts.nnz();
      rec_.end_stage();
      rec_.begin_stage("frip");
      FripResult fr = compute_frip(store_, peaks_, p_.threads);
      qc_.add_f64("atac_frip", fr.frip);
      qc_.add_f64("atac_frac_insertions_in_peaks", fr.frac_insertions_in_regions);
      qc_.add_f64("atac_peak_counts", row_sums(pm.counts));
      rec_.results()["frip_definition"] =
          "fraction of a cell's fragments (all chromosomes in the table) whose interval overlaps a peak";
      rec_.end_stage();
    }
    if (p_.gene_activity == "snapatac2") {
      // pp.make_gene_matrix of SnapATAC2: one region per transcript record, the largest transcript value per
      // gene name, every gene type and every fragment of the table.
      rec_.begin_stage("gene_activity");
      if (transcripts_.empty()) transcripts_ = snapatac2::read_transcripts(p_.gtf);
      snapatac2::GeneMatrixOptions go;
      go.upstream = p_.gene_activity_upstream;
      go.downstream = p_.gene_activity_downstream;
      snapatac2::GeneMatrix gm = snapatac2::gene_matrix(store_, transcripts_, go, p_.threads);
      gene_act_.obs.index = cells_;
      gene_act_.var.index = gm.genes;
      gene_act_.X = shifted_log(gm.counts, p_.gene_activity_target_sum);
      gene_act_.has_x = true;
      gene_act_.layers.emplace_back("counts", std::move(gm.counts));
      Value& gv = rec_.results()["gene_activity"];
      gv["regions"] = "pp.make_gene_matrix of SnapATAC2 2.8.0 (id_type = \"gene\", include_gene_body = True): one region per "
                      "transcript record, the transcript with " + std::to_string(p_.gene_activity_upstream) + " bp upstream and " +
                      std::to_string(p_.gene_activity_downstream) + " bp downstream; a gene's value is the largest of its "
                      "transcripts' values; genes by gene name, in the order of their first transcript in the annotation";
      gv["gene_types"] = "every transcript record, whatever its gene type";
      gv["counting"] = "paired-insertion";
      gv["transcripts"] = static_cast<int64_t>(transcripts_.size());
      gv["X"] = "shifted log of counts per 10,000";
      gv["n_genes"] = static_cast<int64_t>(gene_act_.var.index.size());
      if (p_.gene_activity_norm_given) gene_matrix_values();
      rec_.end_stage();
    } else if (p_.gene_activity != "none") {
      rec_.begin_stage("gene_activity");
      Annotation ga_anno = anno_;
      if (!p_.gene_types.empty()) {
        std::set<std::string> keep(p_.gene_types.begin(), p_.gene_types.end());
        ga_anno.genes.erase(std::remove_if(ga_anno.genes.begin(), ga_anno.genes.end(),
                                           [&](const Gene& g) { return !keep.count(g.type); }),
                            ga_anno.genes.end());
      }
      int64_t genes_over_width = 0;
      if (p_.gene_activity_max_width > 0) {
        // GeneActivity(max.width): a gene whose extent, before the extension, is max.width bases or more is left out.
        const size_t before = ga_anno.genes.size();
        ga_anno.genes.erase(std::remove_if(ga_anno.genes.begin(), ga_anno.genes.end(),
                                           [&](const Gene& g) { return g.end - g.start >= p_.gene_activity_max_width; }),
                            ga_anno.genes.end());
        genes_over_width = static_cast<int64_t>(before - ga_anno.genes.size());
      }
      auto regions = gene_regions(ga_anno, chroms_, p_.gene_activity_upstream, p_.gene_activity_downstream,
                                  p_.gene_activity == "gene-body-promoter");
      RegionMatrix gm = region_matrix(store_, regions, parse_counting(p_.gene_activity_counting), p_.threads);
      gene_act_.obs.index = cells_;
      std::map<std::string, int> seen;
      for (const auto& n : gm.names) {
        int& k = seen[n];
        gene_act_.var.index.push_back(k == 0 ? n : n + "-" + std::to_string(k));
        ++k;
      }
      gene_act_.layers.emplace_back("counts", gm.counts);
      gene_act_.X = shifted_log(gm.counts, p_.gene_activity_target_sum);
      gene_act_.has_x = true;
      rec_.results()["gene_activity"]["regions"] =
          p_.gene_activity == "gene-body-promoter"
              ? "gene body plus " + std::to_string(p_.gene_activity_upstream) + " bp upstream of the TSS"
              : "promoter: " + std::to_string(p_.gene_activity_upstream) + " bp upstream of the TSS";
      rec_.results()["gene_activity"]["gene_types"] = p_.gene_types;
      rec_.results()["gene_activity"]["counting"] = p_.gene_activity_counting;
      if (p_.gene_activity_conventions_given) {
        rec_.results()["gene_activity"]["max_width"] =
            p_.gene_activity_max_width > 0 ? Value(p_.gene_activity_max_width) : Value("none");
        rec_.results()["gene_activity"]["genes_left_out_for_their_width"] = genes_over_width;
        rec_.results()["gene_activity"]["counting_definition"] =
            p_.gene_activity_counting == "fragment"
                ? "1 for each gene region a fragment overlaps, also a region that lies between its two ends (Signac's FeatureMatrix)"
                : p_.gene_activity_counting == "insertion" ? "1 for each fragment end inside the gene region"
                                                           : "1 for each gene region that holds one of the fragment's two ends";
      }
      rec_.results()["gene_activity"]["X"] = "shifted log of counts per 10,000";
      rec_.results()["gene_activity"]["n_genes"] = static_cast<int64_t>(gene_act_.var.index.size());
      if (p_.gene_activity_norm_given) gene_matrix_values();
      rec_.end_stage();
    }
  }

  // --gene-activity-min-cells, --gene-activity-norm, --gene-activity-target-sum: the gene matrix as scanpy's
  // filter_genes(min_cells), normalize_total(target_sum) and log1p leave it (the preparation of SnapATAC2's tutorial
  // for this matrix, which the Python reference chain follows before its marker table). Called when one of the three
  // options was given; the matrix is that of the cells of this run.
  void gene_matrix_values() {
    Value& gv = rec_.results()["gene_activity"];
    gv["n_genes_before_the_gene_filter"] = static_cast<int64_t>(gene_act_.var.index.size());
    if (p_.gene_activity_min_cells > 0) {
      const CsrMatrix& counts = gene_act_.counts();
      std::vector<int64_t> cells_with(static_cast<size_t>(counts.n_cols), 0);
      for (int64_t e = 0; e < counts.nnz(); ++e)
        if (counts.data[e] > 0) ++cells_with[counts.indices[e]];
      std::vector<int64_t> keep;
      for (int64_t j = 0; j < counts.n_cols; ++j)
        if (cells_with[j] >= p_.gene_activity_min_cells) keep.push_back(j);
      if (keep.empty()) fail("--gene-activity-min-cells " + std::to_string(p_.gene_activity_min_cells) + " leaves no gene");
      if (static_cast<int64_t>(keep.size()) < counts.n_cols) gene_act_ = subset_var(gene_act_, keep);
    }
    gv["gene_filter"] = "a gene is kept when at least " + std::to_string(p_.gene_activity_min_cells) +
                        " cells have a count above 0 (scanpy's filter_genes(min_cells)), counted over the cells of the matrix";
    gv["n_genes"] = static_cast<int64_t>(gene_act_.var.index.size());
    if (p_.gene_activity_norm == "scanpy") {
      scanpy::NormalizeTotal nt = scanpy::normalize_total(gene_act_.counts(), p_.gene_activity_target_median ? 0.0 : p_.gene_activity_target_sum);
      scanpy::log1p_inplace(nt.x);
      gv["target_sum"] = static_cast<double>(nt.target);
      gv["target_sum_rule"] = p_.gene_activity_target_median ? "the median of the cells' totals over the kept genes (normalize_total's default)"
                                                             : "as given";
      gene_act_.X = std::move(nt.x);
      gv["X"] = "scanpy 1.11.5 normalize_total(target_sum) and log1p on the counts in single precision";
    } else {
      gene_act_.X = shifted_log(gene_act_.counts(), p_.gene_activity_target_sum);
      gv["target_sum"] = p_.gene_activity_target_sum;
      gv["X"] = "shifted log of counts per the target, over the kept genes";
    }
    gene_act_.has_x = true;
  }

  // ---------------------------------------------------------------------------
  // The start vector of Signac's RunSVD after set.seed(seed): irlba draws one normal per column
  // of its matrix, and the columns are the kept peaks in the order of VariableFeatures, which
  // FindTopFeatures leaves by decreasing count with equal counts in the order of the matrix rows
  // (R's order() is stable). The rows of Signac's peak matrix follow the peak set of CallPeaks:
  // sequences as the groups bring them in, then start. A zero-count peak that FindTopFeatures
  // keeps at quantile 0 comes after every peak with counts, so the draws of the peaks kept here
  // do not depend on such peaks. The stream is the R-compatible one of the DoubletFinder caller.
  std::vector<double> lsi_start_as_r(const CsrMatrix& counts, const std::vector<int64_t>& feats, std::string* order_note,
                                     std::vector<std::string>* first_peaks, std::vector<double>* first_values) {
    const std::vector<double> total = col_sums(counts);
    std::vector<int64_t> order(feats.size());
    std::iota(order.begin(), order.end(), 0);  // positions in feats, which is in matrix order
    bool by_groups = !peak_sequence_position_.empty() && static_cast<int64_t>(peaks_.size()) == counts.n_cols;
    if (by_groups)
      for (int64_t j : feats)
        if (peak_sequence_position_[peaks_[j].chrom] < 0) by_groups = false;
    if (by_groups) {
      std::stable_sort(order.begin(), order.end(), [&](int64_t a, int64_t b) {
        const Interval& x = peaks_[feats[a]];
        const Interval& y = peaks_[feats[b]];
        const int32_t px = peak_sequence_position_[x.chrom], py = peak_sequence_position_[y.chrom];
        return px != py ? px < py : x.start < y.start;
      });
      *order_note = peak_rows_in_file_order_
                        ? "decreasing count; equal counts in the order of the rows of Signac's peak matrix: the rows of "
                          "the peak file of the one call (sequences in the caller's order, then start)"
                        : "decreasing count; equal counts in the order of the rows of Signac's peak matrix: sequences as the "
                          "peak-calling groups bring them in (groups in the order of their first cell, the sequences of a "
                          "group in R's order of sequence names), then start";
    } else {
      *order_note = "decreasing count; equal counts in the order of the peak matrix of this run (the peaks were not "
                    "called by groups here, so the row order of Signac's matrix is not known)";
    }
    std::stable_sort(order.begin(), order.end(),
                     [&](int64_t a, int64_t b) { return total[feats[a]] > total[feats[b]]; });
    DoubletFinderRng rng(p_.seed);
    std::vector<double> start(feats.size(), 0.0);
    for (int64_t position : order) {
      const double value = rng.normal();
      start[static_cast<size_t>(position)] = value;
      if (first_values->size() < 5) {  // the first draws and their peaks, for the record
        first_values->push_back(value);
        first_peaks->push_back(atac_.var.index[static_cast<size_t>(feats[static_cast<size_t>(position)])]);
      }
    }
    return start;
  }

  // ---------------------------------------------------------------------------
  void process_atac() {
    if (!has_peaks_) return;
    rec_.begin_stage("atac_normalize");
    const CsrMatrix& counts = atac_.counts();
    Value& av = rec_.results()["atac"];
    if (p_.atac_norm != "none") {
      atac_.X = tfidf(counts, parse_tfidf(p_.atac_norm), p_.atac_scale_factor);
      atac_.has_x = true;
      av["X"] = "tf-idf variant " + p_.atac_norm + ", scale factor " + format_double(p_.atac_scale_factor, 8);
    }
    std::vector<int64_t> feats;
    if (p_.reduction_on_tiles()) {
      // --atac-reduction-input tiles: the features of the reduction are tiles (atac_tile_features); every peak
      // stays in the peak modality.
      feats.resize(static_cast<size_t>(counts.n_cols));
      std::iota(feats.begin(), feats.end(), 0);
    } else {
      feats = select_atac_features(counts, parse_atac_select(p_.atac_features), p_.atac_feature_value);
      std::vector<bool> sel(counts.n_cols, false);
      for (int64_t j : feats) sel[j] = true;
      atac_.var.add_bool("selected", sel);
      av["features"]["method"] = p_.atac_features;
      av["features"]["value"] = p_.atac_feature_value;
      av["features"]["n_selected"] = static_cast<int64_t>(feats.size());
    }
    rec_.end_stage();
    // ATAC-based doublet scoring (requested, or automatic without RNA); flagged only, because
    // the peak groups were already formed on these cells.
    if (p_.doublets == "scrublet" && (p_.doublet_modality == "atac" || (p_.doublet_modality == "auto" && !has_rna_))) {
      rec_.begin_stage("doublets_scrublet_atac");
      ScrubletResult r = scrublet_by_batch(select_cols(counts, feats), true);
      qc_.add_f64("doublet_score", r.score);
      qc_.add_f64("doublet_probability", r.probability);
      qc_.add_bool("predicted_doublet", r.predicted);
      Value v = r.record;
      v["action"] = "flag (ATAC scores come after peak calling on these cells)";
      if (p_.scrublet_configured) {
        v["RNA_compatibility_applied"] = false;
        v["compatibility_note"] = "RNA-only preprocessing options are inactive; native ATAC embedding, per-batch scoring and flag-only behavior retained";
      }
      rec_.results()["doublets"] = v;
      rec_.end_stage();
    }
    if (p_.reduction_on_tiles()) return;  // reduced, searched and clustered on the tile matrix (process_atac_tiles)
    if (p_.atac_reduction == "none" || !atac_.has_x) return;
    rec_.begin_stage("atac_" + p_.atac_reduction);
    if (p_.atac_reduction == "spectral-arpack") {
      // tl.spectral's decomposition on the selected peaks (the tile matrix is --atac-reduction-input tiles).
      snapatac2::SpectralOptions so;
      so.n_comps = p_.atac_n_comps;
      so.n_vars = counts.n_cols;
      const snapatac2::Spectral sp = snapatac2::spectral(select_cols(counts, feats), so, p_.threads);
      if (sp.embedding.cols < 1) fail("--atac-reduction spectral-arpack: no component has an eigenvalue above 0");
      atac_emb_ = sp.embedding;
      set_named(atac_.obsm, std::string("X_spectral"), atac_emb_);
      av["reduction"] = snapatac2_spectral_record(sp, "atac_spectral", cells_);
      av["reduction"]["n_comps_asked"] = static_cast<int64_t>(p_.atac_n_comps);
    } else if (p_.atac_reduction == "lsi") {
      CsrMatrix xs = select_cols(atac_.X, feats);
      LsiOptions lo;
      lo.n_comps = p_.atac_n_comps;
      lo.depth_cor_max = p_.lsi_depth_cor_max;
      lo.seed = derive_seed(p_.seed, "atac_lsi");
      lo.threads = p_.threads;
      lo.extra_work = p_.atac_lsi_extra_work;
      lo.drop_first = p_.atac_lsi_drop_first;
      std::vector<double> xs_double;
      if (p_.atac_lsi_precision == "double") {
        // feats is ascending (select_atac_features), so the entries are those of xs in its order.
        xs_double = tfidf_values(counts, parse_tfidf(p_.atac_norm), p_.atac_scale_factor, feats);
        lo.values = &xs_double;
      }
      std::string start_order;
      std::vector<std::string> start_first_peaks;
      std::vector<double> start_first_values;
      if (p_.atac_lsi_start == "r")
        lo.start = lsi_start_as_r(counts, feats, &start_order, &start_first_peaks, &start_first_values);
      auto depth = row_sums(counts);
      LsiResult lr = lsi(xs, depth, lo);
      set_named(atac_.obsm, std::string("X_lsi"), lr.embedding.cells);
      av["reduction"] = lr.embedding.record;
      if (p_.atac_lsi_start == "r") {
        av["reduction"]["start_vector"] = "R's normal draws for set.seed(" + std::to_string(p_.seed) +
                                          "), one per kept peak in Signac's order of the kept peaks";
        av["reduction"]["start_vector_order"] = start_order;
        av["reduction"]["start_vector_first_peaks"] = start_first_peaks;
        av["reduction"]["start_vector_first_values"] = start_first_values;
      }
      atac_emb_ = lr.embedding.cells;
    } else {
      SpectralOptions so;
      so.n_comps = std::min(p_.atac_n_comps, 30);
      so.seed = derive_seed(p_.seed, "atac_spectral");
      so.threads = p_.threads;
      Embedding e = spectral(select_cols(counts, feats), so);
      atac_emb_ = e.cells;
      set_named(atac_.obsm, std::string("X_spectral"), atac_emb_);
      av["reduction"] = e.record;
    }
    rec_.end_stage();
    atac_emb_ = batch_corrected(atac_emb_, "atac", atac_, p_.atac_reduction == "lsi" ? "X_lsi" : "X_spectral");
    cluster_modality(atac_emb_, "atac", atac_);
  }

  // ---------------------------------------------------------------------------
  // --joint multi-spectral: tl.multi_spectral of SnapATAC2 on an RNA matrix and the tiles of the ATAC reduction,
  // then the joint embedding's own neighbours and clusters (pp.knn and tl.leiden with --joint-compat snapatac2).
  // The RNA matrix is the one SnapATAC2's tutorial hands in, which the reference chain takes: the counts of the
  // seurat_v3 variable genes, counts per --joint-rna-target-sum over those genes, log1p (scanpy's routines).
  void joint_multi_spectral() {
    if (!has_rna_ || tile_selected_.n_rows == 0)
      fail("--joint multi-spectral needs RNA counts and the tiles of the ATAC reduction (--atac-reduction-input tiles)");
    rec_.begin_stage("joint_multi_spectral");
    const CsrMatrix& counts = rna_.counts();
    if (counts.n_rows != tile_selected_.n_rows) fail("--joint multi-spectral: the RNA and tile matrices differ in cells");
    Value jv = Value::dict();
    CsrMatrix rna_input;
    {
      scanpy::HvgSeuratV3Options vo;
      vo.n_top_genes = p_.joint_rna_n_hvg;
      vo.stripes = p_.rna_sum_stripes;
      const scanpy::HvgSeuratV3 h = scanpy::highly_variable_genes_seurat_v3(counts, vo);
      std::vector<int64_t> genes;
      for (int64_t j = 0; j < counts.n_cols; ++j)
        if (h.highly_variable[static_cast<size_t>(j)]) genes.push_back(j);
      if (genes.empty()) fail("--joint multi-spectral: no variable gene for the RNA input");
      scanpy::NormalizeTotal nt = scanpy::normalize_total(select_cols(counts, genes), p_.joint_rna_target_sum);
      scanpy::log1p_inplace(nt.x);
      rna_input = std::move(nt.x);
      // The genes of the RNA input with their statistics (tables/joint_rna_genes.tsv).
      std::ofstream f(join_path(p_.out_dir, "tables/joint_rna_genes.tsv"));
      f << "gene\tmeans\tvariances\tvariances_norm\thighly_variable_rank\n";
      for (int64_t j : genes) {
        const size_t s = static_cast<size_t>(j);
        f << rna_.var.index[s] << '\t' << format_double(h.means[s], 17) << '\t' << format_double(h.variances[s], 17) << '\t'
          << format_double(h.variances_norm[s], 17) << '\t' << static_cast<int64_t>(h.rank[s]) << '\n';
      }
      Value rv = Value::dict();
      rv["definition"] =
          "scanpy 1.11.5: highly_variable_genes(flavor = \"seurat_v3\", n_top_genes) on the counts of the cells of the embedding, "
          "those genes in the order of the object, normalize_total(target_sum) over them, log1p, in single precision";
      rv["n_top_genes"] = p_.joint_rna_n_hvg;
      rv["target_sum"] = p_.joint_rna_target_sum;
      rv["n_genes"] = static_cast<int64_t>(genes.size());
      rv["n_genes_of_the_object"] = counts.n_cols;
      rv["stored_entries"] = rna_input.nnz();
      rv["choice"] = "the function requires an RNA matrix and has no default for it: the preparation of SnapATAC2's tutorial, "
                     "the reference chain's choice";
      jv["rna_input"] = rv;
    }
    snapatac2::SpectralOptions so;
    so.n_comps = p_.joint_n_comps;
    const snapatac2::MultiSpectral ms = snapatac2::multi_spectral({&rna_input, &tile_selected_}, so, p_.threads);
    if (ms.spectral.embedding.cols < 1) fail("--joint multi-spectral: no component has an eigenvalue above 0");
    joint_emb_ = ms.spectral.embedding;
    jv["method"] =
        "tl.multi_spectral of SnapATAC2 2.8.0: each matrix weighted and set to unit rows as in tl.spectral, multiplied by "
        "sqrt((1 / its norm) / the sum of the reciprocal norms), the columns joined (RNA, then ATAC), then the decomposition of "
        "tl.spectral";
    jv["modalities"] = std::vector<std::string>{"rna", "atac"};
    jv["atac_input"] = "the tiles of the ATAC reduction (" + std::to_string(tile_selected_.n_cols) + ")";
    jv["norm"] = ms.norm;
    jv["scale"] = ms.scale;
    jv["cells_sampled_for_the_norms"] = static_cast<int64_t>(ms.sample.size());
    jv["cells_sampled_rule"] = "every cell up to 2,000 cells; above, 2,000 cells drawn without replacement by Rust's StdRng "
                               "seeded with 2023 (the package's fixed seed, whatever --seed is)";
    jv["embedding"] = snapatac2_spectral_record(ms.spectral, "joint_spectral", cells_);
    jv["embedding"]["n_comps_asked"] = static_cast<int64_t>(p_.joint_n_comps);
    rec_.results()["joint"] = jv;
    tile_selected_ = CsrMatrix();
    rec_.end_stage();
    // The joint embedding's neighbours, graph, clusters and layout (the joint call), held with the cells.
    AnnData holder;
    holder.obs.index = cells_;
    cluster_modality(joint_emb_, "joint", holder);
    if (const CsrMatrix* d = find_named(holder.obsp, std::string("distances"))) joint_distances_ = *d;
    if (const CsrMatrix* g = find_named(holder.obsp, std::string("connectivities"))) joint_graph_ = *g;
    if (const DenseMatrix* u = find_named(holder.obsm, std::string("X_umap"))) joint_umap_ = *u;
  }

  void joint_embedding() {
    std::vector<const DenseMatrix*> embs;
    std::vector<std::string> names;
    if (rna_pca_.rows) {
      embs.push_back(&rna_pca_);
      names.push_back("rna");
    }
    if (atac_emb_.rows) {
      embs.push_back(&atac_emb_);
      names.push_back("atac");
    }
    if (protein_pca_.rows) {
      embs.push_back(&protein_pca_);
      names.push_back("protein");
    }
    if (p_.joint != "wnn" || embs.size() < 2) return;
    rec_.begin_stage("wnn");
    WnnOptions wo;
    wo.k = p_.wnn_k;
    wo.k_range = p_.wnn_k_range;
    wo.threads = p_.threads;
    wo.knn_method = p_.knn_method_of_other_steps();
    wo.annoy = p_.annoy_options();
    wo.bandwidth = parse_wnn_bandwidth(p_.wnn_bandwidth);
    wo.scores = parse_wnn_scores(p_.wnn_scores);
    wo.graph = parse_wnn_graph(p_.wnn_graph);
    wo.k_counts_self = p_.wnn_k_counts_self;
    WnnResult w = wnn(embs, names, wo);
    for (size_t m = 0; m < names.size(); ++m) joint_obs_[names[m] + "_weight"] = w.weights[m];
    joint_graph_ = w.graph;
    rec_.results()["wnn"] = w.record;
    if (p_.knn_method == "scanpy")
      rec_.results()["wnn"]["knn_method_note"] = "--knn-method scanpy is the search of each modality's own neighbours; the joint step searched as with auto";
    rec_.end_stage();
    if (p_.cluster != "none") {
      rec_.begin_stage("wnn_cluster");
      // k-means needs a vector embedding; the WNN graph is clustered with Leiden in that case.
      ClusterResult c = p_.cluster == "kmeans"
                            ? merge_singletons(w.graph, run_leiden(w.graph, derive_seed(p_.seed, "wnn_cluster"),
                                                                   p_.cluster_parallel, p_.cluster_graph_options()))
                            : run_clustering(w.graph, *embs[0], "wnn");
      clusters_["wnn"] = c.labels;
      rec_.results()["wnn"]["clusters"] = c.record;
      rec_.end_stage();
    }
    if (p_.umap) {
      rec_.begin_stage("wnn_umap");
      UmapOptions uo;
      uo.min_dist = p_.umap_min_dist;
      uo.seed = derive_seed(p_.seed, "wnn_umap");
      uo.threads = p_.threads;
      Value uv = Value::dict();
      joint_umap_ = umap(w.knn, uo, &uv);
      rec_.results()["wnn"]["umap"] = uv;
      rec_.end_stage();
    }
  }

  // A marker table with a column or the order of scanpy's rank_genes_groups (--markers t-test, --marker-tie-correct no,
  // --marker-fold-change scanpy, --marker-order numpy). scanpy's routine gives, for every feature of every group, the
  // score, the fold change, P and the adjusted P in scanpy's row order; this command's own table for every feature
  // (`o` without row rules) gives the columns scanpy has not: the detection fractions and the means, and the
  // statistic or the fold change where those are this command's.
  Value scanpy_marker_table(const AnnData& mod, const std::string& name, MarkerOptions o, const std::vector<int32_t>& groups,
                            const std::vector<std::string>& names) {
    const int n_groups = static_cast<int>(names.size());
    const int64_t p = mod.X.n_cols;
    const bool statistic = p_.marker_scanpy_statistic(), fold = p_.marker_fold_change == "scanpy";
    const bool wilcoxon = p_.markers == "wilcoxon";
    o.top = 0;
    o.tie_correct = !(wilcoxon && !p_.marker_tie_correct);
    const MarkerResult own = wilcoxon_markers(mod.X, groups, n_groups, o);
    if (static_cast<int64_t>(own.rows.size()) != static_cast<int64_t>(n_groups) * p) fail("marker table: unexpected number of rows");
    std::vector<int64_t> at(own.rows.size());
    for (size_t r = 0; r < own.rows.size(); ++r) at[static_cast<size_t>(own.rows[r].group) * p + own.rows[r].feature] = static_cast<int64_t>(r);
    // The cells that have a group, in their order (the others take no part, as in the other tables).
    std::vector<int64_t> rows;
    std::vector<int32_t> labels;
    for (size_t i = 0; i < groups.size(); ++i)
      if (groups[i] >= 0) {
        rows.push_back(static_cast<int64_t>(i));
        labels.push_back(groups[i]);
      }
    scanpy::RankGenesOptions ro;
    ro.method = statistic && wilcoxon ? "wilcoxon" : "t-test";
    ro.stripes = p_.rna_sum_stripes;
    CsrMatrix subset;
    const bool every_cell = rows.size() == groups.size();
    if (!every_cell) subset = select_rows(mod.X, rows);
    const scanpy::RankGenes ranked = scanpy::rank_genes_groups(every_cell ? mod.X : subset, labels, n_groups, ro);
    MarkerResult out;
    const int64_t keep = p_.marker_top > 0 ? std::min<int64_t>(p_.marker_top, p) : p;
    std::vector<int32_t> where(static_cast<size_t>(p)), order(static_cast<size_t>(p));
    for (int g = 0; g < n_groups; ++g) {
      const scanpy::RankGenesGroup& grp = ranked.groups[static_cast<size_t>(g)];
      if (static_cast<int64_t>(grp.gene.size()) != p) fail("marker table: unexpected number of features");
      for (int64_t r = 0; r < p; ++r) where[static_cast<size_t>(grp.gene[r])] = static_cast<int32_t>(r);
      if (statistic && p_.marker_order == "numpy") {
        order = grp.gene;  // decreasing score, equal scores as numpy's sort leaves them
      } else if (statistic) {
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](int32_t a, int32_t b) { return grp.score[where[a]] > grp.score[where[b]]; });
      } else {
        for (int64_t r = 0; r < p; ++r) order[static_cast<size_t>(r)] = own.rows[static_cast<size_t>(g) * p + r].feature;
      }
      for (int64_t r = 0; r < keep; ++r) {
        const int32_t j = order[static_cast<size_t>(r)];
        MarkerRow row = own.rows[at[static_cast<size_t>(g) * p + j]];
        const size_t s = static_cast<size_t>(where[j]);
        if (statistic) {
          row.z = static_cast<double>(grp.score[s]);
          row.pval = grp.pval[s];
          row.padj = grp.pval_adj[s];
        }
        if (fold) row.logfc = static_cast<double>(grp.logfoldchange[s]);
        out.rows.push_back(row);
      }
    }
    {
      // z and logfc with nine significant digits (a single-precision number is read back exactly), P with seventeen.
      const std::string path = join_path(p_.out_dir, "tables/markers_" + name + ".tsv");
      std::ofstream f(path);
      if (!f) fail("cannot write " + path);
      f << "group\tfeature\trank\tz\tlogfc\tpct_in\tpct_out\tmean_in\tmean_out\tpval\tpadj\n";
      int32_t last = -1;
      int64_t rank = 0;
      for (const auto& r : out.rows) {
        if (r.group != last) {
          last = r.group;
          rank = 0;
        }
        f << names[r.group] << '\t' << mod.var.index[r.feature] << '\t' << ++rank << '\t' << format_double(r.z, 9) << '\t'
          << format_double(r.logfc, 9) << '\t' << format_double(r.pct_in, 4) << '\t' << format_double(r.pct_out, 4) << '\t'
          << format_double(r.mean_in, 6) << '\t' << format_double(r.mean_out, 6) << '\t' << format_double(r.pval, 17) << '\t'
          << format_double(r.padj, 17) << '\n';
      }
    }
    Value record = Value::dict();
    record["method"] = !statistic ? *own.record.find("method")
                       : wilcoxon ? Value("Wilcoxon rank-sum, one group vs all other cells, as scanpy's rank_genes_groups(method = "
                                          "\"wilcoxon\", tie_correct = False): average ranks, no tie term, normal approximation, z in "
                                          "single precision")
                                  : Value("Welch's t-test, one group vs all other cells, as scanpy's rank_genes_groups(method = "
                                          "\"t-test\"): z is the t statistic in single precision, P from Student's t with real "
                                          "degrees of freedom");
    record["p_adjust"] = "Benjamini-Hochberg over all features, per group";
    record["fold_change"] = fold ? Value("log2((expm1(mean_in) + 1e-9) / (expm1(mean_out) + 1e-9)) in single precision (scanpy's "
                                         "logfoldchanges)")
                                 : *own.record.find("fold_change");
    record["order"] = statistic && p_.marker_order == "numpy"
                          ? "decreasing z, equal values in the order numpy's default sort leaves them (scanpy's row order)"
                          : "decreasing z, equal values in feature order";
    record["columns"] = "pct_in, pct_out, mean_in and mean_out are this command's; scanpy's table has none";
    record["sum_stripes"] = static_cast<int64_t>(p_.rna_sum_stripes);
    record["rows_per_group"] = p_.marker_top;
    record["n_features"] = p;
    record["digits"] = "z and logfc are written with 9 significant digits, pval and padj with 17";
    return record;
  }

  // Markers of the same final groups for each modality.
  // --atac-markers rpkm-zscore: tl.marker_regions of SnapATAC2 2.8.0 on the peak matrix, for each grouping of
  // --atac-marker-groups (msa/snapatac2_markers.hpp). No test of cells: a table operation on the summed counts.
  void compute_marker_regions() {
    if (p_.atac_markers != "rpkm-zscore") return;
    Value& mv = rec_.results()["markers"]["marker_regions"];
    mv["call"] = "SnapATAC2 2.8.0 tl.marker_regions(data = the peak matrix, groupby, pvalue): per group the summed counts of a "
                 "peak, divided by (the group's total / 1e6) and by the peak's length in kb, log2(1 + x), a z-score over the "
                 "groups (n in the denominator); a marker when the upper normal tail of z is below pvalue";
    mv["pvalue"] = p_.atac_marker_pvalue;
    if (!has_peaks_ || !atac_.has_x) {
      mv["skipped"] = "this run has no peak matrix";
      return;
    }
    rec_.begin_stage("marker_regions");
    const CsrMatrix& counts = atac_.counts();
    const std::vector<int64_t> lengths = snapatac2::region_lengths(atac_.var.index);
    std::vector<std::string> groupings;
    if (p_.atac_marker_groups.empty()) {
      // the grouping of the other marker tables
      std::string key = p_.marker_groups;
      if (key == "auto") {
        for (const char* k : {"wnn", "joint", "rna", "atac", "protein"})
          if (clusters_.count(k)) {
            key = k;
            break;
          }
      }
      if (starts_with(key, "file:")) fail("--atac-markers rpkm-zscore with --marker-groups file: needs --atac-marker-groups");
      groupings.push_back(key);
    } else {
      for (const std::string& g : split(p_.atac_marker_groups, ',')) groupings.push_back(trim(g));
    }
    Value per = Value::dict();
    std::vector<std::string> written;
    for (const std::string& key : groupings) {
      std::vector<std::string> labels;
      std::string name = key, source;
      if (starts_with(key, "obs:")) {
        const Column* c = input_obs_.find(key.substr(4));
        if (!c) fail("marker group column " + key.substr(4) + " not found in the input obs");
        labels = c->labels();
        name = key.substr(4);
        for (char& ch : name)
          if (!(std::isalnum(static_cast<unsigned char>(ch)) || ch == '_' || ch == '-' || ch == '.')) ch = '_';
        source = key;
      } else {
        if (!clusters_.count(key))
          fail("--atac-marker-groups " + key + ": this run has no such clusters (joint needs --joint multi-spectral, wnn "
               "--joint wnn, each with a clustering)");
        // a cell without a label is in SnapATAC2's group -1
        for (int32_t l : clusters_[key]) labels.push_back(std::to_string(l < 0 ? -1 : l));
        source = key + " clusters";
      }
      snapatac2::MarkerRegionsOptions o;
      o.pvalue = p_.atac_marker_pvalue;
      const snapatac2::MarkerRegions r = snapatac2::marker_regions(counts, labels, lengths, o);
      const std::string table = "tables/marker_regions_by_" + name + ".tsv";
      std::ofstream f(join_path(p_.out_dir, table));
      f << "group\tpeak\trpkm\tz\tp_value\n";
      Value rows = Value::dict();
      std::vector<std::string> with_markers;
      for (size_t g = 0; g < r.groups.size(); ++g) {
        rows[r.groups[g]] = static_cast<int64_t>(r.markers[g].size());
        if (!r.markers[g].empty()) with_markers.push_back(r.groups[g]);
        for (int32_t j : r.markers[g])
          f << r.groups[g] << '\t' << atac_.var.index[static_cast<size_t>(j)] << '\t'
            << format_double(r.rpkm.at(static_cast<int64_t>(g), j), 17) << '\t' << format_double(r.z.at(static_cast<int64_t>(g), j), 17)
            << '\t' << format_double(r.sf.at(static_cast<int64_t>(g), j), 17) << '\n';
      }
      Value v = Value::dict();
      v["groups_from"] = source;
      v["groups"] = r.groups;
      v["groups_with_a_marker"] = with_markers;
      v["rows_per_group"] = rows;
      v["n_rows"] = r.n_rows;
      v["peaks"] = counts.n_cols;
      v["peaks_with_the_same_value_in_every_group"] = r.features_without_z;
      v["largest_z_possible"] = std::sqrt(static_cast<double>(std::max<size_t>(1, r.groups.size()) - 1));
      v["table"] = table;
      per[name] = v;
      written.push_back(table);
    }
    mv["groupings"] = per;
    mv["tables"] = written;
    rec_.end_stage();
  }

  void compute_markers() {
    // The tests of cells on the peak matrix; --atac-markers rpkm-zscore is compute_marker_regions.
    const bool peak_tests = has_peaks_ && (p_.atac_markers == "lr" || p_.atac_markers == "wilcoxon");
    if (p_.markers == "none" && !peak_tests) return;
    std::vector<std::string> labels;
    std::string source;
    if (starts_with(p_.marker_groups, "file:")) {
      std::map<std::string, std::string> g;
      for (const auto& pr : read_pairs(p_.marker_groups.substr(5))) g[pr.first] = pr.second;
      for (const auto& c : cells_) {
        auto it = g.find(c);
        labels.push_back(it == g.end() ? std::string() : it->second);
      }
      source = p_.marker_groups;
    } else if (starts_with(p_.marker_groups, "obs:")) {
      const Column* c = input_obs_.find(p_.marker_groups.substr(4));
      if (!c) fail("marker group column " + p_.marker_groups.substr(4) + " not found in the input obs");
      labels = c->labels();
      source = p_.marker_groups;
    } else {
      std::string key = p_.marker_groups;
      if (key == "auto") {
        for (const char* k : {"wnn", "joint", "rna", "atac", "protein"})
          if (clusters_.count(k)) {
            key = k;
            break;
          }
      }
      if (!clusters_.count(key)) return;
      // A cell without a label (--leiden-min-cluster-size) is in no group, as a cell missing from a groups file.
      for (int32_t l : clusters_[key]) labels.push_back(l < 0 ? std::string() : std::to_string(l));
      source = key + " clusters";
    }
    std::map<std::string, int32_t> ids;
    std::vector<std::string> names;
    std::vector<int32_t> groups(labels.size(), -1);
    {
      std::vector<std::string> uniq;
      for (const auto& l : labels)
        if (!l.empty()) uniq.push_back(l);
      std::sort(uniq.begin(), uniq.end(), [](const std::string& a, const std::string& b) {
        char* ea = nullptr;
        char* eb = nullptr;
        const long long na = std::strtoll(a.c_str(), &ea, 10), nb = std::strtoll(b.c_str(), &eb, 10);
        if (*ea == '\0' && *eb == '\0') return na < nb;
        return a < b;
      });
      uniq.erase(std::unique(uniq.begin(), uniq.end()), uniq.end());
      for (size_t g = 0; g < uniq.size(); ++g) ids[uniq[g]] = static_cast<int32_t>(g);
      names = uniq;
      for (size_t i = 0; i < labels.size(); ++i)
        if (!labels[i].empty()) groups[i] = ids[labels[i]];
    }
    if (names.empty() || (names.size() < 2 && !peak_tests)) return;
    rec_.begin_stage("markers");
    Value& mv = rec_.results()["markers"];
    mv["groups"] = source;
    mv["n_groups"] = static_cast<int64_t>(names.size());
    const bool double_values = p_.marker_precision != "single";
    const bool rank_single = p_.marker_precision == "rank-single";
    auto run = [&](const AnnData& mod, const std::string& name, FoldChange fc, const std::vector<double>* values = nullptr) {
      if (!mod.has_x || p_.markers == "none" || names.size() < 2) return;
      MarkerOptions o;
      o.top = p_.marker_top;
      o.fold_change = fc;
      o.threads = p_.threads;
      o.continuity_correct = p_.marker_continuity;
      o.min_pct = p_.marker_min_pct;
      o.round_pct = p_.marker_pct_round == "3";
      o.logfc_threshold = p_.marker_logfc_threshold;
      o.max_pval = p_.marker_max_pval;
      o.min_cells_group = p_.marker_min_cells_group;
      o.values = values;
      o.rank_single = rank_single;
      o.ties_below_largest = p_.marker_ties == "below-largest";
      o.sum_other_groups = p_.marker_fold_change == "seurat5";
      if (p_.marker_scanpy_table()) {
        mv[name] = scanpy_marker_table(mod, name, o, groups, names);
        return;
      }
      MarkerResult r = wilcoxon_markers(mod.X, groups, static_cast<int>(names.size()), o);
      write_markers_tsv(join_path(p_.out_dir, "tables/markers_" + name + ".tsv"), r, names, mod.var.index);
      mv[name] = r.record;
    };
    // --marker-fold-change seurat5: Seurat 5's avg_log2FC of an assay's data layer. With a LogNormalize command
    // on the assay, and with no normalization command at all (TF-IDF, dsb values), it is the log2 ratio of
    // (sum(expm1(x)) + 1) / n; with another normalization (CLR) it is that of (sum(x) + 1) / n.
    const bool seurat_fc = p_.marker_fold_change == "seurat5";
    // --marker-precision double: the shifted-log values of every stored entry before they are rounded to single
    // precision (the entries of X are those of the counts, in their order).
    auto all_features = [](const AnnData& mod) {
      std::vector<int64_t> f(static_cast<size_t>(mod.X.n_cols));
      std::iota(f.begin(), f.end(), 0);
      return f;
    };
    if (has_rna_) {
      std::vector<double> values;
      if (double_values && rna_.has_x && p_.markers != "none") values = shifted_log_values(rna_.counts(), rna_target_sum_, all_features(rna_));
      run(rna_, "rna", seurat_fc ? FoldChange::Log1pSum : FoldChange::Log1pMean, values.empty() ? nullptr : &values);
    }
    if (has_protein_)
      run(protein_, "protein",
          seurat_fc ? (protein_norm_ == "clr" ? FoldChange::ValueSum : FoldChange::Log1pSum)
                    : protein_norm_ == "dsb" ? FoldChange::MeanDiff : FoldChange::Log1pMean);
    if (!gene_act_.var.index.empty()) {
      std::vector<double> values;
      if (double_values && p_.markers != "none") values = shifted_log_values(gene_act_.counts(), p_.gene_activity_target_sum, all_features(gene_act_));
      run(gene_act_, "gene_activity", seurat_fc ? FoldChange::Log1pSum : FoldChange::Log1pMean, values.empty() ? nullptr : &values);
    }
    rec_.end_stage();
    if (peak_tests) {
      rec_.begin_stage("markers_atac");
      PeakMarkerOptions o;
      o.test = p_.atac_markers; o.min_pct = p_.atac_marker_min_pct; o.threads = p_.threads;
      o.top = p_.marker_top;
      o.log1p_depth = p_.atac_marker_depth == "log1p";
      o.round_pct = p_.atac_marker_pct_round == "3";
      o.continuity_correct = p_.marker_continuity;
      // The row rules and the fold change of the Wilcoxon tables apply to the peak table with --atac-markers wilcoxon.
      if (p_.atac_markers == "wilcoxon") {
        o.seurat_fold_change = p_.marker_fold_change == "seurat5";
        o.logfc_threshold = p_.marker_logfc_threshold;
        o.max_pval = p_.marker_max_pval;
        o.min_cells_group = p_.marker_min_cells_group;
        o.ties_below_largest = p_.marker_ties == "below-largest";
      }
      std::vector<double> tfidf_double;
      if (p_.atac_markers == "wilcoxon" && double_values && p_.atac_norm != "none") {
        tfidf_double = tfidf_values(atac_.counts(), parse_tfidf(p_.atac_norm), p_.atac_scale_factor, all_features(atac_));
        o.normalized_values = &tfidf_double;
        o.rank_single = rank_single;
      }
      auto r = peak_markers(atac_.counts(), atac_.X, groups, static_cast<int>(names.size()), o);
      r.record["groups"] = source;
      r.record["group_names"] = names;
      write_peak_markers_tsv(join_path(p_.out_dir, "tables/markers_atac.tsv"), r, names, atac_.var.index, o.top);
      write_peak_markers_tsv(join_path(p_.out_dir, "tables/markers_atac_full.tsv.gz"), r, names, atac_.var.index, 0);
      rec_.results()["markers"]["atac"] = r.record;
      rec_.end_stage();
    }
  }

  // ---------------------------------------------------------------------------
  void write_outputs() {
    rec_.begin_stage("write_outputs");
    if (pooled_objects_) {
      // Cells of each pooled capture entering the analysis and in its result.
      std::vector<int64_t> final_cells(sample_names_.size(), 0);
      for (int32_t s : sample_of_cell_) ++final_cells[s];
      Value& pc = rec_.results()["pooled_captures"];
      pc["n_cells_final"] = static_cast<int64_t>(cells_.size());
      for (size_t s = 0; s < sample_names_.size(); ++s) {
        pc["captures"][sample_names_[s]]["n_cells_input"] = cells_input_per_sample_[s];
        pc["captures"][sample_names_[s]]["n_cells_final"] = final_cells[s];
      }
    }
    Frame obs = qc_;
    for (const auto& c : input_obs_.columns)
      if (obs.find(c.name) == nullptr) obs.add(c);
    if (!batch_.empty()) {
      std::vector<std::string> b;
      for (int32_t x : batch_) b.push_back(batch_names_[x]);
      obs.add_categorical("batch", b);
    }
    for (const auto& kv : clusters_) obs.add_categorical_codes(kv.first + "_" + p_.cluster, kv.second);
    for (const auto& kv : joint_obs_) obs.add_f64(kv.first, kv.second);
    write_frame_tsv(obs, "barcode", join_path(p_.out_dir, "tables/cells.tsv"));
    // Tables first; the modalities are then moved (not copied) into the MuData, so writing does
    // not double the memory held by the matrices.
    if (has_peaks_) write_frame_tsv(atac_.var, "peak", join_path(p_.out_dir, "tables/peaks.tsv"));
    if (has_rna_ && rna_.var.find("highly_variable"))
      write_frame_tsv(rna_.var, "gene", join_path(p_.out_dir, "tables/rna_genes.tsv"));
    MuData m;
    m.obs = std::move(obs);
    if (has_rna_) {
      for (const auto& c : qc_.columns)
        if (starts_with(c.name, "rna_") || starts_with(c.name, "doublet_") || c.name == "predicted_doublet") rna_.obs.add(c);
      if (const Value* v = rec_.results().find("rna")) rna_.uns["analysis"] = *v;
      m.mods.emplace_back("rna", std::move(rna_));
    }
    if (has_peaks_) {
      for (const auto& c : qc_.columns)
        if (starts_with(c.name, "atac_")) atac_.obs.add(c);
      if (const Value* v = rec_.results().find("atac")) atac_.uns["analysis"] = *v;
      if (const Value* pk = rec_.results().find("peaks")) atac_.uns["peaks"] = *pk;
      // Only with fragments: a peak-count input (--input-h5ad/--input-h5mu without fragments) has
      // no per-chromosome counts, and an empty obsm entry makes the file unreadable by anndata.
      if (atac_qc_.per_chrom.n_rows == atac_.n_obs() && atac_qc_.per_chrom.n_rows > 0) {
        atac_.obsm_sparse.emplace_back("fragments_per_chromosome", atac_qc_.per_chrom);
        atac_.uns["fragments_per_chromosome_names"] = chroms_.names;
      }
      m.mods.emplace_back("atac", std::move(atac_));
    }
    if (has_protein_ && protein_.has_x) {
      for (const auto& c : qc_.columns)
        if (starts_with(c.name, "protein_")) protein_.obs.add(c);
      if (const Value* v = rec_.results().find("protein")) protein_.uns["analysis"] = *v;
      m.mods.emplace_back("protein", std::move(protein_));
    }
    if (!gene_act_.var.index.empty()) m.mods.emplace_back("gene_activity", std::move(gene_act_));
    for (auto& kv : carried_) m.mods.emplace_back(kv.first, std::move(kv.second));
    carried_.clear();
    if (joint_umap_.rows) m.obsm.emplace_back("X_umap", std::move(joint_umap_));
    if (joint_emb_.rows) m.obsm.emplace_back("X_joint", std::move(joint_emb_));
    if (joint_distances_.n_rows) m.obsp.emplace_back("joint_distances", std::move(joint_distances_));
    if (joint_graph_.n_rows)
      m.obsp.emplace_back(p_.joint == "multi-spectral" ? "joint_connectivities" : "wnn_connectivities", std::move(joint_graph_));
    H5WriteOptions wo;
    wo.gzip_level = p_.h5_compression;
    wo.encoder_version = library_version();
    // Stage timings so far go into .uns; the JSON record also includes the write stage.
    m.uns["analysis"] = rec_.to_value();
    if (const auto* markers = rec_.results().find("markers"))
      if (const auto* atac = markers->find("atac")) m.uns["analysis"]["markers"]["atac"] = *atac;
    write_h5mu(join_path(p_.out_dir, "analysis.h5mu"), m, wo);
    if (p_.write_h5ad) {
      make_dirs(join_path(p_.out_dir, "h5ad"));
      for (const auto& kv : m.mods) write_h5ad(join_path(p_.out_dir, "h5ad/" + kv.first + ".h5ad"), kv.second, wo);
    }
    if (has_tiles_ && p_.write_tiles_h5ad) {
      make_dirs(join_path(p_.out_dir, "h5ad"));
      write_h5ad(join_path(p_.out_dir, "h5ad/tiles.h5ad"), tiles_, wo);
    }
    rec_.end_stage();
    {
      std::ofstream t(join_path(p_.out_dir, "tables/stage_timings.tsv"));
      t << "stage\twall_seconds\tcpu_seconds\tpeak_rss_mib\n";
      for (const auto& s : rec_.stages())
        t << s.name << '\t' << s.wall_seconds << '\t' << s.cpu_seconds << '\t' << s.peak_rss_mib << '\n';
    }
    const auto unused = args_.unused();
    rec_.results()["unused_options"] = unused;
    for (const auto& u : unused) log_warn("option --" + u + " was given but not used");
    rec_.write_json(join_path(p_.out_dir, "run_record.json"));
    std::fprintf(stderr, "%s", rec_.timing_table().c_str());
  }

  const Params& p_;
  const Args& args_;
  Value spec_;
  RunRecord rec_;
  std::vector<std::string> cells_;
  std::map<std::string,int64_t> doubletfinder_cell_rank_,doubletfinder_gene_rank_;
  Frame qc_;
  bool has_rna_ = false, has_atac_ = false, has_peaks_ = false, has_tiles_ = false;
  AnnData rna_, atac_, gene_act_, tiles_, protein_, atac_input_;
  bool has_atac_counts_ = false, harmony_on_ = false;
  Named<AnnData> carried_;
  Frame input_obs_;
  std::vector<int32_t> batch_, sample_of_cell_;
  std::vector<int64_t> cells_called_per_batch_;  // before the QC filter, for the expected doublet rate
  std::vector<std::string> batch_names_, sample_names_;
  bool has_protein_ = false;
  FeatureMatrix cell_protein_;
  CsrMatrix protein_counts_, protein_empty_;
  CsrMatrix protein_input_background_;
  std::vector<std::string> protein_background_cells_, protein_background_barcodes_;
  bool protein_input_background_available_ = false;
  int64_t protein_empty_from_removed_cells_ = 0;  // --dsb-empty-droplets not-kept
  // A samplesheet of packaged captures (h5mu column): the normalisation in effect (dsb when
  // each sample gives its raw matrix), each sample's empty droplets, and the cells per sample.
  std::string protein_norm_;
  std::vector<CsrMatrix> protein_empty_by_sample_;
  bool protein_loaded_ = false, pooled_objects_ = false;
  std::vector<int64_t> cells_input_per_sample_;
  std::vector<std::string> protein_names_;
  DenseMatrix protein_pca_;
  ChromSizes chroms_;
  Annotation anno_;
  FragmentStore store_;
  AtacQc atac_qc_;
  std::vector<Interval> peaks_;
  std::vector<std::string> peak_group_;
  std::vector<int32_t> peak_sequence_position_;  // per sequence, among the rows of Signac's peak set; empty: peaks not called here
  bool peak_rows_in_file_order_ = false;         // the positions are those of one peak file (--peak-calling all-fragments)
  std::vector<double> peak_p_;
  DenseMatrix rna_pca_, atac_emb_, joint_umap_;
  // The SnapATAC2-style steps: the transcript records of the annotation, the tiles of the reduction (indices into
  // the tile matrix), the cells x selected tiles matrix the joint step reads, and the joint embedding of
  // --joint multi-spectral with its neighbour matrix.
  std::vector<snapatac2::Transcript> transcripts_;
  std::vector<int64_t> tile_features_;
  CsrMatrix tile_selected_, joint_distances_;
  DenseMatrix joint_emb_;
  bool atac_reduced_on_tiles_ = false;
  double rna_target_sum_ = 1e4;  // the target of the RNA normalization in effect (the median when --rna-target-sum median)
  CsrMatrix joint_graph_;
  std::map<std::string, std::vector<int32_t>> clusters_;
  std::map<std::string, std::vector<double>> joint_obs_;
};

}  // namespace

void validate_pipeline_options(const Args& args) {
  Params p;
  p.parse(args);
  const auto unused = args.unused();
  if (!unused.empty()) {
    std::string message = "unsupported native options:";
    for (const auto& key : unused) message += " --" + key;
    fail(message);
  }
}

PipelinePlanFacts pipeline_plan_facts(const Args& args) {
  Params p;
  p.parse(args);
  PipelinePlanFacts facts;
  facts.atac_markers = p.atac_markers;
  facts.reads_whole_fragment_input = p.peak_calling == "all-fragments" || p.qc_nucleosome_lines != "all";
  facts.seed = p.seed;
  return facts;
}

int run_pipeline(const Args& args, const Value& spec) {
  Params p;
  p.parse(args);
  Pipeline pl(p, args, spec);
  return pl.run();
}

}  // namespace msa
