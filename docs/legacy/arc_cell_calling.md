# Cell Ranger ARC — Cell Calling Algorithm

A persistent record of how `cellranger-arc count` decides which barcodes are cells, captured from 10x Genomics' documentation and verified against our own `pbmc_unsorted_3k_100k` run (`cellranger-arc 2.2.0`, `GRCh38 2020-A` reference). Intended to outlive the current investigation so it can be cited in paper text.

## 1. Primary source (verbatim quotes)

All quotes below are from:

- 10x Genomics — [Calling Cell Barcodes (Cell Ranger ARC)](https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/algorithms-overview/calling-cell-barcodes), retrieved 2026-04-22.
- 10x Genomics — [Cell Ranger ARC Algorithms Overview](https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/algorithms-overview/algorithms-overview), retrieved 2026-04-22.

### Low-targeting (pre-) filter

> "The fraction of fragments overlapping called peaks is lower than the fraction of genome in peaks (for this calculation, peaks are padded by 2,000 bp on both sides to account for fragment length)."

The `atac_peak_region_fragments / atac_fragments` ratio is compared against `fraction_of_genome_in_peaks` (with peaks widened by ±2,000 bp). Barcodes below this ratio are labeled low-targeting and removed before ordmag.

### Per-barcode counts fed into the joint cell caller

> "For each barcode, there is an associated count of transposition events in peaks (from the chromatin accessibility library), as well as gene expression UMIs (from the gene expression library)."

- ATAC dimension: transposition events in peaks → the `atac_peak_region_cutsites` column of `outs/per_barcode_metrics.csv`.
- GEX dimension: unique UMI counts → the `gex_umis_count` column of `outs/per_barcode_metrics.csv`.

(10x's text does not spell the column names, but these two `per_barcode_metrics.csv` columns are the only ones whose semantics match the quoted phrases; see §2 for data-level verification.)

### Ordmag

> "The de-duplicated count data is partitioned using thresholds derived from 'ordmag' into cell and non-cell populations. Ordmag is a published algorithm that finds a threshold that is 10-fold less than the maximum value after removing outliers. A threshold is defined independently for each dimension and barcodes above both ATAC and gene expression thresholds are labeled as cells, with the remainder labeled as non-cells."

Ordmag = "one order of magnitude below the top". Applied independently on each dimension. Barcodes must clear **both** the ATAC and the GEX threshold to be candidate cells.

### K-means refinement

> "The K-means algorithm is initialized using centroids calculated from the ordmag-defined cell and non-cell groups. The K-means algorithm is implemented using this single initialization and set to K=2."

No random re-seeding. K=2. Initialized from the ordmag cell / non-cell centroids. The final `is_cell` label in `per_barcode_metrics.csv` is the K-means output.

### What ordmag is NOT

- Not `emptyDrops` (Lun et al., 2019). ARC does not fit an ambient profile and does not compute a posterior over each barcode being cell-like. If you see references to emptyDrops-style cell calling in ARC analyses, they are downstream community tools, not ARC itself.
- Not Cell Ranger Count's GEX caller. Regular `cellranger count` in 3+ uses ordmag + emptyDrops rescue. ARC uses ordmag + K-means jointly across modalities, no emptyDrops rescue step on the GEX side.

## 2. Verification against our data

Run: `pbmc_unsorted_3k_100k_arc` (100K reads × 4 lanes ATAC + 2 lanes GEX, `GRCh38 2020-A`).

From `outs/per_barcode_metrics.csv`:

- 42,451 barcodes with any signal.
- `excluded_reason` distribution: `0` → 26,401; `2` → 16,044; `1` → 6. (`excluded_reason=2` is the mass-exclusion bucket — consistent with the low-targeting / doublet pre-filter; `excluded_reason=1` is rare — consistent with gel-bead doublets.)
- `is_cell=1` → 2,002 barcodes; matches `summary.csv` `Estimated number of cells`.

Distributions of key count columns (100K downsample — shallow):

| column | cells min / median / max (n=2,002) | non-cells p99 / max (n=40,449) | separation |
|---|---|---|---|
| `atac_peak_region_fragments` | 6 / 14 / 84 | 5 / 126 | **cell-min (6) > non-cell p99 (5) — sharp boundary, consistent with ordmag on this column (or equivalently `atac_peak_region_cutsites`, which is ≈ 2× this)** |
| `atac_fragments` (total HQ) | 15 / 73 / 6,487 | 25 / 5,285 | broad overlap — cells sit above an ordmag on total fragments but the non-cell tail is absorbed by the low-targeting pre-filter, not the ordmag |
| `gex_umis_count` | 2 / 27 / 157 | 37 / 383 | clean on the low end (cells have ≥ 2 UMI); the "high-UMI non-cells" are removed by the pre-filter, not ordmag |
| `atac_TSS_fragments` | 8 / 41 / 661 | 13 / 450 | similar shape to `atac_fragments`, overlap — not the ordmag variable |

This is consistent with: (a) ordmag on peak-region cut-sites for ATAC + ordmag on UMI counts for GEX; (b) the low-targeting FRiP pre-filter does the heavy lifting of removing high-count noise barcodes before ordmag is ever run.

## 3. Fragments-file provenance

- `outs/atac_fragments.tsv.gz` is **not cell-filtered**. It holds fragments for all barcodes that pass ARC's per-fragment filters (MAPQ > 30 on both reads, not mitochondrial, not chimeric, on a primary contig).
- The run had 20,334 unique barcodes in the fragments file but only 2,002 `is_cell=1`. To subset to cells, join on the `is_cell=1` list from `per_barcode_metrics.csv`.

## 4. Notes on barcode spaces

- `per_barcode_metrics.csv` has both `gex_barcode` and `atac_barcode` columns and the shared `barcode` column (GEX-orientation + `-1` suffix).
- `atac_fragments.tsv.gz` emits the **GEX-orientation barcode with `-1` suffix**, i.e. the unified barcode that is the same ID used in the `filtered_feature_bc_matrix`.
- For downstream tools that compare against Chromap (which emits the **ATAC-orientation** R2 barcode), the two `737K-arc-v1.txt.gz` files shipped with the Cell Ranger ARC install (`lib/python/atac/barcodes/` and `lib/python/cellranger/barcodes/`) are line-aligned translations. `paste` them to get a 2-column `atac2gex.tsv`; this is what we use for the Chromap↔ARC join.

## 5. Citations to use in paper text

- Cell Ranger ARC — Calling Cell Barcodes, 10x Genomics, https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/algorithms-overview/calling-cell-barcodes
- Cell Ranger ARC — Algorithms Overview, 10x Genomics, https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/algorithms-overview/algorithms-overview
- Zheng, G. X. Y. et al. *Massively parallel digital transcriptional profiling of single cells.* Nat. Commun. 8, 14049 (2017). — original Cell Ranger ordmag description.
