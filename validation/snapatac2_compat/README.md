# The ATAC chain as SnapATAC2 runs it: validation scripts

The library reproduces the ATAC steps of SnapATAC2 2.8.0 with every function at its defaults
(`analysis/include/msa/snapatac2_atac.hpp`, the tag options of `analysis/include/msa/peaks.hpp`;
METHODS.md, last section). These scripts write what SnapATAC2 returns and compare the library with
it, step by step on identical inputs and end to end from a fragment file. The library is reached
through the probe `msa_snapatac2_compat_probe` (`analysis/tests/snapatac2_compat_probe.cpp`).

Environment of the reference files: SnapATAC2 2.8.0, MACS3 3.0.4, numpy 1.26.4, scipy 1.17.1,
anndata 0.10.9, polars 1.44.2, scanpy 1.11.5 (for the RNA matrix of the joint embedding), on an
x86-64 processor with AVX2 and FMA and without AVX-512. Python is needed for the scripts only; the
library never calls it and never reads a package's output. Exported tables are read with
`float_precision="round_trip"`: pandas' default number parser can be one unit in the last place
off, which is the size of the differences some of these comparisons look for.

| script | what it does |
|---|---|
| `blackbox_points.py`, `blackbox_summary.py` | behaviour SnapATAC2 takes from other crates, through its public interface on small made-up inputs: transcripts with the same region in `make_gene_matrix`; clustering of touching windows, equal P values, sequence order and clipping in `merge_peaks`; which cells the k-d tree keeps at exactly equal distances |
| `export_snapatac2_steps.py` | from one run of the Python reference chain: the matrices SnapATAC2 read at `select_features`, `spectral` and `multi_spectral` as raw files for the probe, its embedding, and `pp.knn` rerun on that embedding at full precision |
| `export_joint_rna.py` | the RNA matrix the reference chain gave `multi_spectral`, rebuilt with the chain's own scanpy calls |
| `run_snapatac2_atac.py` | SnapATAC2's ATAC steps on any fragment file (no doublet step, no clustering), every intermediate at full precision; used for the second data set |
| `compare_snapatac2_steps.py` | one block per step: values compared, values that differ, largest difference; the embeddings per component with signs aligned; the calls row by row |
| `summarize_comparisons.py` | one line per step from the tables of the script above |
| `self_variation_runs.py` | SnapATAC2 against itself from finished runs of the reference chain: the repeat, four threads, another BLAS kernel setting, another seed, step by step |
| `self_variation_spectral.py`, `self_variation_summary.py` | `tl.spectral` and `tl.multi_spectral` rerun on one fixed input under several seeds, in another process, with four threads and under `OPENBLAS_CORETYPE` settings |
| `joint_norm_check.py` | which reading of `multi_spectral`'s norm and of its row sample gives SnapATAC2's eigenvalues |
| `summit_rounding_check.py` | for one call whose sub-peak summit differs by a base: the slope of the smoothed pile-up as MACS3 computes it (numpy) and as a term-by-term sum, and the maxima each gives |
| `summit_rounding_all.py` | the same for every call of a run whose summit differs, with a third evaluation that pairs the terms either side of the base |
| `make_reference.py` | writes `analysis/tests/python/snapatac2_compat/`, the inputs and reference files of the test `snapatac2_compat` |
| `make_reference_run.py` | writes `analysis/tests/python/snapatac2_run/`: what SnapATAC2 and scanpy return for the steps the run stage reaches through the four `snapatac2` values (clusters of `tl.leiden`, calls per cluster, merged peaks, peak matrix, the joint step on made-up RNA counts), for the test `snapatac2_run` |
| `make_run_inputs.py` | from one run of the Python reference chain: the RNA counts of its input cells as one object, its cells passing QC and its kept cells, and its doublet step as a table for `--doublets supplied` |
| `compare_run_stage.py` | one run stage on the Python path against one run of the reference chain, stage by stage, same seed: QC metrics, cells passing the filters, selected tiles, the two embeddings, neighbours, ATAC and joint clusters cell by cell, calls per cluster, merged peaks, the two matrices, and the RNA side |
| `summarize_run_stage.py` | the comparisons of several runs side by side as one table |

The steps after the chain (`analysis/include/msa/snapatac2_doublets.hpp`, `snapatac2_markers.hpp`,
`snapatac2_motifs.hpp`; METHODS.md, last section), through the probe `msa_snapatac2_steps_probe`
(`analysis/tests/snapatac2_steps_probe.cpp`). Additional environment: scikit-learn 1.9.1,
pyfaidx 0.7.2.2, natsort 8.4.0.

| script | what it does |
|---|---|
| `export_doublet_steps.py` | `pp.scrublet` and `pp.filter_doublets` on one tile matrix, piece by piece with the package's own functions: the simulated pairs, the embedding of the stacked matrix, the neighbour matrix and the simulated rows among the neighbours, the scores, the probabilities, the kept cells; the mixture followed start by start through scikit-learn's own methods and checked against one plain fit; every result compared with the values a run of the reference chain exported |
| `compare_doublet_steps.py` | the library's pieces on SnapATAC2's own inputs (pairs, scores on SnapATAC2's embedding, mixture on SnapATAC2's scores) and the whole step from the same tile matrix |
| `check_self_pair_rows.py` | for every row whose count of simulated neighbours differs between the library and SnapATAC2: whether its last neighbour in SnapATAC2's list is a cell or that cell's own doublet with the other just outside |
| `compare_doublet_e2e.py` | from the fragment file by the library alone (the chain mode of the first probe, then the doublet step) against the cells a run of the reference chain kept |
| `export_marker_steps.py` | `tl.marker_regions` (the summed and normalized counts, the z-scores, the tail probabilities, the rows) and `tl.diff_test` (the table; the two logistic fits of the first tested features one by one) on the peak matrix of a run of the reference chain |
| `compare_marker_steps.py` | the library's `marker_regions` and `diff_test` against those files |
| `export_motif_steps.py` | `tl.motif_enrichment` on the marker regions of a run: the sequences as pyfaidx returns them, which sequences every motif is found in, sites and scores, the tables at full precision |
| `compare_motif_steps.py` | the library's scanner and enrichment against those files or against a run's exported tables (nine digits); optionally the suite's existing scanner on the same sequences |
| `blackbox_natsort.py` | the order natsort gives group names of several kinds, against the library's `natural_order` |
| `self_variation_later_steps.py` | SnapATAC2 against itself in the doublet step, `marker_regions` and `motif_enrichment` from finished runs of the reference chain (repeat, four threads, BLAS kernel settings, seeds), and what moves downstream of the doublet step |
| `self_variation_tables.py` | `diff_test` and `motif_enrichment` rerun on one fixed input under several settings |
| `summarize_later_steps.py` | one line per run from the comparison files |
| `measure_links.py` | what SnapATAC2's network functions give for peak-to-gene links at their defaults on one run (a measurement; no library code follows from it) |
| `make_reference_steps.py` | writes `analysis/tests/python/snapatac2_steps/`, the inputs and reference files of the test `snapatac2_steps` |

```
# the doublet step: SnapATAC2's pieces for seeds 1 to 3, then the library on each piece and on the whole step
python export_doublet_steps.py CONFIG.json            # tile matrix of the cells passing QC, seeds, optional chain runs
msa_snapatac2_steps_probe mode=pairs    out=P n=CELLS seed=S
msa_snapatac2_steps_probe mode=scores   out=C emb=SNAP/seedS/merged_embedding.f64 n=ROWS d=15 n_obs=CELLS
msa_snapatac2_steps_probe mode=mixture  out=M sim=SNAP/seedS/score_sim.f64 obs=SNAP/seedS/score_obs.f64 seed=S
msa_snapatac2_steps_probe mode=scrublet out=W x=SNAP/tile_selected n_cols=500000 seed=S
python compare_doublet_steps.py SNAP/seedS OUT.json pairs=P scores=C mixture=M scrublet=W

# marker regions, the two-group test, motif enrichment on one run of the reference chain
python export_marker_steps.py RUN SNAP matrix,markers,difftest
msa_snapatac2_steps_probe mode=markers  out=K x=SNAP/peak_matrix n_cols=PEAKS peaks=SNAP/peaks.txt groups=SNAP/groups_joint_leiden.txt
msa_snapatac2_steps_probe mode=difftest out=D x=SNAP/peak_matrix n_cols=PEAKS group1=SNAP/difftest_group1.i64 \
    group2=SNAP/difftest_group2.i64 features=SNAP/difftest_features.i64 names=SNAP/peaks.txt
python compare_marker_steps.py SNAP OUT.json markers:joint_leiden=K difftest=D
python export_motif_steps.py RUN MOTIFS
msa_snapatac2_steps_probe mode=motifs   out=E meme=MOTIFS/motifs.meme seqs=MOTIFS/sequences.tsv regions=MOTIFS/regions.tsv
python compare_motif_steps.py MOTIFS E OUT.json
```

## Typical use

```
# identical inputs, one run of the reference chain (the run must have saved its tile matrices)
python export_snapatac2_steps.py RUN STEPS
msa_snapatac2_compat_probe mode=select   out=SEL x=STEPS/tile_common   n_cols=6062095
msa_snapatac2_compat_probe mode=spectral out=SP  x=STEPS/tile_selected n_cols=500000
msa_snapatac2_compat_probe mode=knn      out=KNN emb=STEPS/spectral_embedding.f64 n=CELLS d=COMPONENTS
msa_snapatac2_compat_probe mode=multi    out=J   x1=STEPS/joint_rna n_cols1=3000 x2=STEPS/joint_atac n_cols2=500000
msa_snapatac2_compat_probe mode=merge    out=M   peaks=RUN/export/03_peaks/macs3 groups=0,1,2,... chrom_sizes=STEPS/chrom_sizes.tsv
python compare_snapatac2_steps.py select SEL STEPS select.json        # likewise spectral,knn / knn / joint / merge

# end to end from the fragment file, with the run's cells where another step decides them
python export_joint_rna.py RUN OUT/joint_rna
msa_snapatac2_compat_probe mode=chain out=OUT fragments=FRAGMENTS.tsv.gz gtf=GENES.gtf.gz \
    cells=RUN/reference/input_cells.txt chrom_sizes=STEPS/chrom_sizes.tsv \
    common=RUN/export/01_doublets_qc/cells_passing_qc.txt kept=RUN/export/01_doublets_qc/cells_kept.txt \
    groups=RUN/export/03_peaks/peak_groups.tsv joint_first=OUT/joint_rna joint_first_cols=3000
python compare_snapatac2_steps.py qc,select,spectral,knnlists,joint,jointknnlists,genes,peaks,peakmatrix OUT RUN e2e.json
python summarize_comparisons.py e2e.json
```

The probe writes text tables (`qc.tsv`, `macs3/group_*.tsv`, `merged_peaks.tsv`) and raw
little-endian arrays (`*_indptr.i64`, `*_indices.i32`, `*_data.f32` for matrices; `*.f64` for
embeddings, row-major).

## The run stage

The four values `snapatac2` of the run stage (METHODS.md, "The values and the single options of `run`") are compared
with a run of the reference chain for the same seed. The chain's doublet step is not part of the values, so its
decisions are supplied: the steps before it (feature selection, the gene filter) then see the cells it saw, and the
steps after it its kept cells.

```
python make_run_inputs.py RUN INPUTS            # INPUTS/<sample>/input.h5ad and INPUTS/<sample>/seed<N>/
multiomics-analyze run --input-h5ad INPUTS/<sample>/input.h5ad --fragments FRAGMENTS.tsv.gz \
    --chrom-sizes GENOME.fa.fai --gtf GENES.gtf.gz --out-dir OUT --threads 1 --seed N --umap no --atac-markers none \
    --cells INPUTS/<sample>/seed<N>/cells_passing_qc.txt --cell-filter none \
    --doublets supplied --doublet-calls INPUTS/<sample>/seed<N>/doublet_calls.tsv \
    --qc-compat snapatac2 --rna-compat scanpy --cluster-compat scanpy --marker-compat scanpy \
    --atac-compat snapatac2 --peak-compat snapatac2 --joint-compat snapatac2
python compare_run_stage.py RUN OUT compare.json
python summarize_run_stage.py table.md seed1=compare.json ...
```

From the input cells, with SnapATAC2's own filter: leave out `--cells` and `--cell-filter none` and give the chain's RNA
criterion, `--min-rna-counts 0 --min-rna-genes 100 --dialect snapatac2 --max-rna-pct-mito 100`. The run writes its
values at full precision to `tables/` and `peaks/` (METHODS.md lists the files); the comparison reads those and the
output object.
