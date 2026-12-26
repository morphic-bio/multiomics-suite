# Same-seed regulatory validation

`R_BEHAVIOR.md` describes the package procedures, licence boundary and observed
random streams. `RESULTS.md` records the completed campaign and limitations.
These are correctness checks, not timing benchmarks.

The public-interface reference environment is R 4.5.0 with Signac 1.15.0,
chromVAR 1.30.1, Seurat 5.3.0 and SeuratObject 5.2.0. Export scripts run in the
existing reference environment; native probes link the analysis library and
do not load R. No script installs or downloads anything. Python comparisons
use NumPy, SciPy, pandas and h5py from the existing analysis environment.

Set `OPENBLAS_CORETYPE=Haswell` for new R reference checks and record the
numerical-library thread settings. The original campaign did not pin that
variable; its results must retain that qualification rather than being relabelled
as a Haswell campaign.

## Small numerical fixtures

Run the R exporters into a new evidence directory:

```sh
Rscript export_sampling_reference.R "$OUT/sampling"
Rscript export_background_reference.R "$OUT/background"
Rscript export_links_reference.R "$OUT/links"
Rscript export_density_reference.R "$OUT/density.tsv"
Rscript export_pwm_reference.R "$OUT/pwm.json"
```

Each exporter accepts its output as an argument. Sampling and background
exporters create directories containing their JSON fixtures. Compile the
C++ probes with the same compiler/includes and link libraries as the analysis
unit-test target; `compile_probes.py` reuses that target's generated CMake
flags and link command without changing the build tree:

```sh
python compile_probes.py "$BUILD" "$OUT/probes"
python check_sampling.py "$OUT/probes/sampling_probe" "$OUT/sampling/weighted.json" "$OUT/sampling-check.json"
python check_alias.py "$OUT/probes/alias_probe" "$OUT/background/alias.json" "$OUT/alias-check.json"
python check_background.py "$OUT/probes/background_probe" "$OUT/background" "$OUT/background-check.json"
python check_links.py "$OUT/probes/links_probe" "$OUT/links" "$OUT/links-check"
python check_density.py "$OUT/probes/density_probe" "$OUT/density.tsv" "$OUT/density-check.json"
```
 Read each exporter’s header for its fixture format. The matching C++ probe and `check_*.py` script use those
outputs as their input; they check the generated sequences as well as the
uniforms immediately following the samples. `export_density_kernel.R`
regenerates the numeric singleton-density header through public R calls.
The small R-written fixtures are also encoded in the three
`analysis/tests/unit/test_regulatory_*.cpp` files, so regular CTest requires
no R installation. `make_unit_fixtures.py` and `make_link_unit.py` preserve
how the encoded fixtures were generated.

`export_short_words_reference.R` and `scan_words_probe.cpp` compare public R
calls and native calls on every 7- or 8-base word for selected short profiles,
with ambiguous flanks. `check_short_words.py` records the counterexamples;
this diagnostic does not claim that all scans agree. The input is prepared
from the unchanged bundled JASPAR collection with `prepare_short_words.py`:

```sh
python prepare_short_words.py "$JASPAR" "$OUT/short-profiles.json" MA0033.2 MA0849.1 MA0158.2 MA2102.1 MA2676.1
Rscript export_short_words_reference.R "$OUT/short-profiles.json" "$OUT/short-R.json"
scan_words_probe "$JASPAR" "$OUT/short-native.tsv" 0.00005 MA0033.2 MA0849.1 MA0158.2 MA2102.1 MA2676.1
python check_short_words.py "$OUT/short-R.json" "$OUT/short-native.tsv" "$OUT/short-comparison.json"
Rscript export_short_word_positions.R "$OUT/short-profiles.json" "$OUT/short-comparison.json" "$OUT/short-positions.json"
python check_short_words.py "$OUT/short-R.json" "$OUT/short-native.tsv" "$OUT/short-comparison.json" --positions "$OUT/short-positions.json"
```

## Biological inputs

A reference run must have its completed `export/MANIFEST.tsv`. Use its cells,
peak counts, motif matches, annotation, normalized RNA and raw RNA directly.
The background exporter selects exactly the nonzero peaks used by the R motif
stage; in HIV, this is a proper subset of the full ATAC peak matrix.

```sh
python prepare_real_background.py "$RUN" "$OUT/background" --motifs 1019
real_background_probe "$OUT/background/input.bin" "$SEED" "$OUT/background/native"
python check_real_background.py "$OUT/background"

Rscript export_real_links.R "$RUN" "$OUT/link_reference" "$SEED" 256
python prepare_real_links.py "$RUN" "$OUT/link_reference" "$OUT/link_native"
real_links_probe "$OUT/link_native/input.bin" "$OUT/link_native/metadata.txt" \
  "$SEED" "$OUT/link_native/native"
python check_real_links.py "$OUT/link_reference" "$OUT/link_native/native" \
  "$OUT/link_native/comparison.json"
```

The link reference does one serial `LinkPeaks` call on an annotation-ordered
prefix of detected genes, with P cutoff 1, and traces its ordered background
names. The smaller PBMC pilot uses 16 genes; the CAT-ATAC/HIV pilots use 256.
`--all-genes` in `prepare_real_links.py` selects every detected annotation gene
from the already exported full RNA matrix; the probe's `--no-draws` argument
avoids retaining millions of diagnostic background names for a full screen.
Do not compare a reference full-link table until both its process status and
completion record say it completed successfully. `check_full_links.py` checks
both gates. `check_default_links.py` separately compares the completed true
all-defaults call with the P=1 call filtered at 0.05. `compare_link_seeds.py`
reports ten within-tool comparisons on each side and all 25 between tools;
each seed retains that saved run's cells and RNA, so its table does not
isolate background randomness on one fixed matrix.

`scan_probe.cpp` and `check_scan.py` compare independent motif scans per
profile. `export_fixed_chromvar.R` repeats the R calculation at seeds 1–5 on
one fixed run's cells, counts, motif matches and GC. `compare_five_seeds.py`
compares its five results with five independently scanned native results,
reporting the ten pairs within each tool and all 25 between-tool pairs.
Pass `--profile-table` with `check_scan.py`'s per-profile TSV to also report
only profiles whose motif matches differ. The JSON separates the 20
cross-tool comparisons with different seeds from the five matched-seed
comparisons, and the profile TSV compares each matched-seed correlation
with that profile's observed within-tool range.
The fixed-input R exporter optionally accepts a worker count and a single seed:
`Rscript export_fixed_chromvar.R "$RUN" "$OUT/fixed_R" 5 1`.
Only deterministic score calculation uses workers; `getBackgroundPeaks` uses
one seeded R stream. Run each seed as a separate locked command and check
`check_fixed_reference.py` against the saved seed-1 scores. Completion markers
prevent using an unfinished HDF5 file.

For a shared-node continuation, transfer the existing container and verify
input checksums before submitting independent seed jobs. Run the frozen
exporter through `profile_fixed_chromvar.R` with the same four arguments and
set `FIXED_CHROMVAR_EXPORTER` to its path. The wrapper records package versions,
memory samples and the main R process's profile; forked workers are not
attributed by that profile. Keep scheduler resource accounting separately and
do not interpret these shared-node checks as timing benchmarks.
`check_host_repeat.py LOCAL_SEED_DIRECTORY REMOTE_SEED_DIRECTORY OUTPUT_JSON`
checks a repeated seed before combining results from different hosts. Ordered
backgrounds must match exactly, nonfinite patterns must match, and deviation
and z-score errors must be at most 1e-10; bit equality is also reported.

`prepare_cli_input.py` writes the same inputs in the stage's H5MU/H5AD schema.
The CLI check uses `--motif-compat chromvar --link-compat signac`, with the
explicit data choice `--link-gene-names input` for the reference's gene IDs.
The new Python CTest `regulatory_compat` also checks that explicit single
options override presets and reproduce the preset's calculation.

## Default regression

`compare_default_outputs.py BASELINE CANDIDATE OUTPUT_JSON` compares output
file sets, hashes, all HDF5 paths, attributes and data. Numeric HDF5 arrays
are compared by their bytes, including nonfinite values. It identifies the
source revision and runtime-record fields separately; whole files embedding
those fields are not claimed to have identical bytes. Both stage invocations
must use the same output argument (rename the completed baseline directory
before running the candidate), otherwise the recorded output path is an
additional expected difference.

Build the final committed tree from a fresh `git archive` export and run all
analysis suites in that export's new build directory. A single-CPU run uses
`MSA_TEST_MAX_THREADS=1` and one thread for numerical libraries. Follow the
host's CPU and lock rules when selecting a larger thread count.
