# Multiomics Suite

Multiomics Suite takes single-cell experiments that measure RNA and chromatin
accessibility in the same cells from sequencing reads to finished analyses. Surface
proteins, CRISPR guides, sample hashtags and other tag libraries can be part of the
same run. One program, `multiomics`, does the work, and one command runs it:

```bash
multiomics count --experiment experiment.csv --out-dir runs/sample
```

The run writes count matrices, ATAC fragments, an annotated MuData file (`.h5mu`),
result tables, coverage tracks and an interactive HTML report, with one record of
every input, setting and command. No R or Python is needed.

## What a run does

1. **Processing.** RNA, ATAC and feature libraries are aligned or assigned and counted,
   and cells are called. This uses STAR Suite and Chromap Suite.
2. **Packaging.** Counts, cell labels and guide calls become one MuData file.
3. **Analysis.** Quality filters, doublet removal, normalization, peak calling,
   dimension reduction, clustering of each modality and of all together, markers, and
   optional motif and peak-to-gene analysis. CRISPR screens also get perturbation tests
   on RNA and on accessibility.
4. **Report.** Interactive pages that open offline, with every figure exportable as PNG.

| Libraries besides RNA and ATAC | Example assay |
|---|---|
| none | 10x Multiome |
| antibodies | DOGMA-seq |
| CRISPR guides | CAT-ATAC |
| hashtags, antibodies and a CellTag (custom) library, with the condition tables of `[design]` | DOGMA-plex |
| CRISPR guides with antibodies, hashtags or a custom tag library | combined screens |

Each analysis step has a default and named alternatives. Settings are also provided
that follow Seurat and Signac, and scanpy and SnapATAC2, at their packages' defaults;
see [Methods](analysis/METHODS.md).

## Build

The builder fetches every component at the commit named in
[`compatibility_manifest.json`](compatibility_manifest.json), checks it, compiles, runs
the tests and writes a receipt:

```bash
python3 scripts/build_multiomics.py --build-dir build --jobs 8
build/native/multiomics --version       # version and a digest of the build inputs
build/native/multiomics --components    # the components inside the executable
```

It must run with the compiler versions that the manifest names. The container build
provides them: `scripts/build_multiomics_container.py` with
[`containers/multiomics.Dockerfile`](containers/multiomics.Dockerfile).

The executable is for Linux on x86-64. It uses the system's zlib, bzip2, liblzma,
libdeflate, OpenSSL (libcrypto) and GCC runtime libraries. During processing it also
calls `/bin/sh`, `mkdir`, `rm` and `ls`.

An optional build adds NVIDIA GPU support (CUDA 12) for the perturbation tests:

```bash
python3 scripts/build_multiomics.py --cuda --cuda-root /usr/local/cuda \
  --cuda-driver-library /usr/lib/x86_64-linux-gnu/libcuda.so.1 --build-dir build-gpu --jobs 8
```

At run time the CUDA 12 runtime, NVRTC, cuBLAS, cuBLASLt and the driver must be
visible to the loader. Choose one GPU with `CUDA_VISIBLE_DEVICES`.

## Run

Describe the reference once:

```bash
multiomics reference init --out refs/grch38.json --star-genome STAR_DIR --fasta genome.fa \
    --chromap-index genome.chromap.idx --gex-whitelist gex_wl.txt --atac-whitelist atac_wl.txt \
    --atac-to-gex atac2gex.tsv --chrom-sizes genome.fa.fai --gtf genes.gtf.gz
```

Then describe the experiment in a CSV file:

```csv
[run]
id,S1
reference,refs/grch38.json
threads,16

[libraries]
fastqs,sample,library_type,feature_types,star_chemistry,star_library_id,star_feature_ref
raw/gex,S1,Gene Expression,Gene Expression,TRU,gex,
raw/atac,S1,Chromatin Accessibility,Chromatin Accessibility,,,
```

`--dry-run` checks the inputs and writes the commands without running them. `--resume`
continues an interrupted run. `multiomics count --help` lists the other options.

- **CRISPR screens** need a guide table: [Guide-to-target design](docs/guide-target-design.md).
- **Several captures** of one experiment go into one file with a `capture` column, and
  are analysed together: [Architecture](docs/ARCHITECTURE.md#screens-several-captures-in-one-run).
- **A stage by itself:** `multiomics analyze --help-run` (also `--help-regulatory` and
  `--help-perturbation`) starts from existing count matrices and fragments.

`runs/sample/outs/` holds the results under stable names, and `outs/report/index.html`
the report. `runs/sample/multiomics_run.json` records the version of the program, every
input file with its size, the read pairs taken from each library, and each stage's
command, settings, time and memory.

**Repeating a run.** The same program, inputs and settings are meant to give the same
analysis. Analyses therefore run with one linear-algebra thread and, on processors with
AVX2 and FMA, one linear-algebra kernel; the suite's own parallel work follows
`--threads`. See [Methods](analysis/METHODS.md#dense-numerical-backend-and-worker-budgets).

## Agent server

`mcp_server/` is a Model Context Protocol server. Through it an AI assistant lists the
suite's recipes, reads their parameters, checks a set of inputs, and gets the exact
command for a run with a manifest of its settings. It does not start runs. The same
recipes are web forms at `/launchpad/`.

```bash
python3 -m mcp_server.app                      # HTTP on 127.0.0.1:8875
python3 -m mcp_server.app --transport stdio    # for a client that starts the server itself
```

It needs `fastmcp`, `starlette`, `uvicorn` and `pyyaml` (all in `requirements.txt`).
`multiomics:multiomics-count` is the recipe for one run from an experiment file. The
other recipes are the runs and reports of this repository's test datasets, and their
defaults describe the development machine. Checkouts of morphic-recipes, STAR Suite and
Chromap Suite beside this repository, or at `MORPHIC_RECIPES_ROOT`, `STAR_SUITE_ROOT`
and `CHROMAP_SUITE_ROOT`, add their recipes to the list. Keep the server on the
loopback address: the web forms do not ask for a token.

## Components

| Component | Role |
|---|---|
| [STAR Suite](https://github.com/morphic-bio/STAR-suite) | RNA alignment and counting, feature libraries, cell and guide calling |
| [Chromap Suite](https://github.com/morphic-bio/Chromap-suite) | ATAC alignment and fragments |
| [RapidMACS](https://github.com/morphic-bio/RapidMACS) | peak calling |
| [RapidGLM](https://github.com/morphic-bio/rapidglm) | perturbation and differential tests |

This repository holds the code that joins them (`native/`) and the analysis layer
(`analysis/`). [Architecture](docs/ARCHITECTURE.md) describes how they fit together.

## Licence

MIT; see [`LICENSE`](LICENSE). Files that came from STAR Suite keep its notice
([`native/STAR-SUITE-LICENSE`](native/STAR-SUITE-LICENSE)). The
[third-party list](analysis/THIRD_PARTY_LICENSES.md) covers everything else that is linked
or adapted.
