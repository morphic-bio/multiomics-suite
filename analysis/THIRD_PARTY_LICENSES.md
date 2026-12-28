# Third-party software in the `multiomics` executable

Multiomics Suite is MIT licensed. This file lists the software that is linked into the
`multiomics` executable, the methods written from other projects' published sources, and what a
run writes from them. Licences were read from each project's own licence file at the version
named, or, for Ubuntu packages, from the package's `copyright` file. Notices are in
[`licenses/`](licenses/); in the container image that directory is `licenses/analysis-third-party/`.
Only CC0, MIT, BSD, Boost, Apache-2.0, zlib and Biopython-licensed code is linked,
with the GCC runtime libraries under their exception. No GPL or LGPL library is linked
statically. The optional CUDA build is different: it also links NVIDIA libraries (see below).
The embedded motif matrices are data under CC BY 4.0 (see below).

## Components with their own repositories

| Component | Licence | How it is linked |
|---|---|---|
| STAR Suite (from STAR 2.7.11b) | MIT | static, from the pinned commit |
| Chromap Suite (from Chromap) | MIT | static, from the pinned commit |
| RapidMACS | MIT | static, from Chromap Suite's submodule |
| RapidGLM | MIT; its adapted Boost.Math kernels BSL-1.0 | headers, and an optional CUDA part |
| XGBoost with dmlc-core | Apache-2.0; bundled rabit BSD-3-Clause | static |

The pinned commits are in [`compatibility_manifest.json`](../compatibility_manifest.json), and
`multiomics --components` prints those of an executable.

## Code bundled inside STAR Suite and Chromap Suite

This third-party code is compiled into the executable through those two components. STAR's and
Chromap's own notices are in the components' licence files.

| Code | Licence | Where it is | Notice |
|---|---|---|---|
| Simple Good-Turing (`sgt.h`), David Elworthy | BSD-style, two clauses | STAR Suite cell calling | [notice](licenses/SimpleGoodTuring-BSD.txt) |
| opal, Martin Sosic | MIT | STAR Suite adapter clipping | [notice](licenses/opal-MIT.txt) |
| SIMDe (`simde_avx2.h`) | MIT; parts CC0-1.0 | header of opal | [notice](licenses/simde-MIT-CC0.txt) |
| PCG random number generators, Melissa O'Neill and contributors | Apache-2.0 OR MIT, used under Apache-2.0 (text below) | STAR Suite cell calling | [notice](licenses/pcg-Apache-2.0-OR-MIT.txt) |
| klib (`khash.h`, `kseq.h`, `ksw`), Attractive Chaos | MIT | STAR Suite and Chromap Suite | [notice](licenses/klib-MIT.txt) |
| `bam_cat.c` from samtools, Genome Research and Illumina | MIT | STAR Suite | [notice](licenses/bam_cat-MIT.txt) |
| cxxopts, Jarryd Beck | MIT | header of Chromap Suite | [notice](licenses/cxxopts-MIT.txt) |
| cutadapt's semiglobal alignment (`Aligner.locate()`), ported to C++ | MIT | STAR Suite `libtrim/adapter_trim.cpp` | [notice](licenses/cutadapt-MIT.txt) |

## Libraries of the executable

| Library | Version | Licence | Linkage |
|---|---|---|---|
| HTSlib | 1.23 | MIT/Expat (CRAM code BSD-3-Clause) | static |
| HDF5 | 1.10.7 | BSD-3-Clause (HDF5 licence) | static |
| OpenBLAS with LAPACK | 0.3.20 | BSD-3-Clause | static |
| LAPACKE | 3.10.0 | BSD-3-Clause | static |
| GNU Fortran runtime (libgfortran) | GCC 12.3 | GPL-3 with the GCC Runtime Library Exception | static |
| GNU C++, OpenMP and support runtimes (libstdc++, libgomp, libgcc) | GCC 12.3 | GPL-3 with the GCC Runtime Library Exception | dynamic |
| GNU C library | the system's | LGPL-2.1+ | dynamic |
| zlib | the system's | zlib | dynamic |
| bzip2 | the system's | BSD-style (bzip2 licence) | dynamic |
| XZ Utils (liblzma) | the system's | public domain | dynamic |
| libdeflate | the system's | MIT | dynamic |
| OpenSSL (libcrypto) | 3.x, the system's | Apache-2.0 | dynamic |

The exception permits the GCC runtime libraries in programs under other licences. libquadmath
(LGPL-2.1+) is not linked: `native/src/quadmath_stub.c` stands in for the one function
libgfortran names, and the builder refuses an executable that holds libquadmath code.
`multiomics-analyze` built by itself uses the system's shared libraries instead.

## Optional CUDA build

A `--cuda` build also links NVIDIA's CUDA toolkit libraries (libcudart, NVRTC, cuBLAS and
cuBLASLt) dynamically. They are proprietary, under NVIDIA's End User License Agreement. This
software does not redistribute them.

## Methods and code of the analysis layer

The SnapATAC2 2.8.0 entry also covers its empty-region behaviour in
`tools/_motif.py`: `tl.motif_enrichment(regions = {})` returns an empty
dictionary. The regulatory CLI follows this case, verified through the public
call. The installed metadata declares MIT; the existing notice is
`licenses/SnapATAC2-MIT.txt` (checked 2026-10-15).

| Component | Version pinned | Licence | How it is used |
|---|---|---|---|
| Normalisr | 1.0.0 | BSD-3-Clause | Native high-MOI RNA normalization and DE adaptation. See [notice](licenses/Normalisr-BSD-3-Clause.txt) and [method](NORMALISR.md). |
| DoubletFinder | 2.0.6, 1b244d8f0d54b4b1cb4365639931bbb16f01e1cd | CC0 | Native simulation, pANN and sweep procedure; installed/source license declaration retained in `licenses/DoubletFinder-CC0.txt`; no R runtime (checked 2026-10-12) |
| Seurat modularity optimizer | Seurat 5.3.0, revision 9938d61 | MIT | Suite graph/partition state and narrow annotation API in `src/seurat_louvain.cpp` retain the attributed local-moving/Louvain algorithm and its operation order. Original notice and source inventory under `licenses/removed-seurat-modularity-5.3.0/`. |
| Seurat sparse scaling | 5.3.0 | MIT | FastSparseRowScale nonzero accumulation and analytic zero contribution adapted into `src/doubletfinder.cpp` for the compatibility value; released dense arithmetic remains available; notice in `licenses/chromVAR-Seurat-MIT.txt`; no R runtime (checked 2026-10-14) |
| scikit-misc LOESS numerical primitives | 0.5.2 | BSD-3-Clause; AT&T permissive notice | Own one-dimensional quadratic kernels in `src/loess_local.cpp` preserve the allowed derived algorithm, initial selection order, unfused arithmetic and rounded SVD tests. The interpolation caller remains `src/seurat_loess.cpp`. Original notices remain `licenses/scikit-misc-BSD-3-Clause.txt` and `licenses/LOESS-AT&T.txt`; source inventory under `licenses/removed-scikit-misc-loess-0.5.2/`. |
| rdata | 0.11.2 | MIT | the layout of R's serialization stream (header, item flags, type numbers, the parts of each item, alternative representations, byte code), from its public source (`rdata/parser/_parser.py`, `_xdr.py`), for the `.rds` reader written in C++ (`include/msa/rds.hpp`, `src/rds.cpp`); no code copied; the rest established from "R Internals" and by running R, and no source of R or of the Matrix package (both GPL) was read (`src/rds.PROVENANCE.md`); notice in `licenses/rdata-MIT.txt`; no Python or R runtime dependency (checked 2026-11-25) |
| Scrublet | 0.2.3 | MIT | RNA compatibility preprocessing and error formula adapted into C++; notice in `licenses/Scrublet-MIT.txt`; no Python runtime dependency (checked 2026-10-12) |
| scanpy | 1.11.5 | BSD-3-Clause | the RNA chain at its defaults (`normalize_total`, `log1p`, `highly_variable_genes`, `scale`, the conventions of `pca`, `neighbors`, `rank_genes_groups`) written in C++ from its public source (`include/msa/scanpy_rna.hpp`, `src/scanpy_*.cpp`; the rule of `filter_genes(min_cells)` and the clip of `scale(max_value)` in `src/pipeline.cpp`) and checked against it; the arguments with which `leiden()` calls its two backends and the graph it hands them (`scanpy/tools/_leiden.py`, `scanpy/_utils`), which the clustering of `--cluster-compat scanpy` and the options of `--leiden-engine leidenalg\|igraph` set in `src/pipeline.cpp` (the backends themselves, leidenalg and igraph, are not read: see the table below); notice in `licenses/scanpy-BSD-3-Clause.txt`; no Python runtime dependency (checked 2026-10-13) |
| numpy | 1.26.4 | BSD-3-Clause | the legacy generator `RandomState` and the default `argsort`, written in C++ from its public source (`include/msa/numpy_random.hpp`, `src/numpy_random.cpp`); the order of its sums (pairwise for a contiguous run, in sequence along the first axis) and the draws of `RandomState.choice` with probabilities, as scikit-learn's mixture and k-means use them (`src/sklearn_mixture.cpp`); notice in `licenses/numpy-BSD-3-Clause.txt` |
| pynndescent | 0.6.0 | BSD-2-Clause | the approximate neighbour search as scanpy calls it, written in C++ from its public source (`include/msa/pynndescent.hpp`, `src/pynndescent.cpp`); notice in `licenses/pynndescent-BSD-2-Clause.txt` |
| umap-learn | 0.5.12 | BSD-3-Clause | the graph scanpy stores (`fuzzy_simplicial_set`) and the three-word generator, written in C++ from its public source (`src/scanpy_neighbors.cpp`, `src/numpy_random.cpp`); notice in `licenses/umap-learn-BSD-3-Clause.txt` |
| scikit-learn | 1.9.1 | BSD-3-Clause | the rules of its exact neighbour search and of the signs of its PCA, written in C++ from its public source (`src/scanpy_neighbors.cpp`, `src/scanpy_pca.cpp`); `BayesianGaussianMixture` with the `KMeans` that starts it, for one feature, as SnapATAC2's doublet step calls them (`include/msa/sklearn_mixture.hpp`, `src/sklearn_mixture.cpp`: `mixture/_base.py`, `_bayesian_mixture.py`, `_gaussian_mixture.py`, `cluster/_kmeans.py`, `_k_means_lloyd.pyx`, `_k_means_common.pyx`, `metrics/pairwise.py`, `utils/_array_api.py`); the unpenalized `LogisticRegression` with the `lbfgs` solver and `log_loss`, as SnapATAC2's `diff_test` calls them (`include/msa/sklearn_logistic.hpp`, `src/sklearn_logistic.cpp`: `linear_model/_logistic.py`, `_linear_loss.py`, `_base.py`, `_loss/_loss.pyx.tp`, `metrics/_classification.py`); notice in `licenses/scikit-learn-BSD-3-Clause.txt` |
| scipy, statsmodels | 1.17.1, 0.15.0 | BSD-3-Clause | the test statistics and the P-value adjustment `rank_genes_groups` takes from them, written in C++ from their public sources (`src/scanpy_markers.cpp`); from scipy also the z-score of `stats.zscore` (`src/snapatac2_markers.cpp`: `stats/_stats_py.py`) and the L-BFGS-B iteration without bounds with its line search (`src/sklearn_logistic.cpp`: `optimize/_lbfgsb_py.py` and `optimize/__lbfgsb.c` at the tag v1.17.1, scipy's C translation of L-BFGS-B 3.0 by C. Zhu, R. Byrd, J. Nocedal and J. L. Morales with the MINPACK-2 routines `dcsrch` and `dcstep` of J. J. More' and D. J. Thuente; scipy records the file as BSD-3-Clause); notices in `licenses/scipy-BSD-3-Clause.txt` and `licenses/statsmodels-BSD-3-Clause.txt` |
| SnapATAC2 | 2.8.0 (Python layer as installed; Rust source at tag v2.8.0, commit 5a87c5a) | MIT | the ATAC chain at its defaults (`import_fragments` and its metrics, `tsse`, `filter_cells`, `select_features`, the weighting and the operator of `spectral`, `knn`, the tags of `macs3`, `merge_peaks`, `make_gene_matrix`, `multi_spectral`) written in C++ from its public source (`include/msa/snapatac2_atac.hpp`, `src/snapatac2_atac.cpp`, `src/snapatac2_spectral.cpp`, the tag options of `include/msa/peaks.hpp`) and checked against it; likewise the steps after the chain: `pp.scrublet` and `pp.filter_doublets` (`include/msa/snapatac2_doublets.hpp`, `src/snapatac2_doublets.cpp`), `tl.marker_regions`, `tl.aggregate_X` and `tl.diff_test` (`include/msa/snapatac2_markers.hpp`, `src/snapatac2_markers.cpp`), `tl.motif_enrichment` and the motif scanner of `snapatac2-core/src/motif.rs` (`include/msa/snapatac2_motifs.hpp`, `src/snapatac2_motifs.cpp`); the order of its steps and the defaults of its functions, which the values `snapatac2` of `--qc-compat`, `--atac-compat`, `--peak-compat`, `--joint-compat`, `--doublet-compat` and `--atac-marker-compat` and their single options set in `src/pipeline.cpp`, the value `snapatac2` of `regulatory --enrichment-compat` in `src/regulatory_snapatac2.cpp` and the method `snapatac2-lr` of `differential` in `src/differential_snapatac2.cpp` (the Leiden call of `tl.leiden` goes to igraph, which is not read: see the table below); notice in `licenses/SnapATAC2-MIT.txt`; no Python runtime dependency (checked 2026-10-14) |
| rand, rand_chacha, rand_core (Rust crates) | 0.8.5, 0.3.1, 0.6.4 | MIT OR Apache-2.0 (used under MIT) | the generator `StdRng::seed_from_u64` and `seq::index::sample`, with which SnapATAC2's `multi_spectral` draws its 2,000 cells, written in C++ from their public sources (`RustStdRng`, `rust_index_sample` in `src/snapatac2_atac.cpp`); notice in `licenses/rand-MIT.txt` |
| GVE-Leiden (implementation removed) | commit f741a40 (2025-04-08) | MIT | Attributed static kernels in `src/gve_kernels.hpp`, own CSR/support in `src/gve_storage.hpp`; original notices and modifications under `licenses/removed-gve-leiden-f741a40/`. The former third-party path retains only notices for historical run identifiers. All isolated gates pass; development integration complete; isolated and combined replacement gates pass. |
| CWTS `networkanalysis` (`CWTSLeiden/networkanalysis`) | 1.3.0, commit 8c79c51 (2023-08-19) | MIT | Suite-owned flat cluster membership and graph storage: `include/msa/community.hpp`; retained derived compatibility kernels: `src/community_leiden.hpp` and the attributed Seurat/Python iteration schemes. Algorithm, draws and arithmetic order are preserved. Original licence and translation notice: `licenses/removed-cwts-networkanalysis-1.3.0/`; existing notice `licenses/CWTS-networkanalysis-MIT.txt` retained. |
| umappp algorithm (headers removed) | v3.3.2 | BSD-2-Clause | Narrow fuzzy graph and curve fit in `src/umap_graph.hpp`, own epoch/layout state in `src/umap_layout.hpp`, concrete ordered parallel schedule in `src/umap_parallel.hpp`. Exact arithmetic and update order retained after authorized permissive source review. Original notices under `licenses/removed-umappp-3.3.2/`. |
| `knncolle` (removed) | v3.1.2 | MIT | Former headers removed, original notices under `licenses/removed-knncolle-3.1.2/`; own exact Euclidean tree and neighbour-list storage |
| knncolle_hnsw (removed) | 0.3.2 | MIT | `src/knn_hnsw.cpp` calls the attributed narrow static Euclidean hierarchy directly, preserving float coordinates, insertion order, index defaults, self exclusion and final neighbor order. Original licence and vendoring notice retained under `licenses/removed-knncolle-hnsw-0.3.2/`. |
| hnswlib algorithm (headers removed) | v0.9.0, d9b3608 | Apache-2.0 | Narrow static Euclidean hierarchy in `src/hierarchical_neighbors.hpp`, owned adjacency/point views and per-query workspace; same level RNG, heap ties, insertion/heuristic order and SIMD reduction kernels. Original notices under `licenses/removed-hnswlib-0.9.0/`. |
| Annoy (`spotify/annoy`) | v1.17.3, commit 75429e5 (2023-06-14) | Apache-2.0 | suite-owned specialized Euclidean forest in `src/projection_forest.hpp`, derived from the allowed algorithm with own storage. Original notices under `licenses/removed-annoy-1.17.3/` |
| kmeans algorithm (headers removed) | v4.0.7 | MIT | Concrete suite point/centroid storage, k-means++ sampling and narrow Hartigan-Wong transfer rules in `src/kmeans_{initialization,refinement}.hpp`. Initialization order, exact input-index ties, rejection of zero-weight draws and centroid update arithmetic retained. Original notices under `licenses/removed-kmeans-4.0.7/`. |
| `aarand` (removed) | v1.1.0 | MIT | Former headers removed; original notices retained under `licenses/removed-aarand-1.1.0/`. Suite-owned distribution routines serve the callers. |
| `subpar` (removed) | v0.5.1 | MIT | Original notices retained under `licenses/removed-subpar-0.5.1/`; suite-owned deterministic worker dispatch serves the consumers. |
| `sanisizer` (removed) | v0.2.2 | MIT | Own checked sizes in `include/msa/sizes.hpp`. Original MIT licence and vendoring notice retained under `licenses/removed-sanisizer-0.2.2/`. |
| RapidGLM | v1.9.4 (analysis pin in `compatibility_manifest.json`) | MIT; its adapted Boost.Math polygamma kernels in `vmath.hpp` BSL-1.0 | CPU headers and optional compiled CUDA CRT and Newton adapters from the pinned checkout; contract `docs/contracts/RAPIDGLM_CONTRACT_20260927.md`; notice `licenses/RapidGLM-MIT.txt` and upstream attribution ledger `licenses/RapidGLM-DEPENDENCIES.md` (including MIT PyDESeq2 and jaxQTL notices) |
| Boost.Math / PropertyTree | 1.74.0 | Boost Software License 1.0 | RapidGLM numerical distributions and special functions; inverse-normal evaluation for DoubletFinder's R-compatible random stream; header-only JSON parser for compatibility specs |

Three groups of kernels were written from permissively licensed source: the UMAP graph, curve and
ordered parallel schedule from umappp 3.3.2 (BSD-2-Clause, Copyright 2022 Aaron Lun;
[notice](licenses/umappp-BSD-2-Clause.txt)); the Hartigan-Wong refinement and the weighted sampler
from kmeans 4.0.7 (MIT, Copyright 2021 Aaron Lun; [notice](licenses/kmeans-MIT.txt)); and the
static Euclidean hierarchy from hnswlib 0.9.0 (Apache-2.0;
[notice](licenses/hnswlib-Apache-2.0.txt)). The directories `licenses/removed-*/` keep the original
notices of libraries that earlier versions vendored and that this version replaces with its own code.
Run records still name an algorithm by the version it was first written from.

## Written into reports (not linked)

| Component | Version pinned | Licence | How it is used |
|---|---|---|---|
| plotly.js | 3.7.0, `plotly.min.js` of the npm package `plotly.js-dist-min` (SHA-256 8ef4c6ab1369f0019611cbcd2d5b8aafef23e5d19ef58c39d4b4249831fe2180; the same bytes as the publisher's CDN copy) | MIT | A JavaScript file kept under `data/report/`, compiled into the executable as data and written unchanged into each report's `assets/` directory, where the pages load it. It is not linked into the executable. Its header carries the copyright notice; the licence text is `licenses/plotly.js-MIT.txt` (checked 2026-11-24) |

The bigWig writer and reader (`src/bigwig.cpp`) are the suite's own, written from the published
description of the format (Kent et al., Bioinformatics 26:2204, 2010).

## Checked and not linked

| Component | Licence | Note |
|---|---|---|
| igraph 1.0.0 (python-igraph), leidenalg 0.12.0 | GPL-2+/GPL-3 | comparators only (scanpy's Leiden with either flavor, SnapATAC2's Leiden; Seurat's Leiden through leidenbase). Used through documented calls and by running them; no source read, copied or translated. The Leiden engines that return their labels (`--leiden-engine leidenalg\|igraph`; `src/leiden_leidenalg012.hpp`, `src/leiden_igraph10.hpp`) are made of the translated networkanalysis code and of rules observed through those calls; the record is `src/leiden_python.PROVENANCE.md` |
| RcppAnnoy 0.0.22, RANN 2.6.2, leidenbase 0.1.35 | GPL >= 2, GPL >= 3, GPL-3 | called by Seurat in the R reference chain; used as black boxes through Seurat and their documented calls; no source read |
| Harmony (R `harmony`, Python `harmonypy`) | GPL-3 | Harmony is implemented from the paper (Korsunsky et al. 2019); the packages are comparators only |
| scDblFinder 1.22.0 | GPL-3 + file LICENSE | black-box comparator only; no algorithm source inspected, copied or translated; native strategy derived from the paper, public API and returned data |
| SCEPTRE source | GPL-3 | not used; perturbation testing comes from RapidGLM |
| perturb-resample (evaluated resampling candidate) | **no LICENSE file in the repository** | Its `NOTICE.md` says the resampling kernel implements documented formulas separately (Boost, OpenSSL), while `R/sceptre_workspace.cpp` and builds using `cpp/include/resample/sceptre_fast.hpp` are GPL-3 derivatives. Without a licence file even the kernel (`cpp/include/resample/sampler.hpp`, `sceptre_layout.hpp`) has no stated terms. Not used: perturbation testing uses RapidGLM (MIT). |
| SnapATAC2 | MIT | comparator; its source was read for metric definitions (TSSe, tile counting) to make the G1 comparisons like for like; no code copied. Since 2026-10-13 its ATAC chain is also reproduced as library code: see the table above |
| MACS3 3.0.4 | BSD-3-Clause | called by SnapATAC2's `tl.macs3` in the Python reference chain; comparator for the peak calls (the caller linked is RapidMACS). Read in its installed source, to describe what SnapATAC2's call computes and to explain a difference: `PeakIO.filter_fc` (the inclusive lower bound), the call without a control in `PeakDetect`, the sub-peak summit code of `CallPeakUnit` and `SignalProcessing.maxima` (the rounding of the smoothed slope); no code copied or written from it |
| natsort 8.4.0, pyfaidx 0.7.2.2, the `kdtree` Rust crate, scipy's special and distribution functions (`digamma`, `gammaln`, `betaln`, `ndtr`, `chdtrc`, `hypergeom.cdf`) | MIT; BSD-3-Clause; MIT OR Apache-2.0; BSD-3-Clause (with the Boost Software License for the parts scipy takes from Boost.Math) | called by SnapATAC2, scikit-learn or scipy in the steps after the ATAC chain (the order of group names, the sequences of regions, the neighbour search, the mixture's lower bound and the tail probabilities). Used through their interfaces only; no source read. The library's counterparts (`natural_order`, the exact search of `snapatac2::knn`, `sklearn::digamma`, the C library's `lgamma` and `erfc`, `hypergeom_cdf`) were written from the documented definitions and checked against the packages' values |
| Cell Ranger ATAC/ARC peak caller | proprietary (10x licence) | not reproduced (author decision) |

## Phase 5/6 method references

The chromVAR 1.30.1 and Seurat 5.3.0 implementations were consulted for the
motif-deviation, Mixscape, module-score and cell-cycle procedures. Both are MIT
licensed. The native C++ implementation has no R runtime dependency. The copyright
and permission notices are retained in
[`licenses/chromVAR-Seurat-MIT.txt`](licenses/chromVAR-Seurat-MIT.txt).
The bundled human cell-cycle sets were exported from Seurat 5.3.0's
`cc.genes.updated.2019`.

## Motif matrices (CC BY 4.0)

The executable embeds matrices from JASPAR 2026 CORE, vertebrates, non-redundant, by the JASPAR
consortium (*JASPAR 2026: expansion of transcription factor binding profiles and integration of
deep learning models*, Nucleic Acids Research; https://jaspar.elixir.no/). They are licensed under
Creative Commons Attribution 4.0 International, https://creativecommons.org/licenses/by/4.0/.
Changes made:

- `jaspar2026`, the release as downloaded: none; the file is renamed.
- `jaspar2026-untrimmed`, the default: 665 of the 1,019 profiles are replaced by their immediately
  previous numbered version, where that version is longer and holds identical counts for every
  core column; newlines between profiles are normalized.
- The separate HIC2 profile MA0738.1 (from JASPAR, CC BY 4.0): none.

The full record is `data/motifs/README.md` in the source repository.

motifmatchr and its R dependencies are isolated validation tools, never linked.
MOODS 1.9.4.1 (commit 568b8fc), the scanner behind motifmatchr, is dual-licensed
under GPL version 3 and the Biopython License and is used here under the Biopython
License. Its threshold and boundary rules are implemented in `src/motif_moods.cpp`
for `--motif-scoring moods`. No MOODS file is included; the copyright and permission
notices are in [`licenses/MOODS-Biopython.txt`](licenses/MOODS-Biopython.txt).
Signac 1.15.0 (MIT) was also consulted for the opt-in serial LinkPeaks procedure;
its notice is in [`licenses/Signac-MIT.txt`](licenses/Signac-MIT.txt). The chromVAR
background draw uses its MIT procedure. Weighted sampling and density were
established through public R calls, without R implementation source. The fixed
singleton density kernels are numerical output of R 4.5.0, exported by the
script under `validation/regulatory_same_seed/`; the binary has no R dependency.
This source consultation is limited to the above MIT method references; the
scDblFinder source boundary and doublet defaults are unchanged.

The DoubletFinder reference supplement also installs fields 17.3 (GPL >= 2),
used only as a black-box R comparator dependency. No fields source is read or
linked. KernSmooth 2.23-26 declares Unlimited; its public normal-kernel bandwidth
and binning procedure were consulted for the independent C++ sweep statistic.
The R stats loess and R irlba implementations remain black boxes; the native
one-dimensional interpolated regression is checked against returned R fits.

## Apache License, Version 2.0

The text below is the `LICENSE` file of Annoy at v1.17.3
(`licenses/removed-annoy-1.17.3/LICENSE`). hnswlib, XGBoost and PCG (used under this licence) are
under the same licence; the copies of the first two are in `licenses/removed-hnswlib-0.9.0/LICENSE`
and `third_party/xgboost/`.

```

                                 Apache License
                           Version 2.0, January 2004
                        http://www.apache.org/licenses/

   TERMS AND CONDITIONS FOR USE, REPRODUCTION, AND DISTRIBUTION

   1. Definitions.

      "License" shall mean the terms and conditions for use, reproduction,
      and distribution as defined by Sections 1 through 9 of this document.

      "Licensor" shall mean the copyright owner or entity authorized by
      the copyright owner that is granting the License.

      "Legal Entity" shall mean the union of the acting entity and all
      other entities that control, are controlled by, or are under common
      control with that entity. For the purposes of this definition,
      "control" means (i) the power, direct or indirect, to cause the
      direction or management of such entity, whether by contract or
      otherwise, or (ii) ownership of fifty percent (50%) or more of the
      outstanding shares, or (iii) beneficial ownership of such entity.

      "You" (or "Your") shall mean an individual or Legal Entity
      exercising permissions granted by this License.

      "Source" form shall mean the preferred form for making modifications,
      including but not limited to software source code, documentation
      source, and configuration files.

      "Object" form shall mean any form resulting from mechanical
      transformation or translation of a Source form, including but
      not limited to compiled object code, generated documentation,
      and conversions to other media types.

      "Work" shall mean the work of authorship, whether in Source or
      Object form, made available under the License, as indicated by a
      copyright notice that is included in or attached to the work
      (an example is provided in the Appendix below).

      "Derivative Works" shall mean any work, whether in Source or Object
      form, that is based on (or derived from) the Work and for which the
      editorial revisions, annotations, elaborations, or other modifications
      represent, as a whole, an original work of authorship. For the purposes
      of this License, Derivative Works shall not include works that remain
      separable from, or merely link (or bind by name) to the interfaces of,
      the Work and Derivative Works thereof.

      "Contribution" shall mean any work of authorship, including
      the original version of the Work and any modifications or additions
      to that Work or Derivative Works thereof, that is intentionally
      submitted to Licensor for inclusion in the Work by the copyright owner
      or by an individual or Legal Entity authorized to submit on behalf of
      the copyright owner. For the purposes of this definition, "submitted"
      means any form of electronic, verbal, or written communication sent
      to the Licensor or its representatives, including but not limited to
      communication on electronic mailing lists, source code control systems,
      and issue tracking systems that are managed by, or on behalf of, the
      Licensor for the purpose of discussing and improving the Work, but
      excluding communication that is conspicuously marked or otherwise
      designated in writing by the copyright owner as "Not a Contribution."

      "Contributor" shall mean Licensor and any individual or Legal Entity
      on behalf of whom a Contribution has been received by Licensor and
      subsequently incorporated within the Work.

   2. Grant of Copyright License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      copyright license to reproduce, prepare Derivative Works of,
      publicly display, publicly perform, sublicense, and distribute the
      Work and such Derivative Works in Source or Object form.

   3. Grant of Patent License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      (except as stated in this section) patent license to make, have made,
      use, offer to sell, sell, import, and otherwise transfer the Work,
      where such license applies only to those patent claims licensable
      by such Contributor that are necessarily infringed by their
      Contribution(s) alone or by combination of their Contribution(s)
      with the Work to which such Contribution(s) was submitted. If You
      institute patent litigation against any entity (including a
      cross-claim or counterclaim in a lawsuit) alleging that the Work
      or a Contribution incorporated within the Work constitutes direct
      or contributory patent infringement, then any patent licenses
      granted to You under this License for that Work shall terminate
      as of the date such litigation is filed.

   4. Redistribution. You may reproduce and distribute copies of the
      Work or Derivative Works thereof in any medium, with or without
      modifications, and in Source or Object form, provided that You
      meet the following conditions:

      (a) You must give any other recipients of the Work or
          Derivative Works a copy of this License; and

      (b) You must cause any modified files to carry prominent notices
          stating that You changed the files; and

      (c) You must retain, in the Source form of any Derivative Works
          that You distribute, all copyright, patent, trademark, and
          attribution notices from the Source form of the Work,
          excluding those notices that do not pertain to any part of
          the Derivative Works; and

      (d) If the Work includes a "NOTICE" text file as part of its
          distribution, then any Derivative Works that You distribute must
          include a readable copy of the attribution notices contained
          within such NOTICE file, excluding those notices that do not
          pertain to any part of the Derivative Works, in at least one
          of the following places: within a NOTICE text file distributed
          as part of the Derivative Works; within the Source form or
          documentation, if provided along with the Derivative Works; or,
          within a display generated by the Derivative Works, if and
          wherever such third-party notices normally appear. The contents
          of the NOTICE file are for informational purposes only and
          do not modify the License. You may add Your own attribution
          notices within Derivative Works that You distribute, alongside
          or as an addendum to the NOTICE text from the Work, provided
          that such additional attribution notices cannot be construed
          as modifying the License.

      You may add Your own copyright statement to Your modifications and
      may provide additional or different license terms and conditions
      for use, reproduction, or distribution of Your modifications, or
      for any such Derivative Works as a whole, provided Your use,
      reproduction, and distribution of the Work otherwise complies with
      the conditions stated in this License.

   5. Submission of Contributions. Unless You explicitly state otherwise,
      any Contribution intentionally submitted for inclusion in the Work
      by You to the Licensor shall be under the terms and conditions of
      this License, without any additional terms or conditions.
      Notwithstanding the above, nothing herein shall supersede or modify
      the terms of any separate license agreement you may have executed
      with Licensor regarding such Contributions.

   6. Trademarks. This License does not grant permission to use the trade
      names, trademarks, service marks, or product names of the Licensor,
      except as required for reasonable and customary use in describing the
      origin of the Work and reproducing the content of the NOTICE file.

   7. Disclaimer of Warranty. Unless required by applicable law or
      agreed to in writing, Licensor provides the Work (and each
      Contributor provides its Contributions) on an "AS IS" BASIS,
      WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
      implied, including, without limitation, any warranties or conditions
      of TITLE, NON-INFRINGEMENT, MERCHANTABILITY, or FITNESS FOR A
      PARTICULAR PURPOSE. You are solely responsible for determining the
      appropriateness of using or redistributing the Work and assume any
      risks associated with Your exercise of permissions under this License.

   8. Limitation of Liability. In no event and under no legal theory,
      whether in tort (including negligence), contract, or otherwise,
      unless required by applicable law (such as deliberate and grossly
      negligent acts) or agreed to in writing, shall any Contributor be
      liable to You for damages, including any direct, indirect, special,
      incidental, or consequential damages of any character arising as a
      result of this License or out of the use or inability to use the
      Work (including but not limited to damages for loss of goodwill,
      work stoppage, computer failure or malfunction, or any and all
      other commercial damages or losses), even if such Contributor
      has been advised of the possibility of such damages.

   9. Accepting Warranty or Additional Liability. While redistributing
      the Work or Derivative Works thereof, You may choose to offer,
      and charge a fee for, acceptance of support, warranty, indemnity,
      or other liability obligations and/or rights consistent with this
      License. However, in accepting such obligations, You may act only
      on Your own behalf and on Your sole responsibility, not on behalf
      of any other Contributor, and only if You agree to indemnify,
      defend, and hold each Contributor harmless for any liability
      incurred by, or claims asserted against, such Contributor by reason
      of your accepting any such warranty or additional liability.

   END OF TERMS AND CONDITIONS

   APPENDIX: How to apply the Apache License to your work.

      To apply the Apache License to your work, attach the following
      boilerplate notice, with the fields enclosed by brackets "[]"
      replaced with your own identifying information. (Don't include
      the brackets!)  The text should be enclosed in the appropriate
      comment syntax for the file format. We also recommend that a
      file or class name and description of purpose be included on the
      same "printed page" as the copyright notice for easier
      identification within third-party archives.

   Copyright 2021 (c) Spotify and its affiliates.

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.
```
