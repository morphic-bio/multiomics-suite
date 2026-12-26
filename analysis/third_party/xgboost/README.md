# Native XGBoost dependency

XGBoost 1.7.6, https://github.com/dmlc/xgboost, revision
`36eb41c960483c8b52b44082663c99e6a0de440a`. Its source remains in the external
checkout pinned by `compatibility_manifest.json`; CMake builds the CPU-only static
library directly from that source. No R/Python bindings are built or linked.

Licence: Apache-2.0 (`LICENSE`). dmlc-core is pinned by the parent gitlink at
`81db539486ce6525b31b971545edffee2754aced` (`DMLC_LICENSE`, Apache-2.0).
The CPU rabit support is BSD-3-Clause (`RABIT_LICENSE`). CUDA-only cub/gputreeshap
submodules are not compiled. Retain these notices with distributed binaries.

The initial pin deliberately uses the 1.7 native engine series, corresponding
to the production R comparator's XGBoost generation, not the latest release.
The independent doublet implementation lives in `src/doublets_iterative.cpp`;
it contains no translated or copied scDblFinder implementation.
