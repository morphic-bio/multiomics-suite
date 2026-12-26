# Seurat modularity optimizer

`ModularityOptimizer.h` and `ModularityOptimizer.cpp` are from Seurat 5.3.0,
tag commit `9938d61b484bfc7203cda1bde0e0a8d3540d038b`. The package declares
`MIT + file LICENSE`; its license file identifies the 2021 Seurat authors.
The files are unchanged from that release. The complete MIT notice is beside them.

Only DoubletFinder's homotypic-annotation path uses this implementation.
The adapter in `src/doubletfinder_seurat.cpp` constructs its SNN input and
uses Seurat's defaults of ten starts and ten iterations. Other native
clustering methods are unchanged.
