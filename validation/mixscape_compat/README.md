# Reference values of `perturbation --mixscape-compat seurat5`

`export_mixtools_reference.R OUT.hpp` (mixtools 2.0.0, R 4.5.0) writes
`analysis/tests/unit/mixscape_em_fixture.hpp`: the two-component fit that Seurat's
`RunMixscape` gets from `mixtools::normalmixEM` on constructed projections (200 control values
and 80 target values given by formulas the unit test repeats), for a target that separates and
one that barely does, each with an iteration cap of 60 and of 5,000: whether the fit met its
tolerance, the number of iterations, the proportion, mean and standard deviation of the
perturbed component, the log-likelihood, and the first three log-likelihoods.

`normalmixEM` is called as `RunMixscape` calls it, by its documented arguments, after
`set.seed(1)` and with no mixing proportions; only what it returns is read. The script also
checks that the same call given the proportions `runif(2) / sum(runif(2))` drawn after
`set.seed(1)` returns the same fit, which is the start in effect in `RunMixscape`
(SeuratObject's `WhichCells`, called before each fit, calls `set.seed(1)`).

## Mixscape and its LDA on constructed data

`analysis/tests/python/test_mixscape_compat.py` compares the perturbation stage under
`--mixscape-compat seurat5` with Seurat on constructed data. The reference files in
`analysis/tests/python/mixscape_compat/` are written here:

1. `make_counts.py DIR` writes `counts.tsv`, `labels.tsv` and `embedding.tsv`: 500 cells (180
   controls, targets A, B and C), 150 genes; 90 cells of A and 75 of B respond, C does not. The
   test builds the same matrices with the same generator.
2. `export_seurat_reference.R DIR 2` (Seurat 5.3.0, mixtools 2.0.0, irlba 2.3.5.1, R 4.5.0) calls
   `CalcPerturbSig`, `RunMixscape`, `PrepLDA` and `RunLDA` as the reference chain calls them, with
   seed 2, and writes `seurat_mixscape.tsv` (class and posterior probability of every cell),
   `seurat_lda.tsv` (the LDA embedding of the perturbed cells and the controls),
   `seurat_lda_genes.tsv` (the gene set `PrepLDA` computes for each class) and `versions.txt`.

The stage gives Seurat's class for every cell, its posterior probabilities to 3.2e-7, the same
gene sets and the same LDA axes (canonical correlations within 1e-9 of 1).

The reference call gives `CalcPerturbSig` a five-column embedding and every feature. The test
passes those as single options (`--embedding X_emb --pcs 5`), which override what the value
sets (`X_pca`, 15 components, the variable genes). It also runs the value alone on an object
that holds `X_pca` (the five columns and ten columns of zeros, which leave every distance as
it is) and marks 40 variable genes: the classes and probabilities are the reference's again,
and the signature object holds the 40 genes in the order of their rank, then the Mixscape
genes outside them. That Seurat's signature assay holds the variable features followed by
the Mixscape genes outside them, and that the classes do not depend on it, was checked on the
reference chain's objects at the package defaults (`analysis/METHODS.md`), not on these
constructed data.

