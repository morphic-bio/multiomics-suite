# Multiomics Suite 1.2.1

Multiomics Suite 1.2.0 with RapidGLM 1.9.4 in place of 1.9.3. The other components are the same:
STAR Suite 1.15.0, Chromap Suite commit `0cdd390` and RapidMACS 1.3.1.
`compatibility_manifest.json` has the exact commits.

## Fixed

- **Association tests of the CUDA build.** When one run made several tests with different
  covariates, a later test could compute its null scores with the covariates of an earlier one,
  which changes P values. The default CPU build does not have this fault.

## Changed

- The fits of the association tests use AVX2 routines on x86-64 processors that have them. The
  results of the default build stay the same.
