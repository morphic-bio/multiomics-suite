# Bundled motif reference

The default collection is the same-core untrimmed variant described below
(`--motif-collection jaspar2026-untrimmed`, author decision of 29 September 2026). The
unmodified release described first remains available as `--motif-collection jaspar2026`.
`multiomics-analyze regulatory` verifies the SHA-256 of whichever bundled file it loads
against the pins below and refuses a file that differs.

- Collection: JASPAR 2026 CORE, vertebrates, non-redundant.
- Profiles: 1,019 (including HIC2 MA0738.2).
- Download: https://jaspar.elixir.no/download/data/2026/CORE/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt
- Retrieved: 2026-09-27.
- SHA-256: `4005b5449ba07d9b58495f51143186e7e3959efd0ad670770fbddf57bf941e8f`.
- Attribution: JASPAR consortium, *JASPAR 2026: expansion of transcription factor binding
  profiles and integration of deep learning models*, Nucleic Acids Research; project and
  publication links at https://jaspar.elixir.no/.
- Licence: Creative Commons Attribution 4.0 International,
  https://creativecommons.org/licenses/by/4.0/ (JASPAR licence statement at
  https://jaspar.elixir.no/).
- Changes: none; the downloaded batch JASPAR file is renamed with a `.jaspar` extension.

This is reference data, not generated biological output. Record the profile release and
matrix version IDs in analyses so that a future database update cannot silently change
the motif universe. Preparation of this asset alone does not establish the G5 gate.

## Paper-specific HIC2 reference

`JASPAR_HIC2_MA0738.1.jaspar` is the unchanged nine-base HIC2 profile used in the
CAT-ATAC JASPAR2020 reproduction, downloaded 2026-09-28 from
https://jaspar.elixir.no/api/v1/matrix/MA0738.1.jaspar (JASPAR consortium, CC BY 4.0).
SHA-256: `b09906b49282792edb052dd9d0169e9e1819fe04eafd049b6ff402d1ff1cf062`.
The newer MA0738.2 is six bases long and its minimum achievable null tail exceeds
5e-5 for the observed PBMC peak GC prior, so native strict scanning of the unmodified
release marks it unscorable. The default untrimmed collection substitutes the same
nine-base MA0738.1 for it; this standalone file remains for the paper-specific check.

## Default same-core untrimmed collection

`JASPAR2026_CORE_vertebrates_untrimmed.jaspar` replaces 665 of the 1,019
profiles with their immediate previous numbered version, only where that
version is longer and uniquely contains identical raw counts for every core
column. `JASPAR2026_untrimmed_swaps.json` records all profiles, exact byte hashes,
source URLs, exclusions and column comparisons. Build/audit script:
`validation/analysis_layer/jaspar_trimming/scripts/build_collection.py`.
The variant SHA-256 is
`cb31c69008215438ee3fe7cb0c784f310138c4671a25837a6a605fafe3507c27`.
Both the original matrices and substituted versions are attributed to the
JASPAR consortium under CC BY 4.0. The modifications are profile substitutions
only, with newline normalization between profile blocks. Distinct-core older
models are excluded. This variant is the default (`--motif-collection
jaspar2026-untrimmed`); the swap audit is required to use it, because every
substitution is reported in the motif feature metadata and the run record (current
ID, predecessor ID, flank columns added). See `analysis/METHODS.md` for what the
registered study does and does not support.
