`ResolvedSources.cmake` resolves the layer's component sources. The full interface, including
what the Multiomics builder passes, is in `docs/ANALYSIS_BUILD_INTERFACE.md`.

- Pins (commit, legacy `revision`, and `tree`) always come from `MSA_MANIFEST`.
- **Sources-lock mode**: `-DMSA_SOURCES_LOCK=<multiomics build>/sources.lock.json`
  (`lock_version` 1, written by `scripts/build_multiomics.py`). RapidMACS comes from
  `components.rapidmacs.path`, the one archive from the lock's `rapidmacs_target` file
  (`Multiomics::RapidMACS`), and HTSlib from `htslib.path` (static `libhts.a`). RapidGLM and
  XGBoost come from `analysis_components.<name>.path` when the lock has it, otherwise from
  `-DRAPIDGLM_DIR` / `-DXGBOOST_DIR`.
- **Manifest-path mode** (standalone; `MSA_SOURCES_LOCK` empty): manifest v2 `path` fields, or
  `-DRAPIDMACS_DIR`, `-DRAPIDGLM_DIR`, `-DXGBOOST_DIR`. RapidMACS is Chromap's prebuilt
  `lib/librapidmacs.a` in that checkout (`-DMSA_RAPIDMACS_LIBRARY` overrides the file).
- A parent that already created the RapidMACS target may pass its name in
  `MSA_RAPIDMACS_TARGET`. The layer never compiles RapidMACS sources.

Every checkout must be clean at its pinned commit and tree. Existing build directories
configured before 29 September 2026 need `-DMSA_SOURCES_LOCK= -DMSA_RAPIDMACS_TARGET=` once,
because both defaults changed.
