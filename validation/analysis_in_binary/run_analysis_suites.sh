#!/usr/bin/env bash
# Run the analysis layer's output-producing CTest suites (the commands of analysis/CMakeLists.txt)
# against one executable, keeping every output, so two executables can be compared with
# compare_ctest_outputs.py. For `multiomics analyze`, pass a one-line wrapper:
#   printf '#!/bin/sh\nexec /path/to/multiomics analyze "$@"\n' > multiomics-analyze
# usage: run_analysis_suites.sh EXE OUT_DIR   (PY: comparator Python with anndata/mudata)
set -uo pipefail
EXE=$(realpath "${1:?executable}"); OUT=$(realpath -m "${2:?output directory}")
PY=${PY:-/data/analysis_layer_envs/py311/bin/python}
T=$(cd "$(dirname "$0")/../../analysis/tests/python" && pwd)
DATA=$(cd "$(dirname "$0")/../../analysis/data/motifs" && pwd)
mkdir -p "$OUT"
export MSA_KEEP_TEST_OUTPUT=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} OPENBLAS_NUM_THREADS=1
fail=0
run() {  # suite script [extra]
  local suite=$1 script=$2; shift 2
  if "$PY" "$T/$script" "$EXE" "$OUT/$suite" "$@" > "$OUT/$suite.log" 2>&1; then echo "PASS $suite"
  else echo "FAIL $suite"; fail=1; fi
}
run roundtrip test_roundtrip.py
run compatibility_spec test_spec.py
run case_manifest test_phase78_runner.py
if "$PY" "$T/test_resolved_sources.py" "$T/../../cmake/ResolvedSources.cmake" > "$OUT/resolved_sources.log" 2>&1; then
  echo "PASS resolved_sources"
else
  echo "FAIL resolved_sources"; fail=1
fi
run short_motifs test_short_motifs.py
run motif_collection test_motif_collection.py "$DATA"
run regulatory_perturbation test_regulatory_perturbation.py
run regulatory_compat test_regulatory_compat.py
run mixscape_compat test_mixscape_compat.py
run effect_compat test_effect_compat.py
run qc_pipeline test_qc_pipeline.py
run peak_fragment_weight test_peak_fragment_weight.py
run peak_compat_signac test_peak_compat_signac.py
run supplied_doublets test_supplied_doublets.py
run pool_captures test_pool_captures.py
run iterative_doublets test_iterative_doublets.py
run doubletfinder test_doubletfinder.py ${PROBE_DIR:+"$PROBE_DIR/msa_doubletfinder_probe"}
run rna_compat test_rna_compat.py
run scanpy_run_compat test_scanpy_run.py
run snapatac2_run test_snapatac2_run.py
run snapatac2_later_steps test_snapatac2_later_steps.py
run atac_compat test_atac_compat.py
run qc_compat test_qc_compat.py
run protein_compat test_protein_compat.py
run atac_markers test_atac_markers.py
run marker_compat test_marker_compat.py
run differential_pipeline test_differential.py
run association_stage test_association.py
run association_promoters test_association_promoters.py
# These suites also exercise a test probe linked against the same analysis archive.
# PROBE_DIR names the directory holding those probes; the CLI calls use EXE above.
if [[ -n ${PROBE_DIR:-} ]]; then
  for suite in scrublet_compat graph_cluster_compat scanpy_leiden_run; do
    probe=msa_scrublet_probe
    [[ $suite == graph_cluster_compat || $suite == scanpy_leiden_run ]] && probe=msa_graph_compat_probe
    if "$PY" "$T/test_$suite.py" "$EXE" "$PROBE_DIR/$probe" "$OUT/$suite" > "$OUT/$suite.log" 2>&1; then
      echo "PASS $suite"
    else echo "FAIL $suite"; fail=1; fi
  done
  for suite in scanpy_compat snapatac2_compat snapatac2_steps; do
    if "$PY" "$T/test_$suite.py" "$PROBE_DIR/msa_${suite}_probe" "$OUT/$suite" > "$OUT/$suite.log" 2>&1; then
      echo "PASS $suite"
    else
      echo "FAIL $suite"; fail=1
    fi
  done
else
  echo "FAIL required probes unavailable: scrublet_compat graph_cluster_compat scanpy_leiden_run scanpy_compat snapatac2_compat snapatac2_steps (set PROBE_DIR)"
  fail=1
fi
exit $fail
