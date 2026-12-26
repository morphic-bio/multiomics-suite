#!/usr/bin/env bash
set -uo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
STAR_SUITE_DIR="${STAR_SUITE_DIR:-/data/STAR-suite}"
CHROMAP_SUITE_DIR="${CHROMAP_SUITE_DIR:-/data/Chromap-suite}"
MORPHIC_RECIPES_DIR="${MORPHIC_RECIPES_DIR:-/data/morphic-recipes}"
ARTIFACT_ROOT="${MULTIOMICS_MATRIX_ARTIFACT_ROOT:-${ROOT_DIR}/artifacts/cross_suite_mcp_recipe_matrix}"
RUN_ID="${MULTIOMICS_MATRIX_RUN_ID:-$(date -u +%Y%m%dT%H%M%SZ)}"
OUT_DIR="${ARTIFACT_ROOT}/${RUN_ID}"
RESULTS_TSV="${OUT_DIR}/results.tsv"
SUMMARY_TXT="${OUT_DIR}/SUMMARY.txt"

mkdir -p "${OUT_DIR}"
printf 'case\trepo\tstatus\texit_code\tlog\n' > "${RESULTS_TSV}"

run_case() {
  local case_id="$1"
  local repo="$2"
  shift 2
  local log="${OUT_DIR}/${case_id}.log"
  local status="PASS"
  local rc=0

  echo "== ${case_id} (${repo}) =="
  if [[ ! -d "${repo}" ]]; then
    status="SKIP"
    rc=0
    echo "missing repo: ${repo}" > "${log}"
  else
    (
      cd "${repo}" || exit 99
      "$@"
    ) > "${log}" 2>&1
    rc=$?
    if [[ "${rc}" -ne 0 ]]; then
      status="FAIL"
    fi
  fi

  printf '%s\t%s\t%s\t%s\t%s\n' "${case_id}" "${repo}" "${status}" "${rc}" "${log}" >> "${RESULTS_TSV}"
  tail -20 "${log}" | sed 's/^/  /'
  echo
  return 0
}

has_failures() {
  awk -F'\t' 'NR > 1 && $3 == "FAIL" { found=1 } END { exit found ? 0 : 1 }' "${RESULTS_TSV}"
}

write_summary() {
  {
    printf 'run_id=%s\n' "${RUN_ID}"
    printf 'date_utc=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    printf 'star_suite_dir=%s\n' "${STAR_SUITE_DIR}"
    printf 'chromap_suite_dir=%s\n' "${CHROMAP_SUITE_DIR}"
    printf 'morphic_recipes_dir=%s\n' "${MORPHIC_RECIPES_DIR}"
    printf 'results=%s\n' "${RESULTS_TSV}"
    printf '\n'
    column -t -s $'\t' "${RESULTS_TSV}" 2>/dev/null || cat "${RESULTS_TSV}"
  } > "${SUMMARY_TXT}"
}

run_case "star_mcp_launchpad_workflows" "${STAR_SUITE_DIR}" \
  python3 -m pytest \
    mcp_server/tests/test_workflow_discovery.py \
    mcp_server/tests/test_workflow_render.py \
    mcp_server/tests/test_launchpad.py \
    -q

run_case "chromap_mcp_launchpad_recipes" "${CHROMAP_SUITE_DIR}" \
  python3 -m pytest \
    mcp_server/tests/test_recipe_registry.py \
    mcp_server/tests/test_chromap_workflows.py \
    mcp_server/tests/test_launchpad_chromap.py \
    -q

run_case "multiomics_recipe_dryruns" "${ROOT_DIR}" \
  env PYTHONPATH=. python3 -m pytest tests/test_downsample_smoke_recipes.py -q

run_case "multiomics_mcp_launchpad_aggregator" "${ROOT_DIR}" \
  env PYTHONPATH=. python3 -m pytest \
    tests/test_multiomics_mcp_aggregator.py \
    tests/test_launchpad_structure_sync.py \
    -q

run_case "multiomics_biological_report_recipes" "${ROOT_DIR}" \
  env PYTHONPATH=. python3 -m pytest tests/test_multiomics_biological_report_recipes.py -q

run_case "morphic_recipe_catalog_render" "${MORPHIC_RECIPES_DIR}" \
  python3 "${ROOT_DIR}/scripts/check_morphic_recipe_catalog_consistency.py" \
    --recipes-dir "${MORPHIC_RECIPES_DIR}"

run_case "morphic_agent_protocol_sync" "${MORPHIC_RECIPES_DIR}" \
  python3 tests/check_agent_protocol_sync.py

if ! has_failures; then
  run_case "launchpad_visual_recipe_forms" "${ROOT_DIR}" \
    python3 scripts/launchpad_visual_form_smoke.py \
      --star-suite-dir "${STAR_SUITE_DIR}" \
      --chromap-suite-dir "${CHROMAP_SUITE_DIR}" \
      --output-dir "${OUT_DIR}/launchpad_visual"
else
  echo "Skipping Launchpad visual form tests because an earlier matrix case failed."
fi

write_summary

if has_failures; then
  echo "Cross-suite MCP/recipe matrix FAILED: ${SUMMARY_TXT}" >&2
  exit 1
fi

echo "Cross-suite MCP/recipe matrix passed: ${SUMMARY_TXT}"
