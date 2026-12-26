#!/usr/bin/env bash
set -euo pipefail

TIMESTAMP="$(date -u +%Y%m%dT%H%MZ)"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
R_SCRIPT="${REPO_ROOT}/scripts/hiv_dogma_paper_downstream_macs3.R"

DOCKER_IMAGE="${HIV_DOGMA_PAPER_DOWNSTREAM_DOCKER_IMAGE:-}"
CR5_MEX="${HIV_DOGMA_CR5_MEX:-}"
ARC_OUTS="${HIV_DOGMA_ARC_OUTS:-/data/hiv_dogma_gse239916/arc201_benchmark/arc201_yw8_20260615T0712Z/arc201_yw8_full/outs}"
ARC_FRAGMENTS="${HIV_DOGMA_ARC_FRAGMENTS:-${ARC_OUTS}/atac_fragments.tsv.gz}"
ARC_PEAKS="${HIV_DOGMA_ARC_PEAKS:-${ARC_OUTS}/atac_peaks.bed}"
ARC_METRICS="${HIV_DOGMA_ARC_METRICS:-${ARC_OUTS}/per_barcode_metrics.csv}"
OUTPUT_ROOT="${HIV_DOGMA_PAPER_DOWNSTREAM_ROOT:-/data/hiv_dogma_gse239916/paper_baseline_downstream/downstream_${TIMESTAMP}}"
MACS3_BIN="${MACS3_BIN:-macs3}"
SAMPLE_ID="${HIV_DOGMA_SAMPLE_ID:-YW8}"
CELLTYPE_TSV="${HIV_DOGMA_CELLTYPE_TSV:-}"
GROUP_BY_COLUMN="${HIV_DOGMA_GROUP_BY_COLUMN:-macs_group}"
VALIDATE_FRAGMENTS="${HIV_DOGMA_VALIDATE_FRAGMENTS:-TRUE}"
ATAC_MIN_FRAGMENTS="${HIV_DOGMA_ATAC_MIN_FRAGMENTS:-500}"
ATAC_MAX_FRAGMENTS="${HIV_DOGMA_ATAC_MAX_FRAGMENTS:-100000}"
SKIP_CALLPEAKS="0"
SKIP_DSB="0"
DRY_RUN="0"

usage() {
  cat <<'EOF'
Usage:
  run_hiv_dogma_paper_downstream_macs3_baseline.sh --cr5-mex DIR [options]

Runs the paper-style DOGMA-HIV downstream baseline after the Cell Ranger 5
feature-barcode run:

  CR5 GEX+ADT/HTO MEX -> Seurat MULTIseqDemux/RNA QC
  -> ARC fragments projected to CR5 cells with Signac FeatureMatrix
  -> Signac CallPeaks through MACS3
  -> MACS3-peak FeatureMatrix

HIV DNA/RNA assignment tables are intentionally excluded from this script.

Options:
  --cr5-mex DIR              CR5 filtered_feature_bc_matrix directory
  --docker-image IMAGE       Run the R/MACS3 downstream stage in this image
  --arc-fragments PATH       ARC atac_fragments.tsv.gz
  --arc-peaks PATH           ARC atac_peaks.bed
  --arc-metrics PATH         ARC per_barcode_metrics.csv
  --output-root PATH         Fresh downstream output directory
  --macs3-bin PATH           MACS3 executable [macs3]
  --sample-id ID             Sample label [YW8]
  --celltype-tsv PATH        Optional barcode/group table for paper-like grouping
  --group-by-column COL      Metadata column passed to Signac CallPeaks [macs_group]
  --validate-fragments BOOL  Signac CreateFragmentObject validation [TRUE]
  --atac-min-fragments N     Available ARC fragment-count gate, exclusive [500]
  --atac-max-fragments N     Available ARC fragment-count gate, exclusive [100000]
  --skip-callpeaks           Stop after ARC-peak FeatureMatrix/assembly
  --skip-dsb                 Skip DSB probe-normalization attempt
  --dry-run                  Write manifests and print the command without running
  --help                     Show this help
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --cr5-mex) CR5_MEX="$2"; shift 2 ;;
    --docker-image) DOCKER_IMAGE="$2"; shift 2 ;;
    --arc-fragments) ARC_FRAGMENTS="$2"; shift 2 ;;
    --arc-peaks) ARC_PEAKS="$2"; shift 2 ;;
    --arc-metrics) ARC_METRICS="$2"; shift 2 ;;
    --output-root) OUTPUT_ROOT="$2"; shift 2 ;;
    --macs3-bin) MACS3_BIN="$2"; shift 2 ;;
    --sample-id) SAMPLE_ID="$2"; shift 2 ;;
    --celltype-tsv) CELLTYPE_TSV="$2"; shift 2 ;;
    --group-by-column) GROUP_BY_COLUMN="$2"; shift 2 ;;
    --validate-fragments) VALIDATE_FRAGMENTS="$2"; shift 2 ;;
    --atac-min-fragments) ATAC_MIN_FRAGMENTS="$2"; shift 2 ;;
    --atac-max-fragments) ATAC_MAX_FRAGMENTS="$2"; shift 2 ;;
    --skip-callpeaks) SKIP_CALLPEAKS="1"; shift ;;
    --skip-dsb) SKIP_DSB="1"; shift ;;
    --dry-run) DRY_RUN="1"; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unknown argument $1" >&2; usage >&2; exit 1 ;;
  esac
done

[[ -n "${CR5_MEX}" ]] || { echo "ERROR: --cr5-mex is required" >&2; usage >&2; exit 1; }

CR5_MEX="$(realpath "${CR5_MEX}")"
ARC_FRAGMENTS="$(realpath "${ARC_FRAGMENTS}")"
ARC_PEAKS="$(realpath "${ARC_PEAKS}")"
ARC_METRICS="$(realpath "${ARC_METRICS}")"
OUTPUT_ROOT="$(realpath -m "${OUTPUT_ROOT}")"
LOG_DIR="${OUTPUT_ROOT}/logs"
CMD_TXT="${OUTPUT_ROOT}/paper_downstream_macs3_command.txt"

for required in "${R_SCRIPT}" "${CR5_MEX}" "${ARC_FRAGMENTS}" "${ARC_PEAKS}" "${ARC_METRICS}"; do
  [[ -e "${required}" ]] || { echo "ERROR: missing required input ${required}" >&2; exit 1; }
done
RUN_MODE="local"
DOCKER_IMAGE_ID=""
MACS3_VERSION=""
if [[ -n "${DOCKER_IMAGE}" ]]; then
  RUN_MODE="docker"
  command -v docker >/dev/null 2>&1 || { echo "ERROR: docker is required for --docker-image" >&2; exit 1; }
  if docker image inspect "${DOCKER_IMAGE}" >/dev/null 2>&1; then
    DOCKER_IMAGE_ID="$(docker image inspect "${DOCKER_IMAGE}" --format '{{.Id}}')"
    MACS3_VERSION="$(docker run --rm "${DOCKER_IMAGE}" "${MACS3_BIN}" --version 2>/dev/null || true)"
  elif [[ "${DRY_RUN}" != "1" ]]; then
    echo "ERROR: Docker image is not present locally: ${DOCKER_IMAGE}" >&2
    exit 1
  fi
else
  command -v Rscript >/dev/null 2>&1 || { echo "ERROR: Rscript is required" >&2; exit 1; }
  if [[ "${SKIP_CALLPEAKS}" != "1" ]]; then
    command -v "${MACS3_BIN}" >/dev/null 2>&1 || { echo "ERROR: MACS3 executable not found: ${MACS3_BIN}" >&2; exit 1; }
  fi
  MACS3_VERSION="$("${MACS3_BIN}" --version 2>/dev/null || true)"
fi
if [[ -n "${CELLTYPE_TSV}" ]]; then
  CELLTYPE_TSV="$(realpath "${CELLTYPE_TSV}")"
  [[ -e "${CELLTYPE_TSV}" ]] || { echo "ERROR: missing celltype TSV ${CELLTYPE_TSV}" >&2; exit 1; }
fi

mkdir -p "${LOG_DIR}"

R_ARGS=(
  "${R_SCRIPT}"
  --cr5-mex
  "${CR5_MEX}"
  --arc-fragments
  "${ARC_FRAGMENTS}"
  --arc-peaks
  "${ARC_PEAKS}"
  --arc-metrics
  "${ARC_METRICS}"
  --output-dir
  "${OUTPUT_ROOT}"
  --macs3-bin
  "${MACS3_BIN}"
  --sample-id
  "${SAMPLE_ID}"
  --group-by-column
  "${GROUP_BY_COLUMN}"
  --validate-fragments
  "${VALIDATE_FRAGMENTS}"
  --atac-min-fragments
  "${ATAC_MIN_FRAGMENTS}"
  --atac-max-fragments
  "${ATAC_MAX_FRAGMENTS}"
)

if [[ -n "${CELLTYPE_TSV}" ]]; then
  R_ARGS+=(--celltype-tsv "${CELLTYPE_TSV}")
fi
if [[ "${SKIP_CALLPEAKS}" == "1" ]]; then
  R_ARGS+=(--skip-callpeaks)
fi
if [[ "${SKIP_DSB}" == "1" ]]; then
  R_ARGS+=(--skip-dsb)
fi

if [[ "${RUN_MODE}" == "docker" ]]; then
  CMD=(
    docker
    run
    --rm
    -v
    /data:/data
    -v
    /tmp:/tmp
    -v
    /data:/data
    -w
    "${REPO_ROOT}"
    "${DOCKER_IMAGE}"
    Rscript
    "${R_ARGS[@]}"
  )
else
  CMD=(
    Rscript
    "${R_ARGS[@]}"
  )
fi

{
  printf 'date_utc=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  printf 'run_mode=%s\n' "${RUN_MODE}"
  printf 'docker_image=%s\n' "${DOCKER_IMAGE}"
  printf 'docker_image_id=%s\n' "${DOCKER_IMAGE_ID}"
  printf 'cr5_mex=%s\n' "${CR5_MEX}"
  printf 'arc_fragments=%s\n' "${ARC_FRAGMENTS}"
  printf 'arc_peaks=%s\n' "${ARC_PEAKS}"
  printf 'arc_metrics=%s\n' "${ARC_METRICS}"
  printf 'output_root=%s\n' "${OUTPUT_ROOT}"
  printf 'macs3_bin=%s\n' "${MACS3_BIN}"
  printf 'macs3_version=%s\n' "${MACS3_VERSION}"
  printf 'sample_id=%s\n' "${SAMPLE_ID}"
  printf 'celltype_tsv=%s\n' "${CELLTYPE_TSV:-}"
  printf 'group_by_column=%s\n' "${GROUP_BY_COLUMN}"
  printf 'validate_fragments=%s\n' "${VALIDATE_FRAGMENTS}"
  printf 'atac_min_fragments=%s\n' "${ATAC_MIN_FRAGMENTS}"
  printf 'atac_max_fragments=%s\n' "${ATAC_MAX_FRAGMENTS}"
  printf 'skip_callpeaks=%s\n' "${SKIP_CALLPEAKS}"
  printf 'skip_dsb=%s\n' "${SKIP_DSB}"
  printf 'dry_run=%s\n' "${DRY_RUN}"
  printf 'scope=paper-style downstream assembly through MACS3, excluding HIV DNA/RNA assignment table import\n'
} > "${OUTPUT_ROOT}/RUN_RECORD.txt"

printf '%q ' "${CMD[@]}" > "${CMD_TXT}"
printf '\n' >> "${CMD_TXT}"

echo "Command: $(cat "${CMD_TXT}")"
echo "Output root: ${OUTPUT_ROOT}"

if [[ "${DRY_RUN}" == "1" ]]; then
  exit 0
fi

/usr/bin/time -v -o "${LOG_DIR}/time_paper_downstream_macs3.log" "${CMD[@]}" 2>&1 | tee "${LOG_DIR}/paper_downstream_macs3_stdout.log"
