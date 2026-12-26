#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

EXTRACT_MEX="${REPO_ROOT}/scripts/extract_cr_feature_type_mex.py"
DEMUX_HASH="${REPO_ROOT}/scripts/demux_hash_multiplets.py"
BUILD_MUDATA="${REPO_ROOT}/scripts/build_multiome_mudata.py"
GENERATE_QC="${REPO_ROOT}/scripts/generate_four_factor_qc.py"

STAR_RUN_DIR="${HIV_DOGMA_STAR_RUN_DIR:-/data/hiv_dogma_gse239916/star_four_arm_full/star_run_20260615_001327}"
OUTPUT_ROOT="${HIV_DOGMA_MUDATA_OUTPUT_ROOT:-/data/hiv_dogma_gse239916/star_four_arm_full/mudata}"
PROTEIN_FEATURE_REF="${HIV_DOGMA_PROTEIN_FEATURE_REF:-/data/hiv_dogma_gse239916/refs/YW8_viremic_protein_feature_ref.csv}"
STATE_FEATURE_REF="${HIV_DOGMA_STATE_FEATURE_REF:-/data/hiv_dogma_gse239916/refs/YW8_viremic_state_feature_ref.csv}"
ATAC_METRICS=""
OUTPUT_H5MU=""
QC_PREFIX=""
OUTPUT_H5MU_EXPLICIT="0"
FORCE="0"
SKIP_QC="0"
DRY_RUN="0"
DEMUX_HASH_FLAG="0"
SUBSET_TO_HASH_SINGLETS="0"

usage() {
  cat <<'EOF'
Usage:
  build_hiv_dogma_star_four_arm_mudata.sh [options]

Builds a four-modality MuData object from the existing HIV DOGMA STAR-suite
four-arm output:

  STAR filtered feature MEX: GeneFull-derived Gene Expression + Antibody Capture + Custom
  STAR ATAC peak MEX:       Chromap/MACS peak x barcode matrix

The recipe splits the STAR combined filtered MEX into RNA, protein, and HIV
state MEX inputs, then calls build_multiome_mudata.py and generate_four_factor_qc.py.
For DOGMA-HIV, the MuData RNA layer intentionally keeps the STAR GeneFull count
surface and STAR cell calls together because both are derived consistently from
the same read processing. Exonic Gene counts are a separate comparison artifact,
not the primary four-arm MuData RNA modality.

Options:
  --star-run-dir PATH          STAR four-arm run directory
  --output-root PATH           Output directory for split MEX, logs, h5mu, QC
  --output-h5mu PATH           Output .h5mu path
  --qc-prefix PATH             QC output prefix
  --protein-feature-ref PATH   ADT feature reference CSV
  --state-feature-ref PATH     HIV state feature reference CSV
  --atac-metrics PATH          ATAC metrics TSV/CSV; default: <run>/atac/atac_metrics.tsv
  --force                      Regenerate split MEX and .h5mu
  --skip-qc                    Only build the .h5mu
  --demux-hash                 Split hashtag rows and run post-MEX hash demux
  --subset-to-hash-singlets    Restrict MuData to hash singlet barcodes (requires --demux-hash)
  --dry-run                    Print resolved commands without running them
  --help                       Show this help
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --star-run-dir) STAR_RUN_DIR="$2"; shift 2 ;;
    --output-root) OUTPUT_ROOT="$2"; shift 2 ;;
    --output-h5mu) OUTPUT_H5MU="$2"; OUTPUT_H5MU_EXPLICIT="1"; shift 2 ;;
    --qc-prefix) QC_PREFIX="$2"; shift 2 ;;
    --protein-feature-ref) PROTEIN_FEATURE_REF="$2"; shift 2 ;;
    --state-feature-ref) STATE_FEATURE_REF="$2"; shift 2 ;;
    --atac-metrics) ATAC_METRICS="$2"; shift 2 ;;
    --force) FORCE="1"; shift ;;
    --skip-qc) SKIP_QC="1"; shift ;;
    --demux-hash) DEMUX_HASH_FLAG="1"; shift ;;
    --subset-to-hash-singlets) SUBSET_TO_HASH_SINGLETS="1"; shift ;;
    --dry-run) DRY_RUN="1"; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unknown argument $1" >&2; usage >&2; exit 1 ;;
  esac
done

if [[ "${SUBSET_TO_HASH_SINGLETS}" == "1" && "${DEMUX_HASH_FLAG}" != "1" ]]; then
  echo "ERROR: --subset-to-hash-singlets requires --demux-hash" >&2
  exit 1
fi

STAR_RUN_DIR="$(realpath "${STAR_RUN_DIR}")"
OUTPUT_ROOT="$(realpath -m "${OUTPUT_ROOT}")"
OUTPUT_STEM="hiv_dogma_yw8_star_four_arm"
if [[ "${DEMUX_HASH_FLAG}" == "1" ]]; then
  if [[ "${SUBSET_TO_HASH_SINGLETS}" == "1" ]]; then
    OUTPUT_STEM="${OUTPUT_STEM}_hash_singlets"
  else
    OUTPUT_STEM="${OUTPUT_STEM}_hash_demux"
  fi
fi
OUTPUT_H5MU="${OUTPUT_H5MU:-${OUTPUT_ROOT}/${OUTPUT_STEM}.h5mu}"
OUTPUT_H5MU="$(realpath -m "${OUTPUT_H5MU}")"
QC_PREFIX="${QC_PREFIX:-${OUTPUT_ROOT}/${OUTPUT_STEM}_qc}"
QC_PREFIX="$(realpath -m "${QC_PREFIX}")"
ATAC_METRICS="${ATAC_METRICS:-${STAR_RUN_DIR}/atac/atac_metrics.tsv}"

FEATURE_MEX="${STAR_RUN_DIR}/outs/filtered_feature_bc_matrix"
ATAC_MEX="${STAR_RUN_DIR}/atac/peak_mex"
SPLIT_DIR="${OUTPUT_ROOT}/split_mex"
HASH_DEMUX_DIR="${OUTPUT_ROOT}/hash_demux"
LOG_DIR="${OUTPUT_ROOT}/logs"
RNA_MEX="${SPLIT_DIR}/rna"
PROTEIN_MEX="${SPLIT_DIR}/protein"
STATE_MEX="${SPLIT_DIR}/state"
HASH_MEX=""
HASH_DEMUX_ASSIGNMENTS=""
SINGLET_BARCODES=""
METADATA_JSON="${OUTPUT_ROOT}/hiv_dogma_yw8_star_four_arm_metadata.json"

for required in \
  "${EXTRACT_MEX}" \
  "${BUILD_MUDATA}" \
  "${GENERATE_QC}" \
  "${FEATURE_MEX}/matrix.mtx.gz" \
  "${FEATURE_MEX}/features.tsv.gz" \
  "${FEATURE_MEX}/barcodes.tsv.gz" \
  "${ATAC_MEX}/matrix.mtx.gz" \
  "${ATAC_MEX}/features.tsv.gz" \
  "${ATAC_MEX}/barcodes.tsv.gz" \
  "${PROTEIN_FEATURE_REF}" \
  "${STATE_FEATURE_REF}" \
  "${ATAC_METRICS}"
do
  [[ -e "${required}" ]] || { echo "ERROR: missing required input ${required}" >&2; exit 1; }
done

if [[ "${DEMUX_HASH_FLAG}" == "1" ]]; then
  [[ -e "${DEMUX_HASH}" ]] || { echo "ERROR: missing required input ${DEMUX_HASH}" >&2; exit 1; }
  if [[ "${OUTPUT_H5MU_EXPLICIT}" == "1" && "${FORCE}" != "1" && -f "${OUTPUT_H5MU}" ]]; then
    echo "ERROR: explicit demux output already exists: ${OUTPUT_H5MU}" >&2
    echo "Pass --force to rebuild it or choose a distinct --output-h5mu." >&2
    exit 1
  fi
fi

mkdir -p "${SPLIT_DIR}" "${LOG_DIR}"

log() {
  printf '[%s] %s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$*"
}

print_cmd() {
  printf '  '
  printf '%q ' "$@"
  printf '\n'
}

run_or_print() {
  if [[ "${DRY_RUN}" == "1" ]]; then
    print_cmd "$@"
  else
    "$@"
  fi
}

extract_feature_type() {
  local feature_type="$1"
  local out_dir="$2"
  local log_name="$3"
  if [[ "${FORCE}" == "1" || ! -f "${out_dir}/matrix.mtx.gz" || ! -f "${out_dir}/features.tsv.gz" || ! -f "${out_dir}/barcodes.tsv.gz" ]]; then
    [[ "${DRY_RUN}" == "1" ]] || rm -rf "${out_dir}"
    log "Extracting ${feature_type} -> ${out_dir}"
    if [[ "${DRY_RUN}" == "1" ]]; then
      print_cmd python3 "${EXTRACT_MEX}" --input-mex-dir "${FEATURE_MEX}" --feature-type "${feature_type}" --out-dir "${out_dir}"
    else
      python3 "${EXTRACT_MEX}" \
        --input-mex-dir "${FEATURE_MEX}" \
        --feature-type "${feature_type}" \
        --out-dir "${out_dir}" | tee "${LOG_DIR}/${log_name}"
    fi
  else
    log "Reusing split MEX ${out_dir}"
  fi
}

write_metadata_json() {
  if [[ "${DRY_RUN}" == "1" ]]; then
    log "Would write ${METADATA_JSON}"
    return 0
  fi
  python3 - "${METADATA_JSON}" "${STAR_RUN_DIR}" "${FEATURE_MEX}" "${ATAC_MEX}" <<'PY'
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

out = Path(sys.argv[1])
payload = {
    "sample_id": "hiv_dogma_yw8_viremic",
    "assay_profile": "dogma_relaxed_four_factor_star_full",
    "source_star_run_dir": sys.argv[2],
    "source_feature_mex": sys.argv[3],
    "source_atac_peak_mex": sys.argv[4],
    "rna_count_surface": "STAR-suite merged filtered_feature_bc_matrix Gene Expression; GeneFull-backed for DOGMA-HIV",
    "cell_call_surface": "STAR-suite GeneFull EmptyDrops/cell-calling surface for DOGMA-HIV",
    "recipe": "recipes/build_hiv_dogma_star_four_arm_mudata.sh",
    "created_utc": datetime.now(timezone.utc).isoformat(),
}
out.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
PY
}

extract_feature_type "Gene Expression" "${RNA_MEX}" "extract_rna.log"
extract_feature_type "Custom" "${STATE_MEX}" "extract_state.log"

if [[ "${DEMUX_HASH_FLAG}" == "1" ]]; then
  if [[ "${FORCE}" == "1" || ! -f "${HASH_DEMUX_DIR}/protein/matrix.mtx.gz" ]]; then
    [[ "${DRY_RUN}" == "1" ]] || rm -rf "${HASH_DEMUX_DIR}"
    log "Running hash demux ${FEATURE_MEX} -> ${HASH_DEMUX_DIR}"
    if [[ "${DRY_RUN}" == "1" ]]; then
      print_cmd python3 "${DEMUX_HASH}" --input-mex-dir "${FEATURE_MEX}" --out-dir "${HASH_DEMUX_DIR}" --force
    else
      python3 "${DEMUX_HASH}" \
        --input-mex-dir "${FEATURE_MEX}" \
        --out-dir "${HASH_DEMUX_DIR}" \
        --force | tee "${LOG_DIR}/demux_hash.log"
    fi
  else
    log "Reusing hash demux output ${HASH_DEMUX_DIR}"
  fi
  PROTEIN_MEX="${HASH_DEMUX_DIR}/protein"
  HASH_MEX="${HASH_DEMUX_DIR}/hash"
  HASH_DEMUX_ASSIGNMENTS="${HASH_DEMUX_DIR}/demux_assignments.tsv"
  SINGLET_BARCODES="${HASH_DEMUX_DIR}/singlet_barcodes.tsv"
else
  extract_feature_type "Antibody Capture" "${PROTEIN_MEX}" "extract_protein.log"
fi
write_metadata_json

BUILD_CMD=(
  python3 "${BUILD_MUDATA}"
  --rna-mex-dir "${RNA_MEX}"
  --atac-mex-dir "${ATAC_MEX}"
  --protein-mex-dir "${PROTEIN_MEX}"
  --protein-feature-ref "${PROTEIN_FEATURE_REF}"
  --protein-source "STAR-suite HIV DOGMA filtered_feature_bc_matrix Antibody Capture"
  --protein-normalization clr
  --state-mex-dir "${STATE_MEX}"
  --state-feature-ref "${STATE_FEATURE_REF}"
  --state-source "STAR-suite HIV DOGMA table-backed Custom arm"
  --per-barcode-metrics "${ATAC_METRICS}"
  --metrics-barcode-column barcode
  --all-barcodes-are-cells
  --strip-barcode-suffix
  --rna-source "STAR-suite HIV DOGMA filtered_feature_bc_matrix Gene Expression"
  --atac-source "STAR-suite HIV DOGMA Chromap/MACS peak MEX"
  --cell-call-source "STAR-suite filtered_feature_bc_matrix intersect STAR ATAC peak MEX"
  --metadata-json "${METADATA_JSON}"
  --output-h5mu "${OUTPUT_H5MU}"
)

if [[ "${DEMUX_HASH_FLAG}" == "1" ]]; then
  BUILD_CMD+=(
    --hash-mex-dir "${HASH_MEX}"
    --hash-source "STAR-suite HIV DOGMA hash demux from filtered_feature_bc_matrix Antibody Capture hashtag rows"
    --hash-demux-assignments "${HASH_DEMUX_ASSIGNMENTS}"
  )
fi

if [[ "${SUBSET_TO_HASH_SINGLETS}" == "1" ]]; then
  BUILD_CMD+=(
    --filtered-barcodes "${SINGLET_BARCODES}"
    --subset-to-filtered-barcodes
  )
fi

if [[ "${FORCE}" == "1" || ! -f "${OUTPUT_H5MU}" ]]; then
  log "Building MuData ${OUTPUT_H5MU}"
  if [[ "${DRY_RUN}" == "1" ]]; then
    print_cmd "${BUILD_CMD[@]}"
  else
    "${BUILD_CMD[@]}" | tee "${LOG_DIR}/build_mudata.log"
  fi
else
  log "Reusing MuData ${OUTPUT_H5MU}"
fi

if [[ "${SKIP_QC}" != "1" ]]; then
  QC_CMD=(
    python3 "${GENERATE_QC}"
    --mudata "${OUTPUT_H5MU}"
    --output-prefix "${QC_PREFIX}"
    --identity-mod state
    --protein-marker CD4
    --rna-marker ENSG00000010610
    --frip-column atac_peak_fraction
    --no-png
  )
  log "Rendering four-factor QC ${QC_PREFIX}"
  if [[ "${DRY_RUN}" == "1" ]]; then
    print_cmd "${QC_CMD[@]}"
  else
    "${QC_CMD[@]}" | tee "${LOG_DIR}/generate_four_factor_qc.log"
  fi
fi

log "Done"
log "MuData: ${OUTPUT_H5MU}"
if [[ "${SKIP_QC}" != "1" ]]; then
  log "QC summary: ${QC_PREFIX}.summary.json"
fi
