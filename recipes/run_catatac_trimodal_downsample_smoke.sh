#!/usr/bin/env bash
set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/star_runtime.sh"

STAR_SUITE_DIR="${STAR_SUITE_DIR:-${MULTIOMICS_DEFAULT_STAR_ROOT}}"
STAR_BIN_DEFAULTED="1"
ATAC_PEAK_MEX_BIN_DEFAULTED="1"
if [[ "${STAR_BIN+x}" == "x" ]]; then
  STAR_BIN_DEFAULTED="0"
fi
if [[ "${ATAC_PEAK_MEX_BIN+x}" == "x" ]]; then
  ATAC_PEAK_MEX_BIN_DEFAULTED="0"
fi
STAR_BIN="${STAR_BIN:-${MULTIOMICS_DEFAULT_BIN}}"
ATAC_PEAK_MEX_BIN="${ATAC_PEAK_MEX_BIN:-${MULTIOMICS_DEFAULT_BIN}}"
OUTPUT_ROOT="${CATATAC_E2E_OUTPUT_ROOT:-/data/catatac_gse288996/full_bench}"
RUN_ID="${CATATAC_E2E_RUN_ID:-catatac_trimodal_e2e_100k_$(date -u +%Y%m%dT%H%M%SZ)}"
THREADS="${CATATAC_E2E_THREADS:-8}"
MAX_READS="${CATATAC_E2E_MAX_READS:-100000}"
MACS3_QVALUE="${CATATAC_E2E_MACS3_QVALUE:-}"
RUN_SIGNAC_PROFILE="1"
DRY_RUN="0"

DATASET_ROOT="${CATATAC_E2E_DATASET_ROOT:-}"
GENOME_DIR="${CATATAC_E2E_GENOME_DIR:-}"
GEX_R1="${CATATAC_E2E_GEX_R1:-}"
GEX_R2="${CATATAC_E2E_GEX_R2:-}"
ATAC_R1="${CATATAC_E2E_ATAC_R1:-}"
ATAC_R2="${CATATAC_E2E_ATAC_R2:-}"
ATAC_R3="${CATATAC_E2E_ATAC_R3:-}"
GUIDE_DIR="${CATATAC_E2E_GUIDE_DIR:-}"
FEATURE_REF="${CATATAC_E2E_FEATURE_REF:-}"
GEX_WHITELIST="${CATATAC_E2E_GEX_WHITELIST:-}"
ATAC_WHITELIST="${CATATAC_E2E_ATAC_WHITELIST:-}"
ATAC2GEX="${CATATAC_E2E_ATAC2GEX:-}"
CHROMAP_FASTA="${CATATAC_E2E_CHROMAP_FASTA:-}"
CHROMAP_INDEX="${CATATAC_E2E_CHROMAP_INDEX:-}"
GUIDE_LIBRARY_ID="${CATATAC_E2E_GUIDE_LIBRARY_ID:-}"

usage() {
  cat <<'EOF'
Usage:
  run_catatac_trimodal_downsample_smoke.sh [options]

Runs the CAT-ATAC DMSO1 downsample end-to-end smoke through STAR Suite:
GEX + Chromap ATAC + CRISPR guide capture in one STAR process. The recipe also
runs a standalone Signac/MACS BED-profile peak-MEX pass on the generated ATAC
sidecar unless --skip-signac-profile is set.

Options:
  --read-files-bgzf-mode MODE GEX input: auto, off, or range (default auto)
  --feature-bgzf-mode MODE    feature input: auto, off, or range (default auto)
  --bgzf-reader-threads N     inflater pool size (0 derives from STAR budget)
  --read-files-command CMD   optional GEX decompressor, e.g. rapidgzip -d -c -P 4
  --dataset-root PATH        generated CAT-ATAC fixture root with fastq/ and contracts/
  --star-suite-dir PATH      STAR-suite checkout
  --star-bin PATH            multiomics binary
  --atac-peak-mex-bin PATH   multiomics executable (atac-peak-mex subcommand)
  --output-root PATH         output root outside this repo
  --run-id ID                output directory name under output-root
  --threads N                STAR/Chromap/helper threads
  --max-reads N              downsample read count for GEX and staged ATAC
  --macs3-qvalue Q           optional inline FRAG q-value threshold
  --genome-dir PATH          STAR genome directory
  --gex-r1 PATH              GEX read 1 FASTQ override
  --gex-r2 PATH              GEX read 2 FASTQ override
  --atac-r1 PATH             ATAC read 1 FASTQ override
  --atac-r2 PATH             ATAC barcode/read 2 FASTQ override
  --atac-r3 PATH             ATAC read 3 FASTQ override
  --guide-dir PATH           guide FASTQ directory override
  --feature-ref PATH         guide capture feature reference CSV
  --gex-whitelist PATH       GEX whitelist
  --atac-whitelist PATH      ATAC whitelist
  --atac2gex PATH            ATAC-to-GEX barcode translation table
  --chromap-fasta PATH       Chromap reference FASTA
  --chromap-index PATH       Chromap index
  --guide-library-id ID      guide library id expected by verification
  --skip-signac-profile      skip standalone Signac/MACS BED-profile pass
  --dry-run                  print resolved commands without running
  --help                     show this help
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --read-files-bgzf-mode) MULTIOMICS_GEX_BGZF_MODE="$2"; shift 2 ;;
    --feature-bgzf-mode) MULTIOMICS_FEATURE_BGZF_MODE="$2"; shift 2 ;;
    --bgzf-reader-threads) MULTIOMICS_BGZF_THREADS="$2"; shift 2 ;;
    --read-files-command) MULTIOMICS_READ_FILES_COMMAND="$2"; shift 2 ;;
    --dataset-root) DATASET_ROOT="$2"; shift 2 ;;
    --star-suite-dir) STAR_SUITE_DIR="$2"; shift 2 ;;
    --star-bin) STAR_BIN="$2"; STAR_BIN_DEFAULTED="0"; shift 2 ;;
    --atac-peak-mex-bin) ATAC_PEAK_MEX_BIN="$2"; ATAC_PEAK_MEX_BIN_DEFAULTED="0"; shift 2 ;;
    --output-root) OUTPUT_ROOT="$2"; shift 2 ;;
    --run-id) RUN_ID="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --max-reads) MAX_READS="$2"; shift 2 ;;
    --macs3-qvalue) MACS3_QVALUE="$2"; shift 2 ;;
    --genome-dir) GENOME_DIR="$2"; shift 2 ;;
    --gex-r1) GEX_R1="$2"; shift 2 ;;
    --gex-r2) GEX_R2="$2"; shift 2 ;;
    --atac-r1) ATAC_R1="$2"; shift 2 ;;
    --atac-r2) ATAC_R2="$2"; shift 2 ;;
    --atac-r3) ATAC_R3="$2"; shift 2 ;;
    --guide-dir) GUIDE_DIR="$2"; shift 2 ;;
    --feature-ref) FEATURE_REF="$2"; shift 2 ;;
    --gex-whitelist) GEX_WHITELIST="$2"; shift 2 ;;
    --atac-whitelist) ATAC_WHITELIST="$2"; shift 2 ;;
    --atac2gex) ATAC2GEX="$2"; shift 2 ;;
    --chromap-fasta) CHROMAP_FASTA="$2"; shift 2 ;;
    --chromap-index) CHROMAP_INDEX="$2"; shift 2 ;;
    --guide-library-id) GUIDE_LIBRARY_ID="$2"; shift 2 ;;
    --skip-signac-profile) RUN_SIGNAC_PROFILE="0"; shift ;;
    --dry-run) DRY_RUN="1"; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unknown argument $1" >&2; usage >&2; exit 1 ;;
  esac
done

if [[ "${STAR_BIN_DEFAULTED}" == "1" ]]; then
  STAR_BIN="${MULTIOMICS_DEFAULT_BIN}"
fi
if [[ "${ATAC_PEAK_MEX_BIN_DEFAULTED}" == "1" ]]; then
  ATAC_PEAK_MEX_BIN="${MULTIOMICS_DEFAULT_BIN}"
fi

if [[ -n "${DATASET_ROOT}" ]]; then
  DATASET_ROOT="$(realpath -m "${DATASET_ROOT}")"
  GEX_R1="${GEX_R1:-${DATASET_ROOT}/fastq/GEX/GEX_R1.fastq.gz}"
  GEX_R2="${GEX_R2:-${DATASET_ROOT}/fastq/GEX/GEX_R2.fastq.gz}"
  ATAC_R1="${ATAC_R1:-${DATASET_ROOT}/fastq/ATAC/ATAC_R1.fastq.gz}"
  ATAC_R2="${ATAC_R2:-${DATASET_ROOT}/fastq/ATAC/ATAC_R2.fastq.gz}"
  ATAC_R3="${ATAC_R3:-${DATASET_ROOT}/fastq/ATAC/ATAC_R3.fastq.gz}"
  GUIDE_DIR="${GUIDE_DIR:-${DATASET_ROOT}/fastq/guide}"
  FEATURE_REF="${FEATURE_REF:-${DATASET_ROOT}/contracts/catatac_crispri_guide_capture.csv}"
  GEX_WHITELIST="${GEX_WHITELIST:-${DATASET_ROOT}/contracts/gex_whitelist.txt}"
  ATAC_WHITELIST="${ATAC_WHITELIST:-${DATASET_ROOT}/contracts/atac_whitelist.txt}"
  ATAC2GEX="${ATAC2GEX:-${DATASET_ROOT}/contracts/atac2gex.tsv}"
fi

GENOME_DIR="${GENOME_DIR:-/data/autoindex_98_32/pe_index}"
GEX_R1="${GEX_R1:-/data/catatac_gse288996/fastq/GEX/SRR32265752_1.fastq.gz}"
GEX_R2="${GEX_R2:-/data/catatac_gse288996/fastq/GEX/SRR32265752_2.fastq.gz}"
ATAC_R1="${ATAC_R1:-/data/catatac_gse288996/fastq/ATAC/SRR32265760_1.fastq.gz}"
ATAC_R2="${ATAC_R2:-/data/catatac_gse288996/fastq/ATAC/SRR32265760_2.fastq.gz}"
ATAC_R3="${ATAC_R3:-/data/catatac_gse288996/fastq/ATAC/SRR32265760_3.fastq.gz}"
GUIDE_DIR="${GUIDE_DIR:-/data/catatac_gse288996/guide_redump/fixture}"
FEATURE_REF="${FEATURE_REF:-${STAR_SUITE_DIR}/core/features/process_features/feature_lists/catatac_crispri_guide_capture.csv}"
GEX_WHITELIST="${GEX_WHITELIST:-/data/GEX_whitelist/737K-arc-v1.txt}"
ATAC_WHITELIST="${ATAC_WHITELIST:-/data/atac-seq/benchmarks/pbmc_unsorted_3k_100k/chromap_index/737K-arc-v1_atac.txt}"
ATAC2GEX="${ATAC2GEX:-/data/atac-seq/benchmarks/pbmc_unsorted_3k_100k/chromap_index/atac2gex.tsv}"
CHROMAP_FASTA="${CHROMAP_FASTA:-/data/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa}"
CHROMAP_INDEX="${CHROMAP_INDEX:-/data/catatac_gse288996/refs/GRCh38-arc.chromap.idx}"
GUIDE_LIBRARY_ID="${GUIDE_LIBRARY_ID:-catatac_guide_fixture}"

STAR_SUITE_DIR="$(realpath -m "${STAR_SUITE_DIR}")"
STAR_BIN="$(realpath -m "${STAR_BIN}")"
ATAC_PEAK_MEX_BIN="$(realpath -m "${ATAC_PEAK_MEX_BIN}")"
OUTPUT_ROOT="$(realpath -m "${OUTPUT_ROOT}")"
GENOME_DIR="$(realpath -m "${GENOME_DIR}")"
GEX_R1="$(realpath -m "${GEX_R1}")"
GEX_R2="$(realpath -m "${GEX_R2}")"
ATAC_R1="$(realpath -m "${ATAC_R1}")"
ATAC_R2="$(realpath -m "${ATAC_R2}")"
ATAC_R3="$(realpath -m "${ATAC_R3}")"
GUIDE_DIR="$(realpath -m "${GUIDE_DIR}")"
FEATURE_REF="$(realpath -m "${FEATURE_REF}")"
GEX_WHITELIST="$(realpath -m "${GEX_WHITELIST}")"
ATAC_WHITELIST="$(realpath -m "${ATAC_WHITELIST}")"
ATAC2GEX="$(realpath -m "${ATAC2GEX}")"
CHROMAP_FASTA="$(realpath -m "${CHROMAP_FASTA}")"
CHROMAP_INDEX="$(realpath -m "${CHROMAP_INDEX}")"
RUN_DIR="${OUTPUT_ROOT}/${RUN_ID}"
STAGED_ROOT="${RUN_DIR}/staged"
STAR_SMOKE="${MULTIOMICS_REPO_ROOT}/tests/test_catatac_trimodal_downsample_smoke.sh"
STAR_RUN="${RUN_DIR}/star_run"
LOG_DIR="${RUN_DIR}/logs"
RUN_RECORD="${RUN_DIR}/RUN_RECORD.txt"

if [[ ! "${MAX_READS}" =~ ^[0-9]+$ ]] || [[ "${MAX_READS}" -le 0 ]]; then
  echo "ERROR: --max-reads must be a positive integer" >&2
  exit 1
fi

multiomics_runtime_setup

print_cmd() {
  printf '  '
  printf '%q ' "$@"
  printf '\n'
}

SMOKE_CMD=(bash "${STAR_SMOKE}")
SMOKE_ENV=(
  CATATAC_TRIMODAL_SMOKE_OUT="${RUN_DIR}"
  CATATAC_TRIMODAL_INLINE_ATAC_PEAK_MEX=yes
  CATATAC_TRIMODAL_THREADS="${THREADS}"
  CATATAC_TRIMODAL_MAX_READS="${MAX_READS}"
  CATATAC_TRIMODAL_MACS3_QVALUE="${MACS3_QVALUE}"
  CATATAC_TRIMODAL_GENOME_DIR="${GENOME_DIR}"
  CATATAC_TRIMODAL_GEX_R1="${GEX_R1}"
  CATATAC_TRIMODAL_GEX_R2="${GEX_R2}"
  CATATAC_TRIMODAL_GEX_LIBRARY_DIR="$(dirname "${GEX_R1}")"
  CATATAC_TRIMODAL_ATAC_R1="${ATAC_R1}"
  CATATAC_TRIMODAL_ATAC_R2="${ATAC_R2}"
  CATATAC_TRIMODAL_ATAC_R3="${ATAC_R3}"
  CATATAC_TRIMODAL_GUIDE_DIR="${GUIDE_DIR}"
  CATATAC_TRIMODAL_STAGED_ROOT="${STAGED_ROOT}"
  CATATAC_TRIMODAL_FEATURE_REF="${FEATURE_REF}"
  CATATAC_TRIMODAL_GEX_WHITELIST="${GEX_WHITELIST}"
  CATATAC_TRIMODAL_ATAC_WHITELIST="${ATAC_WHITELIST}"
  CATATAC_TRIMODAL_ATAC2GEX="${ATAC2GEX}"
  CATATAC_TRIMODAL_CHROMAP_FASTA="${CHROMAP_FASTA}"
  CATATAC_TRIMODAL_CHROMAP_INDEX="${CHROMAP_INDEX}"
  CATATAC_GUIDE_LIBRARY_ID="${GUIDE_LIBRARY_ID}"
  STAR_BIN="${STAR_RUNTIME}"
)
SIGNAC_CMD=(
  "${ATAC_PEAK_MEX_BIN}" atac-peak-mex
  --sidecar "${STAR_RUN}/atac_fragments.bin"
  --barcode-translate "${ATAC2GEX}"
  --barcode-translate-from-first
  --call-peaks-from-sidecar
  --peak-call-mode macs-bed
  --macs-profile signac-atac
  --peaks "${STAR_RUN}/signac_atac/atac_peaks.narrowPeak"
  --summits-out "${STAR_RUN}/signac_atac/atac_summits.bed"
  --out-dir "${STAR_RUN}/signac_atac/peak_mex"
  --metrics-tsv "${STAR_RUN}/signac_atac/atac_metrics.tsv"
  --temp-dir "${STAR_RUN}/signac_atac/tmp"
  --keep-intermediates-dir "${STAR_RUN}/signac_atac/keep"
  --threads "${THREADS}"
  --force
)

if [[ "${DRY_RUN}" == "1" ]]; then
  multiomics_runtime_print
  echo "CAT-ATAC trimodal downsample smoke dry run"
  echo "DATASET_ROOT=${DATASET_ROOT}"
  echo "RUN_DIR=${RUN_DIR}"
  echo "STAR_BIN=${STAR_BIN}"
  echo "GENOME_DIR=${GENOME_DIR}"
  echo "GEX_R1=${GEX_R1}"
  echo "ATAC_R1=${ATAC_R1}"
  echo "GUIDE_DIR=${GUIDE_DIR}"
  echo "FEATURE_REF=${FEATURE_REF}"
  echo "ATAC2GEX=${ATAC2GEX}"
  echo "CHROMAP_FASTA=${CHROMAP_FASTA}"
  echo "CHROMAP_INDEX=${CHROMAP_INDEX}"
  echo "MAX_READS=${MAX_READS}"
  echo "THREADS=${THREADS}"
  echo "MACS3_QVALUE=${MACS3_QVALUE}"
  printf 'STAR smoke command:\n'
  print_cmd env "${SMOKE_ENV[@]}" "${SMOKE_CMD[@]}"
  if [[ "${RUN_SIGNAC_PROFILE}" == "1" ]]; then
    printf 'Signac-profile peak-MEX command:\n'
    print_cmd "${SIGNAC_CMD[@]}"
  fi
  exit 0
fi

"${STAR_RUNTIME}" --runtime-check

for required in "${STAR_SMOKE}" "${STAR_BIN}" "${GENOME_DIR}/Genome" \
  "${GEX_R1}" "${GEX_R2}" "${ATAC_R1}" "${ATAC_R2}" "${ATAC_R3}" "${GUIDE_DIR}" \
  "${FEATURE_REF}" "${GEX_WHITELIST}" "${ATAC_WHITELIST}" "${ATAC2GEX}" \
  "${CHROMAP_FASTA}" "${CHROMAP_INDEX}"; do
  [[ -e "${required}" ]] || { echo "ERROR: missing required input ${required}" >&2; exit 1; }
done
if [[ "${RUN_SIGNAC_PROFILE}" == "1" ]]; then
  [[ -x "${ATAC_PEAK_MEX_BIN}" ]] || { echo "ERROR: missing executable ${ATAC_PEAK_MEX_BIN}" >&2; exit 1; }
  "${STAR_RUNTIME}" --helper-check "${ATAC_PEAK_MEX_BIN}"
fi

echo "CAT-ATAC E2E smoke output: ${RUN_DIR}"
env "${SMOKE_ENV[@]}" "${SMOKE_CMD[@]}"

mkdir -p "${LOG_DIR}"
{
  printf 'date_utc=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  printf 'recipe=recipes/run_catatac_trimodal_downsample_smoke.sh\n'
  printf 'star_suite_dir=%s\n' "${STAR_SUITE_DIR}"
  printf 'star_bin=%s\n' "${STAR_BIN}"
  printf 'atac_peak_mex_bin=%s\n' "${ATAC_PEAK_MEX_BIN}"
  printf 'dataset_root=%s\n' "${DATASET_ROOT}"
  printf 'run_dir=%s\n' "${RUN_DIR}"
  printf 'star_run=%s\n' "${STAR_RUN}"
  printf 'genome_dir=%s\n' "${GENOME_DIR}"
  printf 'gex_r1=%s\n' "${GEX_R1}"
  printf 'gex_r2=%s\n' "${GEX_R2}"
  printf 'atac_r1=%s\n' "${ATAC_R1}"
  printf 'atac_r2=%s\n' "${ATAC_R2}"
  printf 'atac_r3=%s\n' "${ATAC_R3}"
  printf 'guide_dir=%s\n' "${GUIDE_DIR}"
  printf 'feature_ref=%s\n' "${FEATURE_REF}"
  printf 'gex_whitelist=%s\n' "${GEX_WHITELIST}"
  printf 'atac_whitelist=%s\n' "${ATAC_WHITELIST}"
  printf 'atac2gex=%s\n' "${ATAC2GEX}"
  printf 'chromap_fasta=%s\n' "${CHROMAP_FASTA}"
  printf 'chromap_index=%s\n' "${CHROMAP_INDEX}"
  printf 'guide_library_id=%s\n' "${GUIDE_LIBRARY_ID}"
  printf 'max_reads=%s\n' "${MAX_READS}"
  printf 'threads=%s\n' "${THREADS}"
  printf 'macs3_qvalue=%s\n' "${MACS3_QVALUE}"
  git -C "${STAR_SUITE_DIR}" rev-parse HEAD 2>/dev/null | sed 's/^/star_suite_commit=/' || true
  git -C "${STAR_SUITE_DIR}" status --short 2>/dev/null | sed 's/^/star_suite_status=/' || true
  "${STAR_RUNTIME}" --runtime-check
} > "${RUN_RECORD}"

if [[ "${RUN_SIGNAC_PROFILE}" == "1" ]]; then
  mkdir -p "${STAR_RUN}/signac_atac"
  printf 'Signac-profile peak-MEX command:\n' | tee "${LOG_DIR}/signac_atac_peak_mex.log"
  print_cmd "${SIGNAC_CMD[@]}" | tee -a "${LOG_DIR}/signac_atac_peak_mex.log"
  "${SIGNAC_CMD[@]}" \
    >"${STAR_RUN}/signac_atac_peak_mex.stdout" \
    2>"${STAR_RUN}/signac_atac_peak_mex.stderr"
  cat "${STAR_RUN}/signac_atac_peak_mex.stderr" | tee -a "${LOG_DIR}/signac_atac_peak_mex.log"
fi

echo "${STAR_RUN}" > "${OUTPUT_ROOT}/LAST_CATATAC_TRIMODAL_E2E_STAR_RUN.txt"
echo "CAT-ATAC E2E smoke completed: ${STAR_RUN}"
