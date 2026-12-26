#!/usr/bin/env bash
set -euo pipefail

ARC_DOCKER_IMAGE="${ARC_DOCKER_IMAGE:-litd/docker-cellranger-arc:v2.0.1}"
REFERENCE="${ARC_REFERENCE:-/data/refdata-cellranger-arc-GRCh38-2020-A-2.0.0}"
SOURCE_FASTQ="${HIV_DOGMA_FASTQ_DIR:-/data/hiv_dogma_gse239916/star_four_arm_full/fastq}"
OUTPUT_ROOT="${HIV_DOGMA_ARC_BENCH_ROOT:-/data/hiv_dogma_gse239916/arc201_benchmark}"
RUN_ID="${HIV_DOGMA_ARC_RUN_ID:-arc201_yw8_full}"
LOCALCORES="${ARC_LOCALCORES:-32}"
LOCALMEM="${ARC_LOCALMEM:-90}"
FORCE="0"
DRY_RUN="0"

usage() {
  cat <<'EOF'
Usage:
  run_hiv_dogma_arc201_benchmark.sh [options]

Runs the DOGMA-HIV YW8 GEX+ATAC baseline with the same Cell Ranger ARC 2.0.1
benchmark surface used for CAT-ATAC:

  cellranger-arc count --no-bam --localcores 32 --localmem 90

ARC only benchmarks the RNA+ATAC portion. ADT/protein and HIV state are outside
Cell Ranger ARC and must be accounted separately for full four-arm timing.

Options:
  --arc-docker-image IMAGE   Docker image for ARC 2.0.1
  --reference PATH           refdata-cellranger-arc-GRCh38-2020-A-2.0.0
  --source-fastq PATH        Directory with gex_R{1,2}, atac_R1, atac_barcode, atac_R3
  --output-root PATH         Fresh benchmark output directory
  --run-id ID                Cell Ranger ARC pipestance id
  --localcores N             ARC --localcores
  --localmem GB              ARC --localmem
  --force                    Remove an existing pipestance with the same id
  --dry-run                  Print command after writing symlinks/manifests
  --help                     Show this help
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --arc-docker-image) ARC_DOCKER_IMAGE="$2"; shift 2 ;;
    --reference) REFERENCE="$2"; shift 2 ;;
    --source-fastq) SOURCE_FASTQ="$2"; shift 2 ;;
    --output-root) OUTPUT_ROOT="$2"; shift 2 ;;
    --run-id) RUN_ID="$2"; shift 2 ;;
    --localcores) LOCALCORES="$2"; shift 2 ;;
    --localmem) LOCALMEM="$2"; shift 2 ;;
    --force) FORCE="1"; shift ;;
    --dry-run) DRY_RUN="1"; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unknown argument $1" >&2; usage >&2; exit 1 ;;
  esac
done

REFERENCE="$(realpath "${REFERENCE}")"
SOURCE_FASTQ="$(realpath "${SOURCE_FASTQ}")"
OUTPUT_ROOT="$(realpath -m "${OUTPUT_ROOT}")"
ARC_FASTQ="${OUTPUT_ROOT}/arc_fastq"
LIBRARIES="${OUTPUT_ROOT}/libraries_arc201_yw8.csv"
LOG_DIR="${OUTPUT_ROOT}/logs"
RUN_DIR="${OUTPUT_ROOT}/${RUN_ID}"
CMD_TXT="${OUTPUT_ROOT}/arc201_command.txt"

for required in \
  "${REFERENCE}" \
  "${SOURCE_FASTQ}/gex_R1.fastq.gz" \
  "${SOURCE_FASTQ}/gex_R2.fastq.gz" \
  "${SOURCE_FASTQ}/atac_R1.fastq.gz" \
  "${SOURCE_FASTQ}/atac_barcode.fastq.gz" \
  "${SOURCE_FASTQ}/atac_R3.fastq.gz"
do
  [[ -e "${required}" ]] || { echo "ERROR: missing required input ${required}" >&2; exit 1; }
done
command -v docker >/dev/null 2>&1 || { echo "ERROR: docker is required for ARC 2.0.1 benchmark parity" >&2; exit 1; }

if [[ -e "${RUN_DIR}" ]]; then
  if [[ "${FORCE}" == "1" ]]; then
    rm -rf "${RUN_DIR}"
  else
    echo "ERROR: existing ARC pipestance ${RUN_DIR}; pass --force or choose --run-id" >&2
    exit 1
  fi
fi

mkdir -p "${ARC_FASTQ}" "${LOG_DIR}"
ln -sfn "${SOURCE_FASTQ}/gex_R1.fastq.gz" "${ARC_FASTQ}/GEX_S1_L001_R1_001.fastq.gz"
ln -sfn "${SOURCE_FASTQ}/gex_R2.fastq.gz" "${ARC_FASTQ}/GEX_S1_L001_R2_001.fastq.gz"
ln -sfn "${SOURCE_FASTQ}/atac_R1.fastq.gz" "${ARC_FASTQ}/ATAC_S1_L001_R1_001.fastq.gz"
ln -sfn "${SOURCE_FASTQ}/atac_barcode.fastq.gz" "${ARC_FASTQ}/ATAC_S1_L001_R2_001.fastq.gz"
ln -sfn "${SOURCE_FASTQ}/atac_R3.fastq.gz" "${ARC_FASTQ}/ATAC_S1_L001_R3_001.fastq.gz"

cat > "${LIBRARIES}" <<EOF
sample,fastqs,library_type
ATAC,${ARC_FASTQ},Chromatin Accessibility
GEX,${ARC_FASTQ},Gene Expression
EOF

{
  printf 'date_utc=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  printf 'arc_docker_image=%s\n' "${ARC_DOCKER_IMAGE}"
  docker image inspect "${ARC_DOCKER_IMAGE}" --format 'docker_image_id={{.Id}}' 2>/dev/null || true
  printf 'reference=%s\n' "${REFERENCE}"
  printf 'source_fastq=%s\n' "${SOURCE_FASTQ}"
  printf 'output_root=%s\n' "${OUTPUT_ROOT}"
  printf 'run_id=%s\n' "${RUN_ID}"
  printf 'localcores=%s\n' "${LOCALCORES}"
  printf 'localmem=%s\n' "${LOCALMEM}"
  printf 'scope=RNA+ATAC only; ARC does not run ADT/protein or HIV state arms\n'
} > "${OUTPUT_ROOT}/RUN_RECORD.txt"

CMD=(
  docker
  run
  --rm
  -v
  /data:/data
  -w
  "${OUTPUT_ROOT}"
  "${ARC_DOCKER_IMAGE}"
  cellranger-arc
  count
  --id="${RUN_ID}"
  --reference="${REFERENCE}"
  --libraries="${LIBRARIES}"
  --no-bam
  --localcores="${LOCALCORES}"
  --localmem="${LOCALMEM}"
)

printf '%q ' "${CMD[@]}" > "${CMD_TXT}"
printf '\n' >> "${CMD_TXT}"

echo "ARC FASTQ dir: ${ARC_FASTQ}"
echo "Libraries CSV: ${LIBRARIES}"
echo "Command: $(cat "${CMD_TXT}")"
echo "Output root: ${OUTPUT_ROOT}"

if [[ "${DRY_RUN}" == "1" ]]; then
  exit 0
fi

cd "${OUTPUT_ROOT}"
/usr/bin/time -v -o "${LOG_DIR}/time_arc201.log" "${CMD[@]}" 2>&1 | tee "${LOG_DIR}/arc201_stdout.log"
