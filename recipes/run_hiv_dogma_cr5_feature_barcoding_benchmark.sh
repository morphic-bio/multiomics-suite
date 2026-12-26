#!/usr/bin/env bash
set -euo pipefail

TIMESTAMP="$(date -u +%Y%m%dT%H%MZ)"
CELLRANGER_BIN="${CELLRANGER_BIN:-cellranger}"
CELLRANGER_DOCKER_IMAGE="${CELLRANGER_DOCKER_IMAGE:-}"
TRANSCRIPTOME="${CELLRANGER_TRANSCRIPTOME:-/data/refdata-gex-GRCh38-2020-A}"
SOURCE_FASTQ="${HIV_DOGMA_FASTQ_DIR:-/data/hiv_dogma_gse239916/star_four_arm_full/fastq}"
OUTPUT_ROOT="${HIV_DOGMA_CR5_BENCH_ROOT:-/data/hiv_dogma_gse239916/cr5_feature_benchmark/cr5_yw8_${TIMESTAMP}}"
RUN_ID="${HIV_DOGMA_CR5_RUN_ID:-cr5_yw8_gex_adt_hto}"
FEATURE_BC_TABLE="${HIV_DOGMA_FEATURE_BC_TABLE:-/tmp/hiv_dogma_gse239916/raw/GSE239903_ADT_HTO_bc_sequences.txt.gz}"
PUBLISHED_FEATURES="${HIV_DOGMA_PUBLISHED_CR5_FEATURES:-/tmp/hiv_dogma_gse239916/raw/GSM7677092_C-YW8_features.tsv.gz}"
FEATURE_REF="${HIV_DOGMA_CR5_FEATURE_REF:-}"
FEATURE_READ="${HIV_DOGMA_FEATURE_READ:-R2}"
FEATURE_PATTERN="${HIV_DOGMA_FEATURE_PATTERN:-5P(BC)}"
CHEMISTRY="${HIV_DOGMA_CR5_CHEMISTRY:-ARC-v1}"
LOCALCORES="${CELLRANGER_LOCALCORES:-32}"
LOCALMEM="${CELLRANGER_LOCALMEM:-90}"
NO_BAM="1"
CELLRANGER_DRY="0"
FORCE="0"
DRY_RUN="0"
ALLOW_NON_CR5="0"

usage() {
  cat <<'EOF'
Usage:
  run_hiv_dogma_cr5_feature_barcoding_benchmark.sh [options]

Runs and times the DOGMA-HIV YW8 Cell Ranger v5 feature-barcode baseline:

  cellranger count --libraries <GEX+Antibody CSV> --feature-ref <ADT+HTO CSV>

This stage is the paper-style RNA + ADT/HTO Cell Ranger surface. ARC RNA+ATAC,
Signac/MACS3 ATAC projection, and HIV table import are separate stages.

Options:
  --cellranger-bin PATH       Cell Ranger 5.x executable
  --cellranger-docker-image IMAGE
                              Run Cell Ranger from a Docker image, e.g.
                              papaemmelab/cellranger:v5.0.1
  --transcriptome PATH        Cell Ranger GEX reference, e.g. GRCh38-2020-A
  --source-fastq PATH         Directory with gex_R{1,2} and adt_R{1,2}
  --output-root PATH          Fresh benchmark output directory
  --run-id ID                 Cell Ranger pipestance id
  --feature-ref PATH          Exact Cell Ranger feature reference CSV to use
  --feature-bc-table PATH     Deposited ADT/HTO barcode table used to generate feature ref
  --published-features PATH   Deposited CR feature TSV used to recover feature names
  --feature-read READ         Feature barcode read column for generated feature ref [R2]
  --feature-pattern PATTERN   Feature barcode pattern for generated feature ref [5P(BC)]
  --chemistry CHEM            Cell Ranger chemistry to pin [ARC-v1]; pass auto for autodetect
  --localcores N              Cell Ranger --localcores
  --localmem GB               Cell Ranger --localmem
  --with-bam                  Do not add --no-bam
  --cellranger-dry            Run Cell Ranger count --dry preflight/MRO generation only
  --allow-non-cr5             Permit a non-5.x Cell Ranger binary, but record it
  --force                     Remove an existing pipestance with the same id
  --dry-run                   Write manifests and print the command without running
  --help                      Show this help
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --cellranger-bin) CELLRANGER_BIN="$2"; shift 2 ;;
    --cellranger-docker-image|--docker-image) CELLRANGER_DOCKER_IMAGE="$2"; shift 2 ;;
    --transcriptome) TRANSCRIPTOME="$2"; shift 2 ;;
    --source-fastq) SOURCE_FASTQ="$2"; shift 2 ;;
    --output-root) OUTPUT_ROOT="$2"; shift 2 ;;
    --run-id) RUN_ID="$2"; shift 2 ;;
    --feature-ref) FEATURE_REF="$2"; shift 2 ;;
    --feature-bc-table) FEATURE_BC_TABLE="$2"; shift 2 ;;
    --published-features) PUBLISHED_FEATURES="$2"; shift 2 ;;
    --feature-read) FEATURE_READ="$2"; shift 2 ;;
    --feature-pattern) FEATURE_PATTERN="$2"; shift 2 ;;
    --chemistry) CHEMISTRY="$2"; shift 2 ;;
    --localcores) LOCALCORES="$2"; shift 2 ;;
    --localmem) LOCALMEM="$2"; shift 2 ;;
    --with-bam) NO_BAM="0"; shift ;;
    --cellranger-dry) CELLRANGER_DRY="1"; shift ;;
    --allow-non-cr5) ALLOW_NON_CR5="1"; shift ;;
    --force) FORCE="1"; shift ;;
    --dry-run) DRY_RUN="1"; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unknown argument $1" >&2; usage >&2; exit 1 ;;
  esac
done

RUN_MODE="local"
if [[ -n "${CELLRANGER_DOCKER_IMAGE}" ]]; then
  RUN_MODE="docker"
fi

TRANSCRIPTOME="$(realpath -m "${TRANSCRIPTOME}")"
SOURCE_FASTQ="$(realpath "${SOURCE_FASTQ}")"
OUTPUT_ROOT="$(realpath -m "${OUTPUT_ROOT}")"
CR_FASTQ="${OUTPUT_ROOT}/cr5_fastq"
LIBRARIES="${OUTPUT_ROOT}/libraries_cr5_yw8.csv"
LOG_DIR="${OUTPUT_ROOT}/logs"
RUN_DIR="${OUTPUT_ROOT}/${RUN_ID}"
CMD_TXT="${OUTPUT_ROOT}/cr5_feature_barcoding_command.txt"
GENERATED_FEATURE_REF="${OUTPUT_ROOT}/feature_ref_cr5_generated.csv"

for required in \
  "${TRANSCRIPTOME}" \
  "${SOURCE_FASTQ}/gex_R1.fastq.gz" \
  "${SOURCE_FASTQ}/gex_R2.fastq.gz" \
  "${SOURCE_FASTQ}/adt_R1.fastq.gz" \
  "${SOURCE_FASTQ}/adt_R2.fastq.gz"
do
  [[ -e "${required}" ]] || { echo "ERROR: missing required input ${required}" >&2; exit 1; }
done

CELLRANGER_VERSION=""
CELLRANGER_DOCKER_IMAGE_ID=""
if [[ "${RUN_MODE}" == "docker" ]]; then
  command -v docker >/dev/null 2>&1 || { echo "ERROR: docker is required for --cellranger-docker-image" >&2; exit 1; }
  if docker image inspect "${CELLRANGER_DOCKER_IMAGE}" >/dev/null 2>&1; then
    CELLRANGER_DOCKER_IMAGE_ID="$(docker image inspect "${CELLRANGER_DOCKER_IMAGE}" --format '{{.Id}}')"
    CELLRANGER_VERSION="$(docker run --rm --entrypoint cellranger "${CELLRANGER_DOCKER_IMAGE}" --version 2>/dev/null || true)"
  elif [[ "${DRY_RUN}" != "1" ]]; then
    {
      echo "ERROR: Docker image is not present locally: ${CELLRANGER_DOCKER_IMAGE}"
      echo "Pull it before starting the timed benchmark so image download time is not included:"
      echo "  docker pull ${CELLRANGER_DOCKER_IMAGE}"
    } >&2
    exit 1
  fi
else
  command -v "${CELLRANGER_BIN}" >/dev/null 2>&1 || { echo "ERROR: Cell Ranger executable not found: ${CELLRANGER_BIN}" >&2; exit 1; }
  CELLRANGER_VERSION="$("${CELLRANGER_BIN}" --version 2>/dev/null || true)"
  if [[ "${ALLOW_NON_CR5}" != "1" ]] && ! grep -Eq 'cellranger[-[:space:]]+cellranger-5\.|cellranger-5\.' <<<"${CELLRANGER_VERSION}"; then
    {
      echo "ERROR: expected Cell Ranger 5.x for this paper baseline."
      echo "Observed: ${CELLRANGER_VERSION:-<no version output>}"
      echo "Pass --cellranger-bin /path/to/cellranger-5.x/bin/cellranger,"
      echo "or --cellranger-docker-image papaemmelab/cellranger:v5.0.1."
      echo "Use --allow-non-cr5 only for exploratory runs."
    } >&2
    exit 1
  fi
fi

if [[ -e "${RUN_DIR}" ]]; then
  if [[ "${FORCE}" == "1" ]]; then
    rm -rf "${RUN_DIR}"
  else
    echo "ERROR: existing Cell Ranger pipestance ${RUN_DIR}; pass --force or choose --run-id" >&2
    exit 1
  fi
fi

mkdir -p "${CR_FASTQ}" "${LOG_DIR}"
ln -sfn "${SOURCE_FASTQ}/gex_R1.fastq.gz" "${CR_FASTQ}/GEX_S1_L001_R1_001.fastq.gz"
ln -sfn "${SOURCE_FASTQ}/gex_R2.fastq.gz" "${CR_FASTQ}/GEX_S1_L001_R2_001.fastq.gz"
ln -sfn "${SOURCE_FASTQ}/adt_R1.fastq.gz" "${CR_FASTQ}/ADT_S1_L001_R1_001.fastq.gz"
ln -sfn "${SOURCE_FASTQ}/adt_R2.fastq.gz" "${CR_FASTQ}/ADT_S1_L001_R2_001.fastq.gz"

cat > "${LIBRARIES}" <<EOF
fastqs,sample,library_type
${CR_FASTQ},GEX,Gene Expression
${CR_FASTQ},ADT,Antibody Capture
EOF

if [[ -n "${FEATURE_REF}" ]]; then
  FEATURE_REF_FOR_RUN="$(realpath "${FEATURE_REF}")"
  [[ -e "${FEATURE_REF_FOR_RUN}" ]] || { echo "ERROR: missing feature reference ${FEATURE_REF_FOR_RUN}" >&2; exit 1; }
else
  [[ -e "${FEATURE_BC_TABLE}" ]] || { echo "ERROR: missing ADT/HTO barcode table ${FEATURE_BC_TABLE}" >&2; exit 1; }
  [[ -e "${PUBLISHED_FEATURES}" ]] || { echo "ERROR: missing published CR feature TSV ${PUBLISHED_FEATURES}" >&2; exit 1; }
  python3 - "${FEATURE_BC_TABLE}" "${PUBLISHED_FEATURES}" "${GENERATED_FEATURE_REF}" "${FEATURE_READ}" "${FEATURE_PATTERN}" <<'PY'
import csv
import gzip
import sys
from pathlib import Path

bc_path, features_path, out_path, feature_read, feature_pattern = sys.argv[1:]

def open_text(path):
    return gzip.open(path, "rt", encoding="utf-8") if path.endswith(".gz") else open(path, "r", encoding="utf-8")

seq_by_id = {}
with open_text(bc_path) as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    for row in reader:
        feature_id = row.get("Protein ID", "").strip()
        seq = row.get("barcode sequence", "").strip()
        if feature_id and seq:
            seq_by_id[feature_id] = seq

rows = []
with open_text(features_path) as handle:
    for raw in handle:
        parts = raw.rstrip("\n").split("\t")
        if len(parts) < 3 or parts[2] != "Antibody Capture":
            continue
        feature_id, feature_name = parts[0], parts[1]
        seq = seq_by_id.get(feature_id)
        if seq is None:
            raise SystemExit(f"Missing barcode sequence for Antibody Capture feature {feature_id}")
        rows.append({
            "id": feature_id,
            "name": feature_name,
            "read": feature_read,
            "pattern": feature_pattern,
            "sequence": seq,
            "feature_type": "Antibody Capture",
        })

if not rows:
    raise SystemExit("No Antibody Capture rows were found while generating Cell Ranger feature reference")

with open(out_path, "w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=["id", "name", "read", "pattern", "sequence", "feature_type"])
    writer.writeheader()
    writer.writerows(rows)
PY
  FEATURE_REF_FOR_RUN="${GENERATED_FEATURE_REF}"
fi

{
  printf 'date_utc=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  printf 'run_mode=%s\n' "${RUN_MODE}"
  printf 'cellranger_bin=%s\n' "${CELLRANGER_BIN}"
  printf 'cellranger_docker_image=%s\n' "${CELLRANGER_DOCKER_IMAGE}"
  printf 'cellranger_docker_image_id=%s\n' "${CELLRANGER_DOCKER_IMAGE_ID}"
  printf 'cellranger_version=%s\n' "${CELLRANGER_VERSION}"
  printf 'transcriptome=%s\n' "${TRANSCRIPTOME}"
  printf 'source_fastq=%s\n' "${SOURCE_FASTQ}"
  printf 'output_root=%s\n' "${OUTPUT_ROOT}"
  printf 'run_id=%s\n' "${RUN_ID}"
  printf 'libraries=%s\n' "${LIBRARIES}"
  printf 'feature_ref=%s\n' "${FEATURE_REF_FOR_RUN}"
  printf 'feature_read=%s\n' "${FEATURE_READ}"
  printf 'feature_pattern=%s\n' "${FEATURE_PATTERN}"
  printf 'chemistry=%s\n' "${CHEMISTRY}"
  printf 'localcores=%s\n' "${LOCALCORES}"
  printf 'localmem=%s\n' "${LOCALMEM}"
  printf 'no_bam=%s\n' "${NO_BAM}"
  printf 'cellranger_dry=%s\n' "${CELLRANGER_DRY}"
  printf 'allow_non_cr5=%s\n' "${ALLOW_NON_CR5}"
  printf 'dry_run=%s\n' "${DRY_RUN}"
  printf 'scope=Cell Ranger feature-barcode RNA+ADT+HTO only; ATAC, MACS3, and HIV table import are separate stages\n'
} > "${OUTPUT_ROOT}/RUN_RECORD.txt"

COUNT_ARGS=(
  count
  --id="${RUN_ID}"
  --transcriptome="${TRANSCRIPTOME}"
  --libraries="${LIBRARIES}"
  --feature-ref="${FEATURE_REF_FOR_RUN}"
  --chemistry="${CHEMISTRY}"
  --localcores="${LOCALCORES}"
  --localmem="${LOCALMEM}"
)
if [[ "${NO_BAM}" == "1" ]]; then
  COUNT_ARGS+=(--no-bam)
fi
if [[ "${CELLRANGER_DRY}" == "1" ]]; then
  COUNT_ARGS+=(--dry)
fi

if [[ "${RUN_MODE}" == "docker" ]]; then
  CMD=(
    docker
    run
    --rm
    --entrypoint
    cellranger
    -v
    /data:/data
    -v
    /data:/data
    -v
    /tmp:/tmp
    -w
    "${OUTPUT_ROOT}"
    "${CELLRANGER_DOCKER_IMAGE}"
    "${COUNT_ARGS[@]}"
  )
else
  CMD=(
    "${CELLRANGER_BIN}"
    "${COUNT_ARGS[@]}"
  )
fi

printf '%q ' "${CMD[@]}" > "${CMD_TXT}"
printf '\n' >> "${CMD_TXT}"

echo "Cell Ranger FASTQ dir: ${CR_FASTQ}"
echo "Libraries CSV: ${LIBRARIES}"
echo "Feature reference: ${FEATURE_REF_FOR_RUN}"
echo "Command: $(cat "${CMD_TXT}")"
echo "Output root: ${OUTPUT_ROOT}"

if [[ "${DRY_RUN}" == "1" ]]; then
  exit 0
fi

cd "${OUTPUT_ROOT}"
/usr/bin/time -v -o "${LOG_DIR}/time_cr5_feature_barcoding.log" "${CMD[@]}" 2>&1 | tee "${LOG_DIR}/cr5_feature_barcoding_stdout.log"
