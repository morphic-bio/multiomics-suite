#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage: run_macs3_peak_call_from_bam.sh [options]

Required:
  --input-bam PATH                 Input BAM (for example ARC atac_possorted_bam.bam)
  --outdir DIR                     Output directory

Optional:
  --prefix NAME                    Output prefix; defaults to BAM basename without .bam
  --mode MODE                      shift-tag|defaults|both (default: both)
  --genome-size SIZE               MACS3 genome size (default: hs)
  --threads N                      samtools sort threads (default: 1)
  --keep-intermediates             Keep name-sorted BAM / BEDPE / tagAlign intermediates
  --macs3-bin PATH                 MACS3 binary (default: macs3 on PATH)
  --samtools-bin PATH              samtools binary (default: samtools on PATH)
  --bedtools-bin PATH              bedtools binary (default: bedtools on PATH)
  -h, --help                       Show this help

Modes:
  shift-tag   Run MACS3 callpeak with this script's shifted-tag settings
  defaults    Run MACS3 callpeak with defaults on the same tagAlign input
  both        Run both modes sequentially

Outputs:
  <outdir>/<prefix>.tagAlign.gz
  <outdir>/<prefix>.macs3_shiftTAG_peaks.*   (if mode includes shift-tag)
  <outdir>/<prefix>.macs3_defaults_peaks.*   (if mode includes defaults)

Example:
  run_macs3_peak_call_from_bam.sh \
    --input-bam /path/to/atac_possorted_bam.bam \
    --outdir /tmp/arc_macs3 \
    --prefix arc_full \
    --mode both \
    --threads 16
EOF
}

INPUT_BAM=""
OUTDIR=""
PREFIX=""
MODE="both"
GENOME_SIZE="hs"
THREADS="1"
KEEP_INTERMEDIATES=0
MACS3_BIN="${MACS3_BIN:-macs3}"
SAMTOOLS_BIN="${SAMTOOLS_BIN:-samtools}"
BEDTOOLS_BIN="${BEDTOOLS_BIN:-bedtools}"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --input-bam) INPUT_BAM="$2"; shift 2;;
    --outdir) OUTDIR="$2"; shift 2;;
    --prefix) PREFIX="$2"; shift 2;;
    --mode) MODE="$2"; shift 2;;
    --genome-size) GENOME_SIZE="$2"; shift 2;;
    --threads) THREADS="$2"; shift 2;;
    --keep-intermediates) KEEP_INTERMEDIATES=1; shift 1;;
    --macs3-bin) MACS3_BIN="$2"; shift 2;;
    --samtools-bin) SAMTOOLS_BIN="$2"; shift 2;;
    --bedtools-bin) BEDTOOLS_BIN="$2"; shift 2;;
    -h|--help) usage; exit 0;;
    *) echo "Unknown option: $1" >&2; usage; exit 2;;
  esac
done

if [[ -z "${INPUT_BAM}" || -z "${OUTDIR}" ]]; then
  usage
  exit 2
fi

if [[ ! -f "${INPUT_BAM}" ]]; then
  echo "Missing input BAM: ${INPUT_BAM}" >&2
  exit 2
fi

case "${MODE}" in
  shift-tag|defaults|both) ;;
  *)
    echo "Invalid --mode: ${MODE}" >&2
    exit 2
    ;;
esac

for tool in "${MACS3_BIN}" "${SAMTOOLS_BIN}" "${BEDTOOLS_BIN}"; do
  if ! command -v "${tool}" >/dev/null 2>&1; then
    echo "Required tool not found on PATH: ${tool}" >&2
    exit 2
  fi
done

mkdir -p "${OUTDIR}"

if [[ -z "${PREFIX}" ]]; then
  bam_base="$(basename "${INPUT_BAM}")"
  PREFIX="${bam_base%.bam}"
fi

WORKDIR="$(mktemp -d "${OUTDIR}/.${PREFIX}.work.XXXXXX")"
NAME_SORT_BAM="${WORKDIR}/${PREFIX}.nmsort.bam"
BEDPE_GZ="${WORKDIR}/${PREFIX}.bedpe.gz"
TAGALIGN_GZ="${OUTDIR}/${PREFIX}.tagAlign.gz"

cleanup() {
  if [[ "${KEEP_INTERMEDIATES}" -eq 0 ]]; then
    rm -rf "${WORKDIR}"
  fi
}
trap cleanup EXIT

echo "[macs3-runner] input_bam=${INPUT_BAM}" >&2
echo "[macs3-runner] outdir=${OUTDIR}" >&2
echo "[macs3-runner] prefix=${PREFIX}" >&2
echo "[macs3-runner] mode=${MODE}" >&2
echo "[macs3-runner] workdir=${WORKDIR}" >&2

echo "[macs3-runner] Name-sorting BAM..." >&2
"${SAMTOOLS_BIN}" sort -n -@ "${THREADS}" -o "${NAME_SORT_BAM}" "${INPUT_BAM}"

echo "[macs3-runner] Converting name-sorted BAM to BEDPE..." >&2
LC_COLLATE=C "${BEDTOOLS_BIN}" bamtobed -bedpe -mate1 -i "${NAME_SORT_BAM}" | gzip -nc > "${BEDPE_GZ}"

echo "[macs3-runner] Converting BEDPE to tagAlign..." >&2
zcat -f "${BEDPE_GZ}" | awk 'BEGIN{OFS="\t"}
  ($1 != "." && $2 >= 0 && $3 > $2 && ($9 == "+" || $9 == "-")) {
    print $1, $2, $3, "N", 1000, $9
  }
  ($4 != "." && $5 >= 0 && $6 > $5 && ($10 == "+" || $10 == "-")) {
    print $4, $5, $6, "N", 1000, $10
  }
' | gzip -nc > "${TAGALIGN_GZ}"

run_shift_tag() {
  local log_file="${OUTDIR}/${PREFIX}.macs3_shiftTAG.log"
  echo "[macs3-runner] Running extracted shiftTAG parameters..." >&2
  echo "[macs3-runner] log=${log_file}" >&2
  "${MACS3_BIN}" callpeak \
    -t "${TAGALIGN_GZ}" \
    -f BED \
    -g "${GENOME_SIZE}" \
    -n "${PREFIX}.macs3_shiftTAG" \
    --outdir "${OUTDIR}" \
    -p 0.01 \
    --keep-dup all \
    --call-summits \
    --nomodel \
    --shift -75 \
    --extsize 150 \
    > "${log_file}" 2>&1
}

run_defaults() {
  local log_file="${OUTDIR}/${PREFIX}.macs3_defaults.log"
  echo "[macs3-runner] Running MACS3 defaults..." >&2
  echo "[macs3-runner] log=${log_file}" >&2
  "${MACS3_BIN}" callpeak \
    -t "${TAGALIGN_GZ}" \
    -f BED \
    -g "${GENOME_SIZE}" \
    -n "${PREFIX}.macs3_defaults" \
    --outdir "${OUTDIR}" \
    > "${log_file}" 2>&1
}

case "${MODE}" in
  shift-tag)
    run_shift_tag
    ;;
  defaults)
    run_defaults
    ;;
  both)
    run_shift_tag
    run_defaults
    ;;
esac

echo "[macs3-runner] tagalign=${TAGALIGN_GZ}" >&2
if [[ "${MODE}" == "shift-tag" || "${MODE}" == "both" ]]; then
  echo "[macs3-runner] shiftTAG peaks prefix=${OUTDIR}/${PREFIX}.macs3_shiftTAG" >&2
fi
if [[ "${MODE}" == "defaults" || "${MODE}" == "both" ]]; then
  echo "[macs3-runner] defaults peaks prefix=${OUTDIR}/${PREFIX}.macs3_defaults" >&2
fi
