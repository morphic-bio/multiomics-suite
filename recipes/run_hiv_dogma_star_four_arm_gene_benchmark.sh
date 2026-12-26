#!/usr/bin/env bash
set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/star_runtime.sh"

STAR_SUITE_DIR="${STAR_SUITE_DIR:-${MULTIOMICS_DEFAULT_STAR_ROOT}}"
STAR_BIN_DEFAULTED=1
[[ "${STAR_BIN+x}" == "x" ]] && STAR_BIN_DEFAULTED=0
STAR_BIN="${STAR_BIN:-${MULTIOMICS_DEFAULT_BIN}}"
CHROMAP_SUITE_DIR="${CHROMAP_SUITE_DIR:-/data/Chromap-suite-atac-sampling-20260916}"
RAPIDMACS_DIR="${RAPIDMACS_DIR:-${CHROMAP_SUITE_DIR}/third_party/rapidmacs}"

SOURCE_FASTQ="${HIV_DOGMA_FASTQ_DIR:-/data/hiv_dogma_gse239916/star_four_arm_full/fastq}"
OUTPUT_ROOT="${HIV_DOGMA_STAR_GENE_BENCH_ROOT:-/data/hiv_dogma_gse239916/star_four_arm_gene_benchmark}"
RUN_ID="${HIV_DOGMA_STAR_GENE_RUN_ID:-star_gene_yw8_$(date -u +%Y%m%dT%H%M%SZ)}"
THREADS="${HIV_DOGMA_STAR_THREADS:-32}"
MACS3_QVALUE="${HIV_DOGMA_STAR_MACS3_QVALUE:-}"
ATAC_BARCODE_SAMPLE_LIMIT=20000000

GENOME="${HIV_DOGMA_STAR_GENOME:-/data/autoindex_98_32/pe_index}"
GEX_WL="${HIV_DOGMA_GEX_WHITELIST:-/data/GEX_whitelist/737K-arc-v1.txt}"
ATAC_WL="${HIV_DOGMA_ATAC_WHITELIST:-/data/atac-seq/benchmarks/pbmc_unsorted_3k_100k/chromap_index/737K-arc-v1_atac.txt}"
ATAC2GEX="${HIV_DOGMA_ATAC2GEX:-/data/atac-seq/benchmarks/pbmc_unsorted_3k_100k/chromap_index/atac2gex.tsv}"
CHROMAP_FASTA="${HIV_DOGMA_CHROMAP_FASTA:-/data/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa}"
CHROMAP_IDX="${HIV_DOGMA_CHROMAP_INDEX:-/data/catatac_gse288996/refs/GRCh38-arc.chromap.idx}"
DOGMA_REFS="${HIV_DOGMA_REFS:-/data/hiv_dogma_gse239916/refs}"
HIV_STATE_COUNTS="${HIV_DOGMA_HIV_STATE_COUNTS:-/data/hiv_dogma_gse239916/star_four_arm_full/hiv_state_counts.tsv}"

FORCE="0"
DRY_RUN="0"
SKIP_ACTIVE_CHECK="0"

usage() {
  cat <<'EOF'
Usage:
  run_hiv_dogma_star_four_arm_gene_benchmark.sh [options]

Runs the DOGMA-HIV YW8 four-arm STAR-suite benchmark from existing FASTQs, with
both RNA count surfaces emitted:

  --soloFeatures Gene GeneFull
  --soloCrGexFeature genefull

GeneFull remains the ED/cell-calling and merged feature-MEX surface. Gene is the
paper-compatible exonic comparison surface and should be compared from
Solo.out/Gene, subset to the GeneFull ED barcode set when a STAR-called cell
universe is required. Do not use Gene to replace the primary DOGMA-HIV MuData
RNA layer; the MuData should keep GeneFull counts and STAR cell calls together.

Options:
  --atac-barcode-sample-limit N  whitelist observations for ATAC learning (20000000; 0 = all)
  --read-files-bgzf-mode MODE GEX input: auto, off, or range (default auto)
  --feature-bgzf-mode MODE    feature input: auto, off, or range (default auto)
  --bgzf-reader-threads N     inflater pool size (0 derives from STAR budget)
  --read-files-command CMD   optional GEX decompressor, e.g. rapidgzip -d -c -P 4
  --star-suite-dir PATH    Clean pinned STAR source checkout
  --star-bin PATH          STAR-suite binary
  --source-fastq PATH      Directory with gex_R{1,2}, adt_R{1,2}, atac_R1,
                           atac_barcode, and atac_R3 FASTQs
  --output-root PATH       Benchmark output root
  --run-id ID              Run directory name under output-root
  --threads N              STAR/Chromap/peak threads
  --macs3-qvalue Q         Use MACS3 FRAG q-value/FDR threshold for inline ATAC peaks
  --genome-dir PATH        STAR genomeDir
  --gex-whitelist PATH     ARC GEX whitelist
  --atac-whitelist PATH    ARC ATAC whitelist
  --atac2gex PATH          ATAC-to-GEX barcode translation TSV
  --chromap-fasta PATH     Chromap reference FASTA
  --chromap-index PATH     Chromap index
  --dogma-refs PATH        Directory with DOGMA protein/state feature refs
  --hiv-state-counts PATH  Table-backed HIV state count TSV
  --force                  Remove an existing run directory with the same id
  --skip-active-check      Do not check for another active STAR process
  --dry-run                Write manifests/config and print the command only
  --help                   Show this help
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --atac-barcode-sample-limit) ATAC_BARCODE_SAMPLE_LIMIT="$2"; shift 2 ;;
    --read-files-bgzf-mode) MULTIOMICS_GEX_BGZF_MODE="$2"; shift 2 ;;
    --feature-bgzf-mode) MULTIOMICS_FEATURE_BGZF_MODE="$2"; shift 2 ;;
    --bgzf-reader-threads) MULTIOMICS_BGZF_THREADS="$2"; shift 2 ;;
    --read-files-command) MULTIOMICS_READ_FILES_COMMAND="$2"; shift 2 ;;
    --star-suite-dir) STAR_SUITE_DIR="$2"; shift 2 ;;
    --star-bin) STAR_BIN="$2"; STAR_BIN_DEFAULTED=0; shift 2 ;;
    --source-fastq) SOURCE_FASTQ="$2"; shift 2 ;;
    --output-root) OUTPUT_ROOT="$2"; shift 2 ;;
    --run-id) RUN_ID="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --macs3-qvalue) MACS3_QVALUE="$2"; shift 2 ;;
    --genome-dir) GENOME="$2"; shift 2 ;;
    --gex-whitelist) GEX_WL="$2"; shift 2 ;;
    --atac-whitelist) ATAC_WL="$2"; shift 2 ;;
    --atac2gex) ATAC2GEX="$2"; shift 2 ;;
    --chromap-fasta) CHROMAP_FASTA="$2"; shift 2 ;;
    --chromap-index) CHROMAP_IDX="$2"; shift 2 ;;
    --dogma-refs) DOGMA_REFS="$2"; shift 2 ;;
    --hiv-state-counts) HIV_STATE_COUNTS="$2"; shift 2 ;;
    --force) FORCE="1"; shift ;;
    --skip-active-check) SKIP_ACTIVE_CHECK="1"; shift ;;
    --dry-run) DRY_RUN="1"; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unknown argument $1" >&2; usage >&2; exit 1 ;;
  esac
done

if [[ "${STAR_BIN_DEFAULTED}" == "1" ]]; then
  STAR_BIN="${MULTIOMICS_DEFAULT_BIN}"
fi

SOURCE_FASTQ="$(realpath "${SOURCE_FASTQ}")"
OUTPUT_ROOT="$(realpath -m "${OUTPUT_ROOT}")"
RUN_DIR="${OUTPUT_ROOT}/${RUN_ID}"
LIB_ROOT="${RUN_DIR}/input_libraries"
LOG_DIR="${RUN_DIR}/logs"
TMP_ROOT="${OUTPUT_ROOT}/tmp"
STAR_TMP="${TMP_ROOT}/${RUN_ID}_star_tmp"
CHROMAP_TMP="${TMP_ROOT}/${RUN_ID}_chromap_tmp"
CONFIG="${RUN_DIR}/pf_multi_config_four_arm_gene.csv"
CMD_TXT="${RUN_DIR}/rendered_star_command.txt"
RUN_RECORD="${RUN_DIR}/RUN_RECORD.txt"

PROTEIN_FEATURE_REF="${DOGMA_REFS}/YW8_viremic_protein_feature_ref.csv"
STATE_FEATURE_REF="${DOGMA_REFS}/YW8_viremic_state_feature_ref.csv"

multiomics_runtime_setup

for required in \
  "${STAR_BIN}" \
  "${GENOME}" \
  "${SOURCE_FASTQ}/gex_R1.fastq.gz" \
  "${SOURCE_FASTQ}/gex_R2.fastq.gz" \
  "${SOURCE_FASTQ}/adt_R1.fastq.gz" \
  "${SOURCE_FASTQ}/adt_R2.fastq.gz" \
  "${SOURCE_FASTQ}/atac_R1.fastq.gz" \
  "${SOURCE_FASTQ}/atac_barcode.fastq.gz" \
  "${SOURCE_FASTQ}/atac_R3.fastq.gz" \
  "${GEX_WL}" \
  "${ATAC_WL}" \
  "${ATAC2GEX}" \
  "${CHROMAP_FASTA}" \
  "${CHROMAP_IDX}" \
  "${PROTEIN_FEATURE_REF}" \
  "${STATE_FEATURE_REF}" \
  "${HIV_STATE_COUNTS}"
do
  [[ -e "${required}" ]] || { echo "ERROR: missing required input ${required}" >&2; exit 1; }
done

if [[ -e "${RUN_DIR}" ]]; then
  if [[ "${FORCE}" == "1" ]]; then
    rm -rf "${RUN_DIR}" "${STAR_TMP}" "${CHROMAP_TMP}"
  else
    echo "ERROR: existing STAR run directory ${RUN_DIR}; pass --force or choose --run-id" >&2
    exit 1
  fi
fi

if [[ "${DRY_RUN}" != "1" && "${SKIP_ACTIVE_CHECK}" != "1" ]] && pgrep -x 'STAR|multiomics' >/dev/null 2>&1; then
  echo "ERROR: STAR or multiomics is already running; keep benchmark runs serialized" >&2
  exit 1
fi

mkdir -p \
  "${LIB_ROOT}/gex" \
  "${LIB_ROOT}/adt" \
  "${LIB_ROOT}/atac" \
  "${LOG_DIR}" \
  "${TMP_ROOT}" \
  "${CHROMAP_TMP}"

ln -sfn "${SOURCE_FASTQ}/gex_R1.fastq.gz" "${LIB_ROOT}/gex/YW8_GEX_R1_001.fastq.gz"
ln -sfn "${SOURCE_FASTQ}/gex_R2.fastq.gz" "${LIB_ROOT}/gex/YW8_GEX_R2_001.fastq.gz"
ln -sfn "${SOURCE_FASTQ}/adt_R1.fastq.gz" "${LIB_ROOT}/adt/YW8_ADT_R1_001.fastq.gz"
ln -sfn "${SOURCE_FASTQ}/adt_R2.fastq.gz" "${LIB_ROOT}/adt/YW8_ADT_R2_001.fastq.gz"
ln -sfn "${SOURCE_FASTQ}/atac_R1.fastq.gz" "${LIB_ROOT}/atac/YW8_ATAC_R1_001.fastq.gz"
ln -sfn "${SOURCE_FASTQ}/atac_barcode.fastq.gz" "${LIB_ROOT}/atac/YW8_ATAC_R2_001.fastq.gz"
ln -sfn "${SOURCE_FASTQ}/atac_R3.fastq.gz" "${LIB_ROOT}/atac/YW8_ATAC_R3_001.fastq.gz"

cat > "${CONFIG}" <<EOF
[libraries]
fastqs,sample,library_type,feature_types,star_chemistry,star_library_id,star_feature_ref,star_whitelist,star_input_format
${LIB_ROOT}/gex,YW8,Gene Expression,Gene Expression,TRU,gex_yw8,,,fastq
${LIB_ROOT}/adt,YW8,Antibody Capture,Protein,TRU,adt_yw8,${PROTEIN_FEATURE_REF},${GEX_WL},fastq
${HIV_STATE_COUNTS},YW8,Custom,Custom,TRU,hiv_state_yw8,${STATE_FEATURE_REF},${GEX_WL},table
EOF

"${STAR_RUNTIME}" --runtime-check

record_component() {
  local label="$1"
  local dir="$2"
  if [[ -e "${dir}/.git" ]]; then
    printf '%s_path=%s\n' "${label}" "${dir}"
    git -C "${dir}" rev-parse HEAD 2>/dev/null | sed "s/^/${label}_commit=/" || true
    git -C "${dir}" status --short 2>/dev/null | sed "s/^/${label}_status=/" || true
  fi
}

{
  printf 'date_utc=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  printf 'scope=full DOGMA-HIV YW8 STAR-suite four-arm benchmark; RNA+ATAC+ADT+HIV state\n'
  printf 'rna_comparison_surface=Solo.out/Gene\n'
  printf 'rna_cell_call_surface=Solo.out/GeneFull\n'
  printf 'merged_feature_mex_gex_surface=GeneFull\n'
  printf 'source_fastq=%s\n' "${SOURCE_FASTQ}"
  printf 'output_root=%s\n' "${OUTPUT_ROOT}"
  printf 'run_id=%s\n' "${RUN_ID}"
  printf 'threads=%s\n' "${THREADS}"
  printf 'macs3_qvalue=%s\n' "${MACS3_QVALUE}"
  printf 'star_bin=%s\n' "${STAR_BIN}"
  "${STAR_BIN}" --version 2>&1 | sed 's/^/star_binary_version=/' || true
  printf 'genome_dir=%s\n' "${GENOME}"
  printf 'gex_whitelist=%s\n' "${GEX_WL}"
  printf 'atac_whitelist=%s\n' "${ATAC_WL}"
  printf 'atac2gex=%s\n' "${ATAC2GEX}"
  printf 'chromap_fasta=%s\n' "${CHROMAP_FASTA}"
  printf 'chromap_index=%s\n' "${CHROMAP_IDX}"
  printf 'protein_feature_ref=%s\n' "${PROTEIN_FEATURE_REF}"
  printf 'state_feature_ref=%s\n' "${STATE_FEATURE_REF}"
  printf 'hiv_state_counts=%s\n' "${HIV_STATE_COUNTS}"
  record_component star_suite "${STAR_SUITE_DIR}"
  record_component chromap_suite "${CHROMAP_SUITE_DIR}"
  record_component rapidmacs "${RAPIDMACS_DIR}"
  "${STAR_RUNTIME}" --runtime-check
} > "${RUN_RECORD}"

CMD=(
  "${STAR_RUNTIME}"
  --runThreadN "${THREADS}"
  --genomeDir "${GENOME}"
  --readFilesIn "${SOURCE_FASTQ}/gex_R2.fastq.gz" "${SOURCE_FASTQ}/gex_R1.fastq.gz"
  --outFileNamePrefix "${RUN_DIR}/"
  --outTmpDir "${STAR_TMP}/"
  --outSAMtype None
  --clipAdapterType CellRanger4
  --clip3pPolyG yes
  --alignEndsType Local
  --chimSegmentMin 1000000
  --soloType CB_UMI_Simple
  --soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 12
  --soloBarcodeReadLength 0
  --soloCBwhitelist "${GEX_WL}"
  --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts
  --soloUMIfiltering MultiGeneUMI_CR
  --soloUMIdedup 1MM_CR
  --soloMultiMappers Unique
  --soloCellFilter EmptyDrops_CR
  --soloCbUbRequireTogether no
  --soloStrand Forward
  --soloFeatures Gene GeneFull
  --soloCrGexFeature genefull
  --soloCrMultimapRescue yes
  --soloInlineHashMode no
  --pfMultiConfig "${CONFIG}"
  --crWhitelist "${GEX_WL}"
  --crChemistry TRU
  --crOutputChemistry TRU
  --crMinUmi 10
  --defaultCrCompat yes
  --dynamicThreadInterface 1
  --dynamicThreadTelemetry 1
  --crAssignConsumerThreads -1
  --crAssignSearchThreads 1
  --chromapAtacEnable 1
  --chromapAtacStartMode concurrent
  --chromapAtacReferenceFasta "${CHROMAP_FASTA}"
  --chromapAtacIndex "${CHROMAP_IDX}"
  --chromapAtacRead1 "${SOURCE_FASTQ}/atac_R1.fastq.gz"
  --chromapAtacRead2 "${SOURCE_FASTQ}/atac_R3.fastq.gz"
  --chromapAtacBarcode "${SOURCE_FASTQ}/atac_barcode.fastq.gz"
  --chromapAtacReadFormat "bc:8:23:-"
  --chromapAtacBarcodeWhitelist "${ATAC_WL}"
  --chromapAtacBarcodeSampleLimit "${ATAC_BARCODE_SAMPLE_LIMIT}"
  --chromapAtacBarcodeTranslate "${ATAC2GEX}"
  --chromapAtacBarcodeTranslateFromFirst 1
  --chromapAtacOutputFormat BAM
  --chromapAtacOutputFragments "${RUN_DIR}/atac_possorted.bam"
  --chromapAtacSecondaryFragments "${RUN_DIR}/atac_fragments.bin"
  --chromapAtacSortBam 1
  --chromapAtacSummary "${RUN_DIR}/chromap_summary.csv"
  --chromapAtacThreads "${THREADS}"
  --chromapAtacLowMem 1
  --chromapAtacMacs3FragLowMem 1
  --chromapAtacTempDir "${CHROMAP_TMP}"
  --chromapAtacTn5ShiftMode classical
  --multiomeAtacPeakMexInline yes
  --multiomeAtacPeakMetricsTsv "${RUN_DIR}/atac/atac_metrics.tsv"
  --multiomeAtacPeakMexOutDir "${RUN_DIR}/atac/peak_mex"
  --multiomeAtacPeakNarrowPeak "${RUN_DIR}/atac/atac_peaks.narrowPeak"
  --multiomeAtacPeakSummits "${RUN_DIR}/atac/atac_summits.bed"
  --multiomeAtacPeakThreads "${THREADS}"
)
if [[ -n "${MACS3_QVALUE}" ]]; then
  CMD+=(--chromapAtacMacs3FragQvalue "${MACS3_QVALUE}")
fi

printf '%q ' "${CMD[@]}" > "${CMD_TXT}"
printf '\n' >> "${CMD_TXT}"

echo "STAR Gene benchmark run dir: ${RUN_DIR}"
echo "pf-multi config: ${CONFIG}"
echo "Run record: ${RUN_RECORD}"
echo "Command: $(cat "${CMD_TXT}")"

if [[ "${DRY_RUN}" == "1" ]]; then
  multiomics_runtime_print
  exit 0
fi

printf 'launch_utc=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "${RUN_RECORD}"
set +e
/usr/bin/time -v -o "${LOG_DIR}/time_star_gene.log" "${CMD[@]}" 2>&1 | tee "${LOG_DIR}/star_gene_stdout.log"
status="${PIPESTATUS[0]}"
set -e
printf 'finish_utc=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "${RUN_RECORD}"
printf 'exit_status=%s\n' "${status}" >> "${RUN_RECORD}"
if [[ "${status}" -eq 0 ]]; then
  echo "OUT_DIR=${RUN_DIR}" > "${OUTPUT_ROOT}/LAST_STAR_GENE_OUT_DIR.txt"
  echo "STAR Gene benchmark completed: ${RUN_DIR}"
else
  echo "ERROR: STAR Gene benchmark failed with exit ${status}; see ${LOG_DIR}" >&2
fi
exit "${status}"
