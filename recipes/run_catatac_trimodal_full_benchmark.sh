#!/usr/bin/env bash
set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/star_runtime.sh"

STAR_SUITE_DIR="${STAR_SUITE_DIR:-${MULTIOMICS_DEFAULT_STAR_ROOT}}"
STAR_BIN_DEFAULTED=1
[[ "${STAR_BIN+x}" == "x" ]] && STAR_BIN_DEFAULTED=0
STAR_BIN="${STAR_BIN:-${MULTIOMICS_DEFAULT_BIN}}"
ATAC_PEAK_MEX_BIN="${ATAC_PEAK_MEX_BIN:-${MULTIOMICS_DEFAULT_BIN}}"

OUTPUT_ROOT="${CATATAC_FULL_BENCH_ROOT:-/data/catatac_gse288996/full_bench}"
RUN_ID="${CATATAC_FULL_RUN_ID:-catatac_trimodal_full_$(date -u +%Y%m%dT%H%M%SZ)}"
THREADS="${CATATAC_FULL_THREADS:-16}"
MACS3_QVALUE="${CATATAC_FULL_MACS3_QVALUE:-0.05}"
ATAC_BARCODE_SAMPLE_LIMIT=20000000

GENOME="${CATATAC_FULL_GENOME:-/data/autoindex_98_32/pe_index}"
GEX_FASTQ_DIR="${CATATAC_FULL_GEX_FASTQ_DIR:-/data/catatac_gse288996/fastq/GEX}"
GEX_R1="${CATATAC_FULL_GEX_R1:-${GEX_FASTQ_DIR}/SRR32265752_1.fastq.gz}"
GEX_R2="${CATATAC_FULL_GEX_R2:-${GEX_FASTQ_DIR}/SRR32265752_2.fastq.gz}"
ATAC_FASTQ_DIR="${CATATAC_FULL_ATAC_FASTQ_DIR:-/data/catatac_gse288996/fastq/ATAC}"
ATAC_R1="${CATATAC_FULL_ATAC_R1:-${ATAC_FASTQ_DIR}/SRR32265760_1.fastq.gz}"
ATAC_R2="${CATATAC_FULL_ATAC_R2:-${ATAC_FASTQ_DIR}/SRR32265760_2.fastq.gz}"
ATAC_R3="${CATATAC_FULL_ATAC_R3:-${ATAC_FASTQ_DIR}/SRR32265760_3.fastq.gz}"
GUIDE_DIR="${CATATAC_FULL_GUIDE_DIR:-/data/catatac_gse288996/guide_redump/full_rnamed}"

FEATURE_REF="${CATATAC_FULL_FEATURE_REF:-${STAR_SUITE_DIR}/core/features/process_features/feature_lists/catatac_crispri_guide_capture.csv}"
GEX_WL="${CATATAC_FULL_GEX_WHITELIST:-/data/GEX_whitelist/737K-arc-v1.txt}"
ATAC_WL="${CATATAC_FULL_ATAC_WHITELIST:-/data/atac-seq/benchmarks/pbmc_unsorted_3k_100k/chromap_index/737K-arc-v1_atac.txt}"
ATAC2GEX="${CATATAC_FULL_ATAC2GEX:-/data/atac-seq/benchmarks/pbmc_unsorted_3k_100k/chromap_index/atac2gex.tsv}"
CHROMAP_FASTA="${CATATAC_FULL_CHROMAP_FASTA:-/data/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa}"
CHROMAP_IDX="${CATATAC_FULL_CHROMAP_INDEX:-/data/catatac_gse288996/refs/GRCh38-arc.chromap.idx}"

GUIDE_LIBRARY_ID="${CATATAC_FULL_GUIDE_LIBRARY_ID:-catatac_guide_dmso1}"
CS1="${CATATAC_FULL_CAPTURE_SEQUENCE_1:-CAAGTTGATAACGGACTAGCC}"
CS2="${CATATAC_FULL_CAPTURE_SEQUENCE_2:-CAAGTTGTAAACGGACTAGCC}"

DRY_RUN="0"
FORCE="0"
SKIP_ACTIVE_CHECK="0"
RUN_SIGNAC_PROFILE="0"

usage() {
  cat <<'EOF'
Usage:
  run_catatac_trimodal_full_benchmark.sh [options]

Renders or runs the full CAT-ATAC DMSO1 trimodal STAR-suite benchmark:
GEX + Chromap ATAC + CRISPR guide capture in one STAR process, with ambient-FDR
guide calling and inline librapidmacs FRAG q-value peak MEX enabled.

This is the production-scale counterpart to the downsample smoke recipe. It
does not use --readMapNumber; every arm consumes the full local FASTQs.
Downstream CAT-ATAC parity must use the finalized 12,220 knee/rescue cell
universe, not the larger candidate-style filtered matrix from generic STAR
verification.

Options:
  --atac-barcode-sample-limit N  whitelist observations for ATAC learning (20000000; 0 = all)
  --read-files-bgzf-mode MODE GEX input: auto, off, or range (default auto)
  --feature-bgzf-mode MODE    feature input: auto, off, or range (default auto)
  --bgzf-reader-threads N     inflater pool size (0 derives from STAR budget)
  --read-files-command CMD   optional GEX decompressor, e.g. rapidgzip -d -c -P 4
  --star-suite-dir PATH      STAR-suite checkout
  --star-bin PATH            multiomics binary
  --atac-peak-mex-bin PATH   multiomics executable (atac-peak-mex subcommand)
  --output-root PATH         benchmark output root
  --run-id ID                output directory name under output-root
  --threads N                STAR/Chromap/helper threads
  --macs3-qvalue Q           inline FRAG q-value threshold
  --genome-dir PATH          STAR genomeDir
  --gex-r1 PATH              GEX barcode/UMI FASTQ
  --gex-r2 PATH              GEX cDNA FASTQ
  --atac-r1 PATH             ATAC read 1 FASTQ
  --atac-r2 PATH             ATAC barcode FASTQ
  --atac-r3 PATH             ATAC read 2 FASTQ
  --guide-dir PATH           Full guide FASTQ directory
  --feature-ref PATH         CAT-ATAC guide feature reference
  --gex-whitelist PATH       ARC GEX whitelist
  --atac-whitelist PATH      ARC ATAC whitelist
  --atac2gex PATH            ATAC-to-GEX barcode translation TSV
  --chromap-fasta PATH       Chromap reference FASTA
  --chromap-index PATH       Chromap index
  --run-signac-profile       Also run standalone Signac/MACS BED-profile peak MEX
  --force                    Remove existing run directory with the same id
  --skip-active-check        Do not check for another active STAR process
  --dry-run                  Write manifests/config and print the command only
  --help                     Show this help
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
    --atac-peak-mex-bin) ATAC_PEAK_MEX_BIN="$2"; shift 2 ;;
    --output-root) OUTPUT_ROOT="$2"; shift 2 ;;
    --run-id) RUN_ID="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --macs3-qvalue) MACS3_QVALUE="$2"; shift 2 ;;
    --genome-dir) GENOME="$2"; shift 2 ;;
    --gex-r1) GEX_R1="$2"; shift 2 ;;
    --gex-r2) GEX_R2="$2"; shift 2 ;;
    --atac-r1) ATAC_R1="$2"; shift 2 ;;
    --atac-r2) ATAC_R2="$2"; shift 2 ;;
    --atac-r3) ATAC_R3="$2"; shift 2 ;;
    --guide-dir) GUIDE_DIR="$2"; shift 2 ;;
    --feature-ref) FEATURE_REF="$2"; shift 2 ;;
    --gex-whitelist) GEX_WL="$2"; shift 2 ;;
    --atac-whitelist) ATAC_WL="$2"; shift 2 ;;
    --atac2gex) ATAC2GEX="$2"; shift 2 ;;
    --chromap-fasta) CHROMAP_FASTA="$2"; shift 2 ;;
    --chromap-index) CHROMAP_IDX="$2"; shift 2 ;;
    --run-signac-profile) RUN_SIGNAC_PROFILE="1"; shift ;;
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

STAR_SUITE_DIR="$(realpath -m "${STAR_SUITE_DIR}")"
STAR_BIN="$(realpath -m "${STAR_BIN}")"
ATAC_PEAK_MEX_BIN="$(realpath -m "${ATAC_PEAK_MEX_BIN}")"
OUTPUT_ROOT="$(realpath -m "${OUTPUT_ROOT}")"
RUN_DIR="${OUTPUT_ROOT}/${RUN_ID}"
STAR_RUN="${RUN_DIR}/star_run"
STAR_TMP="${RUN_DIR}/star_tmp"
CHROMAP_TMP="${RUN_DIR}/chromap_tmp"
LOG_DIR="${RUN_DIR}/logs"
PF_CONFIG="${RUN_DIR}/pf_multi_config.csv"
CMD_TXT="${RUN_DIR}/rendered_star_command.txt"
RUN_RECORD="${RUN_DIR}/RUN_RECORD.txt"
VERIFY_SCRIPT="${MULTIOMICS_REPO_ROOT}/tests/catatac_trimodal_downsample_verify.py"

multiomics_runtime_setup

for required in \
  "${STAR_BIN}" \
  "${GENOME}/Genome" \
  "${GEX_R1}" \
  "${GEX_R2}" \
  "${ATAC_R1}" \
  "${ATAC_R2}" \
  "${ATAC_R3}" \
  "${GUIDE_DIR}" \
  "${FEATURE_REF}" \
  "${GEX_WL}" \
  "${ATAC_WL}" \
  "${ATAC2GEX}" \
  "${CHROMAP_FASTA}" \
  "${CHROMAP_IDX}" \
  "${VERIFY_SCRIPT}"
do
  [[ -e "${required}" ]] || { echo "ERROR: missing required input ${required}" >&2; exit 1; }
done
if [[ "${RUN_SIGNAC_PROFILE}" == "1" ]]; then
  [[ -x "${ATAC_PEAK_MEX_BIN}" ]] || { echo "ERROR: missing executable ${ATAC_PEAK_MEX_BIN}" >&2; exit 1; }
  "${STAR_RUNTIME}" --helper-check "${ATAC_PEAK_MEX_BIN}"
fi

if [[ -e "${RUN_DIR}" ]]; then
  if [[ "${FORCE}" == "1" ]]; then
    rm -rf "${RUN_DIR}"
  else
    echo "ERROR: existing run directory ${RUN_DIR}; pass --force or choose --run-id" >&2
    exit 1
  fi
fi

if [[ "${DRY_RUN}" != "1" && "${SKIP_ACTIVE_CHECK}" != "1" ]] && pgrep -x 'STAR|multiomics' >/dev/null 2>&1; then
  echo "ERROR: STAR or multiomics is already running; keep benchmark runs serialized" >&2
  exit 1
fi

mkdir -p "${RUN_DIR}" "${STAR_RUN}" "${CHROMAP_TMP}" "${LOG_DIR}"

cat > "${PF_CONFIG}" <<EOF
[libraries]
fastqs,sample,library_type,feature_types,star_chemistry,star_library_id,star_feature_ref,star_whitelist,star_layout,star_barcode_read,star_barcode_format,star_umi_read,star_umi_start,star_umi_length,star_feature_read,star_capture_read,star_capture_sequences,star_capture_max_hamming,star_barcode_output_map,star_feature_search_mode,star_max_hamming
${GEX_FASTQ_DIR},DMSO1,Gene Expression,Gene Expression,TRU,gex_dmso1,,,,
${GUIDE_DIR},DMSO1,CRISPR Guide Capture,CRISPR Guide Capture,,${GUIDE_LIBRARY_ID},${FEATURE_REF},${ATAC_WL},catatac_guide,R2,bc:8:23:-,R1,0,12,R3,R1,${CS1}|${CS2},0,${ATAC2GEX},free,1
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
  printf 'scope=full CAT-ATAC DMSO1 STAR-suite trimodal benchmark; RNA+ATAC+CRISPR guide\n'
  printf 'cat_cell_universe_note=downstream parity uses finalized 12220 knee/rescue cells, not the 18K candidate-style matrix\n'
  printf 'output_root=%s\n' "${OUTPUT_ROOT}"
  printf 'run_id=%s\n' "${RUN_ID}"
  printf 'threads=%s\n' "${THREADS}"
  printf 'macs3_qvalue=%s\n' "${MACS3_QVALUE}"
  printf 'star_bin=%s\n' "${STAR_BIN}"
  "${STAR_BIN}" --version 2>&1 | sed 's/^/star_binary_version=/' || true
  printf 'genome_dir=%s\n' "${GENOME}"
  printf 'gex_r1=%s\n' "${GEX_R1}"
  printf 'gex_r2=%s\n' "${GEX_R2}"
  printf 'atac_r1=%s\n' "${ATAC_R1}"
  printf 'atac_r2_barcode=%s\n' "${ATAC_R2}"
  printf 'atac_r3=%s\n' "${ATAC_R3}"
  printf 'guide_dir=%s\n' "${GUIDE_DIR}"
  printf 'feature_ref=%s\n' "${FEATURE_REF}"
  printf 'gex_whitelist=%s\n' "${GEX_WL}"
  printf 'atac_whitelist=%s\n' "${ATAC_WL}"
  printf 'atac2gex=%s\n' "${ATAC2GEX}"
  printf 'chromap_fasta=%s\n' "${CHROMAP_FASTA}"
  printf 'chromap_index=%s\n' "${CHROMAP_IDX}"
  printf 'run_signac_profile=%s\n' "${RUN_SIGNAC_PROFILE}"
  record_component star_suite "${STAR_SUITE_DIR}"
  "${STAR_RUNTIME}" --runtime-check
} > "${RUN_RECORD}"

CMD=(
  "${STAR_RUNTIME}"
  --runThreadN "${THREADS}"
  --genomeDir "${GENOME}"
  --readFilesIn "${GEX_R2}" "${GEX_R1}"
  --outFileNamePrefix "${STAR_RUN}/"
  --outTmpDir "${STAR_TMP}"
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
  --soloFeatures GeneFull
  --soloCrGexFeature genefull
  --soloCrMultimapRescue yes
  --soloInlineHashMode no
  --defaultCrCompat yes
  --pfMultiConfig "${PF_CONFIG}"
  --crWhitelist "${GEX_WL}"
  --crFeatureRef "${FEATURE_REF}"
  --crGuideCaller auto
  --crGuideFdr 0.01
  --crGuideFdrMinUmi 1
  --crGuideFdrEmitQvalues sparse
  --dynamicThreadInterface 1
  --dynamicThreadTelemetry 1
  --crAssignConsumerThreads -1
  --crAssignSearchThreads 1
  --chromapAtacEnable 1
  --chromapAtacStartMode concurrent
  --chromapAtacReferenceFasta "${CHROMAP_FASTA}"
  --chromapAtacIndex "${CHROMAP_IDX}"
  --chromapAtacRead1 "${ATAC_R1}"
  --chromapAtacRead2 "${ATAC_R3}"
  --chromapAtacBarcode "${ATAC_R2}"
  --chromapAtacReadFormat "bc:8:23:-"
  --chromapAtacBarcodeWhitelist "${ATAC_WL}"
  --chromapAtacBarcodeSampleLimit "${ATAC_BARCODE_SAMPLE_LIMIT}"
  --chromapAtacBarcodeTranslate "${ATAC2GEX}"
  --chromapAtacBarcodeTranslateFromFirst 1
  --chromapAtacOutputFormat BAM
  --chromapAtacOutputFragments "${STAR_RUN}/atac_possorted.bam"
  --chromapAtacSecondaryFragments "${STAR_RUN}/atac_fragments.bin"
  --chromapAtacSortBam 1
  --chromapAtacSummary "${STAR_RUN}/chromap_summary.csv"
  --chromapAtacThreads "${THREADS}"
  --chromapAtacLowMem 1
  --chromapAtacLowMemRam 0
  --chromapAtacMacs3FragLowMem 1
  --chromapAtacTempDir "${CHROMAP_TMP}"
  --chromapAtacTn5ShiftMode classical
  --multiomeAtacPeakMexInline yes
  --multiomeAtacPeakMexOutDir "${STAR_RUN}/atac/peak_mex"
  --multiomeAtacPeakNarrowPeak "${STAR_RUN}/atac/atac_peaks.narrowPeak"
  --multiomeAtacPeakSummits "${STAR_RUN}/atac/atac_summits.bed"
  --multiomeAtacPeakMetricsTsv "${STAR_RUN}/atac/atac_metrics.tsv"
  --multiomeAtacPeakThreads "${THREADS}"
)
if [[ -n "${MACS3_QVALUE}" ]]; then
  CMD+=(--chromapAtacMacs3FragQvalue "${MACS3_QVALUE}")
fi

printf '%q ' "${CMD[@]}" > "${CMD_TXT}"
printf '\n' >> "${CMD_TXT}"
{
  printf '#!/usr/bin/env bash\n'
  printf 'set -euo pipefail\n'
  printf '/usr/bin/time -v -o %q \\\n' "${LOG_DIR}/time_trimodal.log"
  printf '  %q' "${CMD[0]}"
  for ((i = 1; i < ${#CMD[@]}; ++i)); do
    printf ' \\\n  %q' "${CMD[$i]}"
  done
  printf '\n'
} > "${RUN_DIR}/RUN_STAR_TRIMODAL_FULL.sh"
chmod +x "${RUN_DIR}/RUN_STAR_TRIMODAL_FULL.sh"

echo "CAT-ATAC full trimodal benchmark run dir: ${RUN_DIR}"
echo "pf-multi config: ${PF_CONFIG}"
echo "Run record: ${RUN_RECORD}"
echo "Command: $(cat "${CMD_TXT}")"
if [[ "${RUN_SIGNAC_PROFILE}" == "1" ]]; then
  echo "Signac-profile sidecar will run after STAR completes."
fi

if [[ "${DRY_RUN}" == "1" ]]; then
  multiomics_runtime_print
  exit 0
fi

printf 'launch_utc=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "${RUN_RECORD}"
set +e
/usr/bin/time -v -o "${LOG_DIR}/time_trimodal.log" "${CMD[@]}" 2>&1 | tee "${LOG_DIR}/star_stdout.log"
STAR_EXIT="${PIPESTATUS[0]}"
set -e
printf '%s\n' "${STAR_EXIT}" > "${LOG_DIR}/star_exit_code.txt"

VERIFY_EXIT=0
python3 "${VERIFY_SCRIPT}" \
  --star-run "${STAR_RUN}" \
  --gex-whitelist "${GEX_WL}" \
  --guide-library-id "${GUIDE_LIBRARY_ID}" \
  --expect-atac-peak-mex yes \
  --report "${RUN_DIR}/trimodal_verify.json" \
  || VERIFY_EXIT=$?

if [[ "${STAR_EXIT}" -eq 0 && "${VERIFY_EXIT}" -eq 0 && "${RUN_SIGNAC_PROFILE}" == "1" ]]; then
  SIGNAC_DIR="${STAR_RUN}/signac_atac"
  mkdir -p "${SIGNAC_DIR}"
  "${ATAC_PEAK_MEX_BIN}" atac-peak-mex \
    --sidecar "${STAR_RUN}/atac_fragments.bin" \
    --barcode-translate "${ATAC2GEX}" \
    --barcode-translate-from-first \
    --call-peaks-from-sidecar \
    --peak-call-mode macs-bed \
    --macs-profile signac-atac \
    --peaks "${SIGNAC_DIR}/atac_peaks.narrowPeak" \
    --summits-out "${SIGNAC_DIR}/atac_summits.bed" \
    --out-dir "${SIGNAC_DIR}/peak_mex" \
    --metrics-tsv "${SIGNAC_DIR}/atac_metrics.tsv" \
    --temp-dir "${SIGNAC_DIR}/tmp" \
    --keep-intermediates-dir "${SIGNAC_DIR}/keep" \
    --threads "${THREADS}" \
    --force \
    >"${LOG_DIR}/signac_atac_peak_mex.stdout" \
    2>"${LOG_DIR}/signac_atac_peak_mex.stderr"
fi

printf 'finish_utc=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "${RUN_RECORD}"
printf 'star_exit_status=%s\n' "${STAR_EXIT}" >> "${RUN_RECORD}"
printf 'verify_exit_status=%s\n' "${VERIFY_EXIT}" >> "${RUN_RECORD}"

if [[ "${STAR_EXIT}" -ne 0 ]]; then
  echo "ERROR: STAR CAT-ATAC full benchmark failed with exit ${STAR_EXIT}; see ${LOG_DIR}" >&2
  exit "${STAR_EXIT}"
fi
if [[ "${VERIFY_EXIT}" -ne 0 ]]; then
  echo "ERROR: CAT-ATAC full benchmark verification failed with exit ${VERIFY_EXIT}" >&2
  exit "${VERIFY_EXIT}"
fi

echo "${RUN_DIR}" > "${OUTPUT_ROOT}/LAST_CATATAC_TRIMODAL_FULL_RUN.txt"
echo "CAT-ATAC full trimodal benchmark completed: ${RUN_DIR}"
