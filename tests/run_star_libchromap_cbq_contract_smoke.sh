#!/usr/bin/env bash
# Moved from STAR Suite 6e8385375942d59b25b90b3aa9db0a87b9fefc7a; MIT, native/STAR-SUITE-LICENSE.
# Multiomics port: the runner is the multiomics atac-contract-runner subcommand;
# chromap and STAR's cbq_ordered_encoder come from build/aux/tools.json, written
# by scripts/setup_aux_tools.py from the pinned component commits. Synthetic
# FASTQ/CBQ contract check only; CBQ biological testing is deferred (author,
# 28 September 2026).
set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd -- "${SCRIPT_DIR}/.." && pwd)"
aux_tool() { python3 "${ROOT_DIR}/scripts/setup_aux_tools.py" --print "$1" 2>/dev/null || true; }

CHROMAP_BIN="${CHROMAP_BIN:-$(aux_tool chromap)}"
RUNNER="${RUNNER:-${ROOT_DIR}/build/native/multiomics}"
ENCODER="${ENCODER:-$(aux_tool cbq_ordered_encoder)}"
OUT_ROOT="${OUT_ROOT:-${TMPDIR:-/tmp}/multiomics_libchromap_cbq_contract_smoke}"

DATA_DIR="${OUT_ROOT}/data"
RUN_DIR="${OUT_ROOT}/run"
CBQ_DIR="${OUT_ROOT}/cbq"

rm -rf "${OUT_ROOT}"
mkdir -p "${DATA_DIR}" "${RUN_DIR}" "${CBQ_DIR}"

if [[ ! -x "${RUNNER}" ]]; then
  echo "ERROR: build Multiomics and required test tools before running this smoke" >&2; exit 2
fi
if [[ -z "${ENCODER}" || ! -x "${ENCODER}" ]]; then
  echo "ERROR: cbq_ordered_encoder not found; run scripts/setup_aux_tools.py or set ENCODER" >&2; exit 2
fi
if [[ -z "${CHROMAP_BIN}" || ! -x "${CHROMAP_BIN}" ]]; then
  echo "ERROR: chromap not found; run scripts/setup_aux_tools.py or set CHROMAP_BIN" >&2
  exit 1
fi

python3 - "${DATA_DIR}" <<'PY'
import random
import sys
from pathlib import Path

out = Path(sys.argv[1])
rng = random.Random(8675309)
alphabet = "ACGT"
genome = "".join(rng.choice(alphabet) for _ in range(12000))

def rc(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]

barcodes = [
    "ACGTACGTACGTACGT",
    "TGCATGCATGCATGCA",
    "GGGGAAAACCCCTTTT",
    "AAAACCCCGGGGTTTT",
]
fragments = [
    ("read001", 400, 560, barcodes[0], "I"),
    ("read002", 2100, 2280, barcodes[1], "H"),
    ("read003", 5300, 5485, barcodes[2], "J"),
    ("read004", 8600, 8790, barcodes[3], "I"),
]

(out / "genome.fa").write_text(">chrSynthetic\n" + genome + "\n", encoding="ascii")
(out / "whitelist.txt").write_text("\n".join(barcodes) + "\n", encoding="ascii")

with (out / "reads_R1.fastq").open("wt", encoding="ascii") as r1, \
     (out / "reads_R2.fastq").open("wt", encoding="ascii") as r2, \
     (out / "barcodes.fastq").open("wt", encoding="ascii") as bc:
    for name, start, end, barcode, qchar in fragments:
        seq1 = genome[start:start + 90]
        seq2 = rc(genome[end - 90:end])
        r1.write(f"@{name}/1 1:N:0:ACGT\n{seq1}\n+\n{qchar * len(seq1)}\n")
        r2.write(f"@{name}/2 2:N:0:ACGT\n{seq2}\n+\n{qchar * len(seq2)}\n")
        bc.write(f"@{name} 3:N:0:ACGT\n{barcode}\n+\n{qchar * len(barcode)}\n")
PY

"${CHROMAP_BIN}" --build-index \
  -r "${DATA_DIR}/genome.fa" \
  -o "${DATA_DIR}/genome.idx" \
  -k 11 -w 5 \
  > "${RUN_DIR}/index.stdout" 2> "${RUN_DIR}/index.stderr"

"${ENCODER}" \
  --readFilesIn "${DATA_DIR}/reads_R1.fastq" "${DATA_DIR}/reads_R2.fastq" \
  --outFile "${CBQ_DIR}/reads_pair.cbq" \
  > "${RUN_DIR}/encode_reads.stdout" 2> "${RUN_DIR}/encode_reads.stderr"

"${ENCODER}" \
  --readFilesIn "${DATA_DIR}/barcodes.fastq" \
  --outFile "${CBQ_DIR}/barcodes.cbq" \
  > "${RUN_DIR}/encode_barcodes.stdout" 2> "${RUN_DIR}/encode_barcodes.stderr"

common_args=(
  --ref "${DATA_DIR}/genome.fa"
  --index "${DATA_DIR}/genome.idx"
  --barcode-whitelist "${DATA_DIR}/whitelist.txt"
  --read-format "bc:0:-1"
  --output-format BED
  --threads 1
)

"${RUNNER}" atac-contract-runner "${common_args[@]}" \
  --read1 "${DATA_DIR}/reads_R1.fastq" \
  --read2 "${DATA_DIR}/reads_R2.fastq" \
  --barcode "${DATA_DIR}/barcodes.fastq" \
  --output "${RUN_DIR}/fastq.fragments.bed" \
  > "${RUN_DIR}/fastq.stdout" 2> "${RUN_DIR}/fastq.stderr"

"${RUNNER}" atac-contract-runner "${common_args[@]}" \
  --input-format cbq \
  --read-pair-cbq "${CBQ_DIR}/reads_pair.cbq" \
  --barcode-cbq "${CBQ_DIR}/barcodes.cbq" \
  --output "${RUN_DIR}/cbq.fragments.bed" \
  > "${RUN_DIR}/cbq.stdout" 2> "${RUN_DIR}/cbq.stderr"

if [[ ! -s "${RUN_DIR}/fastq.fragments.bed" ]]; then
  echo "ERROR: FASTQ contract run produced no fragments" >&2
  exit 1
fi
if [[ ! -s "${RUN_DIR}/cbq.fragments.bed" ]]; then
  echo "ERROR: CBQ contract run produced no fragments" >&2
  exit 1
fi

LC_ALL=C sort "${RUN_DIR}/fastq.fragments.bed" > "${RUN_DIR}/fastq.fragments.sorted.bed"
LC_ALL=C sort "${RUN_DIR}/cbq.fragments.bed" > "${RUN_DIR}/cbq.fragments.sorted.bed"
if ! cmp -s "${RUN_DIR}/fastq.fragments.sorted.bed" "${RUN_DIR}/cbq.fragments.sorted.bed"; then
  echo "ERROR: FASTQ and CBQ contract fragments differ" >&2
  diff -u "${RUN_DIR}/fastq.fragments.sorted.bed" \
    "${RUN_DIR}/cbq.fragments.sorted.bed" | head -80 >&2 || true
  exit 1
fi

echo "PASS: multiomics libchromap CBQ contract smoke output at ${OUT_ROOT}"
