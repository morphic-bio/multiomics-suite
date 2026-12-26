# Shared Multiomics runtime selection; legacy shell variable names are aliases.
MULTIOMICS_REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MULTIOMICS_DEFAULT_STAR_ROOT="$(python3 - "${MULTIOMICS_REPO_ROOT}" <<'PY'
import json, os, sys
from pathlib import Path
root = Path(sys.argv[1])
lock = Path(os.environ.get('MULTIOMICS_SOURCES_LOCK', root / 'build/sources.lock.json'))
if lock.exists():
    print(json.loads(lock.read_text())['components']['star_suite']['path'])
else:
    pin = json.loads((root / 'compatibility_manifest.json').read_text())['components']['star_suite']['commit']
    print(root / 'build/sources/star_suite' / pin)
PY
)"
MULTIOMICS_DEFAULT_BIN="${MULTIOMICS_BIN:-${MULTIOMICS_REPO_ROOT}/build/native/multiomics}"
STAR_RUNTIME="${MULTIOMICS_REPO_ROOT}/scripts/run_multiomics.py"
MULTIOMICS_GEX_BGZF_MODE="${MULTIOMICS_GEX_BGZF_MODE:-auto}"
MULTIOMICS_FEATURE_BGZF_MODE="${MULTIOMICS_FEATURE_BGZF_MODE:-auto}"
MULTIOMICS_BGZF_THREADS="${MULTIOMICS_BGZF_THREADS:-0}"
MULTIOMICS_READ_FILES_COMMAND="${MULTIOMICS_READ_FILES_COMMAND:-}"

multiomics_runtime_setup() {
  export MULTIOMICS_BIN="${STAR_BIN}"
  export MULTIOMICS_GEX_BGZF_MODE MULTIOMICS_FEATURE_BGZF_MODE
  export MULTIOMICS_BGZF_THREADS MULTIOMICS_READ_FILES_COMMAND
  # Validate input combinations during dry-run too, without reading the binary.
  python3 - "${MULTIOMICS_REPO_ROOT}" <<'PY'
import os, sys
sys.path.insert(0, sys.argv[1] + '/scripts')
from run_star_composed import input_options
try:
    input_options([], os.environ)
except ValueError as error:
    raise SystemExit(str(error))
PY
}

multiomics_runtime_print() {
  printf 'STAR_RUNTIME=%s\n' "${STAR_RUNTIME}"
  printf 'MULTIOMICS_BIN=%s\n' "${STAR_BIN}"
  printf 'MULTIOMICS_GEX_BGZF_MODE=%s\n' "${MULTIOMICS_GEX_BGZF_MODE}"
  printf 'MULTIOMICS_FEATURE_BGZF_MODE=%s\n' "${MULTIOMICS_FEATURE_BGZF_MODE}"
  printf 'MULTIOMICS_BGZF_THREADS=%s\n' "${MULTIOMICS_BGZF_THREADS}"
  printf 'MULTIOMICS_READ_FILES_COMMAND=%s\n' "${MULTIOMICS_READ_FILES_COMMAND}"
}
