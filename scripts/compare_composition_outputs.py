#!/usr/bin/env python3
"""Compare two run directories of the composed multiome binary.

This is the comparison rule of the single-binary design
(docs/design/SINGLE_BINARY_OWNERSHIP_20260928.md, Section 6.3), used by every
gate that compares a run against the frozen reference (G0, G-C, G-M1):

* Every file under each run directory is paired by its relative path. A file
  present on one side only is a failure.
* Content is compared as bytes after gunzip (``*.gz``), with each run's own
  directory and the repository roots replaced by placeholders (``<RUN>``,
  ``<REPO0>``, ``<REPO1>``, ...). A directory name inside the run that ends in
  a timestamp (``star_run_20260928_171500``, ``x_20260928T171500Z``) is
  treated as part of the run directory: its path and its placeholder are
  canonicalised to ``<stem>_<TS>``.
* ``assignBarcodes.api_run.txt``: timing and permit telemetry lines
  (``stats.processing_time_sec``, ``dynamicPermit*``) are dropped.
* ``chromap_summary.csv``: equal except the ``cachehit``, ``fric`` and
  ``estfrip`` columns.
* ``*.bam``: ``samtools view -h`` without ``@PG`` and ``@CO`` header lines.
  BAM indexes (``*.bai``, ``*.csi``) are not compared; they follow the BAM.
* ``Log*.out`` are not compared. Further not-compared patterns come from
  ``--not-compared`` files, each line ``<glob><TAB><reason>``.
* Files in an ``--order-only`` list must be equal after canonical sorting or
  parsing. Each line is ``<relative path><TAB><method>``:
    - ``lines``: the same lines, in any order;
    - ``mex``: a Matrix Market ``matrix.mtx[.gz]`` with the same header and
      the same (feature, barcode, value) entries, where feature and barcode
      are read from the sibling ``features``/``barcodes`` file of each run
      (``.tsv``, ``.tsv.gz`` or ``.txt``).
  These methods discard no content: they only undo ordering.
* Files in a ``--content-varying`` list vary in content in the reference
  itself and are compared with named fields removed. Each line is
  ``<relative path><TAB><method>``:
    - ``drop-columns:<name>[,<name>...]``: a header-bearing TSV/CSV; the
      named columns are removed and the remaining rows compared in any order;
    - ``feature-sequences``: ``feature_sequences.txt``; the ``Match Position``
      field is removed and the rows compared in any order.
  Entries here are findings about the reference, not ordering, and the report
  counts them separately.
* Files in a ``--representation`` list differ only in their compressed
  representation. Each line is ``<relative path><TAB><method>``:
    - ``bam-decompressed``: a BGZF BAM compared by its entire decompressed
      byte stream (header, @PG/@CO lines and every record included). This is
      stricter than the default BAM rule; only compression may differ;
    - ``bam-size-field:<field>=<bam path>``: a JSON file whose top-level
      ``<field>`` records the compressed size of ``<bam path>``. The field is
      removed only if, in each run, it equals that run's BAM file size, and the
      BAM is listed as ``bam-decompressed`` and equal by decompressed content.
      Every other field, and the field order, must match.
* Files in an ``--expected-missing`` list record what a decided change of the
  run's command line removes from run B (for example an output that became
  opt-in). Each line is ``<relative path><TAB><method><TAB>accepted:<id>``;
  the acceptance column is required here:
    - ``file``: the file is in run A and absent from run B;
    - ``option:<name>``: an identity file (``--normalize-identity``) whose
      recorded argv holds ``<name> <value>`` once in run A and no ``<name>``
      in run B; the pair is removed from run A's argv before comparison;
    - ``json-flag:<field>``: a JSON file whose top-level ``<field>`` records
      that file's presence: ``true`` in run A, ``false`` in run B. Run B's
      value is read as ``true`` and the file is then compared under its
      other rules.
* Files in an ``--expected-value`` list hold one top-level JSON value that a
  decided change of a pinned dependency changes (for example a telemetry count).
  Each line is ``<relative path><TAB><method><TAB>accepted:<id>``; the
  acceptance column is required:
    - ``json-value:<field>=<A>-><B>``: the JSON file's top-level integer
      ``<field>`` is exactly ``<A>`` in run A and ``<B>`` in run B. Run B's value
      is read as ``<A>`` and the file is then compared under its other rules;
      any other value of the field, or any other difference, stays a failure.
* Any list line may carry a third column ``accepted:<id>``: the entry records
  an author-accepted G-M1 difference (``tests/reference/accepted_differences.tsv``).
  The report names every file that passed through such an entry.

Exit status: 0 when every compared file is equal under these rules and no file
is unpaired, 1 otherwise, 2 on a usage or input error. ``--report`` writes the
full JSON report. ``--derive-order-only FILE`` writes, for the files that
differ byte for byte but are equal under ``lines`` or ``mex``, an order-only
list; files that still differ are left out and stay failures.
"""
from __future__ import annotations

import argparse
import csv
import fnmatch
import gzip
import hashlib
import io
import json
import re
import shlex
import subprocess
import sys
from collections import Counter
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
TELEMETRY = re.compile(rb"^(?:stats\.processing_time_sec|dynamicPermit)[^\n]*(?:\n|\Z)", re.M)
CACHE_COLUMNS = ("cachehit", "fric", "estfrip")
TIMESTAMP_DIR = re.compile(r"^(?P<stem>.+?)_(?:\d{8}_\d{6}|\d{8}T\d{6}Z?)$")
BUILTIN_NOT_COMPARED = (
    ("Log*.out", "STAR logs (design Section 6.3)"),
    ("*.bai", "BAM index; the BAM itself is compared"),
    ("*.csi", "BAM index; the BAM itself is compared"),
)
ORDER_METHODS = ("lines", "mex")
ACCEPTANCE = re.compile(r"^accepted:[A-Za-z0-9][A-Za-z0-9._-]*$")
BAM_SIZE_FIELD = re.compile(r"^bam-size-field:(?P<field>[A-Za-z0-9_]+)=(?P<bam>[^\t]+\.bam)$")
EXPECTED_MISSING = re.compile(r"^(?:file|option:--[A-Za-z0-9]+|json-flag:[A-Za-z0-9_]+)$")
EXPECTED_VALUE = re.compile(r"^json-value:(?P<field>[A-Za-z0-9_]+)=(?P<a>-?[0-9]+)->(?P<b>-?[0-9]+)$")
IDENTITY_FILES = {'multiomics_runtime.json', 'run_record.json',
                  'rendered_star_command.txt', 'PREFLIGHT.txt', 'RUN_STAR_TRIMODAL_SMOKE.sh'}
EXECUTABLE_NAMES = {'STAR', 'multiomics', 'run_star_composed.py', 'run_multiomics.py'}


class InputError(Exception):
    pass


# ---------------------------------------------------------------- run layout


class Run:
    """One run directory: its files by canonical relative path, and placeholders."""

    def __init__(self, root: Path, repo_roots: list[Path]):
        if not root.is_dir():
            raise InputError(f"not a directory: {root}")
        self.given = root.absolute()
        self.root = root.resolve()
        self.files: dict[str, Path] = {}
        aliases: dict[str, str] = {}
        for path in sorted(self.root.rglob("*")):
            if path.is_dir() and not path.is_symlink():
                continue
            parts = path.relative_to(self.root).parts
            canonical = []
            for i, part in enumerate(parts[:-1]):
                match = TIMESTAMP_DIR.match(part)
                if match:
                    part = match.group("stem") + "_<TS>"
                    aliases[str(self.root.joinpath(*parts[: i + 1]))] = "<RUN>/" + "/".join(
                        canonical + [part]
                    )
                canonical.append(part)
            rel = "/".join(canonical + [parts[-1]])
            if rel in self.files:
                raise InputError(f"two files canonicalise to {rel} in {self.root}")
            self.files[rel] = path
        replacements = dict(aliases)
        for run_path in {str(self.given), str(self.root)}:
            replacements[run_path] = "<RUN>"
        for i, repo in enumerate(repo_roots):
            for repo_path in {str(repo.absolute()), str(repo.resolve())}:
                replacements.setdefault(repo_path, f"<REPO{i}>")
        # Longest first, so a timestamped sub-directory wins over its run directory.
        self.replacements = sorted(
            ((k.encode(), v.encode()) for k, v in replacements.items()),
            key=lambda item: len(item[0]),
            reverse=True,
        )
        # rel -> (old, new): one exact substitution (see json-flag entries).
        # rel -> [(pattern, replacement)]: each pattern must match exactly once.
        self.edits: dict[str, list[tuple[bytes, bytes]]] = {}

    def raw(self, rel: str) -> bytes:
        path = self.files[rel]
        if path.is_symlink():
            # A link is compared by its target, with the same placeholders.
            return b"symlink -> " + str(path.readlink()).encode()
        data = path.read_bytes()
        if rel.endswith(".gz"):
            try:
                data = gzip.decompress(data)  # gzip headers carry timestamps
            except (OSError, EOFError) as error:
                raise InputError(f"cannot gunzip {path}: {error}") from error
        return data

    def content(self, rel: str) -> bytes:
        data = self.raw(rel)
        for old, new in self.replacements:
            data = data.replace(old, new)
        if Path(rel).name == "assignBarcodes.api_run.txt":
            data = TELEMETRY.sub(b"", data)
        for pattern, new in self.edits.get(rel, []):
            if len(re.findall(pattern, data)) != 1:
                raise InputError(f"{rel}: expected {pattern.decode()!r} once in {self.root}")
            data = re.sub(pattern, lambda _: new, data)
        return data

    def decompressed_bam(self, rel: str) -> dict:
        """Compressed and BGZF-decompressed identity of a BAM, byte for byte."""
        path = self.files[rel]
        raw, decompressed, size = hashlib.sha256(), hashlib.sha256(), 0
        with path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1 << 20), b""):
                raw.update(chunk)
        try:
            with gzip.open(path, "rb") as stream:
                magic = stream.read(4)
                if magic != b"BAM\1":
                    raise InputError(f"{path}: not a BAM (decompressed magic {magic!r})")
                decompressed.update(magic)
                size = len(magic)
                for chunk in iter(lambda: stream.read(1 << 20), b""):
                    decompressed.update(chunk)
                    size += len(chunk)
        except (OSError, EOFError) as error:
            raise InputError(f"cannot decompress {path}: {error}") from error
        return {"compressed_bytes": path.stat().st_size, "compressed_sha256": raw.hexdigest(),
                "decompressed_bytes": size, "decompressed_sha256": decompressed.hexdigest()}

    def bam_digest(self, rel: str) -> tuple[str, int]:
        """sha256 and line count of `samtools view -h` without @PG/@CO lines."""
        proc = subprocess.Popen(
            ["samtools", "view", "-h", "--no-PG", str(self.files[rel])],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        digest, lines = hashlib.sha256(), 0
        assert proc.stdout is not None
        for line in proc.stdout:
            if line.startswith((b"@PG\t", b"@CO\t")):
                continue
            for old, new in self.replacements:
                line = line.replace(old, new)
            digest.update(line)
            lines += 1
        stderr = proc.stderr.read() if proc.stderr else b""
        if proc.wait() != 0:
            raise InputError(f"samtools view failed on {self.files[rel]}: {stderr.decode()[:300]}")
        return digest.hexdigest(), lines


# ---------------------------------------------------------------- canonical forms


def canonical_identity(run: Run, rel: str, drop_option: str | None = None,
                       forbid_option: str | None = None) -> tuple[bytes, list[str]]:
    """Remove enumerated executable provenance only, preserving every option.

    ``drop_option`` (run A of an ``option:`` expected-missing entry) must occur
    once with a value and is removed with it; ``forbid_option`` (run B) must not
    occur.
    """
    name = Path(rel).name
    text = run.content(rel).decode()
    removed = []
    options_seen = []

    def options(argv):
        options_seen.append(True)
        if forbid_option is not None and forbid_option in argv:
            raise InputError(f'{rel}: {forbid_option} is listed as missing but present')
        if drop_option is not None:
            hits = [i for i, part in enumerate(argv) if part == drop_option]
            if len(hits) != 1 or hits[0] + 1 >= len(argv):
                raise InputError(f'{rel}: expected {drop_option} with a value once')
            del argv[hits[0]:hits[0] + 2]
            removed.append(f'option {drop_option}')

    def executable(argv, index=0):
        if not isinstance(argv, list) or len(argv) <= index or not isinstance(argv[index], str):
            raise InputError(f'{rel}: missing executable in argv')
        if Path(argv[index]).name not in EXECUTABLE_NAMES:
            raise InputError(f'{rel}: unrecognized executable identity {argv[index]!r}')
        argv[index] = '<EXECUTABLE>'
        removed.append(f'argv[{index}]')

    if name in ('multiomics_runtime.json', 'run_record.json'):
        value = json.loads(text)
        executable(value['argv'])
        options(value['argv'])
        fields = {'input_digest', 'binary_sha256', 'binary', 'runner'}
        if name == 'multiomics_runtime.json':
            fields |= {'recipe_revision', 'recipe_tracked_dirty', 'WITH_CHROMAP'}
            if value.get('WITH_CHROMAP', 1) != 1:
                raise InputError(f'{rel}: reference build lacks Chromap')
            if value.get('recipe_tracked_dirty', False):
                raise InputError(f'{rel}: dirty recipe provenance')
            # Retain unexpected nested fields, which could carry options.
            identity_fields = {'repository', 'path', 'revision', 'commit', 'tree', 'tag', 'contract_version'}
            for component, spec in value.get('components', {}).items():
                for field in sorted(identity_fields & spec.keys()):
                    removed.append(f'components.{component}.{field}')
                    del spec[field]
            for section in ('component_labels', 'build_component_labels'):
                labels = value.get(section, {})
                for component, spec in list(labels.items()):
                    if 'tag' in spec:
                        removed.append(f'{section}.{component}.tag')
                        del spec['tag']
                    if not spec:
                        del labels[component]
                if section in value and not labels:
                    del value[section]
        for field in sorted(fields & value.keys()):
            removed.append(field)
            del value[field]
        text = json.dumps(value, sort_keys=True, separators=(',', ':')) + '\n'
    elif name == 'rendered_star_command.txt':
        argv = shlex.split(text)
        executable(argv)
        options(argv)
        text = json.dumps(argv) + '\n'
    elif name == 'PREFLIGHT.txt':
        lines = text.splitlines(keepends=True)
        matches = [i for i, line in enumerate(lines) if line.startswith('star_binary=')]
        if len(matches) != 1:
            raise InputError(f'{rel}: expected one star_binary field')
        index = matches[0]
        argv = shlex.split(lines[index].split('=', 1)[1])
        if len(argv) != 1:
            raise InputError(f'{rel}: star_binary must be a single executable')
        executable(argv)
        lines[index] = 'star_binary=<EXECUTABLE>\n'
        removed = ['star_binary']
        text = ''.join(lines)
    elif name == 'RUN_STAR_TRIMODAL_SMOKE.sh':
        argv = shlex.split(text.replace('\\\n', ''))
        try:
            timed = argv.index('/usr/bin/time')
        except ValueError as error:
            raise InputError(f'{rel}: expected timed command') from error
        if argv[timed + 1:timed + 3] != ['-v', '-o']:
            raise InputError(f'{rel}: unexpected time invocation')
        executable(argv, timed + 4)
        options(argv)
        text = json.dumps(argv) + '\n'
    else:
        raise InputError(f'{rel}: identity normalization not defined')
    if (drop_option or forbid_option) and not options_seen:
        raise InputError(f'{rel}: records no argv for an option entry')
    return text.encode(), removed


def split_lines(data: bytes) -> list[bytes]:
    return data.splitlines()


def canonical_lines(run: Run, rel: str) -> Counter:
    return Counter(split_lines(run.content(rel)))


def _sibling(run: Run, rel: str, stems: tuple[str, ...]) -> str | None:
    parent = rel.rsplit("/", 1)[0] + "/" if "/" in rel else ""
    first = (".tsv.gz", ".tsv", ".txt") if rel.endswith(".gz") else (".tsv", ".tsv.gz", ".txt")
    for stem in stems:
        for ext in first:
            candidate = parent + stem + ext
            if candidate in run.files:
                return candidate
    return None


def canonical_mex(run: Run, rel: str) -> tuple:
    """(header lines, shape, Counter of (feature line, barcode line, value))."""
    features_rel = _sibling(run, rel, ("features", "genes"))
    barcodes_rel = _sibling(run, rel, ("barcodes",))
    if not features_rel or not barcodes_rel:
        raise InputError(f"MEX {rel}: sibling features/barcodes file not found")
    features = split_lines(run.content(features_rel))
    barcodes = split_lines(run.content(barcodes_rel))
    header, shape, entries = [], None, Counter()
    for line in split_lines(run.content(rel)):
        if line.startswith(b"%"):
            header.append(line)
            continue
        if not line.strip():
            continue
        fields = line.split()
        if shape is None:
            shape = tuple(fields)
            continue
        if len(fields) != 3:
            raise InputError(f"MEX {rel}: unexpected entry {line[:80]!r}")
        row, col = int(fields[0]) - 1, int(fields[1]) - 1
        try:
            entries[(features[row], barcodes[col], fields[2])] += 1
        except IndexError as error:
            raise InputError(f"MEX {rel}: index outside features/barcodes") from error
    return tuple(header), shape, entries


def _delimited(data: bytes, rel: str) -> tuple[list[str], list[list[str]]]:
    text = data.decode()
    delimiter = "," if rel.endswith(".csv") else "\t"
    rows = list(csv.reader(io.StringIO(text), delimiter=delimiter))
    if not rows:
        return [], []
    return rows[0], rows[1:]


def canonical_drop_columns(run: Run, rel: str, names: list[str]) -> tuple:
    header, rows = _delimited(run.content(rel), rel)
    missing = [name for name in names if name not in header]
    if missing:
        raise InputError(f"{rel}: columns {missing} not in header {header}")
    keep = [i for i, name in enumerate(header) if name not in names]
    return tuple(header[i] for i in keep), Counter(tuple(row[i] for i in keep if i < len(row)) for row in rows)


def canonical_feature_sequences(run: Run, rel: str) -> tuple:
    """feature_sequences.txt without the Match Position field, rows in any order.

    Rows are ``index sequence hamming counts match_position feature_name``.
    """
    lines = split_lines(run.content(rel))
    if not lines:
        return (), Counter()
    rows = Counter()
    for line in lines[1:]:
        fields = line.split()
        if len(fields) < 6:
            rows[tuple(fields)] += 1
            continue
        rows[tuple(fields[:4] + fields[5:])] += 1
    return (lines[0],), rows


def canonical_chromap_summary(run: Run, rel: str) -> tuple:
    """Rows in file order with the cache-hit statistics removed."""
    header, rows = _delimited(run.content(rel), rel)
    keep = [i for i, name in enumerate(header) if name.strip().lower() not in CACHE_COLUMNS]
    return tuple(header[i] for i in keep), [tuple(row[i] for i in keep if i < len(row)) for row in rows]


def canonical(run: Run, rel: str, method: str):
    if method == "lines":
        return canonical_lines(run, rel)
    if method == "mex":
        return canonical_mex(run, rel)
    if method == "feature-sequences":
        return canonical_feature_sequences(run, rel)
    if method.startswith("drop-columns:"):
        return canonical_drop_columns(run, rel, [n for n in method.split(":", 1)[1].split(",") if n])
    raise InputError(f"unknown method {method!r} for {rel}")


# ---------------------------------------------------------------- lists


def read_method_list(path: Path, allowed, acceptances: dict | None = None) -> dict[str, str]:
    """``<path><TAB><method>[<TAB>accepted:<id>]`` lines; ids go to ``acceptances``."""
    entries = {}
    for number, line in enumerate(path.read_text().splitlines(), 1):
        line = line.rstrip()
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) not in (2, 3):
            raise InputError(f"{path}:{number}: expected <path><TAB><method>[<TAB>accepted:<id>]")
        rel, method = fields[0], fields[1].strip()
        if not allowed(method):
            raise InputError(f"{path}:{number}: method {method!r} not allowed here")
        if rel in entries:
            raise InputError(f"{path}:{number}: {rel} listed twice")
        if len(fields) == 3:
            if not ACCEPTANCE.match(fields[2].strip()):
                raise InputError(f"{path}:{number}: third column must be accepted:<id>")
            if acceptances is not None:
                acceptances[rel] = fields[2].strip().split(":", 1)[1]
        entries[rel] = method
    return entries


def read_expected_missing(path: Path, acceptances: dict) -> dict[str, str]:
    """An ``--expected-missing`` list; every line must carry ``accepted:<id>``."""
    own: dict[str, str] = {}
    entries = read_method_list(path, lambda m: bool(EXPECTED_MISSING.match(m)), own)
    unaccepted = sorted(set(entries) - set(own))
    if unaccepted:
        raise InputError(f"{path}: expected-missing entries need accepted:<id>: {unaccepted}")
    acceptances.update(own)
    return entries


def representation_method_allowed(method: str) -> bool:
    return method == "bam-decompressed" or bool(BAM_SIZE_FIELD.match(method))


def read_not_compared(path: Path) -> list[tuple[str, str]]:
    patterns = []
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        glob, _, reason = line.partition("\t")
        patterns.append((glob.strip(), reason.strip() or "listed in " + path.name))
    return patterns


def not_compared_reason(rel: str, patterns: list[tuple[str, str]]) -> str | None:
    name = rel.rsplit("/", 1)[-1]
    for glob, reason in patterns:
        target = rel if "/" in glob else name
        if fnmatch.fnmatchcase(target, glob):
            return reason
    return None


# ---------------------------------------------------------------- comparison


def first_difference(x: bytes, y: bytes) -> dict:
    lx, ly = split_lines(x), split_lines(y)
    detail = {"lines": [len(lx), len(ly)], "equal_after_sorting_lines": sorted(lx) == sorted(ly)}
    for i, (p, q) in enumerate(zip(lx, ly)):
        if p != q:
            detail["first_difference"] = {
                "line": i + 1,
                "a": p[:200].decode(errors="replace"),
                "b": q[:200].decode(errors="replace"),
            }
            break
    else:
        if len(lx) != len(ly):
            detail["first_difference"] = {"line": min(len(lx), len(ly)) + 1, "a": "", "b": ""}
    return detail


def compare_bam_decompressed(a: Run, b: Run, rel: str) -> dict:
    da, db = a.decompressed_bam(rel), b.decompressed_bam(rel)
    detail = {"method": "bam-decompressed",
              "compressed_bytes": [da["compressed_bytes"], db["compressed_bytes"]],
              "compressed_sha256": [da["compressed_sha256"], db["compressed_sha256"]],
              "decompressed_bytes": [da["decompressed_bytes"], db["decompressed_bytes"]],
              "decompressed_sha256": [da["decompressed_sha256"], db["decompressed_sha256"]]}
    if da["compressed_sha256"] == db["compressed_sha256"]:
        return {"status": "identical", **detail}
    if (da["decompressed_sha256"], da["decompressed_bytes"]) == (db["decompressed_sha256"], db["decompressed_bytes"]):
        return {"status": "equal_decompressed", **detail}
    return {"status": "different", **detail}


def compare_bam_size_field(a: Run, b: Run, rel: str, method: str, representation: dict, files: dict) -> dict:
    match = BAM_SIZE_FIELD.match(method)
    field, bam = match.group("field"), match.group("bam")
    detail = {"method": method}
    if representation.get(bam) != "bam-decompressed":
        return {"status": "different", "error": f"{bam} is not listed as bam-decompressed", **detail}
    if bam not in a.files or bam not in b.files:
        return {"status": "different", "error": f"{bam} is missing from a run", **detail}
    if bam not in files:
        files[bam] = compare_bam_decompressed(a, b, bam)
    if files[bam]["status"] not in ("identical", "equal_decompressed"):
        return {"status": "different", "error": f"{bam} differs by decompressed content", **detail}
    values, rest = [], []
    for run in (a, b):
        value = json.loads(run.content(rel), object_pairs_hook=lambda pairs: pairs)
        if not isinstance(value, list):
            return {"status": "different", "error": "top level is not a JSON object", **detail}
        found = [v for k, v in value if k == field]
        size = run.files[bam].stat().st_size
        if len(found) != 1 or found[0] != size:
            return {"status": "different", "error": f"{field}={found} is not the BAM size {size}", **detail}
        values.append(found[0])
        rest.append(json.dumps([(k, v) for k, v in value if k != field]))
    detail["representation_values"] = values
    detail["bam"] = bam
    return {"status": "equal_except_representation" if rest[0] == rest[1] else "different", **detail}


def compare(a: Run, b: Run, order_only: dict, varying: dict, not_compared: list,
            normalize_identity: bool = False, representation: dict | None = None,
            acceptances: dict | None = None, expected_missing: dict | None = None,
            expected_value: dict | None = None) -> dict:
    files: dict[str, dict] = {}
    representation = representation or {}
    expected_missing = expected_missing or {}
    expected_value = expected_value or {}
    for rel, method in expected_missing.items():
        if method.startswith("json-flag:"):
            field = method.split(":", 1)[1].encode()
            a.edits.setdefault(rel, []).append((re.escape(b'"' + field + b'": true'), b'"' + field + b'": true'))
            b.edits.setdefault(rel, []).append((re.escape(b'"' + field + b'": false'), b'"' + field + b'": true'))
    for rel, method in expected_value.items():
        match = EXPECTED_VALUE.match(method)
        field, value_a, value_b = (match.group(k).encode() for k in ("field", "a", "b"))
        # The whole number only: not a prefix of a longer number.
        a.edits.setdefault(rel, []).append((re.escape(b'"' + field + b'": ' + value_a) + rb"(?![0-9.eE])",
                                            b'"' + field + b'": ' + value_a))
        b.edits.setdefault(rel, []).append((re.escape(b'"' + field + b'": ' + value_b) + rb"(?![0-9.eE])",
                                            b'"' + field + b'": ' + value_a))
    # BAMs first: a size field depends on its BAM's decompressed comparison.
    ordered = sorted(set(a.files) | set(b.files), key=lambda rel: (not rel.endswith(".bam"), rel))
    for rel in ordered:
        if rel in files:
            continue
        reason = not_compared_reason(rel, not_compared)
        if reason:
            files[rel] = {"status": "not_compared", "reason": reason}
            continue
        missing = expected_missing.get(rel)
        if missing == "file":
            if rel in a.files and rel not in b.files:
                files[rel] = {"status": "absent_as_expected", "method": "expected-missing:file"}
            else:
                files[rel] = {"status": "different", "method": "expected-missing:file",
                              "error": "listed as missing from run B, but "
                              + ("present in run B" if rel in b.files else "absent from run A")}
            continue
        if rel not in b.files or rel not in a.files:
            files[rel] = {"status": "only_in_a" if rel in a.files else "only_in_b"}
            continue
        if missing is not None and missing.startswith("option:"):
            option = missing.split(":", 1)[1]
            method = "identity-only;expected-missing:" + missing
            if not normalize_identity or Path(rel).name not in IDENTITY_FILES:
                files[rel] = {"status": "different", "method": method,
                              "error": "option entries apply to identity files under --normalize-identity"}
                continue
            try:
                nx, ignored_a = canonical_identity(a, rel, drop_option=option)
                ny, ignored_b = canonical_identity(b, rel, forbid_option=option)
            except (InputError, KeyError, TypeError, UnicodeDecodeError, ValueError) as error:
                files[rel] = {"status": "different", "method": method, "error": str(error)}
                continue
            files[rel] = {"status": "equal_except_identity" if nx == ny else "different",
                          "method": method, "removed_fields": [ignored_a, ignored_b]}
            if nx != ny:
                files[rel]["normalized_difference"] = first_difference(nx, ny)
            continue
        if representation.get(rel) == "bam-decompressed":
            files[rel] = compare_bam_decompressed(a, b, rel)
            continue
        if rel.endswith(".bam"):
            da, db = a.bam_digest(rel), b.bam_digest(rel)
            files[rel] = (
                {"status": "identical", "method": "bam"}
                if da[0] == db[0]
                else {"status": "different", "method": "bam", "sha256": [da[0], db[0]], "lines": [da[1], db[1]]}
            )
            continue
        try:
            x, y = a.content(rel), b.content(rel)
        except InputError as error:
            if rel not in expected_missing and rel not in expected_value:
                raise
            method = ("expected-missing:" + expected_missing[rel]) if rel in expected_missing else \
                ("expected-value:" + expected_value[rel])
            files[rel] = {"status": "different", "method": method, "error": str(error)}
            continue
        if x == y:
            # Equal only once run B's json-flag or json-value value is read as run A's.
            files[rel] = {"status": "equal_except_expected_missing" if rel in expected_missing else
                          "equal_except_expected_value" if rel in expected_value else "identical"}
            continue
        detail = {
            "bytes": [len(x), len(y)],
            "sha256": [hashlib.sha256(x).hexdigest(), hashlib.sha256(y).hexdigest()],
        }
        if b"\0" not in x[:4096] and b"\0" not in y[:4096]:
            detail.update(first_difference(x, y))
        if normalize_identity and Path(rel).name in IDENTITY_FILES:
            try:
                nx, ignored_a = canonical_identity(a, rel)
                ny, ignored_b = canonical_identity(b, rel)
                files[rel] = {'status': 'equal_except_identity' if nx == ny else 'different',
                              'method': 'identity-only', 'removed_fields': [ignored_a, ignored_b],
                              **detail}
                if nx != ny:
                    files[rel]['normalized_difference'] = first_difference(nx, ny)
            except (InputError, KeyError, TypeError, UnicodeDecodeError, ValueError) as error:
                files[rel] = {'status': 'different', 'method': 'identity-only', 'error': str(error), **detail}
            continue
        if rel in representation:
            files[rel] = {**detail, **compare_bam_size_field(a, b, rel, representation[rel], representation, files)}
            continue
        if Path(rel).name == "chromap_summary.csv":
            method, status = "chromap-summary", "equal_except_cache_columns"
        elif rel in order_only:
            method, status = order_only[rel], "equal_after_canonical_order"
        elif rel in varying:
            method, status = varying[rel], "equal_except_varying_content"
        else:
            files[rel] = {"status": "different", **detail}
            continue
        try:
            if method == "chromap-summary":
                equal = canonical_chromap_summary(a, rel) == canonical_chromap_summary(b, rel)
            else:
                equal = canonical(a, rel, method) == canonical(b, rel, method)
        except (InputError, UnicodeDecodeError, ValueError) as error:
            files[rel] = {"status": "different", "method": method, "error": str(error), **detail}
            continue
        files[rel] = {"status": status if equal else "different", "method": method, **detail}
    for rel, method in expected_missing.items():
        if rel in files:
            files[rel].setdefault("expected_missing", method)
    for rel, acceptance in (acceptances or {}).items():
        if rel in files:
            files[rel]["acceptance"] = acceptance
    return dict(sorted(files.items()))


def derive_order_only(a: Run, b: Run, files: dict) -> dict[str, str]:
    derived = {}
    for rel, result in files.items():
        if result["status"] != "different" or rel.endswith((".bam", ".bin")) or "method" in result:
            continue
        candidates = ["mex"] if re.search(r"(^|/)matrix\.mtx(\.gz)?$", rel) else []
        candidates.append("lines")
        for method in candidates:
            try:
                if canonical(a, rel, method) == canonical(b, rel, method):
                    derived[rel] = method
                    break
            except (InputError, UnicodeDecodeError, ValueError):
                continue
    return derived


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("run_a", type=Path)
    parser.add_argument("run_b", type=Path)
    parser.add_argument("--order-only", type=Path, action="append", default=[])
    parser.add_argument("--content-varying", type=Path, action="append", default=[])
    parser.add_argument("--not-compared", type=Path, action="append", default=[])
    parser.add_argument("--representation", type=Path, action="append", default=[],
                        help="Files that may differ only in compressed representation")
    parser.add_argument("--expected-missing", type=Path, action="append", default=[],
                        help="What a decided command-line change removes from run B (file, option, json-flag)")
    parser.add_argument("--expected-value", type=Path, action="append", default=[],
                        help="A JSON value a decided dependency change moves from A to B (json-value)")
    parser.add_argument(
        "--repo-root",
        type=Path,
        action="append",
        default=None,
        help="Repository root replaced by a placeholder on both sides (repeatable; default: this repository)",
    )
    parser.add_argument(
        "--reference-repo-root",
        type=Path,
        help="Repository root run A (the frozen reference) was produced from, when it differs from this "
        "checkout: it replaces the default root for run A only, so each run's own root becomes <REPO0>",
    )
    parser.add_argument("--repo-root-a", type=Path, action="append", default=[], help="Extra root for run A only")
    parser.add_argument("--repo-root-b", type=Path, action="append", default=[], help="Extra root for run B only")
    parser.add_argument("--report", type=Path)
    parser.add_argument("--derive-order-only", type=Path, help="Write the order-only list derived from these runs")
    parser.add_argument("--quiet", action="store_true")
    parser.add_argument('--normalize-identity', action='store_true',
                        help='Normalize only known binary/runner provenance fields; preserve all options')
    args = parser.parse_args(argv)
    try:
        roots = args.repo_root if args.repo_root is not None else [REPO_ROOT]
        if len(args.repo_root_a) != len(args.repo_root_b):
            raise InputError("--repo-root-a and --repo-root-b must pair up")
        roots_a = roots
        if args.reference_repo_root is not None:
            if args.repo_root is not None:
                raise InputError("--reference-repo-root replaces the default root; do not combine with --repo-root")
            roots_a = [args.reference_repo_root]
        run_a = Run(args.run_a, roots_a + args.repo_root_a)
        run_b = Run(args.run_b, roots + args.repo_root_b)
        order_only, varying, representation, acceptances = {}, {}, {}, {}
        for path in args.order_only:
            order_only.update(read_method_list(path, lambda m: m in ORDER_METHODS, acceptances))
        for path in args.content_varying:
            varying.update(
                read_method_list(path, lambda m: m == "feature-sequences" or m.startswith("drop-columns:"),
                                 acceptances)
            )
        for path in args.representation:
            representation.update(read_method_list(path, representation_method_allowed, acceptances))
        expected_missing: dict[str, str] = {}
        for path in args.expected_missing:
            for rel, method in read_expected_missing(path, acceptances).items():
                if rel in expected_missing:
                    raise InputError(f"{path}: {rel} listed twice")
                expected_missing[rel] = method
        expected_value: dict[str, str] = {}
        for path in args.expected_value:
            own: dict[str, str] = {}
            entries = read_method_list(path, lambda m: bool(EXPECTED_VALUE.match(m)), own)
            unaccepted = sorted(set(entries) - set(own))
            if unaccepted:
                raise InputError(f"{path}: expected-value entries need accepted:<id>: {unaccepted}")
            for rel, method in entries.items():
                if rel in expected_value:
                    raise InputError(f"{path}: {rel} listed twice")
                expected_value[rel] = method
            acceptances.update(own)
        for rel, method in expected_missing.items():
            if (method == "file" or method.startswith("option:")) and (
                    rel in order_only or rel in varying or rel in representation):
                raise InputError(f"{rel}: an expected-missing {method} entry cannot share a file with another list")
        for first, second, label in ((order_only, varying, "order-only and content-varying"),
                                     (order_only, representation, "order-only and representation"),
                                     (varying, representation, "content-varying and representation")):
            overlap = set(first) & set(second)
            if overlap:
                raise InputError(f"listed as both {label}: {sorted(overlap)}")
        not_compared = list(BUILTIN_NOT_COMPARED)
        for path in args.not_compared:
            not_compared.extend(read_not_compared(path))
        files = compare(run_a, run_b, order_only, varying, not_compared, args.normalize_identity,
                        representation, acceptances, expected_missing, expected_value)
        derived = derive_order_only(run_a, run_b, files) if args.derive_order_only else None
    except InputError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2

    counts = Counter(result["status"] for result in files.values())
    failing = {rel: r for rel, r in files.items() if r["status"] in ("different", "only_in_a", "only_in_b")}
    stale = sorted(rel for rel in list(order_only) + list(varying) + list(representation)
                   + list(expected_missing) if rel not in files)
    accepted = {rel: result["acceptance"] for rel, result in files.items()
                if "acceptance" in result and result["status"] not in ("identical", "not_compared")}
    report = {
        "run_a": str(run_a.root),
        "run_b": str(run_b.root),
        "rule": "docs/design/SINGLE_BINARY_OWNERSHIP_20260928.md Section 6.3",
        'identity_normalization': args.normalize_identity,
        "repository_roots": {"a": [str(p) for p in roots_a + args.repo_root_a],
                             "b": [str(p) for p in roots + args.repo_root_b]},
        "order_only_lists": [str(p) for p in args.order_only],
        "content_varying_lists": [str(p) for p in args.content_varying],
        "not_compared_lists": [str(p) for p in args.not_compared],
        "representation_lists": [str(p) for p in args.representation],
        "expected_missing_lists": [str(p) for p in args.expected_missing],
        "author_accepted": accepted,
        "counts": dict(sorted(counts.items())),
        "compared": sum(n for status, n in counts.items() if status != "not_compared"),
        "listed_but_absent": stale,
        "verdict": "PASS" if not failing else "FAIL",
        "files": files,
    }
    if derived is not None:
        report["derived_order_only"] = derived
        lines = [f"{rel}\t{method}" for rel, method in sorted(derived.items())]
        args.derive_order_only.write_text("".join(line + "\n" for line in lines))
    if args.report:
        args.report.write_text(json.dumps(report, indent=2) + "\n")
    if not args.quiet:
        print(f"{run_a.root} vs {run_b.root}")
        print("  " + ", ".join(f"{status}={n}" for status, n in sorted(counts.items())))
        for rel, result in list(failing.items())[:40]:
            print(f"  {result['status']}: {rel} {json.dumps(result.get('first_difference', ''))[:300]}")
        if stale:
            print(f"  listed but absent: {len(stale)}")
        for rel, acceptance in accepted.items():
            print(f"  author-accepted ({acceptance}): {rel} {files[rel]['status']}")
        if derived is not None:
            print(f"  derived order-only entries: {len(derived)} -> {args.derive_order_only}")
        print(f"verdict: {report['verdict']}")
    return 0 if not failing else 1


if __name__ == "__main__":
    sys.exit(main())
