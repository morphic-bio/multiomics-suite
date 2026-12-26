#!/usr/bin/env python3
"""Validate and execute the pinned Chromap-enabled STAR composition.

STAR test harnesses can use this executable as STAR_BIN. Recipe-owned input
settings replace their historical zcat flag; all scientific arguments remain
in the rendered argv and are recorded before exec.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "compatibility_manifest.json"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def git(path: Path, *args: str) -> str:
    return subprocess.check_output(["git", "-C", str(path), *args], text=True).strip()


def validate_sources(manifest: dict, star_root: Path | None = None) -> dict:
    identities = {}
    for name, component in manifest["components"].items():
        path = star_root if name == "star_suite" and star_root else Path(component["path"])
        revision = git(path, "rev-parse", "HEAD")
        tree = git(path, "rev-parse", "HEAD^{tree}")
        if revision != component["revision"] or tree != component["tree"]:
            raise ValueError(f"{name} source identity differs from compatibility manifest: {path}")
        if git(path, "status", "--porcelain", "--untracked-files=no"):
            raise ValueError(f"{name} has tracked modifications: {path}")
        identities[name] = {"path": str(path), "revision": revision, "tree": tree}
    return identities


def split_options(argv: list[str]) -> list[tuple[str, list[str]]]:
    options = []
    for token in argv:
        if token.startswith("--"):
            options.append((token, []))
        elif options:
            options[-1][1].append(token)
        else:
            raise ValueError(f"Expected STAR option, got {token!r}")
    return options


def input_options(argv: list[str], env: dict) -> list[str]:
    gex = env.get("MULTIOMICS_GEX_BGZF_MODE", "auto")
    feature = env.get("MULTIOMICS_FEATURE_BGZF_MODE", "auto")
    threads = env.get("MULTIOMICS_BGZF_THREADS", "0")
    command = shlex.split(env.get("MULTIOMICS_READ_FILES_COMMAND", ""))
    if gex not in {"auto", "off", "range"} or feature not in {"auto", "off", "range"}:
        raise ValueError("BGZF modes must be auto, off, or range")
    if not threads.isdecimal():
        raise ValueError("BGZF reader threads must be a non-negative integer")
    if gex == "range" and command:
        raise ValueError("Forced GEX BGZF range cannot use an external decompressor")
    opts = split_options(argv)
    values = dict(opts)
    if values.get("--dynamicThreadBgzfHierarchy", ["0"]) != ["0"] and values.get("--chromapAtacEnable") == ["1"]:
        raise ValueError("STAR 1.9.4 BGZF hierarchy does not support concurrent ATAC")
    # These are the only runtime arguments owned by this adapter. Preserve
    # table inputs, chemistry, strand, cell calling and all ATAC settings.
    owned = {"--readFilesCommand", "--readFilesBgzfMode", "--crAssignBgzfMode", "--bgzfReaderThreads"}
    existing_command = values.get("--readFilesCommand")
    if existing_command and existing_command != ["zcat"] and not command:
        command = existing_command
    if gex == "range" and command:
        raise ValueError("Forced GEX BGZF range cannot use an external decompressor")
    result = [token for key, vals in opts if key not in owned for token in [key, *vals]]
    if values.get("--readFilesType", [""])[0] == "Binseq":
        if gex == "range" or command:
            raise ValueError("CBQ input cannot use GEX BGZF range or an external decompressor")
    else:
        result.extend(["--readFilesBgzfMode", gex])
        if command:
            result.extend(["--readFilesCommand", *command])
    result.extend(["--crAssignBgzfMode", feature, "--bgzfReaderThreads", threads])
    return result


def validate_binary(manifest: dict, binary: Path, star_root: Path) -> dict:
    identities = validate_sources(manifest, star_root)
    build_path = star_root / "multiomics_build.json"
    build = json.loads(build_path.read_text())
    if build.get("WITH_CHROMAP") != 1:
        raise ValueError("Multiomics requires a WITH_CHROMAP=1 build; the portable tarball is unsupported")
    for name, identity in identities.items():
        if any(build["components"][name][key] != identity[key] for key in ("revision", "tree")):
            raise ValueError(f"Build/source mismatch for {name}")
    actual = sha256(binary)
    if actual != build["binary_sha256"]:
        raise ValueError("STAR binary checksum differs from composed build record")
    pinned = manifest.get("composed_artifact", {}).get("binary_sha256")
    if pinned and actual != pinned:
        raise ValueError("STAR binary differs from the validated composition artifact")
    version = manifest.get("composed_artifact", {}).get("star_version", "1.9.4")
    for option, expected in [("--version", version), ("--source-revision", manifest["components"]["star_suite"]["revision"])]:
        actual_value = subprocess.check_output([str(binary), option], text=True).strip()
        if actual_value != expected:
            raise ValueError(f"STAR {option} mismatch: {actual_value!r}")
    return {"components": identities, "binary": str(binary), "binary_sha256": actual, "WITH_CHROMAP": 1}


def main() -> int:
    manifest = json.loads(MANIFEST.read_text())
    star_root = Path(os.environ.get("MULTIOMICS_STAR_SUITE_DIR", manifest["components"]["star_suite"]["path"]))
    binary = Path(os.environ.get("MULTIOMICS_STAR_BIN", str(star_root / "core/legacy/source/STAR")))
    identity = validate_binary(manifest, binary, star_root)
    argv = sys.argv[1:]
    if argv == ["--runtime-check"]:
        print(json.dumps(identity, indent=2))
        return 0
    if len(argv) == 2 and argv[0] == "--helper-check":
        helper = Path(argv[1])
        if sha256(helper) != manifest["composed_artifact"]["peak_mex_sha256"]:
            raise ValueError("ATAC peak-MEX helper differs from the validated composition")
        print(f"Verified ATAC peak-MEX helper: {helper}")
        return 0
    if argv in (["--version"], ["--source-revision"]):
        os.execv(str(binary), [str(binary), *argv])
    argv = input_options(argv, os.environ)
    options = dict(split_options(argv))
    prefix = options.get("--outFileNamePrefix", ["./"])[0]
    record = Path(prefix + "multiomics_runtime.json")
    record.parent.mkdir(parents=True, exist_ok=True)
    identity["argv"] = [str(binary), *argv]
    identity["recipe_revision"] = git(ROOT, "rev-parse", "HEAD")
    identity["recipe_tracked_dirty"] = bool(git(ROOT, "status", "--porcelain", "--untracked-files=no"))
    with record.open("x") as stream:
        json.dump(identity, stream, indent=2)
        stream.write("\n")
    os.execv(str(binary), identity["argv"])
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ValueError, OSError, KeyError, subprocess.CalledProcessError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        raise SystemExit(2)
