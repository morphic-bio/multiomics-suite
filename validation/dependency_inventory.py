#!/usr/bin/env python3
"""Count vendored source and compiler dependencies without inspecting library bodies.

Run against a tracked checkout and the build of its clean archive. Physical lines
include comments and blanks. A parsed header is not evidence of an executed call.
"""
import argparse
import collections
import hashlib
import json
import os
from pathlib import Path
import subprocess


def physical_lines(path):
    data = path.read_bytes()
    return data.count(b"\n") + int(bool(data) and not data.endswith(b"\n"))


def inventory(repo, source, build):
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=repo, text=True).strip()

    code_extensions = {".h", ".hpp", ".hxx", ".hh", ".c", ".cpp", ".cc", ".cxx", ".f", ".f90", ".f95", ".tcc", ".ipp"}
    groups = collections.defaultdict(list)
    for name in git("ls-files", "analysis/third_party").splitlines():
        groups[name.split("/")[2]].append(name)
    parsed = collections.defaultdict(set)
    units = collections.defaultdict(set)
    boost = set()
    boost_units = set()
    dependency_files = list(build.rglob("*.o.d"))
    for dependency_file in dependency_files:
        words = dependency_file.read_text(errors="replace").replace("\\\n", " ").split()[1:]
        paths = [Path(os.path.normpath(word if word.startswith("/") else str(build / word))) for word in words]
        used = set()
        translation_units = []
        for path in paths:
            try:
                relative = str(path.relative_to(source))
            except ValueError:
                relative = ""
            if relative.startswith("analysis/third_party/"):
                library = relative.split("/")[2]
                parsed[library].add(relative)
                used.add(library)
            elif relative and path.suffix.lower() in {".cpp", ".cc", ".c", ".f"}:
                translation_units.append(relative)
            if "/boost/" in str(path):
                boost.add(path)
        if any("/boost/" in str(path) for path in paths):
            boost_units.update(translation_units)
        for library in used:
            units[library].update(translation_units)
    # gfortran does not emit the C++-style dependency files. Its compiled source
    # objects are observable independently, including when compile_commands is off.
    for name in groups.get("scikit_misc_loess", []):
        if Path(name).suffix.lower() == ".f":
            relative = Path(name).relative_to("analysis")
            if list(build.glob("CMakeFiles/*/" + str(relative) + ".o")):
                parsed["scikit_misc_loess"].add(name)
                units["scikit_misc_loess"].add(name)
    libraries = {}
    for library, paths in sorted(groups.items()):
        code = [p for p in paths if Path(p).suffix.lower() in code_extensions]
        notices = [p for p in paths if any(term in Path(p).name for term in ("LICENSE", "COPYING", "VENDORED"))]
        libraries[library] = {
            "tracked_code_files": len(code),
            "tracked_physical_lines": sum(physical_lines(repo / p) for p in code),
            "parsed_code_files": len(parsed[library]),
            "parsed_physical_lines": sum(physical_lines(repo / p) for p in parsed[library]),
            "translation_units": sorted(units[library]),
            "compiler_dependencies": sorted(parsed[library]),
            "notice_sha256": {p: hashlib.sha256((repo / p).read_bytes()).hexdigest() for p in notices},
        }
    return {
        "source": git("rev-parse", "HEAD"),
        "vendored_tree": git("rev-parse", "HEAD:analysis/third_party"),
        "method": "Tracked physical C/C++/Fortran lines including comments/blanks; compiler dependency files and Fortran objects. No library implementation body inspected. Parsed code is not executed LOC.",
        "dependency_files_scanned": len(dependency_files),
        "libraries": libraries,
        "boost": {
            "parsed_headers": len(boost),
            "parsed_physical_lines": sum(physical_lines(p) for p in boost),
            "translation_units": sorted(boost_units),
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True, help="Clean archive source root used by the compiler")
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = inventory(args.repo.resolve(), args.source.resolve(), args.build.resolve())
    args.output.write_text(json.dumps(result, indent=2) + "\n")
