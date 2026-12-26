#!/usr/bin/env python3
"""Portable Python 3.6+ asynchronous materialization coordinator.

The coordinator owns only process scheduling and immutable artifact publication.
ATAC compaction/finalization remains in Chromap Suite, GEX finalization remains
in STAR Suite, and peak calling remains in RapidMACS. It uses only the Python
standard library so HPC deployments need no environment or module setup.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import socket
import subprocess
import sys
import time
import re


SCHEMA = "multiomics-async-materialization-v1"


class CoordinatorError(RuntimeError):
    pass


def now_ns():
    """Return wall-clock nanoseconds on Python 3.6 and newer."""
    time_ns = getattr(time, "time_ns", None)
    if time_ns is not None:
        return time_ns()
    return int(time.time() * 1000000000)


def require_absolute(path, label):
    value = Path(path)
    if not value.is_absolute():
        raise CoordinatorError(f"{label} must be an absolute path: {path}")
    return value


def load_spec(path):
    try:
        spec = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise CoordinatorError(f"cannot read coordinator spec {path}: {exc}") from exc
    if not isinstance(spec, dict) or spec.get("schema") != SCHEMA:
        raise CoordinatorError(f"coordinator spec must use schema {SCHEMA}")
    workers = spec.get("worker_count")
    if not isinstance(workers, int) or workers < 1:
        raise CoordinatorError("worker_count must be a positive integer")
    require_absolute(str(spec.get("state_dir", "")), "state_dir")
    atac = spec.get("atac")
    if not isinstance(atac, dict):
        raise CoordinatorError("spec requires an atac object")
    ready = atac.get("ready")
    spills = atac.get("spills")
    if not isinstance(ready, list) or not isinstance(spills, list) or (
        len(ready) != workers or len(spills) != workers
    ):
        raise CoordinatorError("atac ready/spills must have worker_count entries")
    for index, path in enumerate(ready):
        require_absolute(str(path), f"atac.ready[{index}]")
    for index, path in enumerate(spills):
        require_absolute(str(path), f"atac.spills[{index}]")
    require_absolute(str(atac.get("materializer", "")), "atac.materializer")
    require_absolute(str(atac.get("work_dir", "")), "atac.work_dir")
    require_absolute(str(atac.get("fragments_completion", "")),
                     "atac.fragments_completion")
    require_absolute(str(atac.get("peaks_completion", "")),
                     "atac.peaks_completion")
    validate_command(atac.get("finalize"), "atac.finalize")
    validate_command(atac.get("peak"), "atac.peak")
    for index, command in enumerate(atac.get("post_peak", [])):
        validate_command(command, f"atac.post_peak[{index}]")
    task_names = set()
    for index, task in enumerate(spec.get("tasks", [])):
        if not isinstance(task, dict) or not task.get("name"):
            raise CoordinatorError(f"tasks[{index}] requires a name")
        name = str(task["name"])
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", name) or name == "atac":
            raise CoordinatorError(f"tasks[{index}].name is not a valid distinct role")
        if name in task_names:
            raise CoordinatorError(f"duplicate task role: {name}")
        task_names.add(name)
        if not isinstance(task.get("ready"), list):
            raise CoordinatorError(f"tasks[{index}].ready must be a list")
        for ready_index, path in enumerate(task["ready"]):
            require_absolute(str(path), f"tasks[{index}].ready[{ready_index}]")
        validate_command(task.get("command"), f"tasks[{index}].command")
        require_absolute(str(task.get("completion", "")),
                         f"tasks[{index}].completion")
    join = spec.get("join")
    if not isinstance(join, dict) or not isinstance(join.get("requires"), list):
        raise CoordinatorError("spec requires join.requires")
    for index, path in enumerate(join["requires"]):
        require_absolute(str(path), f"join.requires[{index}]")
    validate_command(join.get("command"), "join.command")
    require_absolute(str(join.get("completion", "")), "join.completion")
    return spec


def validate_command(command, label):
    if not isinstance(command, dict) or not isinstance(command.get("argv"), list):
        raise CoordinatorError(f"{label} requires an argv list")
    if not command["argv"] or not all(isinstance(item, str) for item in command["argv"]):
        raise CoordinatorError(f"{label}.argv must contain strings")
    environment = command.get("env", {})
    if not isinstance(environment, dict) or not all(
        isinstance(key, str) and isinstance(value, str)
        for key, value in environment.items()
    ):
        raise CoordinatorError(f"{label}.env must map strings to strings")
    for index, publication in enumerate(command.get("publish", [])):
        if not isinstance(publication, dict):
            raise CoordinatorError(f"{label}.publish[{index}] must be an object")
        require_absolute(str(publication.get("source", "")),
                         f"{label}.publish[{index}].source")
        require_absolute(str(publication.get("destination", "")),
                         f"{label}.publish[{index}].destination")


def fsync_directory(path):
    descriptor = os.open(str(path), os.O_RDONLY | getattr(os, "O_DIRECTORY", 0))
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def atomic_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    encoded = (json.dumps(payload, sort_keys=True, separators=(",", ":")) + "\n").encode()
    descriptor = os.open(str(temporary), os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
    try:
        view = memoryview(encoded)
        while view:
            written = os.write(descriptor, view)
            view = view[written:]
        os.fsync(descriptor)
    finally:
        os.close(descriptor)
    os.replace(temporary, path)
    fsync_directory(path.parent)


def append_event(state_dir, event, **fields):
    payload = {
        "event": event,
        "time_ns": now_ns(),
        "host": socket.gethostname(),
        "pid": os.getpid(),
        **fields,
    }
    encoded = (json.dumps(payload, sort_keys=True, separators=(",", ":")) + "\n").encode()
    state_dir.mkdir(parents=True, exist_ok=True)
    descriptor = os.open(str(state_dir / "events.jsonl"),
                         os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o644)
    try:
        os.write(descriptor, encoded)
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def is_ready(path):
    try:
        return Path(path).is_file() and Path(path).stat().st_size > 0
    except OSError:
        return False


def try_claim(state_dir, role, worker_id):
    claims = state_dir / "claims"
    claims.mkdir(parents=True, exist_ok=True)
    claim = claims / role
    try:
        claim.mkdir()
    except FileExistsError:
        return False
    atomic_json(
        claim / "CLAIM.json",
        {
            "schema": SCHEMA,
            "role": role,
            "worker_id": worker_id,
            "host": socket.gethostname(),
            "pid": os.getpid(),
            "claimed_time_ns": now_ns(),
        },
    )
    fsync_directory(claims)
    return True


def command_digest(argv):
    digest = hashlib.sha256()
    for value in argv:
        encoded = value.encode()
        digest.update(len(encoded).to_bytes(8, "little"))
        digest.update(encoded)
    return digest.hexdigest()


def expand_argv(argv, variables, spills=None):
    output = []
    for value in argv:
        if value == "{spills}":
            if spills is None:
                raise CoordinatorError("{spills} used outside ATAC finalization")
            for spill in spills:
                output.extend(("--spill", spill))
            continue
        expanded = value
        for key, replacement in variables.items():
            expanded = expanded.replace("{" + key + "}", replacement)
        if "{" in expanded or "}" in expanded:
            raise CoordinatorError(f"unresolved command template: {expanded}")
        output.append(expanded)
    return output


def publish_outputs(command, variables):
    publications = []
    for item in command.get("publish", []):
        source = Path(expand_argv([item["source"]], variables)[0])
        destination = Path(expand_argv([item["destination"]], variables)[0])
        if not source.is_file() or (item.get("nonempty", True) and source.stat().st_size == 0):
            raise CoordinatorError(f"command did not produce required output: {source}")
        publications.append((source, destination))
    for source, destination in publications:
        destination.parent.mkdir(parents=True, exist_ok=True)
        if destination.exists():
            raise CoordinatorError(f"refusing to replace published output: {destination}")
        os.replace(source, destination)
        fsync_directory(destination.parent)


def run_command(state_dir, role, command, variables, spills=None):
    argv = expand_argv(command["argv"], variables, spills)
    command_environment = {
        key: expand_argv([value], variables)[0]
        for key, value in command.get("env", {}).items()
    }
    environment = os.environ.copy()
    environment.update(command_environment)
    logs = state_dir / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    stdout_path = logs / f"{role}.stdout.log"
    stderr_path = logs / f"{role}.stderr.log"
    append_event(state_dir, "command_start", role=role,
                 argv_sha256=command_digest(argv), argv=argv,
                 env_keys=sorted(command_environment))
    started = now_ns()
    with stdout_path.open("ab") as stdout, stderr_path.open("ab") as stderr:
        completed = subprocess.run(
            argv, stdout=stdout, stderr=stderr, check=False, env=environment
        )
        stdout.flush()
        stderr.flush()
        os.fsync(stdout.fileno())
        os.fsync(stderr.fileno())
    finished = now_ns()
    append_event(state_dir, "command_end", role=role,
                 exit_code=completed.returncode,
                 duration_ns=finished - started)
    if completed.returncode != 0:
        raise CoordinatorError(
            f"{role} failed with exit code {completed.returncode}; see {stderr_path}"
        )
    publish_outputs(command, variables)


class Run:
    def __init__(self, start, span, path):
        self.start = start
        self.span = span
        self.path = path

    @property
    def end(self):
        return self.start + self.span


def load_completed_runs(work_dir, shard_count):
    candidates = []
    records = work_dir / "records"
    if records.is_dir():
        for record_path in records.glob("run.*.json"):
            try:
                record = json.loads(record_path.read_text(encoding="utf-8"))
                run = Run(int(record["start"]), int(record["span"]), str(record["path"]))
            except (OSError, ValueError, KeyError, json.JSONDecodeError):
                continue
            if run.start < 0 or run.span < 2 or run.end > shard_count:
                continue
            if is_ready(run.path):
                candidates.append(run)
    selected = []
    covered = set()
    for run in sorted(candidates, key=lambda item: (-item.span, item.start)):
        ordinals = set(range(run.start, run.end))
        if not (ordinals & covered):
            selected.append(run)
            covered.update(ordinals)
    return sorted(selected, key=lambda item: item.start)


def compact_pair(state_dir, atac, work_dir, left, right):
    if left.span != right.span or left.end != right.start or (
        left.start % (2 * left.span) != 0
    ):
        raise CoordinatorError("internal error: unbalanced ATAC compaction pair")
    span = left.span + right.span
    output = work_dir / "runs" / f"run.{left.start:06d}.{span:06d}.atacms"
    record_path = work_dir / "records" / f"run.{left.start:06d}.{span:06d}.json"
    if record_path.is_file() and output.is_file() and output.stat().st_size > 0:
        return Run(left.start, span, str(output))
    output.parent.mkdir(parents=True, exist_ok=True)
    role = f"atac.compact.{left.start}.{span}"
    command = {
        "argv": [
            atac["materializer"],
            "--spill", left.path,
            "--spill", right.path,
            "--compact-spill-output", str(output),
        ]
    }
    run_command(state_dir, role, command, {})
    if not is_ready(str(output)):
        raise CoordinatorError(f"ATAC compactor did not publish {output}")
    atomic_json(
        record_path,
        {
            "schema": SCHEMA,
            "start": left.start,
            "span": span,
            "path": str(output),
            "left": left.path,
            "right": right.path,
            "completed_time_ns": now_ns(),
        },
    )
    return Run(left.start, span, str(output))


def reduce_inventory(state_dir, atac, work_dir, inventory):
    changed = True
    while changed:
        changed = False
        inventory.sort(key=lambda item: item.start)
        for index in range(len(inventory) - 1):
            left, right = inventory[index], inventory[index + 1]
            if left.span == right.span and left.end == right.start and (
                left.start % (2 * left.span) == 0
            ):
                merged = compact_pair(state_dir, atac, work_dir, left, right)
                inventory[index:index + 2] = [merged]
                changed = True
                break
    return inventory


def inventory_covers(inventory, count):
    cursor = 0
    for run in sorted(inventory, key=lambda item: item.start):
        if run.start != cursor:
            return False
        cursor = run.end
    return cursor == count


def run_atac(spec, worker_id):
    state_dir = Path(spec["state_dir"])
    atac = spec["atac"]
    shard_count = spec["worker_count"]
    work_dir = Path(atac["work_dir"])
    work_dir.mkdir(parents=True, exist_ok=True)
    inventory = load_completed_runs(work_dir, shard_count)
    covered = {ordinal for run in inventory for ordinal in range(run.start, run.end)}
    poll = float(spec.get("poll_seconds", 1.0))
    deadline = time.monotonic() + float(spec.get("wait_timeout_seconds", 86400.0))
    append_event(state_dir, "role_start", role="atac", worker_id=worker_id)

    while not inventory_covers(inventory, shard_count):
        discovered = False
        for ordinal, (ready, spill) in enumerate(zip(atac["ready"], atac["spills"])):
            if ordinal in covered or not is_ready(ready):
                continue
            if not is_ready(spill):
                raise CoordinatorError(
                    f"ATAC readiness record exists but spill is unavailable: {spill}"
                )
            inventory.append(Run(ordinal, 1, spill))
            covered.add(ordinal)
            discovered = True
            append_event(state_dir, "atac_spill_discovered", ordinal=ordinal,
                         path=spill)
        if discovered:
            inventory = reduce_inventory(state_dir, atac, work_dir, inventory)
        if inventory_covers(inventory, shard_count):
            break
        if time.monotonic() >= deadline:
            missing = [index for index in range(shard_count) if index not in covered]
            raise CoordinatorError(f"timed out waiting for ATAC ordinals: {missing}")
        time.sleep(poll)

    spills = [run.path for run in sorted(inventory, key=lambda item: item.start)]
    variables = {
        "state_dir": str(state_dir),
        "work_dir": str(work_dir),
        "worker_id": worker_id,
    }
    run_command(state_dir, "atac.finalize", atac["finalize"], variables, spills)
    fragments_completion = require_absolute(
        str(atac["fragments_completion"]), "atac.fragments_completion"
    )
    atomic_json(fragments_completion, {
        "schema": SCHEMA,
        "arm": "ATAC_FRAGMENTS",
        "worker_id": worker_id,
        "inputs": spills,
        "completed_time_ns": now_ns(),
    })
    run_command(state_dir, "atac.peak", atac["peak"], variables)
    for index, command in enumerate(atac.get("post_peak", [])):
        run_command(state_dir, f"atac.post_peak.{index}", command, variables)
    peaks_completion = require_absolute(
        str(atac["peaks_completion"]), "atac.peaks_completion"
    )
    atomic_json(peaks_completion, {
        "schema": SCHEMA,
        "arm": "ATAC_PEAKS",
        "worker_id": worker_id,
        "completed_time_ns": now_ns(),
    })
    append_event(state_dir, "role_end", role="atac", worker_id=worker_id)


def run_task(spec, task, worker_id):
    state_dir = Path(spec["state_dir"])
    name = str(task["name"])
    append_event(state_dir, "role_start", role=name, worker_id=worker_id)
    run_command(state_dir, name, task["command"], {
        "state_dir": str(state_dir), "worker_id": worker_id
    })
    atomic_json(Path(task["completion"]), {
        "schema": SCHEMA,
        "arm": name,
        "worker_id": worker_id,
        "completed_time_ns": now_ns(),
    })
    append_event(state_dir, "role_end", role=name, worker_id=worker_id)


def worker(spec, worker_id):
    state_dir = Path(spec["state_dir"])
    state_dir.mkdir(parents=True, exist_ok=True)
    if try_claim(state_dir, "atac", worker_id):
        run_atac(spec, worker_id)
    tasks = spec.get("tasks", [])
    role_names = ["atac"] + [str(task["name"]) for task in tasks]
    poll = float(spec.get("poll_seconds", 1.0))
    deadline = time.monotonic() + float(spec.get("wait_timeout_seconds", 86400.0))
    while True:
        for task in tasks:
            name = str(task["name"])
            if all(is_ready(path) for path in task["ready"]) and (
                try_claim(state_dir, name, worker_id)
            ):
                run_task(spec, task, worker_id)
                # The task finished, so this process is a free worker again.
                # It may claim another ready role when there are fewer workers
                # than independent branches.
                break
        else:
            if all((state_dir / "claims" / role).is_dir() for role in role_names):
                append_event(state_dir, "worker_no_role", worker_id=worker_id)
                return
            if time.monotonic() >= deadline:
                raise CoordinatorError("timed out waiting for an asynchronous role")
            time.sleep(poll)
            continue
        if all((state_dir / "claims" / role).is_dir() for role in role_names):
            append_event(state_dir, "worker_no_role", worker_id=worker_id)
            return


def join(spec):
    state_dir = Path(spec["state_dir"])
    join_spec = spec["join"]
    missing = [path for path in join_spec["requires"] if not is_ready(path)]
    if missing:
        raise CoordinatorError(f"cannot join incomplete materialization: {missing}")
    run_command(state_dir, "join", join_spec["command"], {"state_dir": str(state_dir)})
    atomic_json(Path(join_spec["completion"]), {
        "schema": SCHEMA,
        "completed_time_ns": now_ns(),
        "requires": join_spec["requires"],
    })


def parse_args(argv):
    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(dest="command")
    validate_parser = subparsers.add_parser("validate-spec")
    validate_parser.add_argument("--spec", required=True, type=Path)
    worker_parser = subparsers.add_parser("worker")
    worker_parser.add_argument("--spec", required=True, type=Path)
    worker_parser.add_argument("--worker-id", required=True)
    join_parser = subparsers.add_parser("join")
    join_parser.add_argument("--spec", required=True, type=Path)
    args = parser.parse_args(argv)
    if args.command is None:
        parser.error("a command is required")
    return args


def main(argv=None):
    args = parse_args(sys.argv[1:] if argv is None else argv)
    try:
        spec = load_spec(args.spec)
        if args.command == "validate-spec":
            print(f"valid {SCHEMA}: {args.spec}")
        elif args.command == "worker":
            worker(spec, args.worker_id)
        elif args.command == "join":
            join(spec)
        else:
            raise CoordinatorError(f"unknown command: {args.command}")
        return 0
    except CoordinatorError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
