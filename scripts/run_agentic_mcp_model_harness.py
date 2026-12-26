#!/usr/bin/env python3
"""Run a tool-loop MCP/Launchpad recipe harness with remote vLLM-backed agents."""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from urllib.parse import quote

from starlette.testclient import TestClient

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(SCRIPTS_DIR))

from mcp_server.app import build_http_app  # noqa: E402
from run_agent_model_recipe_matrix import (  # noqa: E402
    DEFAULT_MODELS,
    MatrixCase,
    ModelEndpoint,
    build_cases,
    call_remote_vllm,
    command_script,
    expected_outputs,
    materialize_relocated_inputs,
    parse_model,
    parse_model_json,
    sha256_text,
    utc_run_id,
    write_json,
    write_output_manifest,
)


@dataclass
class AgentState:
    actions_seen: list[str]
    observations: list[dict[str, Any]]
    selected_recipe_id: str | None = None
    last_schema: dict[str, Any] | None = None
    last_preflight: dict[str, Any] | None = None
    last_render: dict[str, Any] | None = None
    last_execution: dict[str, Any] | None = None
    finish: dict[str, Any] | None = None


def task_description(case: MatrixCase) -> str:
    if case.case_id == "cat_trimodal_qc":
        return (
            "Create and execute a CAT-ATAC trimodal MuData QC report for a "
            "relocated RNA + ATAC + guide MuData object."
        )
    if case.case_id == "dogma_four_factor_qc":
        return (
            "Create and execute a DOGMA-HIV four-factor MuData QC report for a "
            "relocated RNA + ATAC + protein + identity MuData object. Use CD4 "
            "for both the RNA and protein marker when the schema supports those "
            "parameters."
        )
    return f"Create and execute the report recipe for {case.case_id}."


def output_stem(case: MatrixCase, endpoint: ModelEndpoint) -> str:
    return f"{endpoint.label}/{case.output_stem}"


def required_params(case: MatrixCase, out_dir: Path, relocated_dir: Path, endpoint: ModelEndpoint) -> dict[str, Any]:
    params = {
        "mudata": str(relocated_dir / case.relocated_name),
        "output_prefix": str(out_dir / "outputs" / output_stem(case, endpoint)),
        "title": f"{case.title} via MCP agent loop",
        "no_png": True,
    }
    params.update(case.required_params)
    return params


def action_contract() -> list[dict[str, Any]]:
    return [
        {
            "action": "list_recipes",
            "args": {"include_components": False, "default_only": True},
            "purpose": "Discover available recipes before selecting an id.",
        },
        {
            "action": "describe_recipe",
            "args": {"recipe_id": "..."},
            "purpose": "Optionally inspect a candidate recipe before schema lookup.",
        },
        {"action": "get_schema", "args": {"recipe_id": "..."}, "purpose": "Get parameter and output schema."},
        {
            "action": "preflight",
            "args": {"recipe_id": "...", "params": {"mudata": "...", "output_prefix": "..."}},
            "purpose": "Validate parameter values.",
        },
        {
            "action": "render",
            "args": {"recipe_id": "...", "params": {"mudata": "...", "output_prefix": "..."}},
            "purpose": "Render the command through Launchpad.",
        },
        {"action": "execute_rendered", "args": {}, "purpose": "Execute the most recently rendered argv."},
        {
            "action": "finish",
            "args": {"status": "success", "summary": "..."},
            "purpose": "Finish only after successful execution and output checks.",
        },
    ]


def prompt_for_turn(
    *,
    case: MatrixCase,
    endpoint: ModelEndpoint,
    state: AgentState,
    out_dir: Path,
    relocated_dir: Path,
    turn: int,
) -> str:
    params = required_params(case, out_dir, relocated_dir, endpoint)
    payload = {
        "role": "autonomous MCP Launchpad recipe agent",
        "turn": turn,
        "goal": task_description(case),
        "required_action_sequence": [
            "list_recipes",
            "get_schema",
            "preflight",
            "render",
            "execute_rendered",
            "finish",
        ],
        "action_rules": [
            "Return exactly one JSON object with keys action and args.",
            "Do not return markdown or prose.",
            "Do not invent recipe ids. Select a recipe id from the list_recipes observation.",
            "Prefer source=multiomics when a native and imported recipe have the same title, but either aggregate recipe id is valid if it matches the goal.",
            "Use the required parameter values exactly when calling preflight and render.",
            "Use no_png=true so the report-layer check stays lightweight.",
            "Do not call render until a preflight observation for the same recipe is valid.",
            "Do not call finish until execute_rendered reports returncode 0 and all expected outputs exist.",
        ],
        "required_params": params,
        "available_actions": action_contract(),
        "actions_seen": state.actions_seen,
        "recent_observations": state.observations[-6:],
    }
    return json.dumps(payload, indent=2, sort_keys=True)


def compact_recipes(payload: dict[str, Any]) -> dict[str, Any]:
    recipes = payload.get("recipes") or []
    compact = []
    for recipe in recipes:
        compact.append(
            {
                "id": recipe.get("id"),
                "source": recipe.get("source"),
                "title": recipe.get("title"),
                "summary": recipe.get("summary") or recipe.get("purpose"),
                "runtime_class": recipe.get("runtime_class"),
                "benchmark_policy": recipe.get("benchmark_policy"),
            }
        )
    return {"recipes": compact, "count": len(compact)}


def compact_schema(payload: dict[str, Any]) -> dict[str, Any]:
    return {
        "recipe_id": payload.get("recipe_id"),
        "parameters": [
            {
                "name": p.get("name"),
                "type": p.get("type"),
                "required": p.get("required"),
                "default": p.get("default"),
                "description": p.get("description", ""),
            }
            for p in payload.get("parameters", [])
        ],
        "outputs": payload.get("outputs", []),
    }


def compact_describe(payload: dict[str, Any]) -> dict[str, Any]:
    return {
        "recipe_id": payload.get("recipe_id") or payload.get("id"),
        "title": payload.get("title"),
        "summary": payload.get("summary"),
        "entry_script": payload.get("entry_script"),
        "runtime_class": payload.get("runtime_class"),
        "outputs": payload.get("outputs", []),
    }


def request_json(client: TestClient, method: str, path: str, body: dict[str, Any] | None = None) -> tuple[int, dict[str, Any]]:
    if method == "GET":
        response = client.get(path)
    elif method == "POST":
        response = client.post(path, json=body or {})
    else:
        raise ValueError(f"unsupported HTTP method: {method}")
    try:
        payload = response.json()
    except Exception:
        payload = {"text": response.text}
    return response.status_code, payload


def normalize_action(value: dict[str, Any]) -> tuple[str, dict[str, Any]]:
    action = value.get("action") or value.get("tool") or value.get("name")
    if not isinstance(action, str):
        raise ValueError("agent response did not contain an action string")
    args = value.get("args")
    if args is None:
        args = value.get("arguments", {})
    if not isinstance(args, dict):
        raise ValueError("agent action args must be an object")
    action = action.strip().lower().replace("-", "_")
    aliases = {
        "describe": "describe_recipe",
        "schema": "get_schema",
        "recipe_schema": "get_schema",
        "execute": "execute_rendered",
        "run": "execute_rendered",
    }
    return aliases.get(action, action), args


def build_observation(action: str, ok: bool, detail: dict[str, Any]) -> dict[str, Any]:
    return {"action": action, "ok": ok, **detail}


def execute_rendered(
    *,
    cell_dir: Path,
    rendered: dict[str, Any],
    schema: dict[str, Any],
    timeout: int,
) -> dict[str, Any]:
    started = time.time()
    result = subprocess.run(
        rendered["argv"],
        cwd=REPO_ROOT,
        text=True,
        capture_output=True,
        check=False,
        timeout=timeout,
    )
    elapsed = time.time() - started
    execution = {
        "argv": rendered["argv"],
        "returncode": result.returncode,
        "elapsed_seconds": elapsed,
        "stdout_sha256": sha256_text(result.stdout),
        "stderr_sha256": sha256_text(result.stderr),
    }
    write_json(cell_dir / "execution.json", execution)
    (cell_dir / "execution.log").write_text(
        f"returncode={result.returncode}\nelapsed_seconds={elapsed:.3f}\n\n"
        f"STDOUT\n{result.stdout}\n\nSTDERR\n{result.stderr}\n"
    )
    params = rendered.get("normalized_params", {})
    outputs = expected_outputs(schema, params)
    output_rows = write_output_manifest(cell_dir / "output_manifest.tsv", outputs)
    missing = [row["path"] for row in output_rows if not row["exists"] or row["bytes"] <= 0]
    return {
        **execution,
        "outputs": output_rows,
        "outputs_ok": not missing,
        "missing_outputs": missing,
    }


def execute_action(
    *,
    client: TestClient,
    state: AgentState,
    cell_dir: Path,
    action: str,
    args: dict[str, Any],
    execution_timeout: int,
) -> dict[str, Any]:
    if action == "list_recipes":
        include_components = "1" if args.get("include_components", False) else "0"
        default_only = "1" if args.get("default_only", True) else "0"
        status, payload = request_json(
            client,
            "GET",
            f"/launchpad/api/recipes?include_components={include_components}&default_only={default_only}",
        )
        compact = compact_recipes(payload)
        return build_observation(action, status == 200, {"status_code": status, **compact})

    if action == "describe_recipe":
        recipe_id = str(args.get("recipe_id") or "")
        status, payload = request_json(
            client,
            "GET",
            f"/launchpad/api/recipes/{quote(recipe_id, safe='')}/describe",
        )
        if status == 200:
            state.selected_recipe_id = recipe_id
        return build_observation(action, status == 200, {"status_code": status, **compact_describe(payload)})

    if action == "get_schema":
        recipe_id = str(args.get("recipe_id") or state.selected_recipe_id or "")
        status, payload = request_json(
            client,
            "GET",
            f"/launchpad/api/recipes/{quote(recipe_id, safe='')}/schema",
        )
        compact = compact_schema(payload) if status == 200 else payload
        if status == 200:
            state.last_schema = compact
            state.selected_recipe_id = recipe_id
        return build_observation(action, status == 200, {"status_code": status, **compact})

    if action == "preflight":
        recipe_id = str(args.get("recipe_id") or state.selected_recipe_id or "")
        params = args.get("params") if isinstance(args.get("params"), dict) else {}
        status, payload = request_json(
            client,
            "POST",
            f"/launchpad/api/recipes/{quote(recipe_id, safe='')}/preflight",
            {"params": params, "check_paths": bool(args.get("check_paths", False))},
        )
        state.last_preflight = payload if status == 200 else None
        if status == 200:
            state.selected_recipe_id = recipe_id
        return build_observation(
            action,
            status == 200 and bool(payload.get("valid")),
            {
                "status_code": status,
                "recipe_id": recipe_id,
                "valid": payload.get("valid"),
                "errors": payload.get("errors", []),
                "normalized_params": payload.get("normalized_params", {}),
            },
        )

    if action == "render":
        recipe_id = str(args.get("recipe_id") or state.selected_recipe_id or "")
        params = args.get("params") if isinstance(args.get("params"), dict) else {}
        status, payload = request_json(
            client,
            "POST",
            f"/launchpad/api/recipes/{quote(recipe_id, safe='')}/render",
            {"params": params},
        )
        if status == 200:
            state.last_render = payload
            state.selected_recipe_id = recipe_id
            write_json(cell_dir / "rendered_command.json", payload)
            script_text = command_script(payload["argv"])
            script_path = cell_dir / "rendered_script.sh"
            script_path.write_text(script_text)
            os.chmod(script_path, 0o755)
            (cell_dir / "script_sha256.txt").write_text(sha256_text(script_text) + "\n")
        return build_observation(
            action,
            status == 200,
            {
                "status_code": status,
                "recipe_id": recipe_id,
                "shell_preview": payload.get("shell_preview"),
                "output_root": payload.get("output_root"),
                "normalized_params": payload.get("normalized_params", {}),
            },
        )

    if action == "execute_rendered":
        if not state.last_render:
            return build_observation(action, False, {"error": "no render available"})
        if not state.last_schema:
            return build_observation(action, False, {"error": "no schema available"})
        execution = execute_rendered(
            cell_dir=cell_dir,
            rendered=state.last_render,
            schema=state.last_schema,
            timeout=execution_timeout,
        )
        state.last_execution = execution
        return build_observation(
            action,
            execution["returncode"] == 0 and execution["outputs_ok"],
            {
                "returncode": execution["returncode"],
                "elapsed_seconds": execution["elapsed_seconds"],
                "outputs_ok": execution["outputs_ok"],
                "missing_outputs": execution["missing_outputs"],
                "outputs": execution["outputs"],
            },
        )

    if action == "finish":
        state.finish = dict(args)
        status = str(args.get("status", "")).lower()
        return build_observation(action, status in {"success", "pass", "passed"}, {"finish": args})

    return build_observation(action, False, {"error": f"unknown action: {action}"})


def required_action_check(state: AgentState) -> dict[str, Any]:
    seen = set(state.actions_seen)
    required = {
        "list_recipes",
        "get_schema",
        "preflight",
        "render",
        "execute_rendered",
        "finish",
    }
    missing = sorted(required - seen)
    return {"valid": not missing, "missing": missing, "seen": state.actions_seen}


def acceptable_recipe_ids(case: MatrixCase) -> set[str]:
    source, local_id = case.recipe_id.split(":", 1)
    ids = {case.recipe_id}
    if source == "multiomics":
        ids.add(f"recipes:{local_id}")
    return ids


def validate_cell(case: MatrixCase, state: AgentState) -> list[str]:
    errors: list[str] = []
    action_check = required_action_check(state)
    if not action_check["valid"]:
        errors.append(f"missing required actions: {action_check['missing']}")
    accepted = acceptable_recipe_ids(case)
    if state.selected_recipe_id not in accepted:
        errors.append(f"selected recipe {state.selected_recipe_id!r}, expected one of {sorted(accepted)!r}")
    if not state.last_preflight or not state.last_preflight.get("valid"):
        errors.append("preflight did not pass")
    if not state.last_render:
        errors.append("render did not complete")
    if state.last_execution is None:
        errors.append("execution did not run")
    elif state.last_execution.get("returncode") != 0 or not state.last_execution.get("outputs_ok"):
        errors.append("execution failed or outputs were missing")
    if not state.finish:
        errors.append("agent did not finish")
    elif str(state.finish.get("status", "")).lower() not in {"success", "pass", "passed"}:
        errors.append(f"finish status was not success: {state.finish}")
    return errors


def run_agent_cell(
    *,
    client: TestClient,
    host: str,
    endpoint: ModelEndpoint,
    case: MatrixCase,
    out_dir: Path,
    relocated_dir: Path,
    request_timeout: int,
    execution_timeout: int,
    max_turns: int,
) -> dict[str, Any]:
    cell_id = f"{endpoint.label}_{case.case_id}"
    cell_dir = out_dir / cell_id
    cell_dir.mkdir(parents=True, exist_ok=True)
    state = AgentState(actions_seen=[], observations=[])
    trace_path = cell_dir / "agent_trace.jsonl"
    turn_summaries: list[dict[str, Any]] = []

    for turn in range(1, max_turns + 1):
        prompt = prompt_for_turn(
            case=case,
            endpoint=endpoint,
            state=state,
            out_dir=out_dir,
            relocated_dir=relocated_dir,
            turn=turn,
        )
        response = call_remote_vllm(host=host, endpoint=endpoint, prompt=prompt, timeout=request_timeout)
        content = response["choices"][0]["message"].get("content", "")
        parsed = parse_model_json(content)
        action, args = normalize_action(parsed)
        observation = execute_action(
            client=client,
            state=state,
            cell_dir=cell_dir,
            action=action,
            args=args,
            execution_timeout=execution_timeout,
        )
        state.actions_seen.append(action)
        state.observations.append(observation)
        turn_summary = {
            "turn": turn,
            "prompt_sha256": sha256_text(prompt),
            "prompt_bytes": len(prompt.encode()),
            "response_sha256": sha256_text(content),
            "response_bytes": len(content.encode()),
            "finish_reason": response["choices"][0].get("finish_reason"),
            "usage": response.get("usage", {}),
            "action": action,
            "args": args,
            "observation": observation,
        }
        turn_summaries.append(turn_summary)
        with trace_path.open("a") as handle:
            handle.write(json.dumps(turn_summary, sort_keys=True) + "\n")
        if action == "finish":
            break

    errors = validate_cell(case, state)
    status = "PASS" if not errors else "FAIL"
    summary = {
        "cell_id": cell_id,
        "status": status,
        "errors": errors,
        "model_label": endpoint.label,
        "model": endpoint.model,
        "model_family": endpoint.family,
        "remote_host": host,
        "vllm_port": endpoint.port,
        "case_id": case.case_id,
        "expected_recipe_id": case.recipe_id,
        "acceptable_recipe_ids": sorted(acceptable_recipe_ids(case)),
        "selected_recipe_id": state.selected_recipe_id,
        "required_action_check": required_action_check(state),
        "turns": len(turn_summaries),
        "actions_seen": state.actions_seen,
        "cell_dir": str(cell_dir),
        "execution_returncode": state.last_execution.get("returncode") if state.last_execution else None,
        "execution_elapsed_seconds": (
            state.last_execution.get("elapsed_seconds") if state.last_execution else None
        ),
    }
    write_json(cell_dir / "summary.json", summary)
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Run a multi-turn model agent harness over the Multiomics "
            "Launchpad recipe API using remote host-local vLLM endpoints."
        )
    )
    parser.add_argument("--remote-host", default="10.159.4.53")
    parser.add_argument(
        "--artifact-root",
        type=Path,
        default=REPO_ROOT / "artifacts" / "paper_agentic_mcp_harness",
    )
    parser.add_argument("--run-id", default=utc_run_id())
    parser.add_argument("--request-timeout", type=int, default=120)
    parser.add_argument("--execution-timeout", type=int, default=300)
    parser.add_argument("--max-turns", type=int, default=8)
    parser.add_argument(
        "--model",
        action="append",
        type=parse_model,
        help=(
            "Override model endpoint as label:model:port[:family]. May be repeated. "
            "Defaults to qwen3.6-research on 8001 and gemma4-report on 8002."
        ),
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    models: list[ModelEndpoint] = args.model or list(DEFAULT_MODELS)
    cases = build_cases()
    out_dir = (args.artifact_root / args.run_id).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    relocated_dir = out_dir / "relocated_inputs"
    relocated = materialize_relocated_inputs(cases, relocated_dir)
    write_json(out_dir / "relocated_inputs.json", relocated)

    summaries: list[dict[str, Any]] = []
    with TestClient(build_http_app()) as client:
        for endpoint in models:
            for case in cases:
                summaries.append(
                    run_agent_cell(
                        client=client,
                        host=args.remote_host,
                        endpoint=endpoint,
                        case=case,
                        out_dir=out_dir,
                        relocated_dir=relocated_dir,
                        request_timeout=args.request_timeout,
                        execution_timeout=args.execution_timeout,
                        max_turns=args.max_turns,
                    )
                )

    lines = ["cell\tmodel_family\tmodel\tcase\tstatus\tselected_recipe\texit\tturns\tartifact_dir"]
    for summary in summaries:
        lines.append(
            "\t".join(
                [
                    summary["cell_id"],
                    summary["model_family"],
                    summary["model"],
                    summary["case_id"],
                    summary["status"],
                    str(summary["selected_recipe_id"]),
                    str(summary["execution_returncode"]),
                    str(summary["turns"]),
                    summary["cell_dir"],
                ]
            )
        )
    (out_dir / "results.tsv").write_text("\n".join(lines) + "\n")
    passed = sum(1 for summary in summaries if summary["status"] == "PASS")
    top_summary = {
        "run_id": args.run_id,
        "created_at": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "remote_host": args.remote_host,
        "artifact_root": str(out_dir),
        "passed": passed,
        "total": len(summaries),
        "models": [
            {
                "label": endpoint.label,
                "model": endpoint.model,
                "family": endpoint.family,
                "vllm_port": endpoint.port,
            }
            for endpoint in models
        ],
        "cells": summaries,
    }
    write_json(out_dir / "summary.json", top_summary)
    print(f"Agentic MCP harness: {passed}/{len(summaries)} passed")
    print(out_dir)
    return 0 if passed == len(summaries) else 1


if __name__ == "__main__":
    raise SystemExit(main())
