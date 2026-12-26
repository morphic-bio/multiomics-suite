#!/usr/bin/env python3
"""Run a small model-family recipe rendering matrix through remote vLLM agents."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shlex
import subprocess
import sys
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

from mcp_server.registry import get_spec, render_command, validate_params  # noqa: E402


@dataclass(frozen=True)
class ModelEndpoint:
    label: str
    model: str
    port: int
    family: str
    extra_payload: dict[str, Any]


@dataclass(frozen=True)
class MatrixCase:
    case_id: str
    recipe_id: str
    mudata: Path
    relocated_name: str
    output_stem: str
    title: str
    required_params: dict[str, Any]


DEFAULT_MODELS = (
    ModelEndpoint(
        label="qwen3_6_research",
        model="qwen3.6-research",
        port=8001,
        family="qwen",
        extra_payload={"chat_template_kwargs": {"enable_thinking": False}},
    ),
    ModelEndpoint(
        label="gemma4_report",
        model="gemma4-report",
        port=8002,
        family="gemma4",
        extra_payload={},
    ),
)


def utc_run_id() -> str:
    return datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def selected_schema(spec: dict[str, Any]) -> dict[str, Any]:
    return {
        "id": spec["id"],
        "title": spec.get("title"),
        "purpose": spec.get("purpose"),
        "parameters": [
            {
                "name": p["name"],
                "type": p["type"],
                "required": p.get("required", False),
                "default": p.get("default"),
                "description": p.get("description", ""),
            }
            for p in spec.get("parameters", [])
        ],
        "outputs": spec.get("outputs", []),
    }


def build_prompt(case: MatrixCase, spec: dict[str, Any], params: dict[str, Any]) -> str:
    contract = {
        "task": (
            "Prepare a Multiomics Suite MCP recipe request. Return one JSON object "
            "with keys recipe_id and params. Do not return shell commands."
        ),
        "allowed_recipe_schema": selected_schema(spec),
        "required_values": {
            "recipe_id": case.recipe_id,
            "params": params,
        },
        "rules": [
            "Use only parameter names present in the recipe schema.",
            "Keep the relocated mudata path and output_prefix exactly as provided.",
            "Set no_png to true so the check stays lightweight.",
            "Return JSON only, with no markdown, commentary, or transcript.",
        ],
        "expected_response_shape": {
            "recipe_id": case.recipe_id,
            "params": params,
        },
    }
    return json.dumps(contract, indent=2, sort_keys=True)


def call_remote_vllm(
    *,
    host: str,
    endpoint: ModelEndpoint,
    prompt: str,
    timeout: int,
) -> dict[str, Any]:
    payload: dict[str, Any] = {
        "model": endpoint.model,
        "messages": [
            {
                "role": "system",
                "content": (
                    "You are a strict JSON generator for bioinformatics recipe "
                    "requests. Return only valid JSON. Do not include reasoning, "
                    "markdown fences, or shell commands."
                ),
            },
            {"role": "user", "content": prompt},
        ],
        "temperature": 0,
        "max_tokens": 1536,
    }
    payload.update(endpoint.extra_payload)
    remote = (
        f"curl -sS --fail-with-body --max-time {int(timeout)} "
        "-H 'Content-Type: application/json' "
        f"http://127.0.0.1:{endpoint.port}/v1/chat/completions -d @-"
    )
    result = subprocess.run(
        ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=5", host, remote],
        input=json.dumps(payload),
        text=True,
        capture_output=True,
        check=False,
        timeout=timeout + 15,
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"vLLM request failed for {endpoint.label}: rc={result.returncode}; "
            f"stderr={result.stderr.strip()[:500]}"
        )
    return json.loads(result.stdout)


JSON_FENCE = re.compile(r"```(?:json)?\s*(.*?)\s*```", re.DOTALL | re.IGNORECASE)


def parse_model_json(content: str) -> dict[str, Any]:
    stripped = content.strip()
    fence = JSON_FENCE.search(stripped)
    if fence:
        stripped = fence.group(1).strip()
    try:
        value = json.loads(stripped)
    except json.JSONDecodeError:
        start = stripped.find("{")
        end = stripped.rfind("}")
        if start < 0 or end <= start:
            raise
        value = json.loads(stripped[start : end + 1])
    if not isinstance(value, dict):
        raise ValueError("model response JSON was not an object")
    return value


def materialize_relocated_inputs(cases: list[MatrixCase], relocated_dir: Path) -> dict[str, str]:
    relocated_dir.mkdir(parents=True, exist_ok=True)
    mapping: dict[str, str] = {}
    for case in cases:
        target = relocated_dir / case.relocated_name
        if target.exists() or target.is_symlink():
            target.unlink()
        target.symlink_to(case.mudata)
        mapping[str(target)] = str(case.mudata)
    return mapping


def command_script(argv: list[str]) -> str:
    return "#!/usr/bin/env bash\nset -euo pipefail\n" + " ".join(shlex.quote(arg) for arg in argv) + "\n"


def expected_outputs(spec: dict[str, Any], params: dict[str, Any]) -> list[Path]:
    outputs: list[Path] = []
    for output in spec.get("outputs", []):
        if params.get("no_png") and output.get("artifact_type") == "png":
            continue
        template = output.get("path_template")
        if not template:
            continue
        outputs.append(Path(template.format(**params)))
    return outputs


def write_output_manifest(path: Path, outputs: list[Path]) -> list[dict[str, Any]]:
    rows = []
    lines = ["path\texists\tbytes"]
    for output in outputs:
        exists = output.exists()
        size = output.stat().st_size if exists else 0
        rows.append({"path": str(output), "exists": exists, "bytes": size})
        lines.append(f"{output}\t{int(exists)}\t{size}")
    path.write_text("\n".join(lines) + "\n")
    return rows


def execute_rendered(cell_dir: Path, rendered: dict[str, Any], timeout: int) -> dict[str, Any]:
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
    log = {
        "argv": rendered["argv"],
        "returncode": result.returncode,
        "elapsed_seconds": elapsed,
        "stdout": result.stdout,
        "stderr": result.stderr,
    }
    write_json(cell_dir / "execution.json", log)
    (cell_dir / "execution.log").write_text(
        f"returncode={result.returncode}\nelapsed_seconds={elapsed:.3f}\n\n"
        f"STDOUT\n{result.stdout}\n\nSTDERR\n{result.stderr}\n"
    )
    return log


def run_cell(
    *,
    host: str,
    endpoint: ModelEndpoint,
    case: MatrixCase,
    out_dir: Path,
    relocated_dir: Path,
    request_timeout: int,
    execution_timeout: int,
    skip_execution: bool,
) -> dict[str, Any]:
    spec = get_spec(case.recipe_id)
    if spec is None:
        raise RuntimeError(f"missing recipe spec: {case.recipe_id}")

    cell_id = f"{endpoint.label}_{case.case_id}"
    cell_dir = out_dir / cell_id
    cell_dir.mkdir(parents=True, exist_ok=True)

    params = {
        "mudata": str(relocated_dir / case.relocated_name),
        "output_prefix": str(out_dir / "outputs" / endpoint.label / case.output_stem),
        "title": case.title,
        "no_png": True,
        **case.required_params,
    }
    prompt = build_prompt(case, spec, params)
    prompt_meta = {
        "prompt_sha256": sha256_text(prompt),
        "prompt_bytes": len(prompt.encode()),
        "recipe_id": case.recipe_id,
        "case_id": case.case_id,
        "model_label": endpoint.label,
        "model": endpoint.model,
        "model_family": endpoint.family,
        "remote_host": host,
        "vllm_port": endpoint.port,
    }
    write_json(cell_dir / "prompt_meta.json", prompt_meta)

    status = "PASS"
    errors: list[str] = []
    response_meta: dict[str, Any] = {}
    model_request: dict[str, Any] | None = None
    rendered: dict[str, Any] | None = None
    preflight: dict[str, Any] | None = None
    execution: dict[str, Any] | None = None
    output_rows: list[dict[str, Any]] = []

    try:
        response = call_remote_vllm(
            host=host,
            endpoint=endpoint,
            prompt=prompt,
            timeout=request_timeout,
        )
        content = response["choices"][0]["message"].get("content", "")
        response_meta = {
            "response_sha256": sha256_text(content),
            "response_bytes": len(content.encode()),
            "finish_reason": response["choices"][0].get("finish_reason"),
            "usage": response.get("usage", {}),
            "system_fingerprint": response.get("system_fingerprint"),
        }
        write_json(cell_dir / "model_response_meta.json", response_meta)

        model_request = parse_model_json(content)
        write_json(cell_dir / "model_request.json", model_request)
        if model_request.get("recipe_id") != case.recipe_id:
            raise ValueError(
                f"model selected {model_request.get('recipe_id')!r}, expected {case.recipe_id!r}"
            )
        returned_params = model_request.get("params")
        if not isinstance(returned_params, dict):
            raise ValueError("model request did not contain object params")
        if returned_params.get("mudata") != params["mudata"]:
            raise ValueError("model changed the relocated mudata path")
        if returned_params.get("output_prefix") != params["output_prefix"]:
            raise ValueError("model changed the requested output_prefix")

        preflight = validate_params(spec, returned_params, check_paths=False)
        write_json(cell_dir / "preflight.json", preflight)
        if not preflight["valid"]:
            raise ValueError(f"preflight failed: {preflight['errors']}")

        rendered = render_command(spec, returned_params)
        write_json(cell_dir / "rendered_command.json", rendered)
        script_text = command_script(rendered["argv"])
        script_path = cell_dir / "rendered_script.sh"
        script_path.write_text(script_text)
        os.chmod(script_path, 0o755)
        (cell_dir / "script_sha256.txt").write_text(sha256_text(script_text) + "\n")

        outputs = expected_outputs(spec, returned_params)
        if skip_execution:
            execution = {"returncode": None, "elapsed_seconds": 0, "skipped": True}
            write_json(cell_dir / "execution.json", execution)
        else:
            execution = execute_rendered(cell_dir, rendered, execution_timeout)
            if execution["returncode"] != 0:
                raise RuntimeError(f"rendered command exited {execution['returncode']}")
        output_rows = write_output_manifest(cell_dir / "output_manifest.tsv", outputs)
        if not skip_execution:
            missing = [row["path"] for row in output_rows if not row["exists"] or row["bytes"] <= 0]
            if missing:
                raise RuntimeError(f"missing or empty expected outputs: {missing}")
    except Exception as exc:  # noqa: BLE001 - matrix should summarize all failures.
        status = "FAIL"
        errors.append(str(exc))
        write_json(
            cell_dir / "error.json",
            {
                "errors": errors,
                "response_meta": response_meta,
                "model_request_present": model_request is not None,
                "preflight_valid": preflight.get("valid") if preflight else None,
            },
        )

    summary = {
        "cell_id": cell_id,
        "status": status,
        "errors": errors,
        "model_label": endpoint.label,
        "model": endpoint.model,
        "model_family": endpoint.family,
        "recipe_id": case.recipe_id,
        "case_id": case.case_id,
        "cell_dir": str(cell_dir),
        "prompt_meta": prompt_meta,
        "response_meta": response_meta,
        "execution_returncode": execution.get("returncode") if execution else None,
        "execution_elapsed_seconds": execution.get("elapsed_seconds") if execution else None,
        "outputs": output_rows,
    }
    write_json(cell_dir / "summary.json", summary)
    return summary


def build_cases() -> list[MatrixCase]:
    return [
        MatrixCase(
            case_id="cat_trimodal_qc",
            recipe_id="multiomics:trimodal-qc-report",
            mudata=Path("/data/catatac_gse288996/qc_endpoint/catatac_dmso1_trimodal_fdr.h5mu"),
            relocated_name="cat_relocated_trimodal.h5mu",
            output_stem="cat_trimodal_qc",
            title="CAT-ATAC relocated trimodal QC via model agent",
            required_params={},
        ),
        MatrixCase(
            case_id="dogma_four_factor_qc",
            recipe_id="multiomics:four-factor-qc-report",
            mudata=Path("/data/hiv_dogma_gse239916/qc_endpoint/hiv_dogma_yw8_fourome.h5mu"),
            relocated_name="dogma_relocated_fourome.h5mu",
            output_stem="dogma_four_factor_qc",
            title="DOGMA-HIV relocated four-factor QC via model agent",
            required_params={"protein_marker": "CD4", "rna_marker": "CD4"},
        ),
    ]


def parse_model(value: str) -> ModelEndpoint:
    parts = value.split(":")
    if len(parts) < 3:
        raise argparse.ArgumentTypeError("model must be label:model:port[:family]")
    label = parts[0]
    model = parts[1]
    try:
        port = int(parts[2])
    except ValueError as exc:
        raise argparse.ArgumentTypeError("model port must be an integer") from exc
    family = parts[3] if len(parts) > 3 else label
    extra = {"chat_template_kwargs": {"enable_thinking": False}} if "qwen" in family.lower() else {}
    return ModelEndpoint(label=label, model=model, port=port, family=family, extra_payload=extra)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Ask remote Gemma/Qwen vLLM agents to emit MCP recipe requests, then "
            "validate/render/execute the resulting lightweight Multiomics reports."
        )
    )
    parser.add_argument("--remote-host", default="10.159.4.53")
    parser.add_argument(
        "--artifact-root",
        type=Path,
        default=REPO_ROOT / "artifacts" / "paper_agentic_model_matrix",
    )
    parser.add_argument("--run-id", default=utc_run_id())
    parser.add_argument("--request-timeout", type=int, default=120)
    parser.add_argument("--execution-timeout", type=int, default=300)
    parser.add_argument("--skip-execution", action="store_true")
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
    models = args.model or list(DEFAULT_MODELS)
    cases = build_cases()
    out_dir = (args.artifact_root / args.run_id).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    relocated_dir = out_dir / "relocated_inputs"
    relocated = materialize_relocated_inputs(cases, relocated_dir)
    write_json(out_dir / "relocated_inputs.json", relocated)

    summaries: list[dict[str, Any]] = []
    for endpoint in models:
        for case in cases:
            summaries.append(
                run_cell(
                    host=args.remote_host,
                    endpoint=endpoint,
                    case=case,
                    out_dir=out_dir,
                    relocated_dir=relocated_dir,
                    request_timeout=args.request_timeout,
                    execution_timeout=args.execution_timeout,
                    skip_execution=args.skip_execution,
                )
            )

    lines = ["cell\tmodel_family\tmodel\trecipe\tstatus\texit\telapsed_seconds\tartifact_dir"]
    for summary in summaries:
        lines.append(
            "\t".join(
                [
                    summary["cell_id"],
                    summary["model_family"],
                    summary["model"],
                    summary["recipe_id"],
                    summary["status"],
                    str(summary["execution_returncode"]),
                    (
                        f"{summary['execution_elapsed_seconds']:.3f}"
                        if isinstance(summary["execution_elapsed_seconds"], (int, float))
                        else ""
                    ),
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
        "skip_execution": args.skip_execution,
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

    print(f"Agent model recipe matrix: {passed}/{len(summaries)} passed")
    print(out_dir)
    return 0 if passed == len(summaries) else 1


if __name__ == "__main__":
    raise SystemExit(main())
