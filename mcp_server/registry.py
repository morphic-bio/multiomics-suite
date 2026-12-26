"""Aggregated recipe registry for the Multiomics MCP/Launchpad server."""

from __future__ import annotations

import copy
import json
import os
import re
import shlex
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import yaml


REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = Path(__file__).resolve().parent / "config.yaml"
DEFAULT_SOURCES = Path(__file__).resolve().parent / "registry_sources.yaml"

VALID_TYPES = {"string", "int", "float", "bool", "enum", "file", "directory", "string_list"}

# Checkouts of the component repositories whose recipes this server also lists.
# Each root comes from the environment variable, then from ``repo_root`` in
# registry_sources.yaml, then from a folder beside this repository. A relative
# root is taken from this repository's folder. A component whose checkout is
# absent adds no recipes.
COMPONENT_ROOTS = {
    "recipes": ("MORPHIC_RECIPES_ROOT", "../morphic-recipes"),
    "star": ("STAR_SUITE_ROOT", "../STAR-suite"),
    "chromap": ("CHROMAP_SUITE_ROOT", "../Chromap-suite"),
}


def _read_yaml(path: Path) -> dict[str, Any]:
    with path.open() as handle:
        return yaml.safe_load(handle) or {}


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat().replace("+00:00", "Z")


def _safe_id(recipe_id: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", recipe_id)


def _resolve_path(repo_root: Path, value: str | None) -> str:
    if not value:
        return ""
    path = Path(value)
    if path.is_absolute():
        return str(path)
    return str((repo_root / path).resolve())


def _git_metadata(repo_root: Path) -> dict[str, str]:
    out: dict[str, str] = {"repo_root": str(repo_root)}
    for key, cmd in {
        "git_commit": ["git", "rev-parse", "HEAD"],
        "git_remote": ["git", "remote", "get-url", "origin"],
    }.items():
        try:
            result = subprocess.run(
                cmd,
                cwd=repo_root,
                text=True,
                capture_output=True,
                check=False,
                timeout=5,
            )
        except Exception:
            continue
        if result.returncode == 0:
            out[key] = result.stdout.strip()
    try:
        status = subprocess.run(
            ["git", "status", "--short"],
            cwd=repo_root,
            text=True,
            capture_output=True,
            check=False,
            timeout=5,
        )
        if status.returncode == 0 and status.stdout.strip():
            out["git_status_short"] = status.stdout.strip()
    except Exception:
        pass
    return out


def load_config(path: Path = DEFAULT_CONFIG) -> dict[str, Any]:
    cfg = _read_yaml(path)
    paths = cfg.setdefault("paths", {})
    paths.setdefault("repo_root", str(REPO_ROOT))
    paths.setdefault("artifact_log_root", str(REPO_ROOT / "artifacts" / "mcp_runs"))
    paths.setdefault("temp_root", "/tmp")
    cfg.setdefault("trusted_roots", [str(REPO_ROOT), "/tmp"])
    return cfg


def load_source_config(path: Path = DEFAULT_SOURCES) -> dict[str, Any]:
    raw = _read_yaml(path)
    return raw.get("sources", {})


def component_root(name: str, source: dict[str, Any] | None = None) -> Path:
    env_name, default = COMPONENT_ROOTS[name]
    value = os.environ.get(env_name) or (source or {}).get("repo_root") or default
    path = Path(str(value)).expanduser()
    if not path.is_absolute():
        path = REPO_ROOT / path
    return path.resolve()


def _param(name: str, ptype: str = "string", **kwargs: Any) -> dict[str, Any]:
    item = {
        "name": name,
        "cli_flag": kwargs.pop("cli_flag", f"--{name.replace('_', '-')}"),
        "type": ptype,
        "required": kwargs.pop("required", False),
        "default": kwargs.pop("default", None),
        "description": kwargs.pop("description", ""),
    }
    item.update(kwargs)
    return item


def _generic_recipe_spec(recipe: dict[str, Any], repo_root: Path) -> dict[str, Any]:
    engine = recipe.get("engine") or ""
    return {
        "id": recipe["id"],
        "title": recipe.get("title") or recipe["id"],
        "purpose": recipe.get("notes") or recipe.get("title") or recipe["id"],
        "kind": "imported_recipe",
        "entry_script": _resolve_path(repo_root, engine),
        "runtime_class": "interactive",
        "benchmark_policy": "not_benchmark",
        "enabled": True,
        "default_visible": False,
        "command_template": ["{entry_script}"],
        "parameters": [],
        "parameter_groups": [],
        "constraints": [],
        "outputs": [],
        "docs": [],
        "notes": [recipe.get("notes", "")] if recipe.get("notes") else [],
    }


def _normalize_param(param: dict[str, Any]) -> dict[str, Any]:
    out = {
        "name": param["name"],
        "cli_flag": param.get("cli_flag") or param["name"],
        "type": param.get("type", "string"),
        "required": bool(param.get("required", False)),
        "default": param.get("default"),
        "description": param.get("description", param.get("help", "")),
        "choices": param.get("choices"),
        "repeatable": bool(param.get("repeatable", False)),
        "operand_group": param.get("operand_group"),
        "path_must_exist": bool(param.get("path_must_exist", False)),
        "must_be_executable": bool(param.get("must_be_executable", False)),
        "category": param.get("category"),
        "stage": param.get("stage"),
        "source": param.get("source"),
        "env_var": param.get("env_var"),
        "skip_when_default": bool(param.get("skip_when_default", False)),
        "is_output_root": bool(param.get("is_output_root", False)),
        "ui_gated_by": param.get("ui_gated_by"),
        "label": param.get("label"),
        "help": param.get("help"),
        "example": param.get("example"),
        "widget_hint": param.get("widget_hint"),
        "aliases": param.get("aliases"),
        "advanced": bool(param.get("advanced", False)),
        "display_order": param.get("display_order"),
        "min_value": param.get("min_value"),
        "max_value": param.get("max_value"),
    }
    if out["type"] not in VALID_TYPES:
        out["type"] = "string"
    return out


def _normalize_group(group: dict[str, Any]) -> dict[str, Any]:
    return {
        "name": group.get("name", "parameters"),
        "title": group.get("title", group.get("name", "Parameters")),
        "description": group.get("description", ""),
        "parameters": list(group.get("parameters") or []),
        "gated_by": group.get("gated_by"),
    }


def _fallback_groups(parameters: list[dict[str, Any]]) -> list[dict[str, Any]]:
    if not parameters:
        return []
    by_category: dict[str, list[str]] = {}
    for param in parameters:
        category = param.get("category") or "parameters"
        by_category.setdefault(category, []).append(param["name"])
    return [
        {
            "name": category,
            "title": category.replace("_", " ").title(),
            "description": "",
            "parameters": names,
            "gated_by": None,
        }
        for category, names in by_category.items()
    ]


def _with_source(
    raw: dict[str, Any],
    *,
    source: str,
    repo_root: Path,
    source_file: Path | None,
    namespace_id: str | None = None,
) -> dict[str, Any]:
    spec = copy.deepcopy(raw)
    local_id = spec["id"]
    spec["local_id"] = local_id
    spec["source"] = source
    spec["id"] = namespace_id or f"{source}:{local_id}"
    spec["source_repo"] = str(repo_root)
    spec["entry_script"] = _resolve_path(repo_root, spec.get("entry_script"))
    spec["parameters"] = [_normalize_param(p) for p in spec.get("parameters", [])]
    spec["parameter_groups"] = [_normalize_group(g) for g in spec.get("parameter_groups", [])]
    if not spec["parameter_groups"]:
        spec["parameter_groups"] = _fallback_groups(spec["parameters"])
    spec.setdefault("constraints", [])
    spec.setdefault("outputs", [])
    spec.setdefault("docs", [])
    spec.setdefault("notes", [])
    spec.setdefault("runtime_class", "interactive")
    spec.setdefault("benchmark_policy", "not_benchmark")
    spec.setdefault("enabled", True)
    spec.setdefault("default_visible", source in {"multiomics", "recipes"})
    spec.setdefault("rendering", {})
    spec["source_metadata"] = {
        **_git_metadata(repo_root),
        "source": source,
        "source_file": str(source_file) if source_file else None,
        "local_id": local_id,
    }
    return spec


def _recipe_by_local_id(specs: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    return {spec["local_id"]: spec for spec in specs}


def load_native_specs(sources: dict[str, Any]) -> list[dict[str, Any]]:
    source = sources.get("multiomics", {})
    repo_root = Path(source.get("repo_root", REPO_ROOT)).expanduser().resolve()
    registry_path = repo_root / source.get("registry", "mcp_server/recipes/native.yaml")
    raw = _read_yaml(registry_path)
    return [
        _with_source(recipe, source="multiomics", repo_root=repo_root, source_file=registry_path)
        for recipe in raw.get("recipes", [])
    ]


def load_morphic_specs(
    sources: dict[str, Any],
    native_specs: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    source = sources.get("recipes", {})
    repo_root = component_root("recipes", source)
    catalog_path = repo_root / source.get("catalog", "catalog.yaml")
    if not catalog_path.is_file():
        return []
    catalog = _read_yaml(catalog_path)
    native_by_id = _recipe_by_local_id(native_specs)
    out: list[dict[str, Any]] = []
    for recipe in catalog.get("recipes", []):
        local_id = recipe["id"]
        engine = recipe.get("engine") or ""
        if local_id in native_by_id:
            spec = copy.deepcopy(native_by_id[local_id])
            spec["id"] = local_id
            spec["entry_script"] = _resolve_path(repo_root, engine)
        else:
            spec = _generic_recipe_spec(recipe, repo_root)
        spec["title"] = recipe.get("title") or spec.get("title") or local_id
        spec["purpose"] = recipe.get("notes") or spec.get("purpose") or spec["title"]
        spec["notes"] = [recipe.get("notes", "")] if recipe.get("notes") else spec.get("notes", [])
        spec["provenance_oracle"] = recipe.get("provenance_oracle")
        spec["modality"] = recipe.get("modality")
        spec["default_visible"] = local_id in {
            "multiome",
            "catatac-trimodal-e2e-smoke",
            "dogma-hiv-four-arm-e2e-smoke",
            "trimodal-qc-report",
            "four-factor-qc-report",
            "multiome-mudata-builder",
        }
        out.append(_with_source(spec, source="recipes", repo_root=repo_root, source_file=catalog_path))
    return out


def _workflow_config_map(config_path: Path) -> dict[str, dict[str, Any]]:
    raw = _read_yaml(config_path)
    return {wf["id"]: wf for wf in raw.get("workflows", [])}


def _load_workflow_schema(repo_root: Path, schema_file: str) -> dict[str, Any]:
    return _read_yaml(repo_root / schema_file)


def _workflow_to_spec(
    schema: dict[str, Any],
    *,
    source: str,
    repo_root: Path,
    source_file: Path,
    default_visible: bool,
    outputs: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    raw = {
        "id": schema["id"],
        "title": schema.get("title", schema["id"]),
        "purpose": schema.get("summary", schema.get("title", schema["id"])),
        "kind": schema.get("kind", "shell_workflow"),
        "entry_script": schema.get("entry_script", ""),
        "runtime_class": "interactive",
        "benchmark_policy": "not_benchmark",
        "default_visible": default_visible,
        "parameters": schema.get("parameters", []),
        "parameter_groups": schema.get("parameter_groups", []),
        "constraints": schema.get("constraints", []),
        "rendering": schema.get("rendering", {}),
        "outputs": outputs or [],
        "docs": [{"path": str(source_file.relative_to(repo_root)), "description": "Workflow schema"}],
        "notes": schema.get("caveats", []),
        "default_output_layout": schema.get("default_output_layout", ""),
    }
    return _with_source(raw, source=source, repo_root=repo_root, source_file=source_file)


def load_star_specs(sources: dict[str, Any]) -> list[dict[str, Any]]:
    source = sources.get("star", {})
    repo_root = component_root("star", source)
    config_path = repo_root / source.get("config", "mcp_server/config.yaml")
    if not config_path.is_file():
        return []
    configs = _workflow_config_map(config_path)
    curated = {"morphic_multiome", "star_perturb_cr_compat", "star_scrna_solo_droplet"}
    out: list[dict[str, Any]] = []
    for workflow_id, wf in configs.items():
        schema_file = wf.get("schema_file")
        if not schema_file:
            continue
        schema_path = repo_root / schema_file
        if not schema_path.exists():
            continue
        schema = _load_workflow_schema(repo_root, schema_file)
        visibility = wf.get("visibility", "public")
        out.append(
            _workflow_to_spec(
                schema,
                source="star",
                repo_root=repo_root,
                source_file=schema_path,
                default_visible=visibility == "public" and workflow_id in curated,
            )
        )
    return out


def _chromap_registry_outputs(recipe: dict[str, Any]) -> list[dict[str, Any]]:
    return list(recipe.get("outputs") or [])


def load_chromap_specs(sources: dict[str, Any]) -> list[dict[str, Any]]:
    source = sources.get("chromap", {})
    repo_root = component_root("chromap", source)
    registry_path = repo_root / source.get("registry", "mcp_server/recipes/registry.yaml")
    if not registry_path.is_file():
        return []
    registry = _read_yaml(registry_path)
    curated = {"chromap_atac_bam_fragments", "chromap_atac_bed"}
    out: list[dict[str, Any]] = []
    for recipe in registry.get("recipes", []):
        local_id = recipe["id"]
        workflow_id = recipe.get("workflow_id")
        schema_path = repo_root / "mcp_server" / "workflows" / f"{workflow_id}.yaml" if workflow_id else None
        if schema_path and schema_path.exists():
            schema = _read_yaml(schema_path)
            spec = _workflow_to_spec(
                schema,
                source="chromap",
                repo_root=repo_root,
                source_file=schema_path,
                default_visible=local_id in curated,
                outputs=_chromap_registry_outputs(recipe),
            )
            spec["title"] = recipe.get("title", spec["title"])
            spec["purpose"] = recipe.get("purpose", spec["purpose"])
            spec["local_id"] = local_id
            spec["id"] = f"chromap:{local_id}"
        else:
            command_template = recipe.get("command_template") or ["chromap"]
            raw = {
                "id": local_id,
                "title": recipe.get("title", local_id),
                "purpose": recipe.get("purpose", ""),
                "kind": "chromap_recipe",
                "entry_script": command_template[0],
                "runtime_class": recipe.get("runtime_class", "interactive"),
                "benchmark_policy": recipe.get("benchmark_policy", "not_benchmark"),
                "default_visible": False,
                "command_template": command_template,
                "parameters": recipe.get("inputs", []),
                "outputs": _chromap_registry_outputs(recipe),
                "docs": recipe.get("docs", []),
                "notes": recipe.get("notes", []),
            }
            spec = _with_source(raw, source="chromap", repo_root=repo_root, source_file=registry_path)
        spec["enabled"] = bool(recipe.get("enabled", True))
        spec["runtime_class"] = recipe.get("runtime_class", spec.get("runtime_class", "interactive"))
        spec["benchmark_policy"] = recipe.get("benchmark_policy", spec.get("benchmark_policy", "not_benchmark"))
        out.append(spec)
    return out


def load_all_specs() -> list[dict[str, Any]]:
    sources = load_source_config()
    native = load_native_specs(sources)
    specs: list[dict[str, Any]] = []
    specs.extend(native)
    specs.extend(load_morphic_specs(sources, native))
    specs.extend(load_star_specs(sources))
    specs.extend(load_chromap_specs(sources))
    seen: set[str] = set()
    deduped: list[dict[str, Any]] = []
    for spec in specs:
        if spec["id"] in seen:
            continue
        seen.add(spec["id"])
        deduped.append(spec)
    return deduped


def get_spec(recipe_id: str) -> dict[str, Any] | None:
    for spec in load_all_specs():
        if spec["id"] == recipe_id:
            return spec
    return None


def list_recipe_summaries(
    *,
    include_disabled: bool = False,
    include_components: bool = True,
    default_only: bool = False,
) -> list[dict[str, Any]]:
    recipes = []
    for spec in load_all_specs():
        if not include_disabled and not spec.get("enabled", True):
            continue
        if not include_components and spec.get("source") in {"star", "chromap"}:
            continue
        if default_only and not spec.get("default_visible", False):
            continue
        recipes.append(
            {
                "id": spec["id"],
                "local_id": spec["local_id"],
                "source": spec["source"],
                "title": spec["title"],
                "summary": spec.get("purpose", ""),
                "purpose": spec.get("purpose", ""),
                "enabled": spec.get("enabled", True),
                "workflow_id": spec["id"],
                "runtime_class": spec.get("runtime_class", "interactive"),
                "benchmark_policy": spec.get("benchmark_policy", "not_benchmark"),
                "default_visible": spec.get("default_visible", False),
                "outputs": spec.get("outputs", []),
                "source_metadata": spec.get("source_metadata", {}),
            }
        )
    return sorted(recipes, key=lambda r: (not r.get("default_visible", False), r["source"], r["id"]))


def schema_payload(spec: dict[str, Any]) -> dict[str, Any]:
    parameters = spec.get("parameters", [])
    return {
        "recipe_id": spec["id"],
        "workflow_id": spec["id"],
        "source": spec["source"],
        "parameters": parameters,
        "parameter_groups": spec.get("parameter_groups", []),
        "constraints": spec.get("constraints", []),
        "required_files": [
            {
                "name": p["name"],
                "cli_flag": p.get("cli_flag"),
                "type": p["type"],
                "description": p.get("description", ""),
            }
            for p in parameters
            if p.get("required") and p.get("type") in {"file", "directory"}
        ],
        "outputs": spec.get("outputs", []),
        "runtime_class": spec.get("runtime_class", "interactive"),
        "benchmark_policy": spec.get("benchmark_policy", "not_benchmark"),
    }


def describe_payload(spec: dict[str, Any]) -> dict[str, Any]:
    return {
        "id": spec["id"],
        "recipe_id": spec["id"],
        "workflow_id": spec["id"],
        "source": spec["source"],
        "local_id": spec["local_id"],
        "title": spec["title"],
        "summary": spec.get("purpose", ""),
        "purpose": spec.get("purpose", ""),
        "kind": spec.get("kind", "multiomics_recipe"),
        "entry_script": spec.get("entry_script", ""),
        "runtime_class": spec.get("runtime_class", "interactive"),
        "benchmark_policy": spec.get("benchmark_policy", "not_benchmark"),
        "outputs": spec.get("outputs", []),
        "docs": spec.get("docs", []),
        "handoff_artifacts": spec.get("handoff_artifacts", []),
        "caveats": spec.get("notes", []),
        "default_output_layout": spec.get("default_output_layout", ""),
        "parameter_groups": spec.get("parameter_groups", []),
        "source_metadata": spec.get("source_metadata", {}),
    }


def normalize_params(spec: dict[str, Any], params: dict[str, Any]) -> dict[str, Any]:
    normalized: dict[str, Any] = {}
    for p in spec.get("parameters", []):
        name = p["name"]
        if name in params:
            value = params[name]
        elif p.get("default") is not None:
            value = p.get("default")
        else:
            continue
        ptype = p["type"]
        if value == "" and not p.get("required"):
            continue
        try:
            if ptype == "int" and value is not None:
                value = int(value)
            elif ptype == "float" and value is not None:
                value = float(value)
            elif ptype == "bool":
                if isinstance(value, str):
                    value = value.lower() in {"true", "1", "yes", "on"}
                else:
                    value = bool(value)
            elif ptype == "string_list" and isinstance(value, str):
                value = [part for part in value.split(",") if part]
        except (TypeError, ValueError):
            pass
        normalized[name] = value
    return normalized


def _value_present(value: Any) -> bool:
    if value is None or value is False:
        return False
    if isinstance(value, str) and value == "":
        return False
    if isinstance(value, (list, tuple, set, dict)) and len(value) == 0:
        return False
    return True


def validate_params(
    spec: dict[str, Any],
    params: dict[str, Any],
    *,
    check_paths: bool = False,
) -> dict[str, Any]:
    normalized = normalize_params(spec, params)
    errors: list[str] = []
    warnings: list[str] = []
    field_errors: list[dict[str, str]] = []
    known = {p["name"] for p in spec.get("parameters", [])}
    for key in params:
        if key not in known:
            msg = f"Unknown parameter: {key}"
            errors.append(msg)
            field_errors.append({"field": key, "message": msg, "kind": "error"})
    for p in spec.get("parameters", []):
        name = p["name"]
        value = normalized.get(name)
        if p.get("required") and not _value_present(value):
            msg = f"Missing required parameter: {name}"
            errors.append(msg)
            field_errors.append({"field": name, "message": msg, "kind": "error"})
            continue
        if not _value_present(value):
            continue
        ptype = p["type"]
        if ptype == "int" and not isinstance(value, int):
            msg = f"Parameter '{name}' must be an integer"
            errors.append(msg)
            field_errors.append({"field": name, "message": msg, "kind": "error"})
        if ptype == "float" and not isinstance(value, (int, float)):
            msg = f"Parameter '{name}' must be a float"
            errors.append(msg)
            field_errors.append({"field": name, "message": msg, "kind": "error"})
        if ptype == "enum" and p.get("choices") and str(value) not in p["choices"]:
            msg = f"Parameter '{name}' must be one of {p['choices']}"
            errors.append(msg)
            field_errors.append({"field": name, "message": msg, "kind": "error"})
        if ptype in {"int", "float"} and isinstance(value, (int, float)):
            if p.get("min_value") is not None and float(value) < float(p["min_value"]):
                msg = f"Parameter '{name}' must be >= {p['min_value']}"
                errors.append(msg)
                field_errors.append({"field": name, "message": msg, "kind": "error"})
            if p.get("max_value") is not None and float(value) > float(p["max_value"]):
                msg = f"Parameter '{name}' must be <= {p['max_value']}"
                errors.append(msg)
                field_errors.append({"field": name, "message": msg, "kind": "error"})
        if check_paths and ptype in {"file", "directory"} and p.get("path_must_exist"):
            path = Path(str(value)).expanduser()
            if not path.is_absolute():
                path = Path(spec["source_repo"]) / path
            if not path.exists():
                msg = f"Parameter '{name}' path does not exist: {path}"
                errors.append(msg)
                field_errors.append({"field": name, "message": msg, "kind": "error"})
    if ("read_files_bgzf_mode" in known
            and normalized.get("read_files_bgzf_mode") == "range"
            and _value_present(normalized.get("read_files_command"))):
        msg = "Forced GEX BGZF range cannot use an external decompressor"
        errors.append(msg)
        field_errors.append({"field": "read_files_command", "message": msg, "kind": "error"})
    return {
        "valid": len(errors) == 0,
        "normalized_params": normalized,
        "warnings": warnings,
        "errors": errors,
        "field_errors": field_errors,
        "checks": [],
    }


def _skip_default(p: dict[str, Any], value: Any) -> bool:
    if not p.get("skip_when_default") or p.get("default") is None:
        return False
    return value == p.get("default")


def _render_flag_params(spec: dict[str, Any], normalized: dict[str, Any]) -> tuple[list[str], dict[str, str], str | None]:
    entry = spec.get("entry_script", "")
    command_template = spec.get("command_template") or ["{entry_script}"]
    argv = [_replace_token(token, spec, normalized) for token in command_template]
    env: dict[str, str] = {}
    output_root: str | None = None
    lookup = {p["name"]: p for p in spec.get("parameters", [])}
    flag_order = spec.get("rendering", {}).get("flag_order") or [p["name"] for p in spec.get("parameters", [])]
    chunks: list[list[str]] = []
    operand_groups: dict[tuple[str, str], list[str]] = {}
    for name in flag_order:
        p = lookup.get(name)
        if not p or name not in normalized:
            continue
        value = normalized[name]
        if not _value_present(value):
            continue
        if p.get("is_output_root"):
            output_root = str(value)
        if _skip_default(p, value):
            continue
        if p.get("env_var"):
            env[p["env_var"]] = ",".join(value) if isinstance(value, list) else str(value)
            if p.get("source") != "workflow_wrapper":
                continue
        flag = p.get("cli_flag")
        if p["type"] == "bool":
            if not value:
                continue
            operands = []
        elif p["type"] == "string_list":
            operands = [",".join(str(v) for v in value) if isinstance(value, list) else str(value)]
        else:
            operands = [str(value)]
        group = p.get("operand_group")
        if group:
            key = (str(flag), str(group))
            if key in operand_groups:
                operand_groups[key].extend(operands)
                continue
        chunk = [flag, *operands]
        chunks.append(chunk)
        if group:
            operand_groups[key] = chunk
    argv.extend(token for chunk in chunks for token in chunk)
    return argv, env, output_root


PLACEHOLDER = re.compile(r"\{([A-Za-z_][A-Za-z0-9_]*)\}")


def _replace_token(token: str, spec: dict[str, Any], normalized: dict[str, Any]) -> str:
    if token == "{entry_script}":
        return spec.get("entry_script", "")

    def repl(match: re.Match[str]) -> str:
        name = match.group(1)
        value = normalized.get(name)
        if value is None:
            return ""
        if isinstance(value, list):
            return ",".join(str(v) for v in value)
        return str(value)

    return PLACEHOLDER.sub(repl, token)


def _token_placeholders(token: str) -> list[str]:
    return PLACEHOLDER.findall(token)


def _render_template(spec: dict[str, Any], normalized: dict[str, Any]) -> tuple[list[str], dict[str, str], str | None]:
    argv: list[str] = []
    output_root: str | None = None
    params = {p["name"]: p for p in spec.get("parameters", [])}
    template = spec.get("command_template") or ["{entry_script}"]
    i = 0
    while i < len(template):
        token = template[i]
        next_token = template[i + 1] if i + 1 < len(template) else None
        if next_token and _token_placeholders(next_token):
            names = _token_placeholders(next_token)
            if not all(_value_present(normalized.get(name)) for name in names):
                i += 2
                continue
        names = _token_placeholders(token)
        if names and not all(_value_present(normalized.get(name)) for name in names if name != "entry_script"):
            i += 1
            continue
        argv.append(_replace_token(token, spec, normalized))
        i += 1
    for name, p in params.items():
        if p.get("is_output_root") and _value_present(normalized.get(name)):
            output_root = str(normalized[name])
    return argv, {}, output_root


def render_command(spec: dict[str, Any], params: dict[str, Any]) -> dict[str, Any]:
    validation = validate_params(spec, params, check_paths=False)
    if not validation["valid"]:
        return {
            "recipe_id": spec["id"],
            "valid": False,
            "errors": validation["errors"],
            "field_errors": validation["field_errors"],
        }
    normalized = validation["normalized_params"]
    if spec.get("command_template") and any("{" in token for token in spec.get("command_template", [])):
        mode = "flag_params" if len(spec.get("command_template", [])) <= 2 else "template"
    else:
        mode = "flag_params"
    if spec.get("source") == "chromap" or spec.get("source") == "star" or spec.get("source") in {"multiomics", "recipes"}:
        mode = "flag_params"
    argv, env_overrides, output_root = _render_flag_params(spec, normalized) if mode == "flag_params" else _render_template(spec, normalized)
    shell_preview = " ".join(shlex.quote(str(arg)) for arg in argv)
    return {
        "recipe_id": spec["id"],
        "workflow_id": spec["id"],
        "source": spec["source"],
        "entry_script": spec.get("entry_script", ""),
        "argv": argv,
        "shell_preview": shell_preview,
        "env_overrides": env_overrides,
        "output_root": output_root,
        "normalized_params": normalized,
        "source_metadata": spec.get("source_metadata", {}),
    }


def write_manifest(
    spec: dict[str, Any],
    params: dict[str, Any],
    *,
    execution_status: str = "dry_run",
    config: dict[str, Any] | None = None,
) -> dict[str, Any]:
    cfg = config or load_config()
    artifact_root = Path(cfg["paths"]["artifact_log_root"]).expanduser().resolve()
    run_id = f"{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}_{_safe_id(spec['id'])}"
    artifact_dir = artifact_root / run_id
    artifact_dir.mkdir(parents=True, exist_ok=True)
    preflight = validate_params(spec, params, check_paths=False)
    rendered = render_command(spec, params)
    manifest = {
        "schema_version": 1,
        "created_at": _utc_now(),
        "execution_status": execution_status,
        "recipe_id": spec["id"],
        "source": spec["source"],
        "source_id": spec["local_id"],
        "source_metadata": spec.get("source_metadata", {}),
        "params": params,
        "normalized_params": preflight.get("normalized_params", {}),
        "preflight": preflight,
        "render": rendered,
    }
    manifest_path = artifact_dir / "run.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    return {
        "manifest_path": str(manifest_path),
        "artifact_dir": str(artifact_dir),
        "manifest": manifest,
    }
