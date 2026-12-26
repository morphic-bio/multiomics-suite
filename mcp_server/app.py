"""FastMCP and Launchpad entry point for the Multiomics Suite aggregator."""

from __future__ import annotations

import argparse
import os
import signal
from contextlib import asynccontextmanager
from pathlib import Path
from typing import Any

import uvicorn
from fastmcp import FastMCP
from starlette.applications import Starlette
from starlette.middleware import Middleware
from starlette.requests import Request
from starlette.responses import JSONResponse
from starlette.routing import Mount, Route
from starlette.staticfiles import StaticFiles

from .registry import (
    DEFAULT_CONFIG,
    describe_payload,
    get_spec,
    list_recipe_summaries,
    load_config,
    render_command,
    schema_payload,
    validate_params,
    write_manifest,
)


mcp = FastMCP("multiomics-suite")
_CONFIG_PATH = DEFAULT_CONFIG
_TRUST_LOCAL = False


class AcceptHeaderMiddleware:
    """Ensure MCP HTTP clients accept JSON and event-stream responses."""

    def __init__(self, app):
        self.app = app

    async def __call__(self, scope, receive, send):
        if scope.get("type") == "http":
            headers = dict(scope.get("headers") or [])
            accept = headers.get(b"accept", b"")
            if b"application/json" not in accept or b"text/event-stream" not in accept:
                parts = [p.strip() for p in accept.split(b",") if p.strip()]
                if b"application/json" not in accept:
                    parts.append(b"application/json")
                if b"text/event-stream" not in accept:
                    parts.append(b"text/event-stream")
                headers[b"accept"] = b", ".join(parts)
                scope = {**scope, "headers": list(headers.items())}
        await self.app(scope, receive, send)


def _configured_token() -> str:
    cfg = load_config(_CONFIG_PATH)
    token = str(cfg.get("server", {}).get("auth_token") or "")
    if token.startswith("${") and token.endswith("}"):
        token = os.environ.get(token[2:-1], "")
    return token


def _auth_error(auth_token: str | None, *, discovery: bool = False) -> dict[str, Any] | None:
    if _TRUST_LOCAL:
        return None
    cfg = load_config(_CONFIG_PATH)
    public_discovery = bool(cfg.get("server", {}).get("public_discovery", True))
    expected = _configured_token()
    if not expected:
        return None
    if discovery and public_discovery:
        return None
    if not auth_token:
        return {"error": True, "code": "AUTH_FAILED", "message": "Authentication required."}
    if auth_token != expected:
        return {"error": True, "code": "AUTH_FAILED", "message": "Invalid authentication token."}
    return None


def _json_error(code: str, message: str, status_code: int = 400) -> JSONResponse:
    return JSONResponse({"error": True, "code": code, "message": message}, status_code=status_code)


def _trusted_local(request: Request) -> bool:
    client = request.client
    if client is None:
        return False
    host = (client.host or "").lower()
    return host in {"127.0.0.1", "::1", "localhost", "testclient"} or host.startswith("::ffff:127.0.0.1")


def _get_enabled_spec_or_error(recipe_id: str) -> tuple[dict[str, Any] | None, JSONResponse | None]:
    spec = get_spec(recipe_id)
    if spec is None:
        return None, _json_error("NOT_FOUND", f"Unknown recipe: {recipe_id}", 404)
    if not spec.get("enabled", True):
        return None, _json_error("NOT_EXECUTABLE", f"Recipe is metadata-only: {recipe_id}", 400)
    return spec, None


async def lp_capabilities(request: Request) -> JSONResponse:
    cfg = load_config(_CONFIG_PATH)
    return JSONResponse(
        {
            "launch_supported": False,
            "server_path_check_supported": _trusted_local(request),
            "trusted_local": _trusted_local(request),
            "browse_supported": False,
            "upload_supported": False,
            "browse_roots": cfg.get("trusted_roots", []),
            "composition_utils_ready": False,
            "script_lane_translate_supported": False,
            "script_lane_viability_inputs_supported": False,
            "script_lane_execute_supported": False,
        }
    )


async def lp_list_recipes(request: Request) -> JSONResponse:
    include_disabled = request.query_params.get("include_disabled") in {"1", "true", "yes"}
    include_components = request.query_params.get("include_components", "1") not in {"0", "false", "no"}
    default_only = request.query_params.get("default_only") in {"1", "true", "yes"}
    return JSONResponse(
        {
            "recipes": list_recipe_summaries(
                include_disabled=include_disabled,
                include_components=include_components,
                default_only=default_only,
            )
        }
    )


async def lp_recipe_schema(_request: Request) -> JSONResponse:
    recipe_id = _request.path_params["recipe_id"]
    spec, error = _get_enabled_spec_or_error(recipe_id)
    if error:
        return error
    return JSONResponse(schema_payload(spec))


async def lp_recipe_describe(_request: Request) -> JSONResponse:
    recipe_id = _request.path_params["recipe_id"]
    spec, error = _get_enabled_spec_or_error(recipe_id)
    if error:
        return error
    return JSONResponse(describe_payload(spec))


async def _json_body(request: Request) -> dict[str, Any]:
    try:
        body = await request.json()
    except Exception:
        return {}
    return body if isinstance(body, dict) else {}


async def lp_recipe_preflight(request: Request) -> JSONResponse:
    recipe_id = request.path_params["recipe_id"]
    spec, error = _get_enabled_spec_or_error(recipe_id)
    if error:
        return error
    body = await _json_body(request)
    result = validate_params(
        spec,
        body.get("params") or {},
        check_paths=bool(body.get("check_paths", False)),
    )
    return JSONResponse(result)


async def lp_recipe_render(request: Request) -> JSONResponse:
    recipe_id = request.path_params["recipe_id"]
    spec, error = _get_enabled_spec_or_error(recipe_id)
    if error:
        return error
    body = await _json_body(request)
    result = render_command(spec, body.get("params") or {})
    if result.get("valid") is False:
        return JSONResponse(result, status_code=400)
    return JSONResponse(result)


async def lp_recipe_manifest(request: Request) -> JSONResponse:
    recipe_id = request.path_params["recipe_id"]
    spec, error = _get_enabled_spec_or_error(recipe_id)
    if error:
        return error
    body = await _json_body(request)
    try:
        result = write_manifest(
            spec,
            body.get("params") or {},
            execution_status=body.get("execution_status", "dry_run"),
            config=load_config(_CONFIG_PATH),
        )
    except Exception as exc:
        return _json_error("RUN_MANIFEST_FAILED", str(exc), 400)
    return JSONResponse(result)


async def lp_quit(request: Request) -> JSONResponse:
    if not _trusted_local(request):
        return _json_error("FORBIDDEN", "Quit is only available from loopback clients.", 403)
    os.kill(os.getpid(), signal.SIGTERM)
    return JSONResponse({"ok": True})


def get_launchpad_routes() -> list:
    static_root = Path(__file__).resolve().parent / "launchpad" / "static"
    return [
        Route("/launchpad/api/capabilities", endpoint=lp_capabilities, methods=["GET"]),
        Route("/launchpad/api/recipes", endpoint=lp_list_recipes, methods=["GET"]),
        Route("/launchpad/api/recipes/{recipe_id}/schema", endpoint=lp_recipe_schema, methods=["GET"]),
        Route("/launchpad/api/recipes/{recipe_id}/describe", endpoint=lp_recipe_describe, methods=["GET"]),
        Route("/launchpad/api/recipes/{recipe_id}/preflight", endpoint=lp_recipe_preflight, methods=["POST"]),
        Route("/launchpad/api/recipes/{recipe_id}/render", endpoint=lp_recipe_render, methods=["POST"]),
        Route("/launchpad/api/recipes/{recipe_id}/manifest", endpoint=lp_recipe_manifest, methods=["POST"]),
        Route("/launchpad/api/quit", endpoint=lp_quit, methods=["POST"]),
        Mount("/launchpad", app=StaticFiles(directory=str(static_root), html=True), name="launchpad"),
    ]


def build_http_app() -> Starlette:
    sse_app = mcp.http_app(transport="sse")
    stream_app = mcp.http_app(transport="streamable-http", path="/")

    @asynccontextmanager
    async def lifespan(app: Starlette):
        async with sse_app.lifespan(sse_app), stream_app.lifespan(stream_app):
            yield

    middleware = [Middleware(AcceptHeaderMiddleware)]
    middleware += stream_app.user_middleware + sse_app.user_middleware
    return Starlette(
        routes=get_launchpad_routes() + stream_app.routes + sse_app.routes,
        middleware=middleware,
        lifespan=lifespan,
    )


@mcp.tool()
def list_multiomics_recipes(
    include_components: bool = True,
    default_only: bool = False,
    auth_token: str | None = None,
) -> dict:
    """List native and imported Multiomics recipes."""
    error = _auth_error(auth_token, discovery=True)
    if error:
        return error
    return {
        "recipes": list_recipe_summaries(
            include_disabled=False,
            include_components=include_components,
            default_only=default_only,
        )
    }


@mcp.tool()
def describe_multiomics_recipe(recipe_id: str, auth_token: str | None = None) -> dict:
    """Describe one aggregated Multiomics recipe."""
    error = _auth_error(auth_token, discovery=True)
    if error:
        return error
    spec = get_spec(recipe_id)
    if spec is None:
        return {"error": True, "code": "NOT_FOUND", "message": f"Unknown recipe: {recipe_id}"}
    return describe_payload(spec)


@mcp.tool()
def get_multiomics_recipe_schema(recipe_id: str, auth_token: str | None = None) -> dict:
    """Return the parameter schema for an aggregated Multiomics recipe."""
    error = _auth_error(auth_token, discovery=True)
    if error:
        return error
    spec = get_spec(recipe_id)
    if spec is None:
        return {"error": True, "code": "NOT_FOUND", "message": f"Unknown recipe: {recipe_id}"}
    return schema_payload(spec)


@mcp.tool()
def preflight_multiomics_recipe(
    recipe_id: str,
    params: dict,
    check_paths: bool = False,
    auth_token: str | None = None,
) -> dict:
    """Validate recipe parameters without executing anything."""
    error = _auth_error(auth_token)
    if error:
        return error
    spec = get_spec(recipe_id)
    if spec is None:
        return {"error": True, "code": "NOT_FOUND", "message": f"Unknown recipe: {recipe_id}"}
    return validate_params(spec, params or {}, check_paths=check_paths)


@mcp.tool()
def render_multiomics_recipe(recipe_id: str, params: dict, auth_token: str | None = None) -> dict:
    """Render an aggregated Multiomics recipe command without executing it."""
    error = _auth_error(auth_token)
    if error:
        return error
    spec = get_spec(recipe_id)
    if spec is None:
        return {"error": True, "code": "NOT_FOUND", "message": f"Unknown recipe: {recipe_id}"}
    return render_command(spec, params or {})


@mcp.tool()
def write_multiomics_run_manifest(
    recipe_id: str,
    params: dict,
    execution_status: str = "dry_run",
    auth_token: str | None = None,
) -> dict:
    """Write a reproducibility manifest for a rendered recipe."""
    error = _auth_error(auth_token)
    if error:
        return error
    spec = get_spec(recipe_id)
    if spec is None:
        return {"error": True, "code": "NOT_FOUND", "message": f"Unknown recipe: {recipe_id}"}
    return write_manifest(
        spec,
        params or {},
        execution_status=execution_status,
        config=load_config(_CONFIG_PATH),
    )


def main() -> int:
    global _CONFIG_PATH, _TRUST_LOCAL
    parser = argparse.ArgumentParser(description="Run the Multiomics Suite MCP/Launchpad server.")
    parser.add_argument("--transport", choices=["http", "stdio"], default="http")
    parser.add_argument("--host", default=None)
    parser.add_argument("--port", type=int, default=None)
    parser.add_argument("--config", default=str(DEFAULT_CONFIG))
    args = parser.parse_args()

    _CONFIG_PATH = Path(args.config).expanduser().resolve()
    cfg = load_config(_CONFIG_PATH)
    if args.transport == "stdio":
        _TRUST_LOCAL = True
        mcp.run()
        return 0
    host = args.host or cfg.get("server", {}).get("host", "127.0.0.1")
    port = args.port or int(cfg.get("server", {}).get("port", 8875))
    uvicorn.run(build_http_app(), host=host, port=port)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
