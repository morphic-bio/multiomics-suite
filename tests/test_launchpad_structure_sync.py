from __future__ import annotations

import os
from pathlib import Path

import pytest


REPO_ROOT = Path(__file__).resolve().parents[1]
ROOTS = {
    "multiomics": REPO_ROOT,
    "star": Path(os.environ.get("STAR_SUITE_ROOT", str(REPO_ROOT.parent / "STAR-suite"))),
    "chromap": Path(os.environ.get("CHROMAP_SUITE_ROOT", str(REPO_ROOT.parent / "Chromap-suite"))),
}
# The forms of the three suites share a contract, so these tests need all three checkouts.
pytestmark = pytest.mark.skipif(
    not all((root / "mcp_server" / "launchpad").is_dir() for root in ROOTS.values()),
    reason="set STAR_SUITE_ROOT and CHROMAP_SUITE_ROOT to checkouts of the two suites",
)


def test_launchpad_forms_keep_shared_recipe_selector_contract() -> None:
    for name, root in ROOTS.items():
        index = root / "mcp_server" / "launchpad" / "static" / "index.html"
        text = index.read_text()
        assert 'x-model="workflowId"' in text, name
        assert "form-panel" in text, name
        assert "Generate command" in text, name


def test_launchpad_route_contracts_are_present() -> None:
    multiomics_app = (ROOTS["multiomics"] / "mcp_server" / "app.py").read_text()
    chromap_api = (ROOTS["chromap"] / "mcp_server" / "launchpad" / "api.py").read_text()
    star_api = (ROOTS["star"] / "mcp_server" / "launchpad" / "api.py").read_text()

    for route in [
        "/launchpad/api/recipes",
        "/launchpad/api/recipes/{recipe_id}/schema",
        "/launchpad/api/recipes/{recipe_id}/render",
        "/launchpad/api/recipes/{recipe_id}/manifest",
    ]:
        assert route in multiomics_app
        assert route in chromap_api

    # STAR accepts catalog-qualified workflow IDs through a path converter.
    star_api = star_api.replace("{workflow_id:path}", "{workflow_id}")
    for route in [
        "/launchpad/api/workflows",
        "/launchpad/api/workflows/{workflow_id}/schema",
        "/launchpad/api/workflows/{workflow_id}/render",
    ]:
        assert route in star_api
