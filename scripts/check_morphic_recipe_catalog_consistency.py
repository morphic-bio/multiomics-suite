#!/usr/bin/env python3
"""Check morphic-recipes catalog views without mutating the working tree."""

from __future__ import annotations

import argparse
import difflib
import importlib.util
import sys
from pathlib import Path
from typing import Any

import yaml
from openpyxl import load_workbook


def load_renderer(recipes_dir: Path) -> Any:
    renderer_path = recipes_dir / "scripts" / "render_recipe_catalog.py"
    if not renderer_path.exists():
        raise SystemExit(f"missing renderer: {renderer_path}")
    spec = importlib.util.spec_from_file_location("render_recipe_catalog", renderer_path)
    if spec is None or spec.loader is None:
        raise SystemExit(f"could not load renderer: {renderer_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def check_markdown(recipes_dir: Path, renderer: Any, catalog: dict[str, Any]) -> None:
    md_path = recipes_dir / "RECIPES.md"
    expected = renderer.render_markdown(catalog)
    actual = md_path.read_text()
    if actual == expected:
        return
    diff = "\n".join(
        difflib.unified_diff(
            actual.splitlines(),
            expected.splitlines(),
            fromfile=str(md_path),
            tofile="rendered RECIPES.md",
            lineterm="",
        )
    )
    raise SystemExit(f"RECIPES.md is stale relative to catalog.yaml\n{diff}")


def normalize_xlsx_value(value: Any) -> str:
    if value is None:
        return ""
    return str(value)


def expected_xlsx_rows(renderer: Any, catalog: dict[str, Any]) -> list[list[str]]:
    rows: list[list[str]] = []
    for recipe in catalog.get("recipes", []):
        row: list[str] = []
        for key, _heading in renderer.COLUMNS:
            if key == "compose_up":
                row.append(renderer.compose_badge(recipe.get(key)))
            else:
                row.append(renderer.fmt(recipe.get(key)))
        row.append(" ".join(renderer.fmt(recipe.get("notes")).split()))
        rows.append([normalize_xlsx_value(value) for value in row])
    return rows


def check_xlsx(recipes_dir: Path, renderer: Any, catalog: dict[str, Any]) -> None:
    xlsx_path = recipes_dir / "RECIPES.xlsx"
    expected_headers = [heading for _key, heading in renderer.COLUMNS] + ["notes"]
    expected_rows = expected_xlsx_rows(renderer, catalog)

    workbook = load_workbook(xlsx_path, read_only=True, data_only=True)
    if "Recipes" not in workbook.sheetnames:
        raise SystemExit(f"{xlsx_path} is missing the Recipes worksheet")
    sheet = workbook["Recipes"]
    actual_headers = [
        normalize_xlsx_value(cell.value) for cell in next(sheet.iter_rows(min_row=1, max_row=1))
    ]
    actual_rows = [
        [normalize_xlsx_value(value) for value in row]
        for row in sheet.iter_rows(min_row=2, values_only=True)
    ]

    if actual_headers != expected_headers:
        raise SystemExit(
            "RECIPES.xlsx header mismatch\n"
            f"actual:   {actual_headers}\n"
            f"expected: {expected_headers}"
        )
    if actual_rows != expected_rows:
        actual_ids = [row[0] for row in actual_rows]
        expected_ids = [row[0] for row in expected_rows]
        raise SystemExit(
            "RECIPES.xlsx recipe rows are stale relative to catalog.yaml\n"
            f"actual ids:   {actual_ids}\n"
            f"expected ids: {expected_ids}"
        )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--recipes-dir",
        default="/data/morphic-recipes",
        help="morphic-recipes checkout containing catalog.yaml",
    )
    args = parser.parse_args()

    recipes_dir = Path(args.recipes_dir).expanduser().resolve()
    catalog_path = recipes_dir / "catalog.yaml"
    renderer = load_renderer(recipes_dir)
    catalog = yaml.safe_load(catalog_path.read_text())

    check_markdown(recipes_dir, renderer, catalog)
    check_xlsx(recipes_dir, renderer, catalog)
    print(
        f"catalog entries={len(catalog.get('recipes', []))}; "
        "RECIPES.md and RECIPES.xlsx match catalog.yaml"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
