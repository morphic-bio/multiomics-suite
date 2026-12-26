#!/usr/bin/env python3
"""Playwright visual smoke tests for component Launchpad recipe forms."""

from __future__ import annotations

import argparse
import os
import signal
import socket
import subprocess
import sys
import time
import urllib.error
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from playwright.sync_api import Error as PlaywrightError
from playwright.sync_api import Page, sync_playwright


@dataclass(frozen=True)
class LaunchpadCase:
    suite: str
    repo: Path
    target_id: str
    list_endpoint: str
    expected_labels: tuple[str, ...]
    min_visible_fields: int


VIEWPORTS = {
    "desktop": {"width": 1440, "height": 1100},
    "mobile": {"width": 390, "height": 1000},
}


def free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.bind(("127.0.0.1", 0))
        return int(sock.getsockname()[1])


def wait_url(url: str, timeout_seconds: float = 45.0) -> None:
    deadline = time.monotonic() + timeout_seconds
    last_error: Exception | None = None
    while time.monotonic() < deadline:
        try:
            with urllib.request.urlopen(url, timeout=2) as response:
                if 200 <= response.status < 500:
                    return
        except (OSError, urllib.error.URLError) as exc:
            last_error = exc
        time.sleep(0.4)
    raise RuntimeError(f"timed out waiting for {url}: {last_error}")


def start_launchpad(repo: Path, port: int, log_path: Path) -> subprocess.Popen:
    env = os.environ.copy()
    env["PYTHONPATH"] = str(repo) + os.pathsep + env.get("PYTHONPATH", "")
    cmd = [
        sys.executable,
        "-m",
        "mcp_server.app",
        "--transport",
        "http",
        "--host",
        "127.0.0.1",
        "--port",
        str(port),
        "--config",
        str(repo / "mcp_server" / "config.yaml"),
    ]
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_handle = log_path.open("w")
    proc = subprocess.Popen(
        cmd,
        cwd=repo,
        env=env,
        stdout=log_handle,
        stderr=subprocess.STDOUT,
        text=True,
        start_new_session=True,
    )
    # Store the handle so the file stays open while the child writes to it.
    proc._launchpad_log_handle = log_handle  # type: ignore[attr-defined]
    return proc


def stop_launchpad(proc: subprocess.Popen | None) -> None:
    if proc is None:
        return
    if proc.poll() is None:
        try:
            os.killpg(proc.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
        try:
            proc.wait(timeout=8)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            proc.wait(timeout=8)
    log_handle = getattr(proc, "_launchpad_log_handle", None)
    if log_handle is not None:
        log_handle.close()


def visible_texts(page: Page, selector: str) -> list[str]:
    return [text.strip() for text in page.locator(selector).all_inner_texts() if text.strip()]


def wait_for_form(
    page: Page,
    target_id: str,
    min_visible_fields: int,
    expected_labels: Iterable[str],
) -> None:
    page.wait_for_function(
        """
        ({ targetId, minVisibleFields, expectedLabels }) => {
          const select = document.querySelector('select[x-model="workflowId"]');
          if (!select || select.value !== targetId) return false;
          const fields = Array.from(document.querySelectorAll('.form-panel .field'))
            .filter((el) => {
              const box = el.getBoundingClientRect();
              const style = window.getComputedStyle(el);
              return box.width > 0 && box.height > 0 && style.visibility !== 'hidden';
            });
          const labels = Array.from(document.querySelectorAll('.form-panel .field code'))
            .map((el) => (el.textContent || '').trim())
            .filter(Boolean);
          const error = document.querySelector('[x-text="httpError"]');
          const bodyText = document.body ? document.body.innerText : '';
          return fields.length >= minVisibleFields
            && expectedLabels.every((label) => labels.includes(label))
            && !bodyText.includes('NOT_EXECUTABLE');
        }
        """,
        arg={
            "targetId": target_id,
            "minVisibleFields": min_visible_fields,
            "expectedLabels": list(expected_labels),
        },
        timeout=45_000,
    )


def assert_no_horizontal_overflow(page: Page) -> None:
    metrics = page.evaluate(
        """
        () => ({
          innerWidth: window.innerWidth,
          bodyScrollWidth: document.body.scrollWidth,
          documentScrollWidth: document.documentElement.scrollWidth,
        })
        """
    )
    overflow = max(metrics["bodyScrollWidth"], metrics["documentScrollWidth"]) - metrics["innerWidth"]
    if overflow > 6:
        raise AssertionError(f"page has horizontal overflow of {overflow}px: {metrics}")


def assert_expected_labels(page: Page, expected_labels: Iterable[str]) -> None:
    labels = visible_texts(page, ".form-panel .field:visible code")
    missing = [label for label in expected_labels if label not in labels]
    if missing:
        raise AssertionError(
            "expected form controls were not visible\n"
            f"missing: {missing}\n"
            f"visible labels: {labels[:80]}"
        )


def should_record_console_message(message_type: str, text: str) -> bool:
    normalized = text.lower()
    if message_type not in {"error", "warning"}:
        return False
    if "favicon" in normalized:
        return False
    if "failed to load resource" in normalized and "404" in normalized:
        return False
    return True


def exercise_case(case: LaunchpadCase, output_dir: Path) -> None:
    if not case.repo.is_dir():
        raise AssertionError(f"{case.suite} repo is missing: {case.repo}")

    port = free_port()
    base_url = f"http://127.0.0.1:{port}"
    log_path = output_dir / f"{case.suite}_launchpad_server.log"
    proc: subprocess.Popen | None = None
    try:
        proc = start_launchpad(case.repo, port, log_path)
        wait_url(f"{base_url}{case.list_endpoint}")
        if proc.poll() is not None:
            raise AssertionError(f"{case.suite} Launchpad exited early; see {log_path}")

        with sync_playwright() as playwright:
            executable = os.environ.get("PLAYWRIGHT_CHROMIUM_EXECUTABLE")
            if not executable:
                candidate = Path(playwright.chromium.executable_path)
                executable = str(candidate) if candidate.exists() else None
            launch_kwargs = {"headless": True}
            if executable:
                launch_kwargs["executable_path"] = executable
            browser = playwright.chromium.launch(**launch_kwargs)
            try:
                for viewport_name, viewport in VIEWPORTS.items():
                    page = browser.new_page(viewport=viewport)
                    console_errors: list[str] = []
                    page_errors: list[str] = []
                    page.on(
                        "console",
                        lambda msg: console_errors.append(msg.text)
                        if should_record_console_message(msg.type, msg.text)
                        else None,
                    )
                    page.on("pageerror", lambda exc: page_errors.append(str(exc)))

                    page.goto(f"{base_url}/launchpad/", wait_until="domcontentloaded", timeout=60_000)
                    page.wait_for_selector('select[x-model="workflowId"]', timeout=60_000)
                    page.locator('select[x-model="workflowId"]').select_option(case.target_id)
                    wait_for_form(page, case.target_id, case.min_visible_fields, case.expected_labels)
                    assert_expected_labels(page, case.expected_labels)
                    assert_no_horizontal_overflow(page)

                    screenshot_path = output_dir / f"{case.suite}_{case.target_id}_{viewport_name}.png"
                    page.screenshot(path=str(screenshot_path), full_page=True)
                    if screenshot_path.stat().st_size < 10_000:
                        raise AssertionError(f"screenshot looks empty: {screenshot_path}")
                    if page_errors:
                        raise AssertionError(f"page errors for {case.suite}: {page_errors}")
                    if console_errors:
                        raise AssertionError(f"console errors for {case.suite}: {console_errors}")
                    page.close()
            finally:
                browser.close()
    except PlaywrightError as exc:
        raise AssertionError(
            f"Playwright failed for {case.suite}. If browsers are missing, run "
            "`python3 -m playwright install chromium` or set PLAYWRIGHT_CHROMIUM_EXECUTABLE. "
            f"Original error: {exc}"
        ) from exc
    finally:
        stop_launchpad(proc)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--star-suite-dir", default="/data/STAR-suite")
    parser.add_argument("--chromap-suite-dir", default="/data/Chromap-suite")
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()

    output_dir = Path(args.output_dir).expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    cases = [
        LaunchpadCase(
            suite="multiomics_native",
            repo=Path.cwd(),
            target_id="multiomics:dogma-hiv-four-arm-e2e-smoke",
            list_endpoint="/launchpad/api/recipes",
            expected_labels=("--output-root", "--max-reads", "--dry-run"),
            min_visible_fields=8,
        ),
        LaunchpadCase(
            suite="multiomics_imported",
            repo=Path.cwd(),
            target_id="recipes:four-factor-qc-report",
            list_endpoint="/launchpad/api/recipes",
            expected_labels=("--mudata", "--output-prefix", "--no-png"),
            min_visible_fields=6,
        ),
        LaunchpadCase(
            suite="star",
            repo=Path(args.star_suite_dir).expanduser().resolve(),
            target_id="morphic_multiome",
            list_endpoint="/launchpad/api/workflows",
            expected_labels=("--profile", "--out-dir", "--chromap-macs3-frag-qvalue"),
            min_visible_fields=12,
        ),
        LaunchpadCase(
            suite="chromap",
            repo=Path(args.chromap_suite_dir).expanduser().resolve(),
            target_id="chromap_atac_bam_fragments",
            list_endpoint="/launchpad/api/recipes",
            expected_labels=("reference", "barcode", "call_macs3_frag_peaks", "macs3_frag_qvalue"),
            min_visible_fields=10,
        ),
    ]

    for case in cases:
        exercise_case(case, output_dir)
        print(f"{case.suite}: rendered {case.target_id} form screenshots in {output_dir}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
