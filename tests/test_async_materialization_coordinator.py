import importlib.util
import json
import os
from pathlib import Path
import tempfile
import threading
import unittest


ROOT = Path(__file__).resolve().parents[1]
MODULE_PATH = ROOT / "scripts" / "async_materialization_coordinator.py"
SPEC = importlib.util.spec_from_file_location("async_materialization", MODULE_PATH)
assert SPEC is not None and SPEC.loader is not None
async_materialization = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(async_materialization)


FAKE_TOOL = r'''#!/usr/bin/env python3
from pathlib import Path
import os
import sys

args = sys.argv[1:]
if "--compact-spill-output" in args:
    output = Path(args[args.index("--compact-spill-output") + 1])
    spills = [Path(args[index + 1]) for index, value in enumerate(args) if value == "--spill"]
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("".join(path.read_text() for path in spills))
    Path(str(output) + ".hot").write_text("hot")
elif args[0] == "finalize":
    output = Path(args[args.index("--output") + 1])
    spills = [Path(args[index + 1]) for index, value in enumerate(args) if value == "--spill"]
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("".join(path.read_text() for path in spills))
elif args[0] == "write":
    output = Path(args[1])
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(args[2])
elif args[0] == "write-env":
    output = Path(args[1])
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(os.environ[args[2]])
else:
    raise SystemExit(3)
'''


class AsyncMaterializationCoordinatorTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.state = self.root / "state"
        self.tool = self.root / "fake_tool.py"
        self.tool.write_text(FAKE_TOOL)
        self.tool.chmod(0o755)

    def tearDown(self):
        self.temporary.cleanup()

    def command(self, output: Path, contents: str):
        temporary = output.with_suffix(output.suffix + ".partial")
        return {
            "argv": [str(self.tool), "write", str(temporary), contents],
            "publish": [
                {
                    "source": str(temporary),
                    "destination": str(output),
                    "nonempty": True,
                }
            ],
        }

    def make_spec(self):
        workers = self.root / "workers"
        ready = []
        spills = []
        gex_ready = []
        adt_ready = []
        for ordinal in range(4):
            worker = workers / f"worker.{ordinal:06d}"
            worker.mkdir(parents=True)
            atac_marker = worker / "ATAC_STAGE_COMPLETE"
            gex_marker = worker / "GEX_STAGE_COMPLETE"
            adt_marker = worker / "ADT_STAGE_COMPLETE"
            spill = worker / f"shard.{ordinal:06d}.atacms"
            atac_marker.write_text("ready\n")
            gex_marker.write_text("ready\n")
            adt_marker.write_text("ready\n")
            spill.write_text(f"S{ordinal}")
            ready.append(str(atac_marker))
            gex_ready.append(str(gex_marker))
            adt_ready.append(str(adt_marker))
            spills.append(str(spill))

        fragments = self.root / "materialized" / "fragments.bed"
        fragments_temp = fragments.with_suffix(".bed.partial")
        peaks = self.root / "materialized" / "atac_peaks.narrowPeak"
        gex = self.root / "materialized" / "gex.done"
        adt = self.root / "materialized" / "adt.done"
        joined = self.root / "materialized" / "joined.done"
        completions = {
            "fragments": self.root / "ATAC_FRAGMENTS_COMPLETE",
            "peaks": self.root / "ATAC_PEAKS_COMPLETE",
            "gex": self.root / "GEX_GATHER_COMPLETE",
            "adt": self.root / "ADT_GATHER_COMPLETE",
            "all": self.root / "MATERIALIZATION_COMPLETE",
        }
        spec = {
            "schema": async_materialization.SCHEMA,
            "state_dir": str(self.state),
            "worker_count": 4,
            "poll_seconds": 0.01,
            "wait_timeout_seconds": 5,
            "atac": {
                "ready": ready,
                "spills": spills,
                "materializer": str(self.tool),
                "work_dir": str(self.state / "atac"),
                "finalize": {
                    "argv": [
                        str(self.tool), "finalize", "{spills}",
                        "--output", str(fragments_temp),
                    ],
                    "publish": [
                        {
                            "source": str(fragments_temp),
                            "destination": str(fragments),
                            "nonempty": True,
                        }
                    ],
                },
                "fragments_completion": str(completions["fragments"]),
                "peak": self.command(peaks, "peaks"),
                "post_peak": [],
                "peaks_completion": str(completions["peaks"]),
            },
            "tasks": [
                {
                    "name": "gex",
                    "ready": gex_ready,
                    "command": self.command(gex, "gex"),
                    "completion": str(completions["gex"]),
                },
                {
                    "name": "adt",
                    "ready": adt_ready,
                    "command": self.command(adt, "adt"),
                    "completion": str(completions["adt"]),
                },
            ],
            "join": {
                "requires": [
                    str(completions["peaks"]),
                    str(completions["gex"]),
                    str(completions["adt"]),
                ],
                "command": self.command(joined, "joined"),
                "completion": str(completions["all"]),
            },
        }
        spec_path = self.root / "spec.json"
        spec_path.write_text(json.dumps(spec))
        return spec, spec_path, fragments, peaks, gex, adt, joined, completions

    def test_atomic_claim_has_one_winner(self):
        winners = []
        lock = threading.Lock()

        def claim(index):
            if async_materialization.try_claim(self.state, "atac", str(index)):
                with lock:
                    winners.append(index)

        threads = [threading.Thread(target=claim, args=(index,)) for index in range(16)]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join()
        self.assertEqual(len(winners), 1)

    def test_balanced_atac_and_independent_tasks(self):
        spec, spec_path, fragments, peaks, gex, adt, joined, completions = self.make_spec()
        loaded = async_materialization.load_spec(spec_path)

        async_materialization.worker(loaded, "worker-0")
        self.assertEqual(fragments.read_text(), "S0S1S2S3")
        self.assertEqual(peaks.read_text(), "peaks")
        self.assertTrue(completions["fragments"].is_file())
        self.assertTrue(completions["peaks"].is_file())
        final_run = self.state / "atac" / "runs" / "run.000000.000004.atacms"
        self.assertEqual(final_run.read_text(), "S0S1S2S3")

        async_materialization.worker(loaded, "worker-1")
        async_materialization.worker(loaded, "worker-2")
        async_materialization.worker(loaded, "worker-3")
        self.assertEqual(gex.read_text(), "gex")
        self.assertEqual(adt.read_text(), "adt")

        async_materialization.join(loaded)
        self.assertEqual(joined.read_text(), "joined")
        self.assertTrue(completions["all"].is_file())

        events = [json.loads(line) for line in (self.state / "events.jsonl").read_text().splitlines()]
        compact_starts = [event for event in events if event.get("event") == "command_start" and
                          str(event.get("role", "")).startswith("atac.compact")]
        self.assertEqual(len(compact_starts), 3)

    def test_command_environment_is_expanded(self):
        output = self.root / "environment.txt"
        command = {
            "argv": [str(self.tool), "write-env", str(output), "ROLE_VALUE"],
            "env": {"ROLE_VALUE": "worker={worker_id}"},
        }
        async_materialization.run_command(
            self.state, "environment", command, {"worker_id": "seven"}
        )
        self.assertEqual(output.read_text(), "worker=seven")

    def test_invalid_command_environment_is_rejected(self):
        _, spec_path, *_ = self.make_spec()
        spec = json.loads(spec_path.read_text())
        spec["join"]["command"]["env"] = {"VALID": 7}
        spec_path.write_text(json.dumps(spec))
        with self.assertRaises(async_materialization.CoordinatorError):
            async_materialization.load_spec(spec_path)

    def test_one_worker_can_execute_all_ready_roles(self):
        _, spec_path, fragments, peaks, gex, adt, joined, completions = self.make_spec()
        loaded = async_materialization.load_spec(spec_path)
        async_materialization.worker(loaded, "only-worker")
        self.assertEqual(fragments.read_text(), "S0S1S2S3")
        self.assertEqual(peaks.read_text(), "peaks")
        self.assertEqual(gex.read_text(), "gex")
        self.assertEqual(adt.read_text(), "adt")
        async_materialization.join(loaded)
        self.assertEqual(joined.read_text(), "joined")
        self.assertTrue(completions["all"].is_file())


if __name__ == "__main__":
    unittest.main()
