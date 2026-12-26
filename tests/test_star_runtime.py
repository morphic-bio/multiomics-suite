import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("star_runtime", ROOT / "scripts/run_star_composed.py")
runtime = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runtime)


def test_input_detection_preserves_scientific_and_atac_arguments():
    scientific = ["--readFilesIn", "r2.gz", "r1.gz", "--soloStrand", "Forward",
                  "--soloCellFilter", "EmptyDrops_CR", "--pfMultiConfig", "table.csv",
                  "--chromapAtacEnable", "1", "--chromapAtacRead1", "atac.gz"]
    actual = runtime.input_options(scientific + ["--readFilesCommand", "zcat"], {})
    assert actual[:len(scientific)] == scientific
    opts = dict(runtime.split_options(actual))
    assert "--readFilesCommand" not in opts
    assert opts["--readFilesBgzfMode"] == ["auto"]
    assert opts["--crAssignBgzfMode"] == ["auto"]


def test_rapidgzip_is_an_argv_and_feature_decoding_is_independent():
    actual = runtime.input_options([], {"MULTIOMICS_READ_FILES_COMMAND": "rapidgzip -d -c -P 4",
                                       "MULTIOMICS_FEATURE_BGZF_MODE": "range"})
    opts = dict(runtime.split_options(actual))
    assert opts["--readFilesCommand"] == ["rapidgzip", "-d", "-c", "-P", "4"]
    assert opts["--crAssignBgzfMode"] == ["range"]


@pytest.mark.parametrize("env", [
    {"MULTIOMICS_GEX_BGZF_MODE": "invalid"},
    {"MULTIOMICS_FEATURE_BGZF_MODE": "invalid"},
    {"MULTIOMICS_BGZF_THREADS": "-1"},
    {"MULTIOMICS_GEX_BGZF_MODE": "range", "MULTIOMICS_READ_FILES_COMMAND": "zcat"},
])
def test_invalid_input_contract_rejected(env):
    with pytest.raises(ValueError):
        runtime.input_options([], env)


def test_unsupported_hierarchy_and_cbq_input_combinations_rejected():
    with pytest.raises(ValueError, match="ATAC"):
        runtime.input_options(["--chromapAtacEnable", "1", "--dynamicThreadBgzfHierarchy", "1"], {})
    with pytest.raises(ValueError, match="CBQ"):
        runtime.input_options(["--readFilesType", "Binseq", "PE"], {"MULTIOMICS_GEX_BGZF_MODE": "range"})
    assert "--readFilesBgzfMode" not in runtime.input_options(["--readFilesType", "Binseq", "PE"], {})


def test_composed_binary_rejects_portable_build_and_tampering(tmp_path, monkeypatch):
    binary = tmp_path / "STAR"
    binary.write_bytes(b"composed binary")
    identities = {"star_suite": {"revision": "pinned", "tree": "tree"}}
    monkeypatch.setattr(runtime, "validate_sources", lambda *args: identities)
    build = {"components": identities, "WITH_CHROMAP": 0, "binary_sha256": runtime.sha256(binary)}
    receipt = tmp_path / "multiomics_build.json"
    receipt.write_text(json.dumps(build))
    with pytest.raises(ValueError, match="WITH_CHROMAP"):
        runtime.validate_binary({}, binary, tmp_path)
    build["WITH_CHROMAP"] = 1
    receipt.write_text(json.dumps(build))
    binary.write_bytes(b"replaced binary")
    with pytest.raises(ValueError, match="checksum"):
        runtime.validate_binary({}, binary, tmp_path)


def test_registry_exposes_independent_input_controls():
    from mcp_server.registry import get_spec, render_command, validate_params
    for name in ["catatac-trimodal-e2e-smoke", "dogma-hiv-four-arm-e2e-smoke",
                 "catatac-trimodal-full-benchmark", "dogma-hiv-star-four-arm-gene-benchmark"]:
        recipe = get_spec("multiomics:" + name)
        params = {"read_files_bgzf_mode": "off", "feature_bgzf_mode": "range",
                  "bgzf_reader_threads": 4, "read_files_command": "rapidgzip -d -c -P 4"}
        assert validate_params(recipe, params, check_paths=False)["valid"]
        argv = render_command(recipe, params)["argv"]
        assert argv[argv.index("--read-files-command") + 1] == "rapidgzip -d -c -P 4"
        assert argv[argv.index("--feature-bgzf-mode") + 1] == "range"
        bad = dict(params, read_files_bgzf_mode="range")
        assert not validate_params(recipe, bad, check_paths=False)["valid"]


def test_full_benchmark_barcode_sampling_option():
    from mcp_server.registry import get_spec, render_command, validate_params
    for name in ["catatac-trimodal-full-benchmark", "dogma-hiv-star-four-arm-gene-benchmark"]:
        recipe = get_spec("multiomics:" + name)
        for limit in (0, 20000000):
            params = {"atac_barcode_sample_limit": limit}
            assert validate_params(recipe, params, check_paths=False)["valid"]
            argv = render_command(recipe, params)["argv"]
            assert argv[argv.index("--atac-barcode-sample-limit") + 1] == str(limit)
        assert not validate_params(recipe, {"atac_barcode_sample_limit": -1}, check_paths=False)["valid"]
        argv = runtime.input_options(["--chromapAtacBarcodeSampleLimit", "0"], {})
        assert dict(runtime.split_options(argv))["--chromapAtacBarcodeSampleLimit"] == ["0"]
