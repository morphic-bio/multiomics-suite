import json
import re
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]


def test_permit_component_revisions_and_contract():
    manifest = json.loads(
        (REPO_ROOT / "compatibility_manifest.json").read_text(encoding="utf-8")
    )
    components = manifest["components"]

    star = components["star_suite"]
    assert star["commit"] == "c510d9745404ee24a4694a0ec3b99eebc5071316"
    assert star["tag"] == "v1.15.0"
    assert star["tree"] == "ab46289fd3225a7cd87614b01caf8f38edcd5c6d"
    assert star["capabilities"]["input_consumer_pairs"]["available"] is False
    sidecar = manifest["integration"]["capabilities"]["atac_sidecar_output"]
    assert sidecar["parameter"] == "chromapAtacOutputFormat"
    assert sidecar["value"] == "sidecar"
    assert sidecar["parent_revision"] == "dd14f5ba2191edcf2f4d47c5c014f34b36817b60"
    controller = manifest["integration"]["capabilities"]["multiome_saturation_permit_controller"]
    assert controller["since_revision"] == "c1c9c52de7a5edd6796dbd600ffd15f544f5a799"
    assert controller["controller_mode"] == 2
    assert controller["floor_semantics"] == "borrowable reservations"
    assert controller["domains"] == ["MAP", "FEATURE", "ATAC"]
    assert controller["work_estimate_parameters"] == [
        "dynamicThreadMapWorkEstimate",
        "dynamicThreadFeatureWorkEstimate",
        "dynamicThreadAtacWorkEstimate",
    ]
    assert "explicit durable domain completion" in controller["completion_semantics"]

    chromap = components["chromap_suite"]
    assert chromap["commit"] == "0cdd390a5dd992c9e307d4caaa8b8dbd4a02afe0"
    assert chromap["tree"] == "14d9969520db8da7f8c555d150526b35e1f78396"
    finalize = chromap["capabilities"]["atac_lowmem_parallel_finalize"]
    assert finalize["parameter"] == "MappingParameters::low_mem_finalize_threads"
    assert finalize["host_parameter"] == "chromapAtacLowMemFinalizeThreads" and finalize["host_default"] == 0
    sidecar_only = chromap["capabilities"]["atac_sidecar_only_output"]
    assert sidecar_only["cli_flag"] == "--atac-sidecar-only"
    assert sidecar_only["parent_revision"] == "7265546d60b2d051f68678575083d9f141ac43ff"
    leases = chromap["capabilities"]["atac_permit_lease_boundaries"]
    assert leases["since_revision"] == "7a6b89200c74a336accd068cc93325cc36b7418f"
    assert "logical mapping task grain" in leases["release_boundaries"]
    assert "mapping task group" in leases["release_boundaries"]

    required = manifest["multiome_permit_composition"]["required_capabilities"]
    assert manifest["multiome_permit_composition"]["input_decomposition_dependency"] == "none"
    assert required == [
        "integration.capabilities.multiome_saturation_permit_controller",
        "components.chromap_suite.capabilities.atac_permit_lease_boundaries",
    ]

    compaction = chromap["capabilities"]["incremental_raw_atac_spill_compaction"]
    assert compaction["since_revision"] == "84fd60432d93fbedfc5b382f10cb6650f8e74ab9"
    assert compaction["format"] == "ATACMS4"
    assert "before global barcode correction" in compaction["contract"]

    rapidmacs = components["rapidmacs"]
    assert rapidmacs["commit"] == "2ff92b6cf3044925073179675167afe279e0c60e"
    assert rapidmacs["tag"] == "v1.3.1"
    assert rapidmacs["tree"] == "5ba45446f5be47f90a72b87a4f7b0cbb04d316da"
    assert rapidmacs["provided_by"] == "chromap_suite:third_party/rapidmacs"
    assert star["host_api_version"] == 1
    assert manifest["multiome_permit_composition"]["owner"] == "multiomics_suite"

    async_composition = manifest["async_materialization_composition"]
    assert async_composition["owner"] == "multiomics_suite"
    assert async_composition["runtime"] == "Python >=3.6, standard library only"
    assert async_composition["atac_compactor_owner"] == "chromap_suite"
    assert async_composition["peak_caller_owner"] == "rapidmacs"


def test_third_party_list_cites_files_that_exist():
    analysis = REPO_ROOT / "analysis"
    text = (analysis / "THIRD_PARTY_LICENSES.md").read_text(encoding="utf-8")
    linked = re.findall(r"\]\((licenses/[^)]+)\)", text)
    quoted = re.findall(r"`((?:licenses|third_party)/[^`*]*[^`*/])`", text)
    assert "licenses/SimpleGoodTuring-BSD.txt" in linked
    for path in linked + quoted:
        assert (analysis / path).exists(), path
