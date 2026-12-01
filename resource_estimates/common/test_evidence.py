"""Integrity checks linking the five selected programs, trials and receipts."""

import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path

import pytest

from resource_estimates.run import SLUGS, estimate, metadata, sources

from .selected import build_all

HERE = Path(__file__).resolve().parent.parent
SEEDS = [20261115 + index * 49999 for index in range(4)]
EXPECTED_COUNTS = {
    "energy_qaoa": [5448],
    "routing_qaoa": [7944],
    "chemistry_qpe": [312122],
    "adapt_vqe": [
        8,
        16,
        24,
        32,
        40,
        48,
        56,
        64,
        72,
        80,
        88,
        96,
        104,
        112,
        114,
        116,
        124,
        126,
        134,
        142,
        144,
        152,
        160,
        168,
        176,
        178,
        180,
        188,
        196,
        204,
        212,
        220,
        228,
        230,
        232,
    ],
    "materials_qpe": [71582],
}


def _read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.fixture(scope="module")
def cases():
    return {SLUGS[case["key"]]: case for case in build_all()}


def test_only_the_five_selected_applications_remain():
    infrastructure = {"common", "figures", "__pycache__", ".pytest_cache", ".ruff_cache"}
    application_directories = {
        path.name
        for path in HERE.iterdir()
        if path.is_dir()
        and path.name not in infrastructure
        and not path.name.startswith("replication")
    }
    assert application_directories == set(EXPECTED_COUNTS)
    assert set(SLUGS.values()) == set(EXPECTED_COUNTS)


@pytest.mark.parametrize("slug", EXPECTED_COUNTS)
def test_saved_program_is_the_complete_current_ir(slug, cases):
    case = cases[slug]
    receipt = _read(HERE / slug / "evidence.json")
    assert receipt["workload"] == metadata(case)
    assert [len(batch["circuit"].rotations) for batch in case["batches"]] == EXPECTED_COUNTS[slug]
    actual_digest, expected_digest = hashlib.sha256(), hashlib.sha256()
    with gzip.open(HERE / slug / "program.jsonl.gz", "rt", encoding="utf-8") as stream:
        for index, batch in enumerate(case["batches"]):
            circuit = batch["circuit"]
            header = json.loads(next(stream))
            assert header == {
                "record": "batch",
                "case": case["key"],
                "index": index,
                "width": circuit.width,
                **{key: value for key, value in batch.items() if key != "circuit"},
            }
            prefix = f"{circuit.width}|{batch.get('repeats', 1)}\n".encode()
            actual_digest.update(prefix)
            expected_digest.update(prefix)
            for rotation in circuit.rotations:
                record = json.loads(next(stream))
                assert set(record) == {"word", "theta", "stage"}
                actual_digest.update(
                    (
                        record["word"]
                        + "\0"
                        + float(record["theta"]).hex()
                        + "\0"
                        + record["stage"]
                        + "\n"
                    ).encode()
                )
                expected_digest.update(
                    (
                        rotation.word + "\0" + rotation.theta.hex() + "\0" + rotation.stage + "\n"
                    ).encode()
                )
            assert json.loads(next(stream)) == {
                "record": "end_batch",
                "case": case["key"],
                "index": index,
            }
        assert next(stream, None) is None
    assert actual_digest.digest() == expected_digest.digest()


@pytest.mark.parametrize("slug", EXPECTED_COUNTS)
def test_all_declared_invocations_and_executed_costs_survive_curation(slug, cases):
    case = cases[slug]
    receipt = _read(HERE / slug / "evidence.json")
    trials = receipt["complete_timing_trials"]
    assert len(trials) == 4
    assert receipt.get("source_MC_seeds", receipt.get("seeds")) == SEEDS
    assert estimate(trials) == receipt["comparison"]
    profile = _read(HERE / "manifest.json")["profile"]
    for trial in trials:
        for route in ("on_demand", "graph_factory"):
            row = trial[route]
            assert len(row["batches"]) == len(case["batches"])
            total = Counter()
            for specified, observed in zip(case["batches"], row["batches"]):
                repetitions = specified.get("repeats", 1)
                success = specified.get("success_probability", 1)
                attempts = repetitions / success
                assert observed["requested_results_or_shots"] == repetitions
                assert observed["ideal_terminal_success_probability"] == success
                assert observed["expected_complete_attempts_including_rejects"] == attempts
                attempt = observed["attempt"]
                assert attempt["profile"] == profile
                assert observed["seconds_per_accepted_result"] == attempt["seconds"] / success
                assert observed["mean_executed_work_per_accepted_result"] == {
                    key: count / success
                    for key, count in attempt["executed_work_all_attempts"].items()
                }
                for key, count in attempt["executed_work_all_attempts"].items():
                    total[key] += attempts * count
                assert attempt["resource_purity"] is None
                assert attempt["arbitrary_input_gate_error"] is None
                assert attempt["consumed_CCZ_logical_error"] is None
                assert attempt["measured_algorithm_error"] is None
            for gate, count in case.get("common_readout_basis_operations", {}).items():
                total["terminal_readout_basis_" + gate] += count
            assert dict(sorted(total.items())) == row["mean_executed_work_including_all_rejects"]
    quality = receipt["physical_quality"]
    assert quality["target_code"] == "Tesseract"
    assert quality["logical_adapter_qualified"] is False
    for key in (
        "resource_purity",
        "arbitrary_input_gate_error",
        "consumed_CCZ_logical_error",
        "measured_computation_error",
    ):
        assert quality[key] is None


def test_manifest_pins_the_current_sources_data_and_five_receipts():
    manifest = _read(HERE / "manifest.json")
    assert manifest["sources_unchanged"] is True
    assert manifest["source_sha256_before"] == manifest["source_sha256_after"]
    # Historical run hashes include its then-current tests. The manifest below
    # pins today's tests; the recorded executable estimator inputs stay identical.
    recorded_inputs = {
        name: digest
        for name, digest in manifest["source_sha256_before"].items()
        if not Path(name).name.startswith("test_")
    }
    current_inputs = {
        name: digest
        for name, digest in sources().items()
        if not Path(name).name.startswith("test_")
    }
    assert recorded_inputs == current_inputs
    assert manifest["seeds"] == SEEDS
    assert manifest["source_MC_replicates"] == len(SEEDS)
    assert manifest["comparison"] == ["on_demand", "graph_factory"]
    assert {case["slug"] for case in manifest["cases"]} == set(EXPECTED_COUNTS)
    assert len(manifest["cases"]) == 5
    pinned = manifest["sha256"]
    required = {"run.py", "requirements.txt", "common/formal/verification-v1.json"}
    required.update(path.relative_to(HERE).as_posix() for path in (HERE / "common").glob("*.py"))
    required.update(
        path.relative_to(HERE).as_posix()
        for path in (HERE / "common" / "data").rglob("*")
        if path.is_file()
    )
    required.update(
        "common/formal/" + name
        for name in _read(HERE / "common" / "formal" / "verification-v1.json")["source_sha256"]
    )
    assert required <= set(pinned)
    for relative, expected in pinned.items():
        path = HERE / relative
        assert path.resolve().is_relative_to(HERE)
        assert _sha256(path) == expected, relative
    for record in manifest["cases"]:
        slug = record["slug"]
        assert record["key"] == next(key for key, value in SLUGS.items() if value == slug)
        assert record["evidence"] == f"{slug}/evidence.json"
        assert record["programs"] == f"{slug}/program.jsonl.gz"
        for key in ("evidence", "programs"):
            assert pinned[record[key]] == record[key + "_sha256"]
        receipt = _read(HERE / record["evidence"])
        assert (
            record["quantum_execution_time_saving"]
            == receipt["comparison"]["quantum_execution_time_saving"]
        )


def test_formal_verification_pins_match_the_retained_proof_closure():
    formal = HERE / "common" / "formal"
    receipt = _read(formal / "verification-v1.json")
    assert receipt["status"] == "PASSED"
    assert receipt["standard_foundational_axioms_only"] is True
    assert receipt["proof_holes_or_custom_axioms"] is False
    assert receipt["retained_proof_sources_identical"] is True
    # The historical receipt also hashed its explanatory README. Current prose
    # is pinned by manifest.json; proof identity depends on these executable inputs.
    proof_inputs = {path.name for path in formal.glob("*.lean")} | {
        "check.ps1",
        "lean-toolchain",
        ".gitignore",
    }
    assert proof_inputs == set(receipt["source_sha256"]) - {"README.md"}
    for relative in sorted(proof_inputs):
        assert _sha256(formal / relative) == receipt["source_sha256"][relative], relative
    for relative, expected in receipt["retained_proof_source_sha256"].items():
        assert _sha256(formal / relative) == expected, relative
    assert receipt["typed_audit_targets"] == len(receipt["theorems"]) == 23
    assert all(not tokens for tokens in receipt["forbidden_source_tokens"].values())
