"""Replay the five selected trapped-ion graph-factory resource estimates.

Run from the repository root with ``python -m resource_estimates.run``.
Each replay creates a new directory containing the literal programs, paired
scheduling trials and source/data fingerprints. No device jobs are submitted.
"""

import argparse
import gzip
import hashlib
import json
import statistics
from collections import Counter
from dataclasses import asdict, replace
from pathlib import Path

from .common.backend import run_workload
from .common.model import IonProfile
from .common.selected import build_all

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
SLUGS = {
    "energy_QAOA_16_generators_4_periods_8_layers": "energy_qaoa",
    "logistics_QAOA_9_cities_8_layers": "routing_qaoa",
    "chemistry_qpe": "chemistry_qpe",
    "chemistry_adapt": "adapt_vqe",
    "materials_hubbard_qpe": "materials_qpe",
}
LABELS = {
    "energy_qaoa": "Energy: unit-commitment QAOA",
    "routing_qaoa": "Logistics: route-planning QAOA",
    "chemistry_qpe": "Chemistry: molecular-energy phase estimation",
    "adapt_vqe": "Chemistry: ADAPT-VQE",
    "materials_qpe": "Materials: Hubbard phase estimation",
}
PHYSICAL_QUALITY = {
    "target_code": "Tesseract",
    "resource_purity": None,
    "arbitrary_input_gate_error": None,
    "consumed_CCZ_logical_error": None,
    "measured_computation_error": None,
    "logical_adapter_qualified": False,
}


def _sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sources():
    """Fingerprint the final runner, common implementation, inputs and proofs."""
    paths = [HERE / "run.py", HERE / "requirements.txt"]
    paths.extend((HERE / "common").glob("*.py"))
    paths.extend(path for path in (HERE / "common" / "data").rglob("*") if path.is_file())
    formal = HERE / "common" / "formal"
    paths.extend(formal.glob("*.lean"))
    paths.extend([formal / "lean-toolchain", formal / "check.ps1"])
    return {path.relative_to(REPO).as_posix(): _sha256(path) for path in sorted(set(paths))}


def metadata(case):
    """Describe every batch and repetition count without embedding circuits."""
    result = {key: value for key, value in case.items() if key != "batches"}
    result["batch_manifest"] = [
        {
            **{key: value for key, value in batch.items() if key != "circuit"},
            "IR_rotation_entries": len(batch["circuit"].rotations),
        }
        for batch in case["batches"]
    ]
    return result


def export(cases, path):
    """Write all literal rotations and batch boundaries, with reproducible gzip."""
    path = Path(path)
    with path.open("xb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as stream:

            def line(value):
                stream.write((json.dumps(value, separators=(",", ":")) + "\n").encode())

            for case in cases:
                for index, batch in enumerate(case["batches"]):
                    circuit = batch["circuit"]
                    line(
                        {
                            "record": "batch",
                            "case": case["key"],
                            "index": index,
                            "width": circuit.width,
                            **{key: value for key, value in batch.items() if key != "circuit"},
                        }
                    )
                    for rotation in circuit.rotations:
                        line(
                            {
                                "word": rotation.word,
                                "theta": rotation.theta,
                                "stage": rotation.stage,
                            }
                        )
                    line({"record": "end_batch", "case": case["key"], "index": index})


def online_work(row):
    """Aggregate executed consumer/data work across accepted and rejected attempts."""
    result = Counter()
    for batch in row["batches"]:
        attempts = batch["expected_complete_attempts_including_rejects"]
        for key, count in batch["attempt"]["online_data_and_consumer_work"].items():
            result[key] += attempts * count
    for key, count in row["mean_executed_work_including_all_rejects"].items():
        if key.startswith("terminal_readout_basis_"):
            result[key] += count
    return dict(sorted(result.items()))


def estimate(trials):
    """Summarize paired trials; uncertainty covers scheduling Monte Carlo only."""
    if not trials:
        raise ValueError("At least one complete paired trial is required")
    result = {}
    for route in ("on_demand", "graph_factory"):
        rows = [trial[route] for trial in trials]
        result[route] = {}
        for metric in (
            "seconds",
            "resident_ion_seconds",
            "live_data_source_wait_seconds",
            "local_and_assembly_seconds",
        ):
            values = [row[metric] for row in rows]
            result[route][metric] = {
                "mean": statistics.mean(values),
                "MC_standard_error": statistics.stdev(values) / len(values) ** 0.5
                if len(values) > 1
                else 0,
            }
        result[route]["resident_physical_interface_ions"] = rows[0][
            "resident_physical_interface_ions"
        ]
        work_rows = [row["mean_executed_work_including_all_rejects"] for row in rows]
        online_rows = [online_work(row) for row in rows]
        keys = sorted(set().union(*work_rows))
        result[route]["mean_total_executed_work"] = {
            key: statistics.mean(row.get(key, 0) for row in work_rows) for key in keys
        }
        result[route]["mean_online_data_and_consumer_work"] = {
            key: statistics.mean(row.get(key, 0) for row in online_rows)
            for key in sorted(set().union(*online_rows))
        }
        result[route]["mean_source_and_resource_work"] = {
            key: statistics.mean(
                total.get(key, 0) - online.get(key, 0)
                for total, online in zip(work_rows, online_rows)
            )
            for key in keys
            if any(
                total.get(key, 0) != online.get(key, 0)
                for total, online in zip(work_rows, online_rows)
            )
        }
    direct = result["on_demand"]["seconds"]["mean"]
    factory = result["graph_factory"]["seconds"]["mean"]
    saving = 1 - factory / direct
    leave = (
        [
            1
            - statistics.mean(t["graph_factory"]["seconds"] for j, t in enumerate(trials) if j != i)
            / statistics.mean(t["on_demand"]["seconds"] for j, t in enumerate(trials) if j != i)
            for i in range(len(trials))
        ]
        if len(trials) > 1
        else [saving]
    )
    se = (
        (
            (len(trials) - 1)
            / len(trials)
            * sum((value - statistics.mean(leave)) ** 2 for value in leave)
        )
        ** 0.5
        if len(trials) > 1
        else 0
    )
    result["quantum_execution_time_saving"] = {
        "ratio_of_means": saving,
        "paired_jackknife_MC_standard_error": se,
        "approximate_MC95_interval": [saving - 1.96 * se, saving + 1.96 * se],
    }
    return result


def _write_json(path, value):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(value, stream, indent=2)
        stream.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--trials", type=int, default=4, help="Paired scheduling replicates (minimum 2)"
    )
    parser.add_argument(
        "--output", type=Path, default=HERE / "replication", help="New output directory"
    )
    parser.add_argument(
        "--case",
        choices=list(LABELS),
        nargs="+",
        action="extend",
        help="Selected workload directory name(s); defaults to all five",
    )
    args = parser.parse_args()
    if args.trials < 2:
        parser.error("At least two scheduling replicates are required")
    destination = args.output.resolve()
    if destination.exists():
        raise FileExistsError("Choose a new output directory; saved evidence is never overwritten")
    before = sources()
    cases = build_all()
    if {case["key"] for case in cases} != set(SLUGS) or len(cases) != len(SLUGS):
        raise ValueError("The selected builder must return exactly the five declared workloads")
    if args.case:
        cases = [case for case in cases if SLUGS[case["key"]] in args.case]
    profile = replace(IonProfile(), modules=4)
    seeds = [20261115 + index * 49999 for index in range(args.trials)]
    destination.mkdir(parents=True, exist_ok=False)
    records = []
    for case in cases:
        slug = SLUGS[case["key"]]
        directory = destination / slug
        directory.mkdir()
        programs = directory / "program.jsonl.gz"
        export([case], programs)
        print(f"Estimating {LABELS[slug]}", flush=True)
        trials = [run_workload(case, seed=seed, profile=profile) for seed in seeds]
        comparison = estimate(trials)
        receipt = {
            "schema": "selected-modular-ion-workload-evidence-v1",
            "workload": metadata(case),
            "comparison": comparison,
            "complete_timing_trials": trials,
            "source_MC_replicates": args.trials,
            "source_MC_seeds": seeds,
            "programs": programs.name,
            "programs_sha256": _sha256(programs),
            "physical_quality": PHYSICAL_QUALITY,
        }
        evidence = directory / "evidence.json"
        _write_json(evidence, receipt)
        saving = comparison["quantum_execution_time_saving"]["ratio_of_means"]
        records.append(
            {
                "slug": slug,
                "key": case["key"],
                "label": LABELS[slug],
                "evidence": evidence.relative_to(destination).as_posix(),
                "evidence_sha256": _sha256(evidence),
                "programs": programs.relative_to(destination).as_posix(),
                "programs_sha256": receipt["programs_sha256"],
                "quantum_execution_time_saving": comparison["quantum_execution_time_saving"],
            }
        )
        print(f"  Modeled quantum-execution time saving: {100 * saving:.2f}%", flush=True)
    after = sources()
    if before != after:
        raise RuntimeError("Sources changed during estimation; no complete manifest was written")
    manifest = {
        "schema": "selected-modular-ion-resource-estimates-v1",
        "source_sha256_before": before,
        "source_sha256_after": after,
        "sources_unchanged": before == after,
        "profile": asdict(profile),
        "source_MC_replicates": args.trials,
        "seeds": seeds,
        "comparison": ["on_demand", "graph_factory"],
        "scope": "Five selected application implementations on one declared modular trapped-ion interface. Factory supply overlaps preparation with algorithm execution. Photons distribute entanglement between ions; computation and memory remain in ions.",
        "accounting": "Every coherent attempt starts empty. All executed source failures, retries, conditional corrections and in-flight prefixes at completion are included. Actual finite batch counts weight complete attempts; justified terminal success probabilities include rejected algorithm attempts. Online data/consumer work and total executed work are reported separately.",
        "clock_scope": "Complete declared quantum programs and the saved ADAPT measurement plan, including native gates and terminal basis/readout. Common classical processing time is additional. The fixed QAOA sampling circuits do not include an optimizer or certify a solution probability.",
        "uncertainty_scope": "Paired source/scheduling Monte Carlo only; the reported interval excludes physical-parameter uncertainty and model error.",
        "physical_quality": {
            **PHYSICAL_QUALITY,
            "scope": "Conditional physical-interface timing estimates, excluding qualified Tesseract encoding and arbitrary-angle synthesis. No fault-tolerant speedup or industrial quantum advantage is established.",
        },
        "cases": records,
    }
    _write_json(destination / "manifest.json", manifest)
    print(f"Wrote {destination / 'manifest.json'}", flush=True)


if __name__ == "__main__":
    main()
