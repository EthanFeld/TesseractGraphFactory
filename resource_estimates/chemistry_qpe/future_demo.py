"""Finite, accuracy-budgeted LiH QPE with reproducible trapped-ion schedules.

One complete controlled-U window is scheduled from empty resource inventory.
Windows preserve the live 12-qubit molecule and recycled phase ancilla. Their
explicit flush/reset boundary makes expected full-program costs additive.
"""

from __future__ import annotations

import argparse
import hashlib
import heapq
import json
import math
import statistics
from collections import Counter
from dataclasses import asdict, replace
from pathlib import Path

from resource_estimates.common.backend import NativeSchedule, layout
from resource_estimates.common.circuit import Circuit
from resource_estimates.common.model import IonProfile, Rotation
from resource_estimates.common.selected import INPUT, shared_truncation, strang_terms

from .future_accuracy import SUBDIVISIONS, TAU, build_report

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GROUPS = [[12, 0, 1, 2], [3, 4, 5], [6, 7, 8], [9, 10, 11]]


def controlled_base():
    """Literal exp[-i(H-cI)tau] Strang step, controlled on wire 12."""
    source = json.loads((INPUT / "lih-pauli-hamiltonian.json").read_text(encoding="utf-8"))
    hamiltonian, _ = shared_truncation(source)
    hamiltonian = {
        **hamiltonian,
        "terms": [term for term in hamiltonian["terms"] if term["x_mask"] or term["z_mask"]],
    }
    base = Circuit(13)
    subdivision = strang_terms(hamiltonian)
    for _ in range(SUBDIVISIONS):
        for term, factor in subdivision:
            base.pauli(
                term["pauli_q0_first"] + "I",
                2 * TAU * factor * term["coefficient_Ha"] / SUBDIVISIONS,
                "Shifted Hamiltonian Strang evolution",
            )
    return base.controlled((12,))


def run_window(circuit, profile, seed, *, factory, groups=GROUPS):
    """Execute a full oracle window; only factory ancillas reset at boundaries."""
    if profile.modules != 4:
        raise ValueError("The declared layout has four trapped-ion modules")
    plan = layout(circuit, groups=groups, required_bits=range(circuit.width))
    schedule = NativeSchedule(profile, 4 if factory else 1, seed, buffered=factory)
    enabled = set(plan["used_edges"])
    if factory:
        schedule.enabled = enabled
        schedule.events = [event for event in schedule.events if event[2] in enabled]
        heapq.heapify(schedule.events)
        for edge in range(profile.modules - 1):
            if edge not in enabled:
                schedule.tasks[edge] = None
    cat_ports = max(plan["maximum_pauli_weight"] + 1, 2 * len(enabled)) if enabled else 0
    schedule.idle(profile.reset_ns)
    schedule.work["helper_initial_reset_channels"] += 2 * cat_ports
    reset_dd_ticks = profile.reset_ns // profile.dd_ns
    schedule.work["live_data_window_init_DD_pi_pulses"] += circuit.width * reset_dd_ticks
    if reset_dd_ticks % 2:
        schedule.work["live_data_window_init_DD_compensations"] += circuit.width
        schedule.idle(profile.one_ns)
    timed = {word: Rotation(word) for word in set(plan["words"])}
    for word in plan["words"]:
        schedule.consume(timed[word])
    for key in ("live_data_wait_DD_pi_pulses", "live_data_DD_compensations"):
        raw = schedule.work.get(key, 0)
        assert raw % plan["word_width"] == 0
        schedule.work[key] = raw // plan["word_width"] * circuit.width
    result = schedule.finish(plan["word_width"], allocated_capacity=4)
    space = {
        "active_data_and_algorithm_ancillas": circuit.width,
        "source_Ca_memory": 8 * len(enabled),
        "optical_Sr_network": 2 * len(enabled),
        "cat_Ca_workspace": cat_ports,
        "dedicated_Sr_readout_ports": cat_ports,
    }
    work = result["executed_work_all_attempts"]
    # Source jobs have stopped: finish() charged their executed prefixes.
    # Reset the source/workspace register before the next independent window.
    # The molecule and phase ancilla remain live throughout this barrier.
    work["factory_window_flush_reset_channels"] = sum(space.values()) - circuit.width
    work["factory_window_flushes"] = 1
    flush_ns = profile.reset_ns + (profile.one_ns if reset_dd_ticks % 2 else 0)
    result["seconds"] += flush_ns / 1e9
    result["local_and_assembly_seconds"] += flush_ns / 1e9
    work["live_data_flush_DD_pi_pulses"] = circuit.width * (profile.reset_ns // profile.dd_ns)
    if reset_dd_ticks % 2:
        work["live_data_flush_DD_compensations"] = circuit.width
    result["factory_flush_seconds"] = flush_ns / 1e9
    result["space_ledger"] = space
    result["resident_physical_interface_ions"] = sum(space.values())
    result["resident_ion_seconds"] = sum(space.values()) * result["seconds"]
    result["layout"] = {key: value for key, value in plan.items() if key != "words"}
    result["online_data_and_consumer_work"] = {
        key: value
        for key, value in work.items()
        if key.startswith(("online_", "native_", "local_basis_", "live_data_", "graph_fusion_"))
        or key in ("source_conditional_X", "resource_DD_frame_compensations")
    }
    result["live_algorithm_state_resets"] = 0
    result["algorithm_terminal_measurements"] = 0
    result["window_semantics"] = (
        "One complete controlled U; factory inventory flushed; live input preserved."
    )
    return result


def protocol_overhead(profile, phase_bits, feedback_probabilities, resource_ions):
    """Per complete QPE shot: preparation, real feedback branches and readout."""
    probabilities = tuple(feedback_probabilities)
    if len(probabilities) != phase_bits or any(not 0 <= p <= 1 for p in probabilities):
        raise ValueError("One justified adaptive-Rz branch probability per phase round required")
    feedback_updates = sum(probabilities)
    # Each H is compiled into two priced single-ion rotations. Only the
    # nonzero accumulated feedback angle executes an Rz/frame update.
    work = {
        "molecule_initial_reset_channels": 12,
        "HF_input_X_rotations": 4,
        "phase_ancilla_reset_channels": phase_bits,
        "phase_H_single_ion_rotations": 4 * phase_bits,
        "executed_adaptive_Rz_updates": feedback_updates,
        "phase_readout_channels": phase_bits,
        "classical_feedback_rounds": phase_bits,
        "final_molecule_discard_reset_channels": 12,
    }
    # Molecule initialization and the first phase-ancilla reset overlap.
    # There are m phase-reset clocks plus one final molecule-discard clock.
    seconds = (
        (phase_bits + 1) * profile.reset_ns
        + (4 + 4 * phase_bits) * profile.one_ns
        + phase_bits * (profile.readout_ns + profile.feedback_ns)
        + feedback_updates * (profile.one_ns + profile.feedback_ns)
    ) / 1e9
    return {
        "seconds": seconds,
        "resident_ion_seconds": seconds * resource_ions,
        "executed_work": work,
        "feedback_branch_probabilities": list(probabilities),
    }


def _ratio_summary(pairs, *, saving):
    first = [row[0] for row in pairs]
    second = [row[1] for row in pairs]
    ratio = statistics.mean(second) / statistics.mean(first)
    estimate = 1 - ratio if saving else ratio - 1
    count = len(pairs)
    deleted = []
    for index in range(count):
        relative = (sum(second) - second[index]) / (sum(first) - first[index])
        deleted.append(1 - relative if saving else relative - 1)
    center = statistics.mean(deleted)
    standard_error = math.sqrt((count - 1) / count * sum((x - center) ** 2 for x in deleted))
    return {
        "ratio_of_means": estimate,
        "paired_jackknife_MC_standard_error": standard_error,
        "approximate_MC95_interval": [
            estimate - 1.96 * standard_error,
            estimate + 1.96 * standard_error,
        ],
    }


def profiles():
    base = replace(IonProfile(), modules=4)
    result = {"declared_ion_interface": base}
    for factor in (0.25, 4, 16, 64):
        result[f"herald_{factor:g}x"] = replace(
            base, success_probability=base.success_probability * factor
        )
    for ttl_ms in (100, 10000):
        result[f"storage_{ttl_ms}ms"] = replace(base, ttl_ns=ttl_ms * 1_000_000)
    service_clocks = (
        "cool_ns",
        "reset_ns",
        "cnot_ns",
        "zz_ns",
        "one_ns",
        "readout_ns",
        "feedback_ns",
        "move_cool_ns",
    )
    target = {clock: getattr(base, clock) // 10 for clock in service_clocks}
    result["future_service_clock_target"] = replace(
        base, **target, success_probability=base.success_probability * 16
    )
    return result


def schedule_profile(circuit, accuracy, profile, seeds):
    canonical = accuracy["canonical_configuration"]
    bits = canonical["phase_bits"]
    shots = canonical["minimum_odd_repetitions_at_most_999"]
    calls = canonical["total_controlled_U_calls"]
    branch_probabilities = [
        row["probability_nonzero_adaptive_Rz"] for row in canonical["recycled_ancilla_feedback"]
    ]
    trials = []
    for seed in seeds:
        trial = {}
        for route, factory in (("on_demand", False), ("graph_factory", True)):
            window = run_window(circuit, profile, seed, factory=factory)
            overhead = protocol_overhead(
                profile, bits, branch_probabilities, window["resident_physical_interface_ions"]
            )
            trial[route] = {
                "window": window,
                "complete_program_seconds": calls * window["seconds"] + shots * overhead["seconds"],
                "complete_program_optical_attempts": calls
                * window["executed_work_all_attempts"]["optical_attempts"],
                "QPE_overhead_per_shot": overhead,
            }
        trials.append(trial)
    result = {"profile": asdict(profile), "complete_window_trials": trials}
    for route in ("on_demand", "graph_factory"):
        rows = [trial[route] for trial in trials]
        windows = [row["window"] for row in rows]
        work = Counter()
        online = Counter()
        for row in rows:
            for key, count in row["window"]["executed_work_all_attempts"].items():
                work[key] += calls * count / len(rows)
            for key, count in row["window"]["online_data_and_consumer_work"].items():
                online[key] += calls * count / len(rows)
        for key, count in rows[0]["QPE_overhead_per_shot"]["executed_work"].items():
            work[key] += shots * count
            online[key] += shots * count
        seconds = statistics.mean(row["complete_program_seconds"] for row in rows)
        ions = windows[0]["resident_physical_interface_ions"]
        result[route] = {
            "expected_complete_program_seconds": seconds,
            "expected_complete_program_days": seconds / 86400,
            "expected_live_data_source_wait_seconds": calls
            * statistics.mean(window["live_data_source_wait_seconds"] for window in windows),
            "local_and_assembly_floor_seconds": calls
            * statistics.mean(window["local_and_assembly_seconds"] for window in windows)
            + shots * rows[0]["QPE_overhead_per_shot"]["seconds"],
            "expected_total_executed_work": dict(sorted(work.items())),
            "expected_online_data_and_consumer_work": dict(sorted(online.items())),
            "resident_physical_interface_ions": ions,
            "space_ledger": windows[0]["space_ledger"],
            "resident_ion_seconds": ions * seconds,
            "complete_QPE_shots": shots,
            "controlled_U_calls": calls,
            "algorithm_postselection": False,
            "window_MC_standard_error_seconds": statistics.stdev(w["seconds"] for w in windows)
            / math.sqrt(len(windows)),
        }
        useful_probability = canonical.get("success_lower_bound_with_allocated_nonideal_budget")
        if useful_probability:
            result[route]["correct_output_normalized_quantum_seconds_upper_bound"] = (
                seconds / useful_probability
            )
    result["quantum_time_saving"] = _ratio_summary(
        [
            (
                trial["on_demand"]["complete_program_seconds"],
                trial["graph_factory"]["complete_program_seconds"],
            )
            for trial in trials
        ],
        saving=True,
    )
    result["optical_work_increase"] = _ratio_summary(
        [
            (
                trial["on_demand"]["complete_program_optical_attempts"],
                trial["graph_factory"]["complete_program_optical_attempts"],
            )
            for trial in trials
        ],
        saving=False,
    )
    return result


def _fingerprint(circuit):
    digest = hashlib.sha256()
    for rotation in circuit.rotations:
        digest.update(f"{rotation.word}\0{rotation.theta.hex()}\0{rotation.stage}\n".encode())
    return digest.hexdigest()


def _source_hashes():
    sources = [HERE / "future_demo.py", HERE / "future_accuracy.py"]
    sources += [
        ROOT / "resource_estimates/common" / name
        for name in ("backend.py", "model.py", "circuit.py", "selected.py")
    ]
    sources += [
        INPUT / name
        for name in ("lih-pauli-hamiltonian.json", "lih-hamiltonian.npz", "lih-qpe-program-v1.json")
    ]
    return {
        path.relative_to(ROOT).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sources
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path, help="New evidence directory")
    parser.add_argument("--trials", type=int, default=32)
    arguments = parser.parse_args()
    if arguments.trials < 4:
        parser.error("At least four complete paired oracle-window trials required")
    output = arguments.output.resolve()
    if output.exists():
        parser.error("Choose a new output directory")
    source_hashes = _source_hashes()
    accuracy = build_report()
    circuit = controlled_base()
    output.mkdir(parents=True)

    def write(name, value):
        with (output / name).open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(value, stream, indent=2, allow_nan=False)
            stream.write("\n")

    write("accuracy.json", accuracy)
    write(
        "controlled-U.json",
        {
            "width": circuit.width,
            "phase_control": 12,
            "module_groups": GROUPS,
            "instruction_sha256": _fingerprint(circuit),
            "rotations": [asdict(rotation) for rotation in circuit.rotations],
            "loop_semantics": "For each complete QPE shot, powers 2^14 through 1 repeat this exact controlled-U body. Factory state flushes after every invocation; the live molecule and phase ancilla do not reset between invocations.",
        },
    )
    seeds = [20261116 + index * 49999 for index in range(arguments.trials)]
    results = {}
    for name, profile in profiles().items():
        results[name] = schedule_profile(circuit, accuracy, profile, seeds)
        print(
            name,
            results[name]["graph_factory"]["expected_complete_program_days"],
            results[name]["quantum_time_saving"]["ratio_of_means"],
            flush=True,
        )
    calls = accuracy["canonical_configuration"]["total_controlled_U_calls"]
    rotations = calls * len(circuit.rotations)
    bits = accuracy["canonical_configuration"]["phase_bits"]
    shots = accuracy["canonical_configuration"]["minimum_odd_repetitions_at_most_999"]
    synthesis_rotations = rotations + shots * (4 + 4 * bits + bits - 1)
    if _source_hashes() != source_hashes:
        raise ValueError("Sources changed during estimation; no complete schedule was written")
    write(
        "schedule.json",
        {
            "schema": "finite-chemical-accuracy-qpe-window-schedules-v1",
            "seeds": seeds,
            "complete_controlled_U_rotations": len(circuit.rotations),
            "complete_program_controlled_U_calls": calls,
            "complete_program_controlled_Pauli_rotations": rotations,
            "program_output": "Median of five complete 15-bit spectral samples, decoded with the fixed identity offset.",
            "complete_run_postselection": "None. Every one of the five terminal outcomes participates in the median.",
            "expectation_method": "Exact finite oracle invocation counts times the mean cost of complete, independently cold-started oracle windows, plus full QPE preparation, executed adaptive feedback, readout and discard. Every source failure, transfer rejection, expiry, unused resource, executed correction and in-flight prefix is charged.",
            "uncertainty": "Paired jackknife Monte Carlo error of the estimated expectation at each fixed input profile. Source/gate parameter uncertainty is assessed by the separate profile sweep.",
            "accuracy_service_requirements": {
                "whole_experiment_nonideal_failure_budget": 0.005,
                "arbitrary_input_rotation_channel_failure_budget": 0.0025,
                "algorithm_rotation_channel_count_upper_bound": synthesis_rotations,
                "required_error_per_algorithm_rotation_channel": 0.0025 / synthesis_rotations,
                "whole_experiment_logical_memory_failure_budget": 0.001,
                "whole_experiment_synthesis_channel_distance_budget": 0.001,
                "synthesis_rotation_count_upper_bound_for_error_allocation": synthesis_rotations,
                "required_synthesis_channel_distance_per_rotation": 0.001 / synthesis_rotations,
                "whole_experiment_preparation_reset_readout_failure_budget": 0.0005,
                "meaning": "Sufficient future logical-service targets, combined by a union/diamond-distance bound. Resource purity, arbitrary-input gate error, consumed-CCZ error and measured computation error retain separate qualification measurements. These are required rates, not assigned device fidelities.",
            },
            "space_scope": "Physical-interface allocation under the declared ideal-service clocks. Tesseract encoding, logical resource qualification and angle-synthesis implementation require a backend mapping; the 13 logical algorithm wires and physical-interface ion allocation are reported separately.",
            "classical_postprocessing": "Five decoded energies and a classical median; common host processing time is additional to quantum execution time.",
            "source_sha256": source_hashes,
            "results": results,
        },
    )
    write(
        "manifest.json",
        {
            "source_sha256": source_hashes,
            "sha256": {
                name: hashlib.sha256((output / name).read_bytes()).hexdigest()
                for name in ("accuracy.json", "controlled-U.json", "schedule.json")
            },
        },
    )


if __name__ == "__main__":
    main()
