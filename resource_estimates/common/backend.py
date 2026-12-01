"""Two trapped-ion supply policies for the same explicit algorithm program.

The finite optical-source model counts every executed preparation attempt.
The adapter uses native local rotations/MS gates and the verified cat
consumer remotely.
"""

from __future__ import annotations

import heapq
import math
from collections import Counter
from dataclasses import replace
from functools import lru_cache

from .model import (
    IonProfile,
    Schedule,
)
from .model import (
    Rotation as TimedRotation,
)


class NativeSchedule(Schedule):
    def consume(self, rotation):
        support = rotation.support()
        if not support:
            # Only a whole-program scalar is free here; controlled scalar
            # phases have already become actual Z rotations in the IR.
            self.requests += 1
            self.work["whole_program_scalar_terms"] += 1
            return
        if rotation.edges(self.p.modules):
            return super().consume(rotation)
        self.requests += 1
        p = self.p
        width = len(support)
        if width == 1:
            self.work["native_single_ion_rotations"] += 1
            self.idle(p.one_ns)
        elif width == 2:
            basis_sites = sum(rotation.word[q] != "Z" for q in support)
            self.work["native_two_ion_ZZ_rotations"] += 1
            self.work["local_basis_Cliffords"] += 2 * basis_sites
            self.idle(p.zz_ns + (2 * p.one_ns if basis_sites else 0))
        else:
            self.work["native_collective_MS_gates"] += 2
            self.work["native_single_ion_rotations"] += 1
            self.work["local_basis_Cliffords"] += 2 * width
            # Declared collective-gate duration, not a weight-independent
            # physical error claim or a qualified logical MS implementation.
            self.idle(2 * p.zz_ns + 3 * p.one_ns)


def active_bits(circuit):
    return tuple(sorted({q for r in circuit.rotations for q, p in enumerate(r.word) if p != "I"}))


def layout(circuit, *, groups=None, required_bits=()):
    active = tuple(sorted(set(active_bits(circuit)) | set(required_bits)))
    # The modular scenario has up to four contiguous application registers.
    # Four modes/module is a stated scenario, not a claim that a small
    # prototype cannot fit on a larger physical chain.
    capacity = max(4, math.ceil(len(active) / 4))
    if groups:
        if len(groups) > 4:
            raise ValueError("At most four application modules supported")
        flat = [q for group in groups for q in group]
        if len(flat) != len(set(flat)) or not set(active) <= set(flat):
            raise ValueError("Module groups must cover every active wire exactly once")
        capacity = max(map(len, groups))
        wire_map = {
            q: module * capacity + index
            for module, group in enumerate(groups)
            for index, q in enumerate(group)
        }
    else:
        wire_map = {q: i for i, q in enumerate(active)}
    width = 4 * capacity

    @lru_cache(maxsize=None)
    def map_word(word):
        result = ["I"] * width
        for q, p in enumerate(word):
            if p != "I":
                result[wire_map[q]] = p
        return "".join(result)

    words = [map_word(r.word) for r in circuit.rotations if r.theta != 0]
    used_edges = sorted({edge for word in set(words) for edge in TimedRotation(word).edges(4)})
    max_weight = max((sum(p != "I" for p in word) for word in words), default=0)
    return {
        "active_bits": active,
        "word_width": width,
        "modes_per_module": capacity,
        "used_edges": used_edges,
        "maximum_pauli_weight": max_weight,
        "words": words,
        "source_rotations": len(words),
        "module_groups": groups,
    }


def run_attempt(circuit, profile, seed, *, factory, groups=None, required_bits=()):
    if profile.modules != 4:
        raise ValueError("This interface adapter requires four available modules")
    plan = layout(circuit, groups=groups, required_bits=required_bits)
    schedule = NativeSchedule(profile, 4 if factory else 1, seed, buffered=factory)
    enabled = set(plan["used_edges"])
    if factory:
        # Cancel unneeded ports at t=0, before any reset or optical attempt
        # executes. Static compile-time support determines which links exist.
        schedule.enabled = enabled
        schedule.events = [event for event in schedule.events if event[2] in enabled]
        heapq.heapify(schedule.events)
        for edge in range(profile.modules - 1):
            if edge not in enabled:
                schedule.tasks[edge] = None
    schedule.idle(profile.reset_ns)
    schedule.work["algorithm_input_reset_channels"] += len(plan["active_bits"])
    remote = bool(enabled)
    cat_ports = max(plan["maximum_pauli_weight"] + 1, 2 * len(enabled)) if remote else 0
    schedule.work["helper_initial_reset_channels"] += 2 * cat_ports
    timed = {word: TimedRotation(word) for word in set(plan["words"])}
    for word in plan["words"]:
        schedule.consume(timed[word])
    # There are no future consumers after the last coherent operation.
    # Cancel source jobs at this boundary, charging their executed prefixes.
    source_cutoff_seconds = schedule.time / 1e9
    schedule.work["final_algorithm_readout_channels"] += len(plan["active_bits"])
    # The virtual padding only locates modules. It is not an allocated ion,
    # and receives no dynamical-decoupling pulses in the executed program.
    for key in ("live_data_wait_DD_pi_pulses", "live_data_DD_compensations"):
        raw = schedule.work.get(key, 0)
        assert raw % plan["word_width"] == 0
        schedule.work[key] = raw // plan["word_width"] * len(plan["active_bits"])
    result = schedule.finish(plan["word_width"], allocated_capacity=4)
    result["seconds"] += profile.readout_ns / 1e9
    result["local_and_assembly_seconds"] += profile.readout_ns / 1e9
    result["source_stop_after_last_coherent_operation_seconds"] = source_cutoff_seconds
    space = {
        "active_data_and_algorithm_ancillas": len(plan["active_bits"]),
        "source_Ca_memory": 8 * len(enabled),
        "optical_Sr_network": 2 * len(enabled),
        "cat_Ca_workspace": cat_ports,
        "dedicated_Sr_readout_ports": cat_ports,
    }
    resident = sum(space.values())
    result["space_ledger"] = space
    result["resident_physical_interface_ions"] = resident
    result["resident_ion_seconds"] = resident * result["seconds"]
    result["nonidentity_rotation_gates"] = result["rotations"] - schedule.work.get(
        "whole_program_scalar_terms", 0
    )
    result["online_data_and_consumer_work"] = {
        key: value
        for key, value in result["executed_work_all_attempts"].items()
        if key.startswith(
            (
                "online_",
                "native_",
                "local_basis_",
                "live_data_",
                "algorithm_",
                "final_",
                "graph_fusion_",
                "fusion_readout_",
            )
        )
        or key
        in (
            "source_conditional_X",
            "resource_DD_frame_compensations",
            "dedicated_Sr_readout_resets",
        )
    }
    result["layout"] = {key: value for key, value in plan.items() if key != "words"}
    result["preparation_and_delivery_wait_seconds"] = result["live_data_source_wait_seconds"]
    result["scope"] = (
        "Complete finite attempt from empty inventory. Source/measurement/correction work is counted; ion counts are physical-interface allocations, excluding Tesseract encoding, logical resource qualification and arbitrary-angle synthesis."
    )
    return result


def run_workload(case, *, seed=20261115, profile=None):
    profile = replace(IonProfile(), modules=4) if profile is None else profile
    result = {}
    for name, factory in (("on_demand", False), ("graph_factory", True)):
        totals, work, batches = Counter(), Counter(), []
        for index, batch in enumerate(case["batches"]):
            if batch.get("initial_basis", 0) != 0:
                raise ValueError("Compile known-input X gates explicitly before resource counting")
            repetitions = int(batch.get("repeats", 1))
            success = float(batch.get("success_probability", 1))
            if repetitions < 1 or not 0 < success <= 1:
                raise ValueError(
                    "Positive finite result count and justified success probability required"
                )
            expected_attempts = repetitions / success
            row = run_attempt(
                batch["circuit"],
                profile,
                seed + index * 32452843,
                factory=factory,
                groups=case.get("module_groups"),
                required_bits=case.get("required_bits", ()),
            )
            for metric in (
                "seconds",
                "resident_ion_seconds",
                "live_data_source_wait_seconds",
                "local_and_assembly_seconds",
            ):
                totals[metric] += expected_attempts * row[metric]
            for key, count in row["executed_work_all_attempts"].items():
                work[key] += expected_attempts * count
            batches.append(
                {
                    "label": batch.get("label", str(index)),
                    "requested_results_or_shots": repetitions,
                    "ideal_terminal_success_probability": success,
                    "expected_complete_attempts_including_rejects": expected_attempts,
                    "seconds_per_accepted_result": row["seconds"] / success,
                    "mean_executed_work_per_accepted_result": {
                        key: count / success
                        for key, count in row["executed_work_all_attempts"].items()
                    },
                    "attempt": row,
                }
            )
        basis = case.get("common_readout_basis_operations", {})
        basis_seconds = sum(basis.values()) * profile.one_ns / 1e9
        totals["seconds"] += basis_seconds
        totals["local_and_assembly_seconds"] += basis_seconds
        for gate, count in basis.items():
            work["terminal_readout_basis_" + gate] += count
        allocated = max(row["attempt"]["resident_physical_interface_ions"] for row in batches)
        totals["resident_ion_seconds"] = allocated * totals["seconds"]
        result[name] = {
            **totals,
            "resident_physical_interface_ions": allocated,
            "terminal_basis_serial_seconds": basis_seconds,
            "mean_executed_work_including_all_rejects": dict(sorted(work.items())),
            "batches": batches,
            "result_contract": case.get(
                "result_contract",
                "One complete declared quantum workload, including the specified measurements/training evaluations.",
            ),
        }
    direct, factory = result["on_demand"]["seconds"], result["graph_factory"]["seconds"]
    result["fractional_quantum_execution_time_saving"] = 1 - factory / direct
    result["speedup"] = direct / factory
    return result
