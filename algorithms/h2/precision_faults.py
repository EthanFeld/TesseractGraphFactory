"""Exact Pauli fault responses for a complete postselected native relay.

Single-fault certification and exact zero/one/two-location probabilities are
separate from all-orders simulation. No independent-error approximation to a
depolarizing channel is used: alternatives at one location are exclusive.
"""

from collections import defaultdict

import numpy as np
import stim

from algorithms.h2.quantum_relay import css_corrections
from src.graph_factory.lean_factory import channel_signature


def catalog(protocol):
    if protocol.config.get("readin", "zero") != "zero":
        raise ValueError("This certificate requires strict syndrome postselection")
    circuit = protocol.circuit
    count = circuit.num_measurements
    record = [1 << i for i in range(count)]
    basis = [[0, 0] for _ in range(circuit.num_qubits)]
    events, locations = [], []

    def add(probability, alternatives, instruction, qubits):
        if not probability:
            return
        location = len(locations)
        locations.append(dict(probability=probability, instruction=instruction, qubits=qubits))
        for fault, response in alternatives:
            events.append(dict(location=location, fault=fault, response=response,
                               probability=probability / len(alternatives), instruction=instruction,
                               qubits=qubits))

    def effect(qs, pauli):
        value = 0
        for q, v in zip(qs, pauli, strict=True):
            if v in (1, 2):
                value ^= basis[q][0]
            if v in (2, 3):
                value ^= basis[q][1]
        return value

    for index in reversed(range(len(circuit))):
        inst = circuit[index]
        name, targets, args = inst.name, inst.targets_copy(), inst.gate_args_copy()
        qs = [t.value for t in targets]
        if name == "DEPOLARIZE1":
            for q in qs:
                add(args[0], [(v, effect([q], [v])) for v in (1, 2, 3)], index, [q])
        elif name == "DEPOLARIZE2":
            for j in range(0, len(qs), 2):
                pair = qs[j:j + 2]
                add(args[0], [(4 * a + b, effect(pair, [a, b]))
                              for a in range(4) for b in range(4) if a or b], index, pair)
        elif name in ("X_ERROR", "Y_ERROR", "Z_ERROR"):
            pauli = {"X_ERROR": 1, "Y_ERROR": 2, "Z_ERROR": 3}[name]
            for q in qs:
                add(args[0], [(pauli, effect([q], [pauli]))], index, [q])
        elif name == "R":
            for q in qs:
                basis[q] = [0, 0]
        elif name == "M":
            for q in reversed(qs):
                count -= 1
                if args and args[0]:
                    add(args[0], [("report", record[count])], index, [q])
                basis[q][0] ^= record[count]
        elif name == "MPP":
            groups, group = [], []
            for j, target in enumerate(targets):
                if target.is_combiner:
                    continue
                if group and not targets[j - 1].is_combiner:
                    groups.append(group)
                    group = []
                group.append(target)
            if group:
                groups.append(group)
            for group in reversed(groups):
                count -= 1
                for target in group:
                    if target.is_y_target or target.is_z_target:
                        basis[target.value][0] ^= record[count]
                    if target.is_x_target or target.is_y_target:
                        basis[target.value][1] ^= record[count]
        elif name == "TICK":
            continue
        elif name in ("CX", "CZ") and any(t.is_measurement_record_target for t in targets):
            for j in reversed(range(0, len(targets), 2)):
                control, target = targets[j:j + 2]
                if not control.is_measurement_record_target or not target.is_qubit_target:
                    raise ValueError("Unsupported feedback direction")
                record[count + control.value] ^= basis[target.value][0 if name == "CX" else 1]
        else:
            tableau = stim.Tableau.from_named_gate(name)
            width = len(tableau)
            for start in reversed(range(0, len(qs), width)):
                group = qs[start:start + width]
                old = [effect(group, tableau.x_output(j)) for j in range(width)]
                oldz = [effect(group, tableau.z_output(j)) for j in range(width)]
                for j, q in enumerate(group):
                    basis[q] = [old[j], oldz[j]]
    if count:
        raise ValueError("Measurement bookkeeping mismatch")
    detectors = getattr(protocol, "detector_masks", None)
    if detectors is None:
        detectors = []
        for stage in protocol.stages[:protocol.offline_stages]:
            mask = sum(1 << j for j in range(stage["start"], stage["stop"]))
            if stage["guard"]:
                detectors += [1 << stage["start"], mask ^ (1 << stage["start"])]
            elif stage["parity"]:
                detectors.append(mask)
            else:
                detectors += [1 << j for j in range(stage["start"], stage["stop"])]
        stage = protocol.readin_stage
        from src.graph_factory.block_consumer import x_checks
        for offset in (0, 16):
            for check in x_checks():
                detectors.append(sum(1 << (stage["start"] + offset + q) for q in range(16) if check >> q & 1))
        for stage in protocol.stages[protocol.offline_stages + 1:]:
            detectors += [1 << j for j in range(stage["start"], stage["stop"])]
    for event in events:
        response = event["response"]
        event["detector"] = sum(((response & mask).bit_count() & 1) << j for j, mask in enumerate(detectors))
        event["observable"] = (response >> protocol.diagnostic_start) & ((1 << 18) - 1)
        event["stage"] = next((s["name"] for s in protocol.stages
                               if s["instruction_start"] <= event["instruction"] < s["instruction_stop"]), "link")
    return dict(events=events, locations=locations, detector_masks=detectors,
                allowed=sorted({channel_signature(e) for e in css_corrections().values()}))


def analyze(protocol):
    data = catalog(protocol)
    events, locations = data["events"], data["locations"]
    allowed = np.zeros(1 << 18, bool)
    allowed[data["allowed"]] = True
    single_bad = [e for e in events if not e["detector"] and not allowed[e["observable"]]]
    grouped = defaultdict(list)
    for event in events:
        grouped[event["detector"]].append(event)
    zero = float(np.prod([1 - p["probability"] for p in locations]))
    bad_sum, malignant = 0., 0
    witnesses = []
    for group in grouped.values():
        obs = np.array([e["observable"] for e in group], np.uint32)
        loc = np.array([e["location"] for e in group], np.uint32)
        odds = np.array([e["probability"] / (1 - locations[e["location"]]["probability"]) for e in group])
        for i, event in enumerate(group):
            bad = ~allowed[obs[i + 1:] ^ obs[i]] & (loc[i + 1:] != loc[i])
            malignant += int(bad.sum())
            bad_sum += odds[i] * odds[i + 1:][bad].sum()
            if bad.any() and len(witnesses) < 8:
                j = i + 1 + int(np.flatnonzero(bad)[0])
                witnesses.append(dict(first=event, second=group[j]))
    return dict(single_faults=len(events), single_fault_accepted_bad=len(single_bad),
                locations=len(locations), zero_fault_probability=zero,
                malignant_two_location_pairs=malignant,
                exact_two_fault_bad_probability=float(zero * bad_sum),
                exact_single_fault_bad_probability=float(zero * sum(
                    e["probability"] / (1 - locations[e["location"]]["probability"])
                    for e in single_bad)),
                single_bad=single_bad[:8], witnesses=witnesses,
                scope="exact contributions from exactly two faulty locations; not an all-orders bound")


def replay(protocol, events, seed=124829):
    """Independent forward tableau/sampler replay of chosen physical faults."""
    chosen = defaultdict(list)
    for event in events:
        chosen[event["instruction"]].append(event)
    circuit = stim.Circuit()
    for index, inst in enumerate(protocol.circuit):
        name, targets, args = inst.name, inst.targets_copy(), inst.gate_args_copy()
        faults = chosen.get(index, [])
        if name in ("DEPOLARIZE1", "DEPOLARIZE2", "X_ERROR", "Y_ERROR", "Z_ERROR"):
            for event in faults:
                fault = event["fault"]
                paulis = (fault // 4, fault % 4) if name == "DEPOLARIZE2" else (fault,)
                for q, value in zip(event["qubits"], paulis, strict=True):
                    if value:
                        circuit.append(("X_ERROR", "Y_ERROR", "Z_ERROR")[value - 1], [q], 1)
        elif name == "M":
            for target in targets:
                flip = any(event["qubits"] == [target.value] for event in faults)
                circuit.append("M", [target], int(flip))
        else:
            circuit.append(name, targets, args)
    sample = circuit.compile_sampler(seed=seed).sample(1)[0]
    specification = catalog(protocol)
    packed = sum(int(v) << j for j, v in enumerate(sample))
    detector = sum(((packed & mask).bit_count() & 1) << j
                   for j, mask in enumerate(specification["detector_masks"]))
    observable = (packed >> protocol.diagnostic_start) & ((1 << 18) - 1)
    expected_detector, expected_observable = 0, 0
    for event in events:
        expected_detector ^= event["detector"]
        expected_observable ^= event["observable"]
    if detector != expected_detector or observable != expected_observable:
        raise ValueError("Reverse fault response disagrees with forward physical replay")
    return dict(accepted=detector == 0,
                logical_bad=observable not in specification["allowed"],
                detector=detector, observable=observable, matched=True)
