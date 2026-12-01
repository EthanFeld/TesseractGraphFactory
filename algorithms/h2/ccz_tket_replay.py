"""Offline replay of the serialized TKET circuit.

This executes the serialized classical operations and the supplied Wasm binary,
not the authored controller. Physical measurement journals supply Born/readout
samples. Every executed quantum operation must be a linear extension of the
reference physical trace: order on every wire and the identity of shared
two-qubit operations are retained; operations on disjoint wires may commute.
This validates serialization against physical replays, not a provider runtime.
"""

import hashlib
import math
from collections import Counter, defaultdict, deque
from pathlib import Path

import wasmtime

from algorithms.h2.ccz_pilot import json_file


def _unit(value):
    if not isinstance(value, (list, tuple)) or len(value) != 2:
        raise ValueError("Malformed serialized unit")
    name, index = value
    if not isinstance(name, str) or not isinstance(index, (list, tuple)) or len(index) != 1:
        raise ValueError("Only one-dimensional named units are supported")
    if isinstance(index[0], bool) or not isinstance(index[0], int) or index[0] < 0:
        raise ValueError("Invalid unit index")
    return name, index[0]


def _integer(value):
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise ValueError("Expected a nonnegative integer")
    return value


def _i32(value):
    value &= 0xFFFFFFFF
    return value if value < 0x80000000 else value - 0x100000000


def _same_angles(kind, actual, expected):
    if len(actual) != len(expected):
        return False
    for j, (a, b) in enumerate(zip(actual, expected, strict=True)):
        period = 2 if kind == "PhasedX" and j == 1 else 4
        difference = (a - b + period / 2) % period - period / 2
        if not math.isclose(difference, 0, abs_tol=1e-11):
            return False
    return True


class TketJournalReplay:
    """Validate exact TKET JSON against a complete physical measurement journal.

    Unsupported operations, hidden wire permutations and missing output columns
    fail closed. Each validate call instantiates fresh independent Wasm state.
    """

    QUANTUM = {
        "Reset": (1, 0),
        "Measure": (1, 0),
        "Rz": (1, 1),
        "PhasedX": (1, 2),
        "ZZPhase": (2, 1),
        "Barrier": (None, 0),
    }

    def __init__(self, program_folder, payload, *, journal=None, wasm_path=None):
        self.folder = Path(program_folder)
        self.payload = json_file(payload) if isinstance(payload, (str, Path)) else payload
        if journal is None:
            raise ValueError("A complete graph measurement journal is required")
        self.journal = journal
        self.engine = self.journal.engine
        self.module = self.journal.module
        self.required = self.journal.required
        self.controller = self.journal.controller
        self.bits = {_unit(b) for b in self.payload["bits"]}
        self.qubits = {_unit(q) for q in self.payload["qubits"]}
        if len(self.bits) != len(self.payload["bits"]) or len(self.qubits) != len(
            self.payload["qubits"]
        ):
            raise ValueError("Duplicate serialized wires")
        if self.bits & self.qubits or any(q[0] != "q" for q in self.qubits):
            raise ValueError("Unexpected quantum wire mapping")
        if self.payload.get("created_qubits") or self.payload.get("discarded_qubits"):
            raise ValueError("Hidden quantum allocation/discard is unsupported")
        for source, dest in self.payload.get("implicit_permutation", []):
            if source != dest:
                raise ValueError("Nonidentity implicit wire permutation")
        if self.payload.get("number_of_ws") != 1:
            raise ValueError("Expected exactly one ordered Wasm state wire")
        for name, width in self.required.items():
            if not {(name, j) for j in range(width)} <= self.bits:
                raise ValueError(f"Missing required output bits: {name}")
        # TKET's UID is a digest of its normalized Wasm representation, not the
        # raw-file SHA256. Use its actual local file handler to bind both.
        from pytket.wasm import WasmFileHandler

        self.wasm_uid = str(WasmFileHandler(str(wasm_path or self.folder / "wasm/decoder.wasm")))
        self.commands = []
        for command in self.payload["commands"]:
            op, args = command["op"], tuple(_unit(a) for a in command["args"])
            self._check(op, args)
            self.commands.append((op, args))

    def _check(self, op, args):
        kind = op["type"]
        if kind == "Conditional":
            conditional = op["conditional"]
            width = _integer(conditional["width"])
            value = _integer(conditional["value"])
            if not width or len(args) < width or value >= 1 << width:
                raise ValueError("Malformed condition")
            if not set(args[:width]) <= self.bits:
                raise ValueError("Condition references unknown classical bits")
            self._check(conditional["op"], args[width:])
        elif kind == "SetBits":
            values = op["classical"]["values"]
            if len(values) != len(args) or any(type(v) is not bool for v in values):
                raise ValueError("Malformed SetBits")
            if not set(args) <= self.bits:
                raise ValueError("SetBits references unknown bits")
        elif kind == "CopyBits":
            n = _integer(op["classical"]["n_i"])
            if not n or len(args) != 2 * n or not set(args) <= self.bits:
                raise ValueError("Malformed CopyBits")
        elif kind == "WASM":
            w = op["wasm"]
            widths = w["width_i_parameter"] + w["width_o_parameter"]
            if (
                w["wasm_file_uid"] != self.wasm_uid
                or w["ww_n"] != 1
                or any(type(n) is not int or not 1 <= n <= 32 for n in widths)
                or w["n"] != sum(widths)
                or len(args) != sum(widths) + 1
                or args[-1] != ("_w", 0)
                or not set(args[:-1]) <= self.bits
            ):
                raise ValueError("Wasm binding/argument layout mismatch")
            store = wasmtime.Store(self.engine)
            function = wasmtime.Instance(store, self.module, []).exports(store).get(w["func_name"])
            if function is None or not isinstance(function, wasmtime.Func):
                raise ValueError("Missing actual Wasm function")
            signature = function.type(store)
            if (
                len(signature.params) != len(w["width_i_parameter"])
                or len(signature.results) != len(w["width_o_parameter"])
                or any(str(t) != "i32" for t in [*signature.params, *signature.results])
            ):
                raise ValueError("Wasm i32 signature mismatch")
        elif kind in self.QUANTUM:
            nq, np = self.QUANTUM[kind]
            if nq is None:
                nq = len(args)
            params = op.get("params", [])
            if (
                len(args) != nq + (kind == "Measure")
                or not set(args[:nq]) <= self.qubits
                or len(set(args[:nq])) != nq
                or len(params) != np
                or (kind == "Measure" and args[-1] not in self.bits)
            ):
                raise ValueError("Malformed native quantum operation")
            if any(not math.isfinite(float(a)) for a in params):
                raise ValueError("Nonfinite/symbolic gate parameter")
        else:
            raise ValueError(f"Unsupported actual TKET operation: {kind}")

    def _reference(self, supplied):
        """Produce the physical operation dependency graph and Wasm call trace."""
        # This also rejects corrupted/missing journal snapshots and validates
        # returned counters before they can become inputs to payload replay.
        reference_result = self.journal.validate(supplied)
        store = wasmtime.Store(self.engine)
        functions = wasmtime.Instance(store, self.module, []).exports(store)
        registers = dict.fromkeys(self.controller["registers"], 0)
        events, calls = [], []
        for index, instruction in enumerate(self.controller["instructions"]):
            guard = instruction.get("guard")
            if guard and not registers[guard]:
                continue
            kind = instruction["kind"]
            if kind == "set":
                registers[instruction["dest"]] = instruction["value"]
            elif kind == "wasm":
                inputs = [registers[a] for a in instruction["args"]]
                value = functions[instruction["name"]](store, *map(_i32, inputs))
                values = [] if value is None else [int(value) & 0xFFFFFFFF]
                calls.append((instruction["name"], inputs, values))
                dest = instruction["dest"]
                if dest:
                    registers[dest] = values[0] & ((1 << self.controller["registers"][dest]) - 1)
            elif kind == "pack_pair":
                registers[instruction["dest"]] |= (
                    registers[instruction["source"]] << instruction["shift"]
                )
            elif kind == "native":
                history = self.journal.measured.get(index)
                word = supplied[history["word_register"]] if history else 0
                for operation in instruction["operations"]:
                    event = dict(
                        kind=operation["kind"],
                        qubits=tuple(("q", q) for q in operation["qubits"]),
                        params=tuple(operation["params"]),
                        stage=instruction["name"],
                    )
                    if operation["kind"] == "Measure":
                        event["value"] = (word >> operation["bit"]) & 1
                        event["measurement_bit"] = (instruction["dest"], operation["bit"])
                    events.append(event)
                registers[instruction["dest"]] = word
            else:
                raise ValueError(f"Unsupported reference operation: {kind}")
        return events, deque(calls), reference_result

    def validate(self, supplied):
        events, expected_calls, reference_result = self._reference(supplied)
        queues = defaultdict(deque)
        for index, event in enumerate(events):
            for q in event["qubits"]:
                queues[q].append(index)
        store = wasmtime.Store(self.engine)
        functions = wasmtime.Instance(store, self.module, []).exports(store)
        bits = dict.fromkeys(self.bits, 0)
        counts = Counter()
        wasm_calls, quantum_events, measurements = 0, 0, 0

        def packed(args):
            return sum(bits[b] << j for j, b in enumerate(args))

        def execute(op, args):
            nonlocal wasm_calls, quantum_events, measurements
            kind = op["type"]
            if kind == "Conditional":
                conditional = op["conditional"]
                n = conditional["width"]
                if packed(args[:n]) == conditional["value"]:
                    execute(conditional["op"], args[n:])
            elif kind == "SetBits":
                bits.update(zip(args, map(int, op["classical"]["values"]), strict=True))
            elif kind == "CopyBits":
                n = op["classical"]["n_i"]
                # Simultaneous assignment is essential when operands overlap.
                values = [bits[a] for a in args[:n]]
                bits.update(zip(args[n:], values, strict=True))
            elif kind == "WASM":
                w, offset, inputs, outputs = op["wasm"], 0, [], []
                for n in w["width_i_parameter"]:
                    inputs.append(packed(args[offset : offset + n]))
                    offset += n
                result = functions[w["func_name"]](store, *map(_i32, inputs))
                raw_results = (
                    []
                    if result is None
                    else (result if isinstance(result, (list, tuple)) else [result])
                )
                results = [int(v) & 0xFFFFFFFF for v in raw_results]
                if not expected_calls:
                    raise ValueError("Extra serialized Wasm call")
                expected_name, expected_inputs, expected_results = expected_calls.popleft()
                if (w["func_name"], inputs, results) != (
                    expected_name,
                    expected_inputs,
                    expected_results,
                ):
                    raise ValueError(
                        f"Serialized Wasm call disagrees with physical trace: {w['func_name']}"
                    )
                for n, value in zip(w["width_o_parameter"], results, strict=True):
                    outputs.extend((args[offset + j], (value >> j) & 1) for j in range(n))
                    offset += n
                bits.update(outputs)
                wasm_calls += 1
            else:
                nq = self.QUANTUM[kind][0]
                if nq is None:
                    nq = len(args)
                qubits = args[:nq]
                if not queues[qubits[0]]:
                    raise ValueError("Extra executed serialized quantum operation")
                index = queues[qubits[0]][0]
                event = events[index]
                if (
                    event["kind"] != kind
                    or event["qubits"] != qubits
                    or any(not queues[q] or queues[q][0] != index for q in qubits)
                    or not _same_angles(
                        kind, tuple(map(float, op.get("params", []))), event["params"]
                    )
                ):
                    raise ValueError(
                        f"Serialized quantum operation/order mismatch at {event['stage']}: {kind}"
                    )
                for q in qubits:
                    queues[q].popleft()
                if kind == "Measure":
                    if args[-1] != event["measurement_bit"]:
                        raise ValueError(
                            "Serialized measurement destination disagrees with physical trace"
                        )
                    bits[args[-1]] = event["value"]
                    measurements += 1
                counts[kind] += 1
                quantum_events += 1

        for op, args in self.commands:
            execute(op, args)
        if expected_calls or any(queues.values()):
            raise ValueError("Serialized payload omitted executed physical operations/Wasm calls")
        for name, width in self.required.items():
            if packed([(name, j) for j in range(width)]) != supplied[name]:
                raise ValueError(f"Actual serialized payload output mismatch: {name}")
        actual_costs = [
            counts["PhasedX"] + counts["Rz"],
            counts["ZZPhase"],
            counts["Reset"] + counts["Measure"],
            counts["PhasedX"],
        ]
        if actual_costs != reference_result["executed_costs"]:
            raise ValueError("Actual serialized primitive counts disagree with physical trace")
        return dict(
            status="PASS_EXACT_SERIALIZED_PAYLOAD_JOURNAL_REPLAY",
            quantum_operations=quantum_events,
            measurements=measurements,
            wasm_calls=wasm_calls,
            executed_costs=actual_costs,
            primitive_counts=dict(counts),
            required_registers=len(self.required),
            provider_jobs=0,
            hqc_spent=0,
        )


def payload_sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()
