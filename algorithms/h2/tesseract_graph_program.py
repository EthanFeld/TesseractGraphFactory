"""Small literal QASM/Wasm controller for graph purification and teleportation."""

import hashlib
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
import stim
import wasmtime
from pytket import Circuit
from pytket.qasm import circuit_from_qasm_str_wasmmh
from pytket.wasm import WasmFileHandler

from algorithms.h2.noise import PROFILES, gate_probability
from algorithms.h2.tesseract_graph_factory import (
    balanced_subset,
    coupling_and_readout,
    deferred_flagged_source,
    flagged_source_stages,
    lc_operations,
    partial_graph,
    source_operations,
    specification,
)
from src.graph_factory.applications import logical_pauli
from src.graph_factory.block_consumer import x_checks
from src.graph_factory.core import lower, op, physical, published_preparation, tableau


def variants():
    a, b = specification()["colors"]
    return dict(
        direct21=dict(),
        graph_cz=dict(graph_cz=True),
        flagged41=dict(flagged=True),
        flagged41_one_round=dict(deferred_flags=True),
        partial_A=dict(checks=[balanced_subset(a)]),
        partial_AB=dict(checks=[balanced_subset(a), balanced_subset(b)]),
        targeted_AB=dict(checks=[[4, 8, 12], [5, 10, 13]]),
        merged_partial=dict(checks=[balanced_subset(a), balanced_subset(b)], merged=True),
        merged_targeted=dict(checks=[[4, 8, 12], [5, 10, 13]], merged=True),
        merged_full=dict(checks=[a, b], merged=True),
        full_A=dict(checks=[a]),
        full_B=dict(checks=[b]),
        full_AB=dict(checks=[a, b]),
        double_A=dict(checks=[a], double=True),
        double_AB=dict(checks=[a, b], double=True),
    )


@lru_cache(None)
def choi_specification():
    c = Circuit(20)
    masks = []
    for j in range(4):
        c.H(16 + j)
        mask = sum(1 << q for q, v in enumerate(logical_pauli("X", j, width=16)) if v)
        masks.append(mask)
        for q in range(16):
            if mask >> q & 1:
                c.CX(16 + j, q)
    sim = stim.TableauSimulator()
    sim.set_num_qubits(20)
    physical(published_preparation(False, logical_plus=False) + lower(c), sim)
    groups = [[], []]
    for p in sim.canonical_stabilizers():
        if all(v in (0, 1) for v in p):
            group = 0
        elif all(v in (0, 3) for v in p):
            group = 1
        else:
            raise ValueError("Encoded Choi target is not CSS")
        groups[group].append(
            dict(mask=sum(1 << q for q, v in enumerate(p) if v), sign=int(p.sign.real < 0))
        )
    if sum(map(len, groups)) != 20:
        raise ValueError("Incomplete encoded Choi target")
    return dict(groups=groups, logical_x_masks=masks)


class GraphProgram:
    def __init__(self, name, mode="resource", patterns=None, source_fault=None):
        if mode not in ("resource", "resource_dfe", "teleport"):
            raise ValueError("Unknown graph consumer")
        self.name, self.mode = name, mode
        self.source_fault = source_fault
        self.config = variants()[name]
        self.registers, self.ir, self.history = {}, [], []
        self.patterns = json.loads(json.dumps(patterns or []))
        for k, width in (
            ("resource_ready", 1),
            ("accepted", 1),
            ("coin", 1),
            ("choice", 2),
            ("frame", 4),
            ("terminal", 20 if mode == "teleport" else 16),
        ):
            self.reg(k, width)
            self.set(k, int(k == "resource_ready"))
        self.build()

    def reg(self, name, width):
        if name in self.registers and self.registers[name] != width:
            raise ValueError("Register width conflict")
        self.registers[name] = width
        return name

    def set(self, dest, value):
        self.ir.append(dict(kind="set", dest=dest, value=int(value)))

    def copy(self, source, dest):
        self.ir.append(dict(kind="copy", source=source, dest=dest))

    def const(self, value):
        if not 0 <= value <= 65535:
            raise ValueError("Graph controller constants must fit a nonnegative half-word")
        name = f"constant_{value}"
        if name not in self.registers:
            self.reg(name, max(1, value.bit_length()))
            self.set(name, value)
        return name

    def call(self, function, args, dest):
        if any(self.registers[a] > 16 for a in args):
            raise ValueError("Wide measurement words must be split before a Wasm call")
        self.ir.append(dict(kind="wasm", name=function, args=args, dest=dest))

    @staticmethod
    def guard(reg, value=1, bit=None):
        return dict(register=reg, value=value, bit=bit)

    def native(self, operations, name, guard=None, word=None):
        positions = [o["bit"] for o in operations if o["kind"] == "Measure"]
        if positions:
            word = word or f"word_{len(self.history)}"
            self.reg(word, max(positions) + 1)
            self.set(word, 0)
            executed = self.reg(f"observed_{len(self.history)}", 1)
            self.set(executed, 0)
        self.ir.append(
            dict(kind="native", name=name, operations=operations, guard=guard, dest=word)
        )
        if positions:
            self.ir.append(dict(kind="set", dest=executed, value=1, guard=guard))
            self.history.append(
                dict(stage=name, word=word, executed=executed, width=max(positions) + 1)
            )
        return word

    def verify(self, word, masks, keep="resource_ready"):
        pattern = list(masks)
        if pattern not in self.patterns:
            self.patterns.append(pattern)
        which = self.const(self.patterns.index(pattern))
        if self.registers[word] > 16:
            if self.registers[word] > 32:
                raise ValueError("Verifier word exceeds two half-words")
            halves = []
            for offset in (0, 16):
                dest = self.reg(f"{word}_half_{offset}", 16)
                self.set(dest, 0)
                self.ir.append(
                    dict(
                        kind="copy_slice",
                        source=word,
                        dest=dest,
                        offset=offset,
                        width=min(16, self.registers[word] - offset),
                    )
                )
                halves.append(dest)
            self.call("verify_split", [keep, *halves, which], keep)
        else:
            self.call("verify", [keep, word, which], keep)

    def pump_parts(self, check, bank=16):
        full = any(set(check) == set(c) for c in specification()["colors"])
        if full:
            vertices, mapping, prep = (
                list(range(16)),
                {q: bank + q for q in range(16)},
                source_operations(bank),
            )
        else:
            vertices, mapping, prep = partial_graph(check, bank)
        operations, masks = coupling_and_readout(check, vertices, mapping)
        return prep, operations, masks, len(vertices)

    def single_pump(self, check):
        prep, operations, masks, _ = self.pump_parts(check)
        guard = self.guard("resource_ready")
        self.native(prep, "auxiliary_graph", guard)
        word = self.native(operations, "partial_graph_pump", guard)
        self.verify(word, masks)

    def double_pump(self, check):
        other = next(c for c in specification()["colors"] if not set(check) <= set(c))
        guard = self.guard("resource_ready")
        self.native(source_operations(16) + source_operations(32), "two_auxiliary_graphs", guard)
        first, first_masks = coupling_and_readout(
            check, list(range(16)), {q: 16 + q for q in range(16)}
        )
        second, second_masks = coupling_and_readout(
            other, list(range(16)), {q: 32 + q for q in range(16)}, data_bank=16
        )
        # First readout H gates must follow the second coupling: do not rotate
        # the still-live verifier into its readout basis before verification.
        c = Circuit(56)
        for q in range(16):
            c.CX(16 + q, q) if q in check else c.CX(q, 16 + q)
        coupling_first = lower(c, "double_first_couple")
        second_gates = [o for o in second if o["kind"] != "Measure"]
        h = Circuit(56)
        for q in check:
            h.H(16 + q)
        measured = [o for o in first if o["kind"] == "Measure"]
        measured += [dict(o, bit=o["bit"] + 16) for o in second if o["kind"] == "Measure"]
        word = self.native(
            coupling_first + second_gates + lower(h) + measured, "double_graph_pump", guard
        )
        self.verify(word, first_masks + [m << 16 for m in second_masks])

    def build(self):
        merged_parts = []
        if self.config.get("merged"):
            # Verifiers age while the fresh retained source is prepared. The
            # retained source no longer waits for auxiliary preparation/reset.
            merged_parts = [
                self.pump_parts(check, bank)
                for check, bank in zip(self.config["checks"], (16, 32), strict=True)
            ]
            self.native([o for prep, _, _, _ in merged_parts for o in prep], "auxiliary_graph")
            sites = set(range(16)) | {
                q for prep, _, _, _ in merged_parts for o in prep for q in o["qubits"]
            }
            self.native([op("Barrier", sorted(sites))], "source_preparation_fence")
        if self.config.get("deferred_flags"):
            word = self.native(
                deferred_flagged_source(), "flagged_tesseract_source", self.guard("resource_ready")
            )
            self.call("zero", ["resource_ready", word], "resource_ready")
            self.native(lc_operations(), "source_graph_LC", self.guard("resource_ready"))
        elif self.config.get("flagged"):
            for stage in flagged_source_stages():
                word = self.native(stage, "flagged_tesseract_source", self.guard("resource_ready"))
                self.call("zero", ["resource_ready", word], "resource_ready")
            self.native(lc_operations(), "source_graph_LC", self.guard("resource_ready"))
        else:
            self.native(
                source_operations(graph_cz=self.config.get("graph_cz", False)),
                "tesseract_graph_source",
            )
        if self.source_fault is not None:
            axis, site = self.source_fault
            if axis not in ("X", "Y", "Z") or not 0 <= site < 16:
                raise ValueError("Invalid diagnostic source fault")
            c = Circuit(56)
            getattr(c, axis)(site)
            self.native(
                lower(c), "diagnostic_deliberate_source_fault", self.guard("resource_ready")
            )
        if merged_parts:
            gates, measurements, masks, offset = [], [], [], 0
            for _, operations, pattern, width in merged_parts:
                gates += [o for o in operations if o["kind"] != "Measure"]
                measurements += [
                    dict(o, bit=o["bit"] + offset) for o in operations if o["kind"] == "Measure"
                ]
                masks += [mask << offset for mask in pattern]
                offset += width
            # Deferred measurements commute with the other fragment's gates.
            # Speculative second-fragment work on rejected attempts is counted.
            word = self.native(
                gates + measurements, "merged_graph_pump", self.guard("resource_ready")
            )
            self.verify(word, masks)
        else:
            for check in self.config.get("checks", []):
                (self.double_pump if self.config.get("double") else self.single_pump)(check)
        self.copy("resource_ready", "accepted")
        if self.mode == "teleport":
            self.consume()
        if self.mode == "resource_dfe":
            self.fidelity_sampling()
            return
        guard = self.guard("accepted")
        self.native(
            [op("Reset", (55,))] + lower(Circuit(56).H(55)) + [op("Measure", (55,), bit=0)],
            "post_acceptance_random_basis",
            guard,
            "coin",
        )
        self.call("choose", ["accepted", "coin"], "choice")
        if self.mode == "resource":
            groups = specification()["colors"]
            readout = [(q, q) for q in range(16)]
        else:
            groups = [list(range(16)) + list(range(48, 52)), []]
            readout = [(q, q) for q in range(16)] + [(48 + q, 16 + q) for q in range(4)]
        for j, sites in enumerate(groups):
            c = Circuit(56)
            for q in sites:
                c.H(q)
            self.native(lower(c), f"terminal_basis_{j}", self.guard("choice", 1 + 2 * j))
        self.native(
            [op("Measure", (q,), bit=b) for q, b in readout],
            "terminal_graph_readout",
            guard,
            "terminal",
        )

    def fidelity_sampling(self):
        guard = self.guard("accepted")
        self.reg("sample", 16)
        c = Circuit(56)
        for q in range(16, 32):
            c.H(q)
        self.native(
            [op("Reset", (q,)) for q in range(16, 32)]
            + lower(c)
            + [op("Measure", (16 + q,), bit=q) for q in range(16)],
            "post_acceptance_uniform_stabilizer",
            guard,
            "sample",
        )
        for name in ("dfe_x", "dfe_y", "dfe_mask", "dfe_sign"):
            self.reg(name, 1 if name == "dfe_sign" else 16)
            self.call(name, ["sample"], name)
        for q in range(16):
            self.native(lower(Circuit(56).H(q)), "DFE_X_basis", self.guard("dfe_x", bit=q))
            self.native(lower(Circuit(56).Rx(0.5, q)), "DFE_Y_basis", self.guard("dfe_y", bit=q))
        self.native(
            [op("Measure", (q,), bit=q) for q in range(16)],
            "terminal_DFE_readout",
            guard,
            "terminal",
        )

    def consume(self):
        guard = self.guard("accepted")
        self.native(lc_operations(inverse=True), "graph_to_teleport_resource", guard)
        source = [op("Reset", (16 + q,)) for q in range(16)]
        source += [
            dict(o, qubits=[16 + q for q in o["qubits"]])
            for o in published_preparation(False, logical_plus=False)
        ]
        c = Circuit(56)
        for j, mask in enumerate(choi_specification()["logical_x_masks"]):
            source.append(op("Reset", (48 + j,)))
            c.H(48 + j)
            for q in range(16):
                if mask >> q & 1:
                    c.CX(48 + j, 16 + q)
        self.native(source + lower(c), "online_encoded_reference_input", guard)
        c = Circuit(56)
        for q in range(16):
            c.CX(16 + q, q)
        for q in range(16):
            c.H(16 + q)
        word = self.native(
            lower(c) + [op("Measure", (16 + q,), bit=q) for q in range(16)],
            "online_one_bit_teleportation",
            guard,
        )
        self.verify(word, x_checks(), keep="accepted")
        self.call("frames", ["accepted", word], "frame")
        for j in range(4):
            c = Circuit(56)
            for q, value in enumerate(logical_pauli("Z", j, width=16)):
                if value:
                    c.Z(q)
            self.native(lower(c), f"online_Z_frame_{j}", self.guard("frame", bit=j))

    def wasm(self):
        from algorithms.h2.graph_fidelity_sampling import wasm_functions

        def bad(masks, *, split=False):
            terms = [
                (
                    f"(i32.and (i32.xor (i32.popcnt (i32.and (local.get $lo) (i32.const {m & 65535}))) (i32.popcnt (i32.and (local.get $hi) (i32.const {m >> 16})))) (i32.const 1))"
                    if split
                    else f"(i32.and (i32.popcnt (i32.and (local.get $word) (i32.const {m}))) (i32.const 1))"
                )
                for m in masks
            ]
            expression = "(i32.const 0)"
            for term in terms:
                expression = f"(i32.or {expression} {term})"
            return expression

        choices = "".join(
            f"(if (i32.eq (local.get $which) (i32.const {i})) (then (return (i32.and (local.get $keep) (i32.eqz {bad(masks)})))))"
            for i, masks in enumerate(self.patterns)
            if all(m <= 65535 for m in masks)
        )
        split_choices = "".join(
            f"(if (i32.eq (local.get $which) (i32.const {i})) (then (return (i32.and (local.get $keep) (i32.eqz {bad(masks, split=True)})))))"
            for i, masks in enumerate(self.patterns)
        )
        frame = "(i32.const 0)"
        for j, mask in enumerate(choi_specification()["logical_x_masks"]):
            term = f"(i32.shl (i32.and (i32.popcnt (i32.and (local.get $word) (i32.const {mask}))) (i32.const 1)) (i32.const {j}))"
            frame = f"(i32.or {frame} {term})"
        wat = f"""(module
          (func (export "init"))
          (func (export "verify") (param $keep i32) (param $word i32) (param $which i32) (result i32) {choices} (i32.const 0))
          (func (export "verify_split") (param $keep i32) (param $lo i32) (param $hi i32) (param $which i32) (result i32) {split_choices} (i32.const 0))
          (func (export "zero") (param $keep i32) (param $word i32) (result i32) (i32.and (local.get $keep) (i32.eqz (local.get $word))))
          (func (export "choose") (param $keep i32) (param $coin i32) (result i32) (i32.or (local.get $keep) (i32.shl (local.get $coin) (i32.const 1))))
          (func (export "frames") (param $keep i32) (param $word i32) (result i32) (select {frame} (i32.const 0) (local.get $keep)))
          {wasm_functions()}
        )"""
        return wat, bytes(wasmtime.wat2wasm(wat))

    def export(self, folder):
        folder = Path(folder)
        folder.mkdir(parents=True, exist_ok=False)
        wat, binary = self.wasm()
        (folder / "decoder.wat").write_text(wat)
        (folder / "decoder.wasm").write_bytes(binary)
        sites = sorted(
            {
                q
                for i in self.ir
                if i["kind"] == "native"
                for o in i["operations"]
                for q in o["qubits"]
            }
        )
        mapping = {q: j for j, q in enumerate(sites)}
        ir = json.loads(json.dumps(self.ir))
        for i in ir:
            if i["kind"] == "native":
                for o in i["operations"]:
                    o["qubits"] = [mapping[q] for q in o["qubits"]]
        lines = ["OPENQASM 2.0;", 'include "hqslib1.inc";', f"qreg q[{len(sites)}];"]
        registers = dict(self.registers)
        for j, i in enumerate(ir):
            if i["kind"] == "wasm" and i["dest"] in i["args"]:
                registers[f"call_result_{j}"] = registers[i["dest"]]
        lines += [f"creg {k}[{v}];" for k, v in registers.items()]
        for j, i in enumerate(ir):
            g = i.get("guard")
            cond = ""
            if g:
                name = g["register"] if g["bit"] is None else f"{g['register']}[{g['bit']}]"
                cond = f"if({name}=={g['value']}) "
            kind = i["kind"]
            if kind == "set":
                lines.append(f"{cond}{i['dest']} = {i['value']};")
            elif kind == "copy":
                lines.append(f"{i['dest']} = {i['source']};")
            elif kind == "copy_slice":
                for bit in range(i["width"]):
                    lines.append(f"{i['dest']}[{bit}] = {i['source']}[{bit + i['offset']}];")
            elif kind == "wasm":
                target = f"call_result_{j}" if i["dest"] in i["args"] else i["dest"]
                lines.append(f"{target} = {i['name']}({', '.join(i['args'])});")
                if target != i["dest"]:
                    lines.append(f"{i['dest']} = {target};")
            elif kind == "native":
                for o in i["operations"]:
                    q, p, gate = o["qubits"], o["params"], o["kind"]
                    if gate == "Reset":
                        line = f"reset q[{q[0]}];"
                    elif gate == "Measure":
                        line = f"measure q[{q[0]}] -> {i['dest']}[{o['bit']}];"
                    elif gate == "Rz":
                        line = f"rz({p[0]}*pi) q[{q[0]}];"
                    elif gate == "PhasedX":
                        line = f"U1q({p[0]}*pi,{p[1]}*pi) q[{q[0]}];"
                    elif gate == "ZZPhase":
                        line = f"RZZ({p[0]}*pi) q[{q[0]}],q[{q[1]}];"
                    elif gate == "Barrier":
                        line = "barrier " + ",".join(f"q[{site}]" for site in q) + ";"
                    else:
                        raise ValueError(gate)
                    lines.append(cond + line)
            else:
                raise ValueError(kind)
        qasm = "\n".join(lines) + "\n"
        handler = WasmFileHandler(str(folder / "decoder.wasm"))
        circuit = circuit_from_qasm_str_wasmmh(qasm, handler)
        if circuit.n_qubits != len(sites):
            raise ValueError("Graph QASM parser changed layout")
        (folder / "program.qasm").write_text(qasm, newline="\n")
        (folder / "program.json").write_text(json.dumps(circuit.to_dict()) + "\n")
        controller = dict(
            registers=self.registers, instructions=ir, measurement_history=self.history
        )
        (folder / "controller.json").write_text(json.dumps(controller, indent=2) + "\n")
        operations = [o for i in ir if i["kind"] == "native" for o in i["operations"]]
        counts = [
            sum(o["kind"] == "PhasedX" for o in operations),
            sum(o["kind"] == "ZZPhase" for o in operations),
            sum(o["kind"] in ("Reset", "Measure") for o in operations),
        ]
        manifest = dict(
            name=self.name,
            mode=self.mode,
            target=specification(),
            config=self.config,
            deliberate_source_fault=self.source_fault,
            runtime_qubits=len(sites),
            qubit_map=mapping,
            static_native_counts=counts,
            wasm_calls=sum(i["kind"] == "wasm" for i in ir),
            measurement_groups=len(self.history),
            patterns=self.patterns,
            required_registers=self.registers,
            witness="Resource: two-color graph stabilizer test. Teleport: complete encoded-reference experiment; not SPAM-free channel error.",
            basis_randomized_after_acceptance=True,
            no_terminal_postselection=True,
            program_sha256=hashlib.sha256(qasm.encode()).hexdigest(),
            wasm_sha256=hashlib.sha256(binary).hexdigest(),
            hardware_qualified=False,
            hardware_jobs=0,
            emulator_jobs=0,
            wasm_transport="Nonnegative arguments of at most 16 bits; wide verifier parity computed from separate half-words",
        )
        if self.mode == "teleport":
            from algorithms.h2.tesseract_graph_readout import checks, logical_masks

            asset = dict(
                output_center_checks={axis: list(checks(axis)) for axis in ("X", "Z")},
                logical_masks={axis: list(logical_masks(axis)) for axis in ("X", "Z")},
                policy="Correct a unique single-bit syndrome using output bits only; count uncorrectable words as computation failures; never change factory heralding",
                metric="Measured logical correlations; not live quantum output correction",
            )
            (folder / "readout-decoder.json").write_text(json.dumps(asset, indent=2) + "\n")
            manifest["readout_decoder_sha256"] = hashlib.sha256(
                (folder / "readout-decoder.json").read_bytes()
            ).hexdigest()
        (folder / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        return manifest


@lru_cache(32)
def wasm_runtime(binary):
    engine = wasmtime.Engine()
    return engine, wasmtime.Module(engine, binary)


def replay_graph(folder, seed=0, *, ideal=True, wait_z=0.0, noisy_scopes=None):
    folder = Path(folder)
    m = json.loads((folder / "manifest.json").read_text())
    controller = json.loads((folder / "controller.json").read_text())
    engine, module = wasm_runtime((folder / "decoder.wasm").read_bytes())
    store = wasmtime.Store(engine)
    functions = wasmtime.Instance(store, module, []).exports(store)
    sim = stim.TableauSimulator(seed=seed)
    sim.set_num_qubits(m["runtime_qubits"])
    rng = np.random.default_rng(seed ^ 0x32123)
    r = dict.fromkeys(controller["registers"], 0)
    costs = [0, 0, 0]
    online_costs = [0, 0, 0]
    ledger = []
    online = False
    profile = PROFILES["H2-1"]
    resource_diagnostic = None
    measurement_waits = 0

    def scope(stage):
        if stage == "auxiliary_graph" or stage == "two_auxiliary_graphs":
            return "auxiliary"
        if stage in ("partial_graph_pump", "merged_graph_pump", "double_graph_pump"):
            return "interface"
        if stage.startswith("online_") or stage == "graph_to_teleport_resource":
            return "consumer"
        if stage.startswith(("terminal_", "post_acceptance_", "DFE_")):
            return "assay"
        return "source"

    for i in controller["instructions"]:
        g = i.get("guard")
        if g:
            value = r[g["register"]] if g["bit"] is None else (r[g["register"]] >> g["bit"]) & 1
            if value != g["value"]:
                continue
        kind = i["kind"]
        if kind == "set":
            r[i["dest"]] = i["value"]
        elif kind == "copy":
            r[i["dest"]] = r[i["source"]]
        elif kind == "copy_slice":
            r[i["dest"]] = (r[i["source"]] >> i["offset"]) & ((1 << i["width"]) - 1)
        elif kind == "wasm":
            r[i["dest"]] = int(functions[i["name"]](store, *[r[x] for x in i["args"]])) & (
                (1 << controller["registers"][i["dest"]]) - 1
            )
        elif kind == "native":
            if (
                resource_diagnostic is None
                and scope(i["name"]) in ("consumer", "assay")
                and r["resource_ready"]
            ):
                from algorithms.h2.tesseract_graph_factory import graph_generators

                syndrome = sum(
                    int(sim.peek_observable_expectation(g) < 0.5) << q
                    for q, g in enumerate(graph_generators())
                )
                resource_diagnostic = dict(
                    syndrome=syndrome,
                    bad=int(bool(syndrome)),
                    scope="Local non-invasive graph-state diagnostic at factory-ready, never used for acceptance",
                )
            noisy = not ideal and (noisy_scopes is None or scope(i["name"]) in noisy_scopes)
            online |= i["name"] == "online_encoded_reference_input"
            word = 0
            local = [0, 0, 0]
            for o in i["operations"]:
                gate, q = o["kind"], o["qubits"]
                if gate == "Barrier":
                    continue
                elif gate == "Reset":
                    sim.reset(q[0])
                    local[2] += 1
                    if noisy and rng.random() < profile["p_init"]:
                        sim.x(q[0])
                elif gate == "Measure":
                    value = int(sim.measure(q[0]))
                    local[2] += 1
                    if noisy and rng.random() < profile["p_meas"]:
                        value ^= 1
                    word |= value << o["bit"]
                else:
                    sim.do_tableau(tableau(gate, tuple(o["params"])), q)
                    local[1 if gate == "ZZPhase" else 0] += int(gate != "Rz")
                    if noisy and rng.random() < gate_probability(o, profile):
                        fault = int(rng.integers(1, 4 ** len(q)))
                        for j, site in enumerate(q):
                            letter = "IXYZ"[(fault >> (2 * j)) & 3]
                            if letter != "I":
                                getattr(sim, letter.lower())(site)
            if i["dest"]:
                r[i["dest"]] = word
            if any(o["kind"] == "Measure" for o in i["operations"]):
                measurement_waits += 1
            if wait_z and any(o["kind"] == "Measure" for o in i["operations"]):
                for q in range(16):
                    if rng.random() < wait_z:
                        sim.z(q)
            costs = [a + b for a, b in zip(costs, local)]
            if online:
                online_costs = [a + b for a, b in zip(online_costs, local)]
            ledger.append(dict(stage=i["name"], costs=local, word=word))
        else:
            raise ValueError(kind)
    return dict(
        registers=r,
        costs=costs,
        online_costs=online_costs,
        ledger=ledger,
        resource_diagnostic=resource_diagnostic,
        measurement_groups_executed=measurement_waits,
        model="Independent native Pauli screening / explicit measurement-wait stress; not calibrated H2 timing/noise"
        if not ideal or wait_z
        else "Ideal direct Stim + actual Wasm",
    )


def observed_bad(manifest, registers):
    if not registers["accepted"]:
        return None
    word, basis = registers["terminal"], registers["coin"]
    if manifest["mode"] == "resource_dfe":
        return ((word & registers["dfe_mask"]).bit_count() & 1) ^ registers["dfe_sign"]
    if manifest["mode"] == "resource":
        spec = specification()
        masks = [
            dict(mask=(1 << q) | sum(1 << n for n in spec["neighbors"][q]), sign=0)
            for q in spec["colors"][basis]
        ]
    else:
        masks = choi_specification()["groups"][basis]
    return int(any(((word & x["mask"]).bit_count() & 1) != x["sign"] for x in masks))
