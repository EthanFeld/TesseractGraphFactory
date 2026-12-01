"""Independent serialized TKET replay using the graph measurement journal."""

import json
from collections import Counter, deque
from pathlib import Path
from types import SimpleNamespace

import wasmtime

from algorithms.h2.ccz_tket_replay import TketJournalReplay, _i32
from algorithms.h2.tesseract_graph_program import wasm_runtime


class GraphReplay(TketJournalReplay):
    def __init__(self, folder):
        folder = Path(folder)
        engine, module = wasm_runtime((folder / "decoder.wasm").read_bytes())
        controller = json.loads((folder / "controller.json").read_text())
        journal = SimpleNamespace(
            engine=engine, module=module, required=controller["registers"], controller=controller
        )
        super().__init__(
            folder, folder / "program.json", journal=journal, wasm_path=folder / "decoder.wasm"
        )

    def _reference(self, supplied):
        for name, width in self.required.items():
            if type(supplied.get(name)) is not int or not 0 <= supplied[name] < (1 << width):
                raise ValueError(f"Missing or malformed register {name}")
        store = wasmtime.Store(self.engine)
        functions = wasmtime.Instance(store, self.module, []).exports(store)
        registers = dict.fromkeys(self.required, 0)
        counts = Counter()
        events, calls = [], deque()
        for instruction in self.controller["instructions"]:
            g = instruction.get("guard")
            if g:
                v = registers[g["register"]]
                if g["bit"] is not None:
                    v = (v >> g["bit"]) & 1
                if v != g["value"]:
                    continue
            kind = instruction["kind"]
            if kind == "set":
                registers[instruction["dest"]] = instruction["value"]
            elif kind == "copy":
                registers[instruction["dest"]] = registers[instruction["source"]]
            elif kind == "copy_slice":
                registers[instruction["dest"]] = (
                    registers[instruction["source"]] >> instruction["offset"]
                ) & ((1 << instruction["width"]) - 1)
            elif kind == "wasm":
                inputs = [registers[a] for a in instruction["args"]]
                value = int(functions[instruction["name"]](store, *map(_i32, inputs))) & 0xFFFFFFFF
                calls.append((instruction["name"], inputs, [value]))
                registers[instruction["dest"]] = value & (
                    (1 << self.required[instruction["dest"]]) - 1
                )
            elif kind == "native":
                measurements = [o for o in instruction["operations"] if o["kind"] == "Measure"]
                word = supplied[instruction["dest"]] if measurements else 0
                for o in instruction["operations"]:
                    event = dict(
                        kind=o["kind"],
                        qubits=tuple(("q", q) for q in o["qubits"]),
                        params=tuple(o["params"]),
                        stage=instruction["name"],
                    )
                    if o["kind"] == "Measure":
                        event.update(
                            value=(word >> o["bit"]) & 1,
                            measurement_bit=(instruction["dest"], o["bit"]),
                        )
                    events.append(event)
                    counts[o["kind"]] += 1
                if instruction["dest"]:
                    registers[instruction["dest"]] = word
            else:
                raise ValueError(kind)
        if registers != {k: supplied[k] for k in self.required}:
            differences = {
                k: dict(expected=registers[k], returned=supplied[k])
                for k in self.required
                if registers[k] != supplied[k]
            }
            raise ValueError(
                f"Reported controller output disagrees with measurement history: {differences}"
            )
        costs = [
            counts["PhasedX"] + counts["Rz"],
            counts["ZZPhase"],
            counts["Reset"] + counts["Measure"],
            counts["PhasedX"],
        ]
        return events, calls, dict(executed_costs=costs)
