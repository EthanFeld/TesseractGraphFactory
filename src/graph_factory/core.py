"""Structured native operations, published preparations and decoder semantics."""

import json
from functools import lru_cache
from pathlib import Path

import stim
from pytket import Circuit, OpType
from pytket.passes import AutoRebase

DATA = Path(__file__).with_name("data")


@lru_cache(None)
def inputs():
    return json.loads((DATA / "primitives.json").read_text())


def op(kind, qubits, params=(), bit=-1, stage="prepare"):
    return dict(kind=kind, qubits=list(qubits), params=list(params), bit=bit, stage=stage)


def lower(circuit, stage="prepare"):
    circuit = circuit.copy()
    AutoRebase({OpType.Rz, OpType.PhasedX, OpType.ZZPhase}, allow_swaps=False).apply(circuit)
    return [
        op(
            cmd.op.type.name,
            [q.index[0] for q in cmd.qubits],
            list(map(float, cmd.op.params)),
            stage=stage,
        )
        for cmd in circuit.get_commands()
    ]


def published_preparation(flagged=False, *, logical_plus=True):
    """Fig. 9a data network, with optional flags and stabilizer postselection.

    Every flag is read before its wire is reused. The final transversal H changes
    the published logical-zero initialization to the fixed logical-plus target.
    """
    operations = []
    circuit = Circuit(23)
    for q in (0, 1, 2, 3, 4, 8, 12):
        circuit.H(q)
    for row, flag in ((4, 20), (8, 21), (12, 22)):
        if flagged:
            circuit.CX(row, flag)
        for target in range(row + 1, row + 4):
            circuit.CX(row, target)
        if flagged:
            circuit.CX(row, flag)
    if flagged:
        for q in range(4):
            circuit.CX(q, 16 + q)
    for row in (4, 8, 12):
        for q in range(4):
            circuit.CX(q, row + q)
    if flagged:
        for q in range(4):
            circuit.CX(q, 16 + q)
    operations += lower(circuit)
    if flagged:
        for q in range(16, 23):
            operations += [op("Measure", (q,), bit=q - 16), op("Reset", (q,))]
        check = Circuit(23)
        check.H(19)
        for control, target in ((19, 18), (19, 0), (19, 1), (19, 2), (19, 3), (19, 18)):
            check.CX(control, target)
        check.H(19)
        operations += lower(check)
        for q, bit in ((18, 7), (19, 8)):
            operations += [op("Measure", (q,), bit=bit), op("Reset", (q,))]
    if not logical_plus:
        return operations
    h = Circuit(23)
    for q in range(16):
        h.H(q)
    return operations + lower(h)


@lru_cache(None)
def tableau(kind, params):
    circuit = Circuit(2 if kind == "ZZPhase" else 1)
    circuit.add_gate(getattr(OpType, kind), list(params), list(range(circuit.n_qubits)))
    return stim.Tableau.from_unitary_matrix(circuit.get_unitary(), endian="big")


def physical(operations, sim, event=None):
    raw = 0
    for index, operation in enumerate(operations):
        kind, qubits = operation["kind"], operation["qubits"]
        if kind == "Reset":
            sim.reset(*qubits)
        elif kind == "Measure":
            raw |= int(sim.measure(qubits[0])) << operation["bit"]
        else:
            sim.do_tableau(tableau(kind, tuple(operation["params"])), qubits)
        if event is not None and event["index"] == index:
            if event["fault"] == "report_flip":
                raw ^= 1 << operation["bit"]
            else:
                for letter, q in zip(event["fault"], qubits):
                    if letter != "I":
                        getattr(sim, letter.lower())(q)
    return raw
