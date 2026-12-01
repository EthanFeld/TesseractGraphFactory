"""Native Clifford gates compiled to Stim circuits."""

from functools import lru_cache

import stim

from .core import tableau


@lru_cache(None)
def gate_circuit(kind, params, qubits):
    result = stim.Circuit()
    for inst in tableau(kind, params).to_circuit():
        result.append(
            inst.name, [qubits[t.value] for t in inst.targets_copy()], inst.gate_args_copy()
        )
    return result
