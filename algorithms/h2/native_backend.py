"""Offline native-gate constraints for local circuit validation."""

from dataclasses import replace


def offline_backend():
    """Use SDK H2 dimensions and its normal API gate-set augmentation offline."""
    from pytket.extensions.quantinuum import QuantinuumBackend
    from pytket.extensions.quantinuum.backends.data import H2
    from pytket.extensions.quantinuum.backends.quantinuum import (
        _ADDITIONAL_GATES,
        QuantinuumBackendCompilationConfig,
    )

    # H2's stored data contain only native quantum gates. The online SDK's
    # _get_gateset adds these same classical/measurement/control operations.
    # Supplying data explicitly prevents device discovery and remote execution.
    return QuantinuumBackend(
        "H2-1",
        data=replace(H2, gate_set=frozenset(H2.gate_set | _ADDITIONAL_GATES)),
        compilation_config=QuantinuumBackendCompilationConfig(
            allow_implicit_swaps=False, preserve_qubit_names=True
        ),
    )
