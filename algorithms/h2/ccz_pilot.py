"""Named-register conversion for saved graph-factory measurement records."""

import json
from pathlib import Path

import numpy as np


def json_file(path):
    return json.loads(Path(path).read_text())


def bit_columns(widths):
    return [dict(register=name, index=j) for name, width in widths.items() for j in range(width)]


def rows_to_registers(columns, rows, required, declared=None):
    """Explicit column mapping, unsigned register bit j contributes 2**j."""
    declared = required if declared is None else declared
    keys = [(b["register"], b["index"]) for b in columns]
    if len(keys) != len(set(keys)):
        raise ValueError("Duplicate bit column")
    for name, index in keys:
        if (
            name not in declared
            or isinstance(index, bool)
            or not isinstance(index, int)
            or not 0 <= index < declared[name]
        ):
            raise ValueError("Unknown or out-of-range bit column")
    needed = {(name, j) for name, width in required.items() for j in range(width)}
    if not needed <= set(keys):
        raise ValueError("Missing required public/history bits")
    result = []
    for row in rows:
        if len(row) != len(keys) or any(
            not isinstance(v, (int, bool, np.integer, np.bool_)) or v not in (0, 1) for v in row
        ):
            raise ValueError("Each chronological shot needs one binary value per named column")
        registers = dict.fromkeys(required, 0)
        for (name, index), value in zip(keys, row, strict=True):
            if name in required:
                registers[name] |= int(value) << index
        result.append(dict(registers=registers))
    return result


def backend_result_table(result, required):
    """Read an already downloaded pytket BackendResult; never contacts a backend.

    Caller must provide provider-to-authored Bit mapping if compilation renames
    outputs; this adapter intentionally refuses to guess such a mapping.
    Counts-only results cannot preserve chronological per-attempt records.
    """
    from pytket import Bit

    columns = bit_columns(required)
    bits = [Bit(b["register"], b["index"]) for b in columns]
    shots = result.get_shots(cbits=bits)
    # Revalidate rather than trusting a third-party array's dtype or shape.
    rows_to_registers(columns, shots, required)
    return dict(bit_columns=columns, shots=shots.tolist())
