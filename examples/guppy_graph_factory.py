"""Consume live factory qubits in Guppy. Local Selene execution only."""

from guppylang import guppy
from guppylang.std.angles import pi
from guppylang.std.builtins import output
from guppylang.std.qsystem.helios import rz
from guppylang.std.quantum import h, measure, qubit
from tesseract_graph_factory import graph_resource, rz_via_graph


@guppy
def main() -> None:
    resource, attempts = graph_resource(3)
    output("factory_attempts", attempts)
    output("accepted", resource.is_some())
    if resource.is_some():
        graph = resource.unwrap()
        data = qubit()
        h(data)
        result = rz_via_graph(data, graph, pi / 2)
        # Rz(pi/2)|+> = |+i>; an S-dagger then X readout returns zero.
        rz(result, -pi / 2)
        h(result)
        output("demo", measure(result).read())
    else:
        resource.unwrap_nothing()
