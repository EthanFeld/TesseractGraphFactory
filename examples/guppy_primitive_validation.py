"""Local qualification entry points for the reusable Guppy factory."""

from guppylang import guppy
from guppylang.std.angles import pi
from guppylang.std.builtins import array, output
from guppylang.std.qsystem.helios import rz
from guppylang.std.quantum import cx, h, measure, qubit
from tesseract_graph_factory import decode_record, extract_links, rz_via_graph, rz_via_link
from tesseract_graph_factory.primitive import _resource, stabilizer_test


@guppy
def validate(mode: int, generator: int, fault_mask: int, cap: int) -> None:
    if mode == 2:
        for key in range(65536):
            keep, frame = decode_record(key & 255, key >> 8)
            output("decision", array(int(keep), frame))
    else:
        resource, attempts = _resource(cap, fault_mask)
        output("attempts", attempts)
        output("accepted", resource.is_some())
        if resource.is_some():
            graph = resource.unwrap()
            if mode == 0:
                output("passed", stabilizer_test(graph, generator))
            elif mode == 3:
                links = extract_links(graph)
                for j in range(3):
                    reference = qubit()
                    data = qubit()
                    h(reference)
                    cx(reference, data)
                    edge = array(links.take(2 * j), links.take(2 * j + 1))
                    result = rz_via_link(data, edge, pi / 2)
                    rz(result, -pi / 2)
                    cx(reference, result)
                    h(reference)
                    first = measure(reference).read()
                    second = measure(result).read()
                    output("link_passed", not first and not second)
                links.discard_all_taken()
            else:
                reference = qubit()
                data = qubit()
                h(reference)
                cx(reference, data)
                result = rz_via_graph(data, graph, pi / 2)
                rz(result, -pi / 2)
                cx(reference, result)
                h(reference)
                first = measure(reference).read()
                second = measure(result).read()
                output("passed", not first and not second)
        else:
            resource.unwrap_nothing()
