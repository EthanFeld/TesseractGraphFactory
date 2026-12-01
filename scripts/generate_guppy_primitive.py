"""Generate the Guppy primitive from a deterministic local circuit export."""

import hashlib
import json
from tempfile import TemporaryDirectory
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / "packages/tesseract_graph_factory/tesseract_graph_factory"


def generate():
    from algorithms.h2.factory_programs import constructor

    with TemporaryDirectory() as folder:
        source = Path(folder) / "circuit"
        constructor("shared_post").export(source)
        _write_binding(source)


def _write_binding(source):
    controller = json.loads((source / "controller.json").read_text())
    manifest = json.loads((source / "manifest.json").read_text())
    table = manifest["recovery_tables"][manifest["recovery_table_index"]]
    from algorithms.h2.tesseract_graph_factory import specification

    spec = specification()
    lines = [
        '''"""Tesseract graph factory: generated native Guppy, locally qualified only.

The classical decoder is compiled Guppy logic equivalent to the generated Wasm,
not a foreign Wasm call. Fresh Guppy compilation may change scheduling;
the interface makes no hardware timing claim.
"""''',
        "from guppylang import guppy",
        "from guppylang.std.builtins import array",
        "from guppylang.std.lang import owned",
        "from guppylang.std.option import Option, nothing, some",
        "from guppylang.std.quantum import qubit, discard_array, h, x, z, cz",
        "from guppylang.std.qsystem.helios import phased_x, rz, zz_phase, reset, measure",
        "from guppylang.std.angles import angle, pi",
        "",
        "@guppy",
        "def decode_record(syndrome: int, flags: int) -> tuple[bool, int]:",
        "    if syndrome < 0 or syndrome >= 256 or flags < 0 or flags >= 256:",
        "        return False, 0",
        "    key = syndrome | (flags << 8)",
    ]
    for key, frame in sorted(table.items(), key=lambda kv: int(kv[0])):
        lines += [f"    if key == {int(key)}:", f"        return True, {frame}"]
    lines += [
        "    return False, 0",
        "",
        "@guppy",
        "def _native(data: array[qubit, 16], helpers: array[qubit, 10], fault_mask: int) -> None:",
    ]

    def q(index):
        return f"data[{index}]" if index < 16 else f"helpers[{index - 16}]"

    counts = {}
    for instruction in controller["instructions"]:
        if instruction.get("name") not in (
            "compact_helper_init",
            "compact_tesseract_source",
            "compact_extraction",
        ):
            continue
        for op in instruction["operations"]:
            kind, qs, params = op["kind"], op["qubits"], op["params"]
            counts[kind] = counts.get(kind, 0) + 1
            if kind == "Reset":
                text = f"reset({q(qs[0])})"
            elif kind == "PhasedX":
                text = f"phased_x({q(qs[0])}, pi*{params[0]!r}, pi*{params[1]!r})"
            elif kind == "Rz":
                text = f"rz({q(qs[0])}, pi*{params[0]!r})"
            elif kind == "ZZPhase":
                text = f"zz_phase({q(qs[0])}, {q(qs[1])}, pi*{params[0]!r})"
            else:
                raise ValueError(kind)
            lines.append("    " + text)
        if instruction["name"] == "compact_tesseract_source":
            for index in range(16):
                gate = (
                    f"phased_x(data[{index}], pi, pi*0.0)"
                    if index in spec["lc_hadamards"]
                    else f"rz(data[{index}], pi)"
                )
                lines += [f"    if ((fault_mask >> {index}) & 1) != 0:", "        " + gate]
    lines += [
        "",
        "@guppy",
        "def _attempt(data: array[qubit, 16], fault_mask: int) -> tuple[bool, int, int, int]:",
        "    helpers = array(qubit() for _ in range(10))",
        "    _native(data, helpers, fault_mask)",
        "    flags = 0",
        "    syndrome = 0",
    ]
    for stage, dest in (("compact_flags", "flags"), ("compact_syndrome", "syndrome")):
        instruction = next(i for i in controller["instructions"] if i.get("name") == stage)
        for op in instruction["operations"]:
            index = op["qubits"][0] - 16
            lines.append(
                f"    {dest} = {dest} | (int(measure(helpers.take({index})).read()) << {op['bit']})"
            )
    lines += [
        "    helpers.discard_all_taken()",
        "    keep, frame = decode_record(syndrome, flags)",
        "    for j in range(16):",
        "        if ((frame >> j) & 1) != 0:",
        "            rz(data[j], pi)",
        "    return keep, syndrome, flags, frame",
        "",
        "@guppy",
        "def prepare_once(data: array[qubit, 16]) -> tuple[bool, int, int, int]:",
        '    """Overwrite data with one factory attempt; caller must inspect keep."""',
        "    return _attempt(data, 0)",
        "",
        "@guppy",
        "def _resource(max_attempts: int, fault_mask: int) -> tuple[Option[array[qubit, 16]], int]:",
        "    if max_attempts < 1:",
        "        return nothing(), 0",
        "    data = array(qubit() for _ in range(16))",
        "    attempts = 0",
        "    ready = False",
        "    while attempts < max_attempts and not ready:",
        "        ready, syndrome, flags, frame = _attempt(data, fault_mask)",
        "        attempts += 1",
        "    if ready:",
        "        return some(data), attempts",
        "    discard_array(data)",
        "    return nothing(), attempts",
        "",
        "@guppy",
        "def graph_resource(max_attempts: int) -> tuple[Option[array[qubit, 16]], int]:",
        '    """Return live corrected qubits or nothing; bounded retries count all attempts."""',
        "    return _resource(max_attempts, 0)",
        "",
        "@guppy",
        "def extract_edge(graph: array[qubit, 16] @ owned) -> array[qubit, 2]:",
        '    """Z-delete other vertices and correct measurement byproducts; keep edge 0--5."""',
        "    f0 = False",
        "    f5 = False",
    ]
    for index in range(16):
        if index in (0, 5):
            continue
        lines.append(f"    m = measure(graph.take({index})).read()")
        if index in spec["neighbors"][0]:
            lines.append("    f0 = f0 != m")
        if index in spec["neighbors"][5]:
            lines.append("    f5 = f5 != m")
    lines += [
        "    if f0:",
        "        z(graph[0])",
        "    if f5:",
        "        z(graph[5])",
        "    edge = array(graph.take(0), graph.take(5))",
        "    graph.discard_all_taken()",
        "    return edge",
        "",
        "@guppy",
        "def extract_links(graph: array[qubit, 16] @ owned) -> array[qubit, 6]:",
        '    """Extract disjoint graph edges (1,5), (2,10), (3,15), with byproduct correction."""',
        "    frame = 0",
    ]
    kept = (1, 5, 2, 10, 3, 15)
    actual = {tuple(sorted(e)) for e in spec["edges"] if all(v in kept for v in e)}
    assert actual == {(1, 5), (2, 10), (3, 15)}
    for index in range(16):
        if index in kept:
            continue
        mask = sum(1 << j for j, qid in enumerate(kept) if qid in spec["neighbors"][index])
        lines += [f"    m = measure(graph.take({index})).read()"]
        if mask:
            lines += ["    if m:", f"        frame = frame ^ {mask}"]
    for j, qid in enumerate(kept):
        lines += [f"    if ((frame >> {j}) & 1) != 0:", f"        z(graph[{qid}])"]
    lines += [
        "    result = array(" + ", ".join(f"graph.take({q})" for q in kept) + ")",
        "    graph.discard_all_taken()",
        "    return result",
        "",
        "@guppy",
        "def rz_via_link(data: qubit @ owned, edge: array[qubit, 2] @ owned, theta: angle) -> qubit:",
        '    """Consume one prepared graph edge to teleport Rz(theta); angle remains online."""',
        "    cz(data, edge[0])",
        "    rz(data, theta)",
        "    h(data)",
        "    a = measure(data).read()",
        "    h(edge[0])",
        "    b = measure(edge.take(0)).read()",
        "    result = edge.take(1)",
        "    edge.discard_all_taken()",
        "    if a:",
        "        z(result)",
        "    if b:",
        "        x(result)",
        "    return result",
        "",
        "@guppy",
        "def rz_via_graph(data: qubit @ owned, graph: array[qubit, 16] @ owned, theta: angle) -> qubit:",
        '    """Convenience single-port consumer; use extract_links for three ports per graph."""',
        "    return rz_via_link(data, extract_edge(graph), theta)",
        "",
        "@guppy",
        "def stabilizer_test(graph: array[qubit, 16] @ owned, generator: int) -> bool:",
        '    """Destructive diagnostic only; True means the sampled generator passed."""',
        "    if generator < 0 or generator >= 16:",
        "        discard_array(graph)",
        "        return False",
        "    mask = 0",
    ]
    for index in range(16):
        mask = (1 << index) | sum(1 << n for n in spec["neighbors"][index])
        lines += [f"    if generator == {index}:", f"        mask = {mask}"]
    lines += [
        "    h(graph[generator])",
        "    parity = False",
        "    for j in range(16):",
        "        m = measure(graph.take(j)).read()",
        "        if ((mask >> j) & 1) != 0:",
        "            parity = parity != m",
        "    graph.discard_all_taken()",
        "    return not parity",
        "",
    ]
    PACKAGE.mkdir(parents=True, exist_ok=True)
    (PACKAGE / "primitive.py").write_text("\n".join(lines), encoding="utf-8", newline="\n")
    metadata = dict(
        factory_qubits=26,
        resource_qubits=16,
        native_counts=counts,
        graph_edges=spec["edges"],
        decoder_table=table,
        independent_extracted_links=[[1, 5], [2, 10], [3, 15]],
        source_sha256={
            name: hashlib.sha256((source / name).read_bytes()).hexdigest()
            for name in ("controller.json", "manifest.json", "decoder.wasm")
        },
        decoder_backend="Compiled Guppy lookup equivalent to locally generated Wasm",
        qualification="Local Guppy interface; no hardware qualification implied",
        differences="Compiler barriers omitted; helper qubits destructively measured and released. No post-herald assay in factory API.",
    )
    (PACKAGE / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    return PACKAGE / "primitive.py"


if __name__ == "__main__":
    print(generate())
