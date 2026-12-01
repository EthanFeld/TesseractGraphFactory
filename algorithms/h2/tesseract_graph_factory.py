"""Tesseract-based graph resources with sacrificial partial-graph purification.

Graph G is derived from the published 16-qubit Tesseract CSS preparation by
local Cliffords. No CCZ/T-state components or ideal hardware projectors are used.
Purification checks graph stabilizers, retaining the original complete graph.
"""

import itertools
from functools import lru_cache

import stim
from pytket import Circuit

from src.graph_factory.core import lower, op, physical, published_preparation


def pauli_mask(p, axis):
    return sum(1 << q for q, value in enumerate(p) if value == (1 if axis == "X" else 3))


@lru_cache(None)
def specification():
    sim = stim.TableauSimulator()
    sim.set_num_qubits(16)
    physical(published_preparation(False, logical_plus=False), sim)
    generators = sim.canonical_stabilizers()
    x_rows = [pauli_mask(p, "X") for p in generators if all(v in (0, 1) for v in p)]
    z_rows = [pauli_mask(p, "Z") for p in generators if all(v in (0, 3) for v in p)]
    if len(x_rows) + len(z_rows) != 16:
        raise ValueError("Published Tesseract source is not a complete pure CSS state")
    rows, pivots, rank = list(x_rows), [], 0
    for q in range(16):
        chosen = next((j for j in range(rank, len(rows)) if rows[j] >> q & 1), None)
        if chosen is None:
            continue
        rows[rank], rows[chosen] = rows[chosen], rows[rank]
        for j in range(len(rows)):
            if j != rank and rows[j] >> q & 1:
                rows[j] ^= rows[rank]
        pivots.append(q)
        rank += 1
    other = [q for q in range(16) if q not in pivots]
    edges = [(q, b) for q, row in zip(pivots, rows, strict=True) for b in other if row >> b & 1]
    neighbors = {q: [] for q in range(16)}
    for a, b in edges:
        neighbors[a].append(b)
        neighbors[b].append(a)
    for q in other:
        sim.h(q)
    signs = 0
    for q in range(16):
        k = stim.PauliString(16)
        k[q] = 1
        for b in neighbors[q]:
            k[b] = 3
        value = sim.peek_observable_expectation(k)
        if value not in (-1, 1):
            raise ValueError("CSS-to-graph transformation did not produce graph stabilizers")
        if value == -1:
            signs |= 1 << q
    reached, todo = set(), [0]
    while todo:
        q = todo.pop()
        if q not in reached:
            reached.add(q)
            todo.extend(neighbors[q])
    if len(reached) != 16:
        raise ValueError("Target graph is not connected")
    return dict(
        vertices=16,
        colors=[pivots, other],
        edges=edges,
        neighbors=neighbors,
        lc_hadamards=other,
        lc_z_correction=signs,
        css_x_generators=x_rows,
        css_z_generators=z_rows,
        preparation_citation="Published Tesseract Fig. 9a data network; 21 CNOTs",
        target="Connected 16-qubit bipartite graph, local-Clifford equivalent to the Tesseract code state",
    )


@lru_cache(None)
def graph_generators():
    spec = specification()
    result = []
    for q in range(16):
        p = stim.PauliString(16)
        p[q] = 1
        for n in spec["neighbors"][q]:
            p[n] = 3
        result.append(p)
    return result


def lc_operations(bank=0, *, inverse=False):
    spec = specification()
    c = Circuit(56)

    def signs():
        for q in range(16):
            if spec["lc_z_correction"] >> q & 1:
                c.Z(bank + q)

    if inverse:
        signs()
    for q in spec["lc_hadamards"]:
        c.H(bank + q)
    if not inverse:
        signs()
    return lower(c, "tesseract_graph_lc")


def source_operations(bank=0, *, graph_cz=False):
    reset = [op("Reset", (bank + q,)) for q in range(16)]
    if graph_cz:
        c = Circuit(56)
        for q in range(16):
            c.H(bank + q)
        for a, b in specification()["edges"]:
            c.CZ(bank + a, bank + b)
        return reset + lower(c, "direct_graph_CZ")
    raw = published_preparation(False, logical_plus=False)
    return (
        reset + [dict(o, qubits=[bank + q for q in o["qubits"]]) for o in raw] + lc_operations(bank)
    )


def flagged_source_stages(bank=0):
    raw = published_preparation(True, logical_plus=False)
    count, split = 0, None
    for j, o in enumerate(raw):
        if o["kind"] == "Measure":
            count += 1
            if count == 7:
                split = j + 1
                break
    if split is None:
        raise ValueError("Published flagged source changed")
    groups = [raw[:split], raw[split:]]
    result = []
    for i, group in enumerate(groups):
        measurements = [o for o in group if o["kind"] == "Measure"]
        # Move resets of a just-measured flag to the next group. Measurement
        # bits are retained; distinct helper readouts form one physical group.
        after = []
        measured_so_far = set()
        before = []
        for o in group:
            if o["kind"] == "Measure":
                measured_so_far.update(o["qubits"])
            elif o["kind"] == "Reset" and o["qubits"][0] in measured_so_far:
                after.append(o)
            else:
                before.append(o)

        def move(o):
            return dict(o, qubits=[bank + q if q < 16 else 48 + q - 16 for q in o["qubits"]])

        stage = [move(o) for o in before]
        stage += [dict(move(o), bit=j) for j, o in enumerate(measurements)]
        if i == 0:
            stage = (
                [op("Reset", (bank + q,)) for q in range(16)]
                + [op("Reset", (q,)) for q in range(48, 55)]
                + stage
            )
        result.append(stage)
        if i + 1 < len(groups):
            groups[i + 1] = after + groups[i + 1]
    return result


def deferred_flagged_source():
    """Published flagged instrument, nine distinct flags and one final readout.

    The late two flags use fresh wires rather than resetting previously read
    helpers beside live data. Deferred first measurements commute with all
    later gates, which use only data and the disjoint late flag pair.
    """
    first, second = flagged_source_stages()
    active = sorted({q for o in second if o["kind"] not in ("Reset", "Measure")
                     for q in o["qubits"] if q>=48})
    if len(active)!=2:
        raise ValueError("Published late flag pair changed")
    mapping={q:16+j for j,q in enumerate(active)}
    late=[]
    for o in second:
        if o["kind"]=='Reset' and o["qubits"][0]>=48:
            continue
        late.append(dict(o,qubits=[mapping.get(q,q) for q in o["qubits"]]))
    gates=[o for o in first if o["kind"]!='Measure']
    gates += [op('Reset',(q,)) for q in mapping.values()]
    gates += [o for o in late if o["kind"]!='Measure']
    measurements=[o for o in first if o["kind"]=='Measure']
    measurements += [dict(o,bit=o['bit']+7) for o in late if o['kind']=='Measure']
    return gates+measurements


def partial_graph(check_vertices, bank=16):
    spec = specification()
    check_vertices = tuple(sorted(check_vertices))
    if not check_vertices or not any(set(check_vertices) <= set(c) for c in spec["colors"]):
        raise ValueError("A purification batch must check one independent color subset")
    vertices = sorted(
        set(check_vertices) | {b for a in check_vertices for b in spec["neighbors"][a]}
    )
    mapping = {q: bank + j for j, q in enumerate(vertices)}
    c = Circuit(56)
    for q in vertices:
        c.H(mapping[q])
    for a in check_vertices:
        for b in spec["neighbors"][a]:
            c.CZ(mapping[a], mapping[b])
    prepare = [op("Reset", (mapping[q],)) for q in vertices] + lower(c, "partial_graph_prepare")
    return vertices, mapping, prepare


def coupling_and_readout(check_vertices, vertices, mapping, *, data_bank=0):
    spec = specification()
    c = Circuit(56)
    for q in vertices:
        if q in check_vertices:
            c.CX(mapping[q], data_bank + q)
        else:
            c.CX(data_bank + q, mapping[q])
    h = Circuit(56)
    for q in check_vertices:
        h.H(mapping[q])
    ops = lower(c, "partial_graph_couple") + lower(h, "partial_graph_readout")
    ops += [op("Measure", (mapping[q],), bit=j) for j, q in enumerate(vertices)]
    positions = {q: j for j, q in enumerate(vertices)}
    masks = [sum(1 << positions[q] for q in [a, *spec["neighbors"][a]]) for a in check_vertices]
    return ops, masks


def balanced_subset(color, size=3):
    """Structural screening choice; no hardware or confirmation outcomes used."""
    spec = specification()
    best = None
    for vertices in itertools.combinations(color, min(size, len(color))):
        touched = set(vertices) | {b for a in vertices for b in spec["neighbors"][a]}
        edges = sum(len(spec["neighbors"][a]) for a in vertices)
        score = (len(touched), -edges, tuple(-x for x in vertices))
        if best is None or score > best[0]:
            best = score, vertices
    return list(best[1])
