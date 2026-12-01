"""Tesseract graph factory: generated native Guppy, locally qualified only.

The classical decoder is compiled Guppy logic equivalent to the generated Wasm,
not a foreign Wasm call. Fresh Guppy compilation may change scheduling;
the interface makes no hardware timing claim.
"""
from guppylang import guppy
from guppylang.std.builtins import array
from guppylang.std.lang import owned
from guppylang.std.option import Option, nothing, some
from guppylang.std.quantum import qubit, discard_array, h, x, z, cz
from guppylang.std.qsystem.helios import phased_x, rz, zz_phase, reset, measure
from guppylang.std.angles import angle, pi

@guppy
def decode_record(syndrome: int, flags: int) -> tuple[bool, int]:
    if syndrome < 0 or syndrome >= 256 or flags < 0 or flags >= 256:
        return False, 0
    key = syndrome | (flags << 8)
    if key == 0:
        return True, 0
    if key == 5:
        return True, 257
    if key == 7:
        return True, 0
    if key == 9:
        return True, 4097
    if key == 12:
        return True, 0
    if key == 14:
        return True, 0
    if key == 15:
        return True, 0
    if key == 51:
        return True, 113
    if key == 112:
        return True, 0
    if key == 197:
        return True, 1793
    if key == 201:
        return True, 28673
    if key == 224:
        return True, 0
    if key == 240:
        return True, 0
    if key == 304:
        return True, 0
    if key == 368:
        return True, 0
    if key == 448:
        return True, 0
    if key == 480:
        return True, 0
    if key == 496:
        return True, 0
    if key == 515:
        return True, 0
    if key == 519:
        return True, 0
    if key == 524:
        return True, 0
    if key == 526:
        return True, 0
    if key == 527:
        return True, 0
    return False, 0

@guppy
def _native(data: array[qubit, 16], helpers: array[qubit, 10], fault_mask: int) -> None:
    reset(helpers[0])
    reset(helpers[1])
    reset(helpers[2])
    reset(helpers[3])
    reset(helpers[4])
    reset(helpers[5])
    reset(helpers[6])
    reset(helpers[7])
    reset(helpers[8])
    reset(helpers[9])
    reset(data[0])
    reset(data[1])
    reset(data[2])
    reset(data[3])
    reset(data[4])
    reset(data[5])
    reset(data[6])
    reset(data[7])
    reset(data[8])
    reset(data[9])
    reset(data[10])
    reset(data[11])
    reset(data[12])
    reset(data[13])
    reset(data[14])
    reset(data[15])
    phased_x(data[0], pi*3.5, pi*0.5)
    phased_x(data[1], pi*3.5, pi*0.5)
    phased_x(data[2], pi*3.5, pi*0.5)
    phased_x(data[3], pi*3.5, pi*0.5)
    phased_x(data[4], pi*3.5, pi*0.5)
    phased_x(data[5], pi*2.5, pi*0.5)
    phased_x(data[6], pi*2.5, pi*0.5)
    phased_x(data[7], pi*2.5, pi*0.5)
    phased_x(data[8], pi*3.5, pi*0.5)
    phased_x(data[9], pi*2.5, pi*0.5)
    phased_x(data[10], pi*2.5, pi*0.5)
    phased_x(data[11], pi*2.5, pi*0.5)
    phased_x(data[12], pi*3.5, pi*0.5)
    phased_x(data[13], pi*2.5, pi*0.5)
    phased_x(data[14], pi*2.5, pi*0.5)
    phased_x(data[15], pi*2.5, pi*0.5)
    zz_phase(data[4], data[5], pi*0.5)
    zz_phase(data[8], data[9], pi*0.5)
    zz_phase(data[12], data[13], pi*0.5)
    zz_phase(data[1], data[5], pi*0.5)
    zz_phase(data[4], data[6], pi*0.5)
    zz_phase(data[8], data[10], pi*0.5)
    zz_phase(data[12], data[14], pi*0.5)
    zz_phase(data[1], data[9], pi*0.5)
    zz_phase(data[2], data[6], pi*0.5)
    zz_phase(data[4], data[7], pi*0.5)
    phased_x(data[5], pi*3.5, pi*1.5)
    zz_phase(data[8], data[11], pi*0.5)
    zz_phase(data[12], data[15], pi*0.5)
    zz_phase(data[1], data[13], pi*0.5)
    zz_phase(data[2], data[10], pi*0.5)
    zz_phase(data[3], data[7], pi*0.5)
    phased_x(data[4], pi*2.5, pi*0.0)
    rz(data[5], pi*1.0)
    phased_x(data[6], pi*3.5, pi*1.5)
    phased_x(data[8], pi*2.5, pi*0.0)
    phased_x(data[9], pi*3.5, pi*1.5)
    phased_x(data[12], pi*2.5, pi*0.0)
    zz_phase(data[0], data[4], pi*0.5)
    rz(data[1], pi*0.5)
    zz_phase(data[2], data[14], pi*0.5)
    zz_phase(data[3], data[11], pi*0.5)
    rz(data[6], pi*1.0)
    phased_x(data[7], pi*3.5, pi*1.5)
    rz(data[9], pi*1.0)
    phased_x(data[10], pi*3.5, pi*1.5)
    phased_x(data[13], pi*3.5, pi*1.5)
    zz_phase(data[0], data[8], pi*0.5)
    rz(data[2], pi*0.5)
    zz_phase(data[3], data[15], pi*0.5)
    phased_x(data[4], pi*3.5, pi*0.5)
    rz(data[7], pi*1.0)
    rz(data[10], pi*1.0)
    phased_x(data[11], pi*3.5, pi*1.5)
    rz(data[13], pi*1.0)
    phased_x(data[14], pi*3.5, pi*1.5)
    zz_phase(data[0], data[12], pi*0.5)
    rz(data[3], pi*0.5)
    phased_x(data[8], pi*3.5, pi*0.5)
    rz(data[11], pi*1.0)
    rz(data[14], pi*1.0)
    phased_x(data[15], pi*3.5, pi*1.5)
    rz(data[0], pi*0.5)
    phased_x(data[12], pi*3.5, pi*0.5)
    rz(data[15], pi*1.0)
    if ((fault_mask >> 0) & 1) != 0:
        rz(data[0], pi)
    if ((fault_mask >> 1) & 1) != 0:
        rz(data[1], pi)
    if ((fault_mask >> 2) & 1) != 0:
        rz(data[2], pi)
    if ((fault_mask >> 3) & 1) != 0:
        rz(data[3], pi)
    if ((fault_mask >> 4) & 1) != 0:
        rz(data[4], pi)
    if ((fault_mask >> 5) & 1) != 0:
        phased_x(data[5], pi, pi*0.0)
    if ((fault_mask >> 6) & 1) != 0:
        phased_x(data[6], pi, pi*0.0)
    if ((fault_mask >> 7) & 1) != 0:
        phased_x(data[7], pi, pi*0.0)
    if ((fault_mask >> 8) & 1) != 0:
        rz(data[8], pi)
    if ((fault_mask >> 9) & 1) != 0:
        phased_x(data[9], pi, pi*0.0)
    if ((fault_mask >> 10) & 1) != 0:
        phased_x(data[10], pi, pi*0.0)
    if ((fault_mask >> 11) & 1) != 0:
        phased_x(data[11], pi, pi*0.0)
    if ((fault_mask >> 12) & 1) != 0:
        rz(data[12], pi)
    if ((fault_mask >> 13) & 1) != 0:
        phased_x(data[13], pi, pi*0.0)
    if ((fault_mask >> 14) & 1) != 0:
        phased_x(data[14], pi, pi*0.0)
    if ((fault_mask >> 15) & 1) != 0:
        phased_x(data[15], pi, pi*0.0)
    phased_x(helpers[0], pi*3.5, pi*0.5)
    phased_x(helpers[1], pi*3.5, pi*0.5)
    phased_x(helpers[2], pi*3.5, pi*0.5)
    phased_x(helpers[3], pi*3.5, pi*0.5)
    phased_x(helpers[4], pi*3.5, pi*0.5)
    phased_x(helpers[5], pi*3.5, pi*0.5)
    phased_x(helpers[6], pi*3.5, pi*0.5)
    phased_x(helpers[7], pi*3.5, pi*0.5)
    phased_x(helpers[8], pi*2.5, pi*0.5)
    phased_x(helpers[9], pi*2.5, pi*0.5)
    zz_phase(helpers[0], helpers[9], pi*0.5)
    zz_phase(helpers[4], helpers[8], pi*0.5)
    zz_phase(helpers[1], helpers[9], pi*0.5)
    phased_x(helpers[4], pi*1.0, pi*1.0)
    zz_phase(helpers[5], helpers[8], pi*0.5)
    zz_phase(helpers[4], data[0], pi*0.5)
    zz_phase(helpers[2], helpers[9], pi*0.5)
    phased_x(helpers[5], pi*1.0, pi*1.0)
    zz_phase(helpers[6], helpers[8], pi*0.5)
    phased_x(data[0], pi*2.5, pi*0.0)
    zz_phase(helpers[5], data[2], pi*0.5)
    zz_phase(helpers[4], data[4], pi*0.5)
    zz_phase(helpers[3], helpers[9], pi*0.5)
    phased_x(helpers[6], pi*1.0, pi*1.0)
    zz_phase(helpers[7], helpers[8], pi*0.5)
    zz_phase(helpers[0], data[0], pi*0.5)
    zz_phase(helpers[4], data[1], pi*0.5)
    phased_x(data[2], pi*2.5, pi*0.0)
    phased_x(data[4], pi*2.5, pi*0.0)
    zz_phase(helpers[5], data[6], pi*0.5)
    zz_phase(helpers[6], data[8], pi*0.5)
    phased_x(helpers[7], pi*1.0, pi*1.0)
    phased_x(data[0], pi*3.5, pi*0.5)
    phased_x(data[1], pi*2.5, pi*0.0)
    zz_phase(helpers[5], data[3], pi*0.5)
    zz_phase(helpers[1], data[4], pi*0.5)
    zz_phase(helpers[4], data[5], pi*0.5)
    phased_x(data[6], pi*2.5, pi*0.0)
    phased_x(data[8], pi*2.5, pi*0.0)
    zz_phase(helpers[7], data[10], pi*0.5)
    zz_phase(helpers[6], data[12], pi*0.5)
    zz_phase(helpers[0], data[1], pi*0.5)
    phased_x(data[3], pi*2.5, pi*0.0)
    phased_x(data[4], pi*3.5, pi*0.5)
    phased_x(data[5], pi*2.5, pi*0.0)
    zz_phase(helpers[5], data[7], pi*0.5)
    zz_phase(helpers[2], data[8], pi*0.5)
    zz_phase(helpers[6], data[9], pi*0.5)
    phased_x(data[10], pi*2.5, pi*0.0)
    phased_x(data[12], pi*2.5, pi*0.0)
    zz_phase(helpers[7], data[14], pi*0.5)
    phased_x(helpers[4], pi*1.0, pi*0.0)
    phased_x(data[1], pi*3.5, pi*0.5)
    zz_phase(helpers[0], data[2], pi*0.5)
    zz_phase(helpers[1], data[5], pi*0.5)
    phased_x(data[7], pi*2.5, pi*0.0)
    phased_x(data[8], pi*3.5, pi*0.5)
    phased_x(data[9], pi*2.5, pi*0.0)
    zz_phase(helpers[7], data[11], pi*0.5)
    zz_phase(helpers[3], data[12], pi*0.5)
    zz_phase(helpers[6], data[13], pi*0.5)
    phased_x(data[14], pi*2.5, pi*0.0)
    zz_phase(helpers[4], helpers[8], pi*0.5)
    phased_x(helpers[5], pi*1.0, pi*0.0)
    phased_x(data[2], pi*3.5, pi*0.5)
    zz_phase(helpers[0], data[3], pi*0.5)
    phased_x(data[5], pi*1.0, pi*0.0)
    zz_phase(helpers[1], data[6], pi*0.5)
    zz_phase(helpers[2], data[9], pi*0.5)
    phased_x(data[11], pi*2.5, pi*0.0)
    phased_x(data[12], pi*3.5, pi*0.5)
    phased_x(data[13], pi*2.5, pi*0.0)
    zz_phase(helpers[7], data[15], pi*0.5)
    phased_x(helpers[4], pi*0.5, pi*1.5)
    zz_phase(helpers[5], helpers[8], pi*0.5)
    phased_x(helpers[6], pi*1.0, pi*0.0)
    phased_x(data[3], pi*3.5, pi*0.5)
    phased_x(data[6], pi*1.0, pi*0.0)
    zz_phase(helpers[1], data[7], pi*0.5)
    phased_x(data[9], pi*1.0, pi*0.0)
    zz_phase(helpers[2], data[10], pi*0.5)
    zz_phase(helpers[3], data[13], pi*0.5)
    phased_x(data[15], pi*2.5, pi*0.0)
    zz_phase(helpers[0], helpers[9], pi*0.5)
    rz(helpers[4], pi*1.0)
    phased_x(helpers[5], pi*0.5, pi*1.5)
    zz_phase(helpers[6], helpers[8], pi*0.5)
    phased_x(helpers[7], pi*1.0, pi*0.0)
    phased_x(data[7], pi*1.0, pi*0.0)
    phased_x(data[10], pi*1.0, pi*0.0)
    zz_phase(helpers[2], data[11], pi*0.5)
    phased_x(data[13], pi*1.0, pi*0.0)
    zz_phase(helpers[3], data[14], pi*0.5)
    phased_x(helpers[0], pi*0.5, pi*1.5)
    zz_phase(helpers[1], helpers[9], pi*0.5)
    rz(helpers[5], pi*1.0)
    phased_x(helpers[6], pi*0.5, pi*1.5)
    zz_phase(helpers[7], helpers[8], pi*0.5)
    phased_x(data[11], pi*1.0, pi*0.0)
    phased_x(data[14], pi*1.0, pi*0.0)
    zz_phase(helpers[3], data[15], pi*0.5)
    rz(helpers[0], pi*1.0)
    phased_x(helpers[1], pi*0.5, pi*1.5)
    zz_phase(helpers[2], helpers[9], pi*0.5)
    rz(helpers[6], pi*1.0)
    phased_x(helpers[7], pi*0.5, pi*1.5)
    phased_x(helpers[8], pi*3.5, pi*0.5)
    phased_x(data[15], pi*1.0, pi*0.0)
    rz(helpers[1], pi*1.0)
    phased_x(helpers[2], pi*0.5, pi*1.5)
    zz_phase(helpers[3], helpers[9], pi*0.5)
    rz(helpers[7], pi*1.0)
    rz(helpers[2], pi*1.0)
    phased_x(helpers[3], pi*0.5, pi*1.5)
    phased_x(helpers[9], pi*3.5, pi*0.5)
    rz(helpers[3], pi*1.0)

@guppy
def _attempt(data: array[qubit, 16], fault_mask: int) -> tuple[bool, int, int, int]:
    helpers = array(qubit() for _ in range(10))
    _native(data, helpers, fault_mask)
    flags = 0
    syndrome = 0
    flags = flags | (int(measure(helpers.take(8)).read()) << 0)
    flags = flags | (int(measure(helpers.take(9)).read()) << 1)
    syndrome = syndrome | (int(measure(helpers.take(0)).read()) << 0)
    syndrome = syndrome | (int(measure(helpers.take(1)).read()) << 1)
    syndrome = syndrome | (int(measure(helpers.take(2)).read()) << 2)
    syndrome = syndrome | (int(measure(helpers.take(3)).read()) << 3)
    syndrome = syndrome | (int(measure(helpers.take(4)).read()) << 4)
    syndrome = syndrome | (int(measure(helpers.take(5)).read()) << 5)
    syndrome = syndrome | (int(measure(helpers.take(6)).read()) << 6)
    syndrome = syndrome | (int(measure(helpers.take(7)).read()) << 7)
    helpers.discard_all_taken()
    keep, frame = decode_record(syndrome, flags)
    for j in range(16):
        if ((frame >> j) & 1) != 0:
            rz(data[j], pi)
    return keep, syndrome, flags, frame

@guppy
def prepare_once(data: array[qubit, 16]) -> tuple[bool, int, int, int]:
    """Overwrite data with one factory attempt; caller must inspect keep."""
    return _attempt(data, 0)

@guppy
def _resource(max_attempts: int, fault_mask: int) -> tuple[Option[array[qubit, 16]], int]:
    if max_attempts < 1:
        return nothing(), 0
    data = array(qubit() for _ in range(16))
    attempts = 0
    ready = False
    while attempts < max_attempts and not ready:
        ready, syndrome, flags, frame = _attempt(data, fault_mask)
        attempts += 1
    if ready:
        return some(data), attempts
    discard_array(data)
    return nothing(), attempts

@guppy
def graph_resource(max_attempts: int) -> tuple[Option[array[qubit, 16]], int]:
    """Return live corrected qubits or nothing; bounded retries count all attempts."""
    return _resource(max_attempts, 0)

@guppy
def extract_edge(graph: array[qubit, 16] @ owned) -> array[qubit, 2]:
    """Z-delete other vertices and correct measurement byproducts; keep edge 0--5."""
    f0 = False
    f5 = False
    m = measure(graph.take(1)).read()
    f5 = f5 != m
    m = measure(graph.take(2)).read()
    m = measure(graph.take(3)).read()
    m = measure(graph.take(4)).read()
    f5 = f5 != m
    m = measure(graph.take(6)).read()
    f0 = f0 != m
    m = measure(graph.take(7)).read()
    f0 = f0 != m
    m = measure(graph.take(8)).read()
    m = measure(graph.take(9)).read()
    f0 = f0 != m
    m = measure(graph.take(10)).read()
    f0 = f0 != m
    m = measure(graph.take(11)).read()
    f0 = f0 != m
    m = measure(graph.take(12)).read()
    m = measure(graph.take(13)).read()
    f0 = f0 != m
    m = measure(graph.take(14)).read()
    f0 = f0 != m
    m = measure(graph.take(15)).read()
    f0 = f0 != m
    if f0:
        z(graph[0])
    if f5:
        z(graph[5])
    edge = array(graph.take(0), graph.take(5))
    graph.discard_all_taken()
    return edge

@guppy
def extract_links(graph: array[qubit, 16] @ owned) -> array[qubit, 6]:
    """Extract disjoint graph edges (1,5), (2,10), (3,15), with byproduct correction."""
    frame = 0
    m = measure(graph.take(0)).read()
    if m:
        frame = frame ^ 42
    m = measure(graph.take(4)).read()
    if m:
        frame = frame ^ 2
    m = measure(graph.take(6)).read()
    if m:
        frame = frame ^ 4
    m = measure(graph.take(7)).read()
    if m:
        frame = frame ^ 16
    m = measure(graph.take(8)).read()
    if m:
        frame = frame ^ 8
    m = measure(graph.take(9)).read()
    if m:
        frame = frame ^ 1
    m = measure(graph.take(11)).read()
    if m:
        frame = frame ^ 16
    m = measure(graph.take(12)).read()
    if m:
        frame = frame ^ 32
    m = measure(graph.take(13)).read()
    if m:
        frame = frame ^ 1
    m = measure(graph.take(14)).read()
    if m:
        frame = frame ^ 4
    if ((frame >> 0) & 1) != 0:
        z(graph[1])
    if ((frame >> 1) & 1) != 0:
        z(graph[5])
    if ((frame >> 2) & 1) != 0:
        z(graph[2])
    if ((frame >> 3) & 1) != 0:
        z(graph[10])
    if ((frame >> 4) & 1) != 0:
        z(graph[3])
    if ((frame >> 5) & 1) != 0:
        z(graph[15])
    result = array(graph.take(1), graph.take(5), graph.take(2), graph.take(10), graph.take(3), graph.take(15))
    graph.discard_all_taken()
    return result

@guppy
def rz_via_link(data: qubit @ owned, edge: array[qubit, 2] @ owned, theta: angle) -> qubit:
    """Consume one prepared graph edge to teleport Rz(theta); angle remains online."""
    cz(data, edge[0])
    rz(data, theta)
    h(data)
    a = measure(data).read()
    h(edge[0])
    b = measure(edge.take(0)).read()
    result = edge.take(1)
    edge.discard_all_taken()
    if a:
        z(result)
    if b:
        x(result)
    return result

@guppy
def rz_via_graph(data: qubit @ owned, graph: array[qubit, 16] @ owned, theta: angle) -> qubit:
    """Convenience single-port consumer; use extract_links for three ports per graph."""
    return rz_via_link(data, extract_edge(graph), theta)

@guppy
def stabilizer_test(graph: array[qubit, 16] @ owned, generator: int) -> bool:
    """Destructive diagnostic only; True means the sampled generator passed."""
    if generator < 0 or generator >= 16:
        discard_array(graph)
        return False
    mask = 0
    if generator == 0:
        mask = 61153
    if generator == 1:
        mask = 8738
    if generator == 2:
        mask = 17476
    if generator == 3:
        mask = 34952
    if generator == 4:
        mask = 240
    if generator == 5:
        mask = 51
    if generator == 6:
        mask = 85
    if generator == 7:
        mask = 153
    if generator == 8:
        mask = 3840
    if generator == 9:
        mask = 771
    if generator == 10:
        mask = 1285
    if generator == 11:
        mask = 2313
    if generator == 12:
        mask = 61440
    if generator == 13:
        mask = 12291
    if generator == 14:
        mask = 20485
    if generator == 15:
        mask = 36873
    h(graph[generator])
    parity = False
    for j in range(16):
        m = measure(graph.take(j)).read()
        if ((mask >> j) & 1) != 0:
            parity = parity != m
    graph.discard_all_taken()
    return not parity
