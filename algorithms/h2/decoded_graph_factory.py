"""Known-state Tesseract graph preparation with repeated syndrome recovery.

This is a 16-qubit *known graph* factory, not an unknown-input logical decoder.
Its full-rank stabilizer syndrome specifies a graph-basis Pauli correction.
Two independent extraction banks must agree, all hook flags must be zero,
and recovery is restricted to a fixed whitelist of single-Pauli syndromes.
All 40 helper measurements are deferred until extraction is complete. There
are no helper resets or measurement-dependent decisions beside the live graph.
The 16 data + 32 parity + 8 flag wires fit the 56-qubit H2 footprint.
"""

import json
from functools import lru_cache
from pathlib import Path

import numpy as np
import stim
import wasmtime
from pytket import Circuit

from algorithms.h2.noise import PROFILES, gate_probability
from algorithms.h2.tesseract_graph_factory import (
    graph_generators, source_operations, specification,
)
from algorithms.h2.tesseract_graph_program import GraphProgram, wasm_runtime
from src.graph_factory.core import lower, op, physical, published_preparation
from src.graph_factory.simulation import gate_circuit


@lru_cache(None)
def extraction_generators():
    """Seven X and nine Z weight-four generators of the exact pure source.

    They include logical/gauge state information. They must never be used to
    measure or reset an unknown encoded input's logical state.
    """
    supports = [("X", [4 * r + c for r in range(4)]) for c in range(4)]
    supports += [("X", list(range(4 * r, 4 * r + 4))) for r in (1, 2, 3)]
    # Z rectangles use columns a and 3 in rows 0 and b//4.
    supports += [("Z", [a, 3, b + a, b + 3])
                 for a in (0, 1, 2) for b in (4, 8, 12)]
    sim = stim.TableauSimulator()
    sim.set_num_qubits(16)
    physical(published_preparation(False, logical_plus=False), sim)
    transformed = []
    for axis, sites in supports:
        p = stim.PauliString(16)
        for q in sites:
            p[q] = 1 if axis == "X" else 3
        if sim.peek_observable_expectation(p) != 1:
            raise ValueError("Check does not stabilize the published Tesseract source")
        for q in specification()["lc_hadamards"]:
            p[q] = {0: 0, 1: 3, 3: 1}[p[q]]
        # The LC's Z corrections conjugate any X term.
        if sum(bool(specification()["lc_z_correction"] >> q & 1)
               for q in range(16) if p[q] == 1) & 1:
            p.sign = -1
        transformed.append(p)
    # A full-rank X component is the graph-basis generator change of basis.
    inverse_columns(tuple(sum((p[q] in (1, 2)) << q for q in range(16))
                          for p in transformed))
    return tuple(transformed)


@lru_cache(None)
def inverse_columns(rows):
    augmented = [int(row) | (1 << (16 + j)) for j, row in enumerate(rows)]
    for q in range(16):
        chosen = next((j for j in range(q, 16) if augmented[j] >> q & 1), None)
        if chosen is None:
            raise ValueError("Syndrome is not complete for the known graph")
        augmented[q], augmented[chosen] = augmented[chosen], augmented[q]
        for j in range(16):
            if j != q and augmented[j] >> q & 1:
                augmented[j] ^= augmented[q]
    return tuple(sum(((augmented[q] >> (16 + j)) & 1) << q for q in range(16))
                 for j in range(16))


@lru_cache(None)
def correction_columns():
    return inverse_columns(tuple(sum((p[q] in (1, 2)) << q for q in range(16))
                                 for p in extraction_generators()))


# Frozen from recovery_risk_table(): zero plus single-Pauli classes whose
# exact <=2-location conditional model risk is no greater than the zero
# class. This is a design heuristic, not an all-orders safety guarantee.
CONFIDENT_SYNDROMES = (
    0,17,18,20,24,33,34,36,40,65,66,68,72,145,289,577,1042,2082,4162,
    8212,9344,9368,16420,18688,18728,32836,37376,37448,
)


@lru_cache(None)
def recoverable_syndromes(conservative=True):
    """Zero or a single physical Pauli, optionally filtered by native risk.

    Agreement alone is insufficient evidence to correct arbitrary multi-fault
    patterns. The default also excludes classes that are unusually vulnerable
    to two false readouts. Tables never use an assay's expected answer or
    terminal bits. Fault-model screening is separate from fresh confirmation.
    """
    if conservative:
        return CONFIDENT_SYNDROMES
    result = {0}
    for q in range(16):
        for axis in (1,2,3):
            result.add(sum(int(p[q] not in (0,axis))<<j
                           for j,p in enumerate(extraction_generators())))
    return tuple(sorted(result))


def decode(first, second, first_flags, second_flags, *, correct=True, conservative=True):
    if any(type(v) is not int or not 0 <= v < (65536 if j < 2 else 16)
           for j, v in enumerate((first, second, first_flags, second_flags))):
        raise ValueError("Decoder expects two 16-bit syndromes and two 4-bit flag words")
    keep = first == second and not (first_flags or second_flags)
    keep &= first in recoverable_syndromes(conservative) if correct else first == 0
    frame = 0
    if keep:
        for j, column in enumerate(correction_columns()):
            if first >> j & 1:
                frame ^= column
    return int(keep), frame


def extraction_round(which):
    """Controlled stabilizers with one shared hook flag per four checks.

    Each round has independent flags. The flag's two contacts surround every
    parity ancilla's four data contacts; flags never touch data. Checks are
    complete commuting instruments, with no unsafe pulse interleaving.
    """
    circuit = Circuit(56)
    for j, p in enumerate(extraction_generators()):
        helper, flag = 16 + 16 * which + j, 48 + 4 * which + j // 4
        circuit.H(helper).CX(helper, flag)
        for q, axis in enumerate(p):
            if axis == 1:
                circuit.CX(helper, q)
            elif axis == 3:
                circuit.CZ(helper, q)
            elif axis:
                raise ValueError("Unexpected non-CSS transformed generator")
        circuit.CX(helper, flag)
        if p.sign.real < 0:
            circuit.Z(helper)
        circuit.H(helper)
    return lower(circuit, "known_graph_syndrome")


class DecodedGraphProgram(GraphProgram):
    def __init__(self, *, correct=True, conservative=True, mode="resource", source_fault=None):
        if mode not in ("resource", "resource_dfe", "teleport"):
            raise ValueError("Unsupported graph consumer")
        self.name = "decoded_graph" if correct else "strict_graph_control"
        self.mode, self.source_fault = mode, source_fault
        self.config = dict(correct=bool(correct), tesseract=True, rounds=2,
                           deferred_helper_readout=True, unknown_input_decoder=False,
                           conservative_recovery=bool(conservative))
        self.registers, self.ir, self.history, self.patterns = {}, [], [], []
        for name, width in (("resource_ready", 1), ("accepted", 1), ("coin", 1),
                            ("choice", 2), ("frame", 4), ("graph_frame", 16),
                            ("terminal", 20 if mode == "teleport" else 16)):
            self.reg(name, width)
            self.set(name, int(name == "resource_ready"))
        # Reset every helper before preparing data. No live-data helper reset.
        self.native([op("Reset", (q,)) for q in range(16, 56)], "factory_helper_init")
        self.native([op("Barrier", range(56))], "factory_helper_init_fence")
        self.native(source_operations(), "factory_tesseract_source")
        if source_fault is not None:
            axis, q = source_fault
            if axis not in "XYZ" or not 0 <= q < 16:
                raise ValueError("Invalid source fault")
            self.native(lower(getattr(Circuit(56), axis)(q)), "factory_injected_fault")
        for which in range(2):
            self.native(extraction_round(which), f"factory_extraction_{which}")
        self.native([op("Barrier", range(56))], "factory_readout_fence")
        words, flags = [], []
        for which in range(2):
            word = self.native([op("Measure", (16 + 16 * which + j,), bit=j)
                                for j in range(16)], f"factory_syndrome_readout_{which}")
            flag = self.native([op("Measure", (48 + 4 * which + j,), bit=j)
                                for j in range(4)], f"factory_flag_readout_{which}")
            words.append(word)
            flags.append(flag)
        args = [words[0], words[1], flags[0], flags[1], self.const(int(correct))]
        self.call("graph_keep", args, "resource_ready")
        self.call("graph_recovery", [*args[:4]], "graph_frame")
        for q in range(16):
            # Z is a real exported virtual frame change, not post-hoc scoring.
            self.native(lower(Circuit(56).Z(q)), f"factory_Z_recovery_{q}",
                        self.guard("graph_frame", bit=q))
        self.native([op("Barrier", range(56))], "factory_ready_fence")
        self.copy("resource_ready", "accepted")
        self.factory_stop = len(self.ir)
        if mode == "teleport":
            self.consume()
        if mode == "resource_dfe":
            self.fidelity_sampling()
            return
        guard = self.guard("accepted")
        self.native([op("Reset", (55,))] + lower(Circuit(56).H(55))
                    + [op("Measure", (55,), bit=0)], "post_acceptance_random_basis", guard, "coin")
        self.call("choose", ["accepted", "coin"], "choice")
        groups = (specification()["colors"] if mode == "resource"
                  else [list(range(16)) + list(range(48, 52)), []])
        for j, sites in enumerate(groups):
            c = Circuit(56)
            for q in sites:
                c.H(q)
            self.native(lower(c), f"terminal_basis_{j}", self.guard("choice", 1 + 2 * j))
        readout = [(q, q) for q in range(16)]
        if mode == "teleport":
            readout += [(48 + j, 16 + j) for j in range(4)]
        self.native([op("Measure", (q,), bit=bit) for q, bit in readout],
                    "terminal_graph_readout", guard, "terminal")

    def wasm(self):
        wat, _ = super().wasm()
        frame = "(i32.const 0)"
        for j, column in enumerate(correction_columns()):
            frame = f"(i32.xor {frame} (select (i32.const {column}) (i32.const 0) (i32.and (local.get $a) (i32.const {1 << j}))))"
        trusted = '(i32.const 0)'
        for syndrome in recoverable_syndromes(self.config['conservative_recovery']):
            trusted = f'(i32.or {trusted} (i32.eq (local.get $a) (i32.const {syndrome})))'
        extra = f"""
        (func $trusted (param $a i32) (result i32) {trusted})
        (func $consistent (param $a i32) (param $b i32) (param $f i32) (param $g i32) (result i32)
          (i32.and (i32.eq (local.get $a) (local.get $b)) (i32.eqz (i32.or (local.get $f) (local.get $g)))))
        (func (export "graph_keep") (param $a i32) (param $b i32) (param $f i32) (param $g i32) (param $correct i32) (result i32)
          (i32.and (call $consistent (local.get $a) (local.get $b) (local.get $f) (local.get $g))
             (select (call $trusted (local.get $a)) (i32.eqz (local.get $a)) (local.get $correct))))
        (func (export "graph_recovery") (param $a i32) (param $b i32) (param $f i32) (param $g i32) (result i32)
          (select {frame} (i32.const 0) (i32.and (call $trusted (local.get $a))
             (call $consistent (local.get $a) (local.get $b) (local.get $f) (local.get $g)))))
        """
        wat = wat.rstrip()[:-1] + extra + ")"
        return wat, bytes(wasmtime.wat2wasm(wat))

    def export(self, folder):
        manifest = super().export(folder)
        manifest.update(target=specification()["target"],
                        known_state_only=True,
                        decoder_contract="Repeated complete known-graph syndromes must agree; both independent flag banks zero; fixed syndrome whitelist with optional native fault-risk filter; physical virtual-Z recovery before release.",
                        syndrome_generators=[str(p) for p in extraction_generators()],
                        correction_columns=list(correction_columns()),
                        recoverable_syndromes=list(recoverable_syndromes(self.config['conservative_recovery'])),
                        no_new_remote_execution=True,
                        factory_stop=self.factory_stop)
        Path(folder, "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        return manifest


def compile_local(program, *, ideal=False, idle_z=0.0, measurement_z=0.0,
                  injected_pauli=None, native_noise_scale=1.0):
    """Exact full graph circuit with explicit, uncalibrated memory stresses.

    idle_z is per native entangler on each other data/helper qubit. It is an
    exposure proxy, not a gate duration. measurement_z applies once to each
    live data qubit across the deferred helper-readout interval. Neither rate
    is represented as measured H2 timing or inferred from a handful of runs.
    The ideal final stabilizer projector is diagnostic only.
    """
    if not 0 <= idle_z <= .5 or not 0 <= measurement_z <= .5 or native_noise_scale < 0:
        raise ValueError("Invalid local noise parameters")
    c, measurements = stim.Circuit(), {}
    noise = {k: (0 if ideal else v * native_noise_scale) for k, v in PROFILES['H2-1'].items()}
    memory_inserted = False
    for index, instruction in enumerate(program.ir[:program.factory_stop]):
        if instruction['kind'] != 'native' or instruction['name'].startswith('factory_Z_recovery_'):
            continue
        positions = []
        for o in instruction['operations']:
            kind, qs = o['kind'], o['qubits']
            if kind == 'Barrier':
                continue
            if kind == 'Reset':
                c.append('R', qs)
                if noise['p_init']:
                    c.append('X_ERROR', qs, noise['p_init'])
            elif kind == 'Measure':
                if not memory_inserted and measurement_z:
                    c.append('Z_ERROR', range(16), measurement_z)
                    memory_inserted = True
                positions.append((c.num_measurements, o['bit']))
                c.append('M', qs, noise['p_meas'])
            else:
                c += gate_circuit(kind, tuple(o['params']), tuple(qs))
                p = gate_probability(o, noise)
                if p:
                    c.append('DEPOLARIZE2' if len(qs) == 2 else 'DEPOLARIZE1', qs, p)
                if idle_z and kind == 'ZZPhase':
                    c.append('Z_ERROR', [q for q in range(56) if q not in qs], idle_z)
        if positions:
            measurements[instruction['dest']] = positions
        if instruction['name'] == 'factory_tesseract_source' and injected_pauli is not None:
            axis, q = injected_pauli
            c.append(axis, [q])
    diagnostic_start = c.num_measurements
    from algorithms.h2.quantum_relay import mpp
    for p in graph_generators():
        mpp(c, p)
    return c, measurements, diagnostic_start


def local_sample(program, shots, seed, **noise):
    """Full-state projector after actual Wasm recovery; no terminal filtering.

    Wasm is called on every distinct observed syndrome/flag tuple. Equivalent
    outcomes share a cached call, not a surrogate Python decision function.
    """
    c, measurements, start = compile_local(program, **noise)
    bits = c.compile_sampler(seed=seed).sample(shots)
    names = ['factory_syndrome_readout_0', 'factory_syndrome_readout_1',
             'factory_flag_readout_0', 'factory_flag_readout_1']
    by_stage = {i['name']:i['dest'] for i in program.ir if i['kind']=='native'}
    words = []
    for name in names:
        value = np.zeros(shots, np.uint32)
        for position, bit in measurements[by_stage[name]]:
            value |= bits[:,position].astype(np.uint32) << bit
        words.append(value)
    tuples = np.stack(words,axis=1)
    unique, inverse = np.unique(tuples,axis=0,return_inverse=True)
    engine,module = wasm_runtime(program.wasm()[1])
    store = wasmtime.Store(engine)
    functions = wasmtime.Instance(store,module,[]).exports(store)
    keep, frames = np.zeros(len(unique),bool),np.zeros(len(unique),np.uint32)
    for j, row in enumerate(unique):
        args = list(map(int,row))
        keep[j] = bool(functions['graph_keep'](store,*args,int(program.config['correct'])))
        frames[j] = functions['graph_recovery'](store,*args)
    keep,frames = keep[inverse],frames[inverse]
    # Graph generator K_q anticommutes with exactly physical Z_q.
    state = bits[:,start:start+16].copy()
    for q in range(16):
        state[:,q] ^= ((frames >> q)&1).astype(bool)
    bad = state.any(axis=1)
    accepted = int(keep.sum())
    native = [o for i in program.ir[:program.factory_stop] if i['kind']=='native'
              and not i['name'].startswith('factory_Z_recovery_') for o in i['operations']]
    cost = [sum(o['kind']=='PhasedX' for o in native),sum(o['kind']=='ZZPhase' for o in native),
            sum(o['kind'] in ('Reset','Measure') for o in native)]
    return dict(attempts=shots,accepted=accepted,accepted_bad=int((keep&bad).sum()),
                accepted_state_error=float((keep&bad).sum()/accepted) if accepted else None,
                recovered_nonzero=int((keep&(words[0]!=0)).sum()),
                untrusted_agreement_rejections=int(((words[0]==words[1]) &
                    ~np.isin(words[0],recoverable_syndromes(program.config['conservative_recovery'])) & ((words[2]|words[3])==0)).sum()),
                syndrome_disagreements=int((words[0]!=words[1]).sum()),
                flag_rejections=int(((words[2]|words[3])!=0).sum()),
                executed_native_counts=[n*shots for n in cost],
                entanglers_per_accepted=cost[1]*shots/accepted if accepted else None,
                distinct_wasm_decisions=len(unique),model=noise,
                metric='Full 16-generator graph-state projector, with ideal diagnostic only; local noise model, not H2 certification')


def direct_sample(shots, seed, *, ideal=False, idle_z=0.0,
                  measurement_z=0.0, native_noise_scale=1.0):
    """Same 21-entangler source and full-state diagnostic, without extraction.

    There is no mid-circuit readout in direct preparation, so measurement_z
    adds no artificial factory wait to this control.
    """
    noise = {k:(0 if ideal else v*native_noise_scale) for k,v in PROFILES['H2-1'].items()}
    c = stim.Circuit()
    for o in source_operations():
        kind, qs = o['kind'], o['qubits']
        if kind == 'Reset':
            c.append('R',qs)
            if noise['p_init']:
                c.append('X_ERROR',qs,noise['p_init'])
        else:
            c += gate_circuit(kind,tuple(o['params']),tuple(qs))
            p = gate_probability(o,noise)
            if p:
                c.append('DEPOLARIZE2' if len(qs)==2 else 'DEPOLARIZE1',qs,p)
            if idle_z and kind=='ZZPhase':
                c.append('Z_ERROR',[q for q in range(16) if q not in qs],idle_z)
    from algorithms.h2.quantum_relay import mpp
    for p in graph_generators():
        mpp(c,p)
    bad = int(c.compile_sampler(seed=seed).sample(shots).any(axis=1).sum())
    return dict(attempts=shots,accepted=shots,accepted_bad=bad,
                accepted_state_error=bad/shots,recovered_nonzero=0,
                executed_entanglers=21*shots,entanglers_per_accepted=21,
                metric='Same full known-graph projector as factory; ideal diagnostic; local model only')


def single_fault_audit(program):
    """Exhaust the local native stochastic locations, including readout.

    The reverse Pauli propagation is independent of the sampling/decoder.
    Nonzero syndromes are decoded by actual Wasm. A single accepted residual
    state fault is reported, even when it is a correctable physical error.
    This is not an all-orders or coherent-noise certificate.
    """
    from types import SimpleNamespace
    from collections import Counter
    from algorithms.h2.precision_faults import catalog

    c,words,start = compile_local(program)
    data = catalog(SimpleNamespace(config={'readin':'zero'},circuit=c,
                                   diagnostic_start=start,stages=[],detector_masks=[]))
    stages = ['factory_syndrome_readout_0','factory_syndrome_readout_1',
              'factory_flag_readout_0','factory_flag_readout_1']
    dests = {i['name']:i['dest'] for i in program.ir if i['kind']=='native'}
    engine,module = wasm_runtime(program.wasm()[1])
    store = wasmtime.Store(engine)
    f = wasmtime.Instance(store,module,[]).exports(store)
    counts = Counter()
    first_order_bad_probability = 0.0
    witness = None
    for event in data['events']:
        values = [sum(((event['response']>>pos)&1)<<bit for pos,bit in words[dests[s]])
                  for s in stages]
        keep = f['graph_keep'](store,*values,int(program.config['correct']))
        frame = f['graph_recovery'](store,*values)
        bad = bool((event['response']>>start)^frame)
        if not keep:
            counts['rejected'] += 1
        elif bad:
            counts['accepted_state_bad'] += 1
            first_order_bad_probability += event['probability']
            if values[0]:
                counts['nonzero_recovery_state_bad'] += 1
            witness = witness or event
        else:
            counts['accepted_exact_state'] += 1
            if values[0]:
                counts['nonzero_recovery_exact_state'] += 1
    return dict(native_locations=len(data['locations']),fault_alternatives=len(data['events']),
                outcomes=dict(counts),first_order_bad_probability_sum=first_order_bad_probability,
                residual_state_fault_witness=witness,
                scope='Exhaustive single-location Pauli audit. Accepted residual faults exist; no claim of zero single-fault graph infidelity or all-orders fault tolerance.')


def recovery_risk_table():
    """Reproduce the conservative whitelist from exclusive native faults.

    Sum probabilities relative to the common zero-fault probability for
    exactly zero, one and two distinct faulty locations. The common factor
    cancels in conditional ratios. Alternatives at one location never pair.
    Three-or-more faults and non-Pauli mechanisms remain outside this table.
    """
    from collections import defaultdict
    from types import SimpleNamespace
    from algorithms.h2.precision_faults import catalog

    program=DecodedGraphProgram(conservative=False)
    circuit,_,start=compile_local(program)
    if start!=40:
        raise ValueError('Risk-table measurement layout changed')
    data=catalog(SimpleNamespace(config={'readin':'zero'},circuit=circuit,
                                diagnostic_start=start,stages=[],detector_masks=[]))
    frame=np.zeros(65536,np.uint32)
    for j,column in enumerate(correction_columns()):
        frame^=(((np.arange(65536)>>j)&1)*column).astype(np.uint32)
    groups=defaultdict(list)
    total,bad=np.zeros(65536),np.zeros(65536)
    total[0]=1
    for event in data['events']:
        response=event['response']
        a,b=response&65535,(response>>20)&65535
        flags=((response>>16)&15)|(((response>>36)&15)<<4)
        detector=(a^b)|(flags<<16)
        residual=(response>>40)^int(frame[a])
        odds=event['probability']/(1-data['locations'][event['location']]['probability'])
        groups[detector].append((a,residual,odds,event['location']))
        if detector==0:
            total[a]+=odds
            if residual:
                bad[a]+=odds
    for entries in groups.values():
        if len(entries)<2:
            continue
        a=np.array([v[0] for v in entries],np.uint32)
        residual=np.array([v[1] for v in entries],np.uint32)
        weight=np.array([v[2] for v in entries])
        location=np.array([v[3] for v in entries])
        for j in range(len(entries)-1):
            valid=location[j+1:]!=location[j]
            syndromes=a[j]^a[j+1:][valid]
            weights=weight[j]*weight[j+1:][valid]
            total+=np.bincount(syndromes,weights=weights,minlength=65536)
            bad+=np.bincount(syndromes,weights=weights*(residual[j]!=residual[j+1:][valid]),minlength=65536)
    zero_risk=bad[0]/total[0]
    rows=[dict(syndrome=s,conditional_risk=bad[s]/total[s] if total[s] else None,
               approved=bool(total[s] and bad[s]/total[s]<=zero_risk))
          for s in recoverable_syndromes(False)]
    selected=[r['syndrome'] for r in rows if r['approved']]
    if selected!=list(CONFIDENT_SYNDROMES):
        raise ValueError('Frozen confidence table differs from the native fault model')
    return dict(rows=rows,selected=selected,zero_class_conditional_risk=float(zero_risk),
                scope='Exact zero/one/two-location relative contributions. Screening heuristic only, not an all-orders risk bound; requires independent confirmation.')
