"""Small Tesseract known-graph factories with fault-supported Wasm recovery.

One bank of low-weight CSS checks replaces two complete graph check banks.
Same-axis contacts commute and are interleaved; helper readout is deferred.
The complete sixteen-generator graph state remains the quality endpoint.
No unknown logical input is measured or restored by this known-state decoder.
"""

import json
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import stim
import wasmtime
from pytket import Circuit

from algorithms.h2.decoded_graph_factory import DecodedGraphProgram
from algorithms.h2.noise import PROFILES, gate_probability
from algorithms.h2.precision_faults import catalog
from algorithms.h2.quantum_relay import mpp
from algorithms.h2.tesseract_graph_factory import graph_generators, lc_operations, specification
from algorithms.h2.tesseract_graph_program import GraphProgram, wasm_runtime
from src.graph_factory.core import lower, op, physical, published_preparation
from src.graph_factory.simulation import gate_circuit


@lru_cache(None)
def css_checks():
    labels = []
    for direction in ("row", "column"):
        for j in range(4):
            sites = list(range(4*j,4*j+4)) if direction=="row" else [4*r+j for r in range(4)]
            labels.append(("X",tuple(sites)))
    for rows in combinations(range(4),2):
        for cols in combinations(range(4),2):
            labels.append(("Z",tuple(4*r+c for r in rows for c in cols)))
    sim=stim.TableauSimulator()
    sim.set_num_qubits(16)
    physical(published_preparation(False,logical_plus=False),sim)
    for axis,sites in labels:
        p=stim.PauliString(16)
        for q in sites:
            p[q]=1 if axis=="X" else 3
        if sim.peek_observable_expectation(p)!=1:
            raise ValueError("Check is not in the known Tesseract target")
    return tuple(labels)


def tile_checks():
    wanted=[]
    for rows in ((0,1),(2,3)):
        for cols in ((0,1),(2,3)):
            wanted.append(("Z",tuple(4*r+c for r in rows for c in cols)))
    return tuple(css_checks().index(label) for label in wanted)


def recipes():
    tiles=tile_checks()
    result={"rows8":tuple(range(4))+tiles,"columns8":tuple(range(4,8))+tiles}
    # Independent known-state CSS generators, truncated variants require
    # complete single-Pauli coverage in selection, not presumed code distance.
    base=list(range(4))+list(tiles)
    for count in (9,10,12,16):
        chosen=base.copy()
        remaining=[j for j in range(8,len(css_checks())) if j not in base]
        while len(chosen)<count:
            best=max(remaining,key=lambda j: _split_score(chosen,j))
            chosen.append(best)
            remaining.remove(best)
        result[f"rows{count}"]=tuple(chosen)
    return result


def _split_score(chosen,candidate):
    old=defaultdict(list)
    for q in range(16):
        for axis in ("X","Y","Z"):
            bits=sum(int(q in css_checks()[j][1] and axis!=css_checks()[j][0])<<k
                     for k,j in enumerate(chosen))
            old[bits].append((q,axis))
    label,sites=css_checks()[candidate]
    return sum(sum(q in sites and axis!=label for q,axis in group)*
               sum(not(q in sites and axis!=label) for q,axis in group)
               for group in old.values())


def extraction(indices,flagged,hook=None):
    """Safe parallelization within each commuting CSS-axis block."""
    n=len(indices)
    c=Circuit(56)
    for axis in ("Z","X"):
        group=[(j,css_checks()[index][1]) for j,index in enumerate(indices)
               if css_checks()[index][0]==axis]
        for j,_ in group:
            c.H(16+j)
            if flagged:
                c.CX(16+j,16+n+j)
        # Each controlled-Pauli contact has the same axis in this block.
        # Reordering contacts across different helpers is exactly commuting.
        for step in range(4):
            for j,sites in group:
                (c.CX if axis=="X" else c.CZ)(16+j,sites[step])
            if hook and hook[0] in [j for j,_ in group] and step==hook[1]:
                getattr(c,hook[2])(16+hook[0])
        for j,_ in group:
            if flagged:
                c.CX(16+j,16+n+j)
            c.H(16+j)
    return lower(c,"compact_css_extraction")


def wasm_bank(tables,patterns=()):
    # Superset also runs the archived repeated-bank control unchanged.
    base=DecodedGraphProgram()
    base.patterns=list(patterns)
    wat,_=base.wasm()
    keep_branches,frame_branches=[],[]
    for index,table in enumerate(tables):
        keep="(i32.const 0)"
        frame=""
        for key,value in sorted(table.items()):
            condition=f"(i32.eq (local.get $key) (i32.const {key}))"
            keep=f"(i32.or {keep} {condition})"
            frame+=f"(if {condition} (then (return (i32.const {value}))))"
        which=f"(i32.eq (local.get $which) (i32.const {index}))"
        keep_branches.append(f"(if {which} (then (return {keep})))")
        frame_branches.append(f"(if {which} (then {frame}))")
    key="(local.set $key (i32.or (local.get $syndrome) (i32.shl (local.get $flags) (local.get $width))))"
    params="(param $syndrome i32) (param $flags i32) (param $width i32) (param $which i32)"
    extra=f"""
      (func (export "compact_keep") {params} (result i32) (local $key i32)
        {key} {''.join(keep_branches)} (i32.const 0))
      (func (export "compact_frame") {params} (result i32) (local $key i32)
        {key} {''.join(frame_branches)} (i32.const 0))
    """
    wat=wat.rstrip()[:-1]+extra+")"
    return wat,bytes(wasmtime.wat2wasm(wat))


class CompactGraphProgram(GraphProgram):
    def __init__(self,indices,*,flagged=True,table=None,tables=None,which=0,
                 mode="resource_dfe",source_fault=None,hook=None,name="compact_graph"):
        if mode not in ("resource","resource_dfe","teleport"):
            raise ValueError("Unknown consumer")
        self.indices=tuple(indices)
        n=len(self.indices)
        if not 1<=n<=16 or len(set(self.indices))!=n:
            raise ValueError("Distinct checks, at most sixteen")
        if hook and (not 0<=hook[0]<n or not 0<=hook[1]<4 or hook[2] not in 'XYZ'):
            raise ValueError('Invalid injected helper hook')
        self.name,self.mode,self.source_fault=name,mode,source_fault
        self.config=dict(check_indices=list(self.indices),flagged=bool(flagged),
                         known_state_only=True,css_until_release=True,rounds=1,
                         flags_measured_first=True,injected_helper_hook=hook)
        self.tables=tables if tables is not None else [table or {0:0}]
        self.which=which
        self.registers,self.ir,self.history,self.patterns={ },[],[],[]
        for field,width in (("resource_ready",1),("accepted",1),("coin",1),("choice",2),
                            ("frame",4),("graph_frame",16),("terminal",20 if mode=="teleport" else 16)):
            self.reg(field,width)
            self.set(field,int(field=="resource_ready"))
        self.factory_qubits=16+n*(2 if flagged else 1)
        self.native([op("Reset",(q,)) for q in range(16,self.factory_qubits)],"compact_helper_init")
        self.native([op("Barrier",range(self.factory_qubits))],"compact_helper_fence")
        self.native([op("Reset",(q,)) for q in range(16)]+published_preparation(False,logical_plus=False),
                    "compact_tesseract_source")
        if source_fault:
            faults=[source_fault] if isinstance(source_fault[0],str) else source_fault
            c=Circuit(56)
            for axis,q in faults:
                if axis not in 'XYZ' or not 0<=q<16:
                    raise ValueError('Invalid source Pauli fault')
                if q in specification()["lc_hadamards"]:
                    axis={"X":"Z","Y":"Y","Z":"X"}[axis]
                getattr(c,axis)(q)
            self.native(lower(c),"compact_injected_fault")
        self.native(extraction(self.indices,flagged,hook),"compact_extraction")
        self.native([op("Barrier",range(self.factory_qubits))],"compact_readout_fence")
        flags=(self.native([op("Measure",(16+n+j,),bit=j) for j in range(n)],"compact_flags")
               if flagged else self.const(0))
        if flagged:
            self.native([op("Barrier",range(self.factory_qubits))],"compact_flags_first_fence")
        word=self.native([op("Measure",(16+j,),bit=j) for j in range(n)],"compact_syndrome")
        args=[word,flags,self.const(n),self.const(which)]
        self.call("compact_keep",args,"resource_ready")
        self.call("compact_frame",args,"graph_frame")
        # The target's final LC is real and noisy. Recovery is a physical Z
        # frame before release, never a correction selected from terminal data.
        self.native(lc_operations(),"compact_graph_LC",self.guard("resource_ready"))
        for q in range(16):
            self.native(lower(Circuit(56).Z(q)),f"compact_Z_recovery_{q}",self.guard("graph_frame",bit=q))
        self.native([op("Barrier",range(self.factory_qubits))],"compact_ready_fence")
        self.copy("resource_ready","accepted")
        self.factory_stop=len(self.ir)
        if mode=="teleport":
            self.consume()
        if mode=="resource_dfe":
            self.fidelity_sampling()
            return
        guard=self.guard("accepted")
        self.native([op("Reset",(16,))]+lower(Circuit(56).H(16))+[op("Measure",(16,),bit=0)],
                    "post_acceptance_random_basis",guard,"coin")
        self.call("choose",["accepted","coin"],"choice")
        groups=(specification()["colors"] if mode=="resource" else [list(range(16))+list(range(48,52)),[]])
        for j,sites in enumerate(groups):
            c=Circuit(56)
            for q in sites:
                c.H(q)
            self.native(lower(c),f"terminal_basis_{j}",self.guard("choice",1+2*j))
        readout=[(q,q) for q in range(16)]+([(48+j,16+j) for j in range(4)] if mode=="teleport" else [])
        self.native([op("Measure",(q,),bit=b) for q,b in readout],"terminal_graph_readout",guard,"terminal")

    def wasm(self):
        return wasm_bank(self.tables,self.patterns)

    def export(self,folder):
        manifest=super().export(folder)
        manifest.update(factory_qubits=self.factory_qubits,factory_stop=self.factory_stop,
                        checks=[dict(axis=css_checks()[j][0],sites=css_checks()[j][1]) for j in self.indices],
                        recovery_tables=[{str(k):v for k,v in t.items()} for t in self.tables],
                        recovery_table_index=self.which,known_state_only=True)
        Path(folder,"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
        return manifest


def compile_instrument(program,*,ideal=False,idle_z=0.,measurement_z=0.,active_z=0.,incoming_support=False):
    c=stim.Circuit()
    records={}
    noise={k:0 if ideal else v for k,v in PROFILES['H2-1'].items()}
    waited=False
    for i in program.ir[:program.factory_stop]:
        if i['kind']!='native' or i['name'].startswith(('compact_Z_recovery_','factory_Z_recovery_')):
            continue
        positions=[]
        for o in i['operations']:
            kind,qs=o['kind'],o['qubits']
            if kind=='Barrier':
                continue
            if kind=='Reset':
                c.append('R',qs)
                if noise['p_init']:
                    c.append('X_ERROR',qs,noise['p_init'])
            elif kind=='Measure':
                if measurement_z and not waited:
                    c.append('Z_ERROR',range(16),measurement_z)
                    waited=True
                positions.append((c.num_measurements,o['bit']))
                c.append('M',qs,noise['p_meas'])
            else:
                c+=gate_circuit(kind,tuple(o['params']),tuple(qs))
                probability=gate_probability(o,noise)
                if probability:
                    c.append('DEPOLARIZE2' if len(qs)==2 else 'DEPOLARIZE1',qs,probability)
                if idle_z and kind=='ZZPhase':
                    c.append('Z_ERROR',[q for q in range(getattr(program,'factory_qubits',56)) if q not in qs],idle_z)
                if active_z and kind=='ZZPhase':
                    c.append('Z_ERROR',qs,active_z)
        if positions:
            records[i['name']]=positions
        if incoming_support and i['name']=='compact_tesseract_source':
            c.append('DEPOLARIZE1',range(16),1e-12)
    start=c.num_measurements
    for p in graph_generators():
        mpp(c,p)
    return c,records,start


@lru_cache(None)
def train_recovery(indices,flagged=True):
    p=CompactGraphProgram(indices,flagged=flagged)
    c,records,start=compile_instrument(p,idle_z=1e-12,incoming_support=True)
    d=catalog(SimpleNamespace(config={'readin':'zero'},circuit=c,
                              diagnostic_start=start,stages=[],detector_masks=[]))
    classes=defaultdict(set)
    for event in d['events']:
        classes[record_key(event['response'],records,len(indices))].add(event['response']>>start)
    table={0:0}
    for key,frames in classes.items():
        if key and len(frames)==1:
            table[key]=next(iter(frames))
    return table


def record_key(response,records,width):
    return sum(((response>>position)&1)<<(bit+offset)
               for name,offset in (('compact_syndrome',0),('compact_flags',width))
               for position,bit in records.get(name,[]))


def sample(program,shots,seed,**noise):
    c,records,start=compile_instrument(program,**noise)
    bits=c.compile_sampler(seed=seed).sample(shots)
    compact=hasattr(program,'indices')
    names=(['compact_syndrome','compact_flags'] if compact else
           ['factory_syndrome_readout_0','factory_syndrome_readout_1',
            'factory_flag_readout_0','factory_flag_readout_1'])
    words=[np.zeros(shots,np.uint32) for _ in names]
    for name,dest in zip(names,words,strict=True):
        for position,bit in records.get(name,[]):
            dest|=bits[:,position].astype(np.uint32)<<bit
    pairs=np.stack(words,axis=1)
    unique,inverse=np.unique(pairs,axis=0,return_inverse=True)
    engine,module=wasm_runtime(program.wasm()[1])
    store=wasmtime.Store(engine)
    functions=wasmtime.Instance(store,module,[]).exports(store)
    keep=np.zeros(len(unique),bool)
    frames=np.zeros(len(unique),np.uint32)
    for j,row in enumerate(unique):
        if compact:
            args=[*map(int,row),len(program.indices),program.which]
            keep[j]=bool(functions['compact_keep'](store,*args))
            frames[j]=functions['compact_frame'](store,*args)
        else:
            args=list(map(int,row))
            keep[j]=bool(functions['graph_keep'](store,*args,int(program.config['correct'])))
            frames[j]=functions['graph_recovery'](store,*args)
    keep,frames=keep[inverse],frames[inverse]
    bad=bits[:,start:start+16].copy()
    for q in range(16):
        bad[:,q]^=((frames>>q)&1).astype(bool)
    bad=bad.any(axis=1)
    counts=np.zeros(3,np.int64)
    for i in program.ir[:program.factory_stop]:
        if i['kind']!='native':
            continue
        if i['name'].startswith(('compact_Z_recovery_','factory_Z_recovery_')):
            continue # Only virtual Rz; no physical/2Q cost.
        n=int(keep.sum()) if i['name']=='compact_graph_LC' else shots
        for o in i['operations']:
            counts+=n*np.array([o['kind']=='PhasedX',o['kind']=='ZZPhase',o['kind'] in ('Reset','Measure')])
    a=int(keep.sum())
    return dict(attempts=shots,accepted=a,accepted_bad=int((keep&bad).sum()),
                fidelity=1-float((keep&bad).sum()/a) if a else None,
                yield_fraction=a/shots,executed_native_counts=counts.tolist(),
                entanglers_per_accepted=counts[1]/a if a else None,
                nonzero_recoveries=int((keep&(frames!=0)).sum()),
                harmless_nonzero_records=int((keep&(np.bitwise_or.reduce(words)!=0)&(frames==0)).sum()),
                metric='Full sixteen-generator graph projector after actual Wasm recovery. Ideal diagnostic only; explicit local noise, not H2 calibration.')


def audit(program):
    c,records,start=compile_instrument(program,idle_z=1e-12,incoming_support=True)
    data=catalog(SimpleNamespace(config={'readin':'zero'},circuit=c,
                                diagnostic_start=start,stages=[],detector_masks=[]))
    table=program.tables[program.which]
    results=defaultdict(int)
    native_bad_weight=0.
    nonzero_bad=[]
    for e in data['events']:
        key=record_key(e['response'],records,len(program.indices))
        if key not in table:
            results['rejected']+=1
            continue
        residual=(e['response']>>start)^table[key]
        if residual:
            results['accepted_state_bad']+=1
            native_bad_weight+=e['probability']
            if key:
                nonzero_bad.append(e)
        else:
            results['accepted_exact_state']+=1
            if key:
                results['accepted_exact_state_nonzero_record']+=1
    return dict(fault_locations=len(data['locations']),fault_alternatives=len(data['events']),
                outcomes=dict(results),accepted_nonzero_record_bad=len(nonzero_bad),
                first_order_state_bad_probability_sum=native_bad_weight,
                scope='Native single faults plus incoming single-Pauli and idle-Z support. Late/undetected zero-record faults remain; not an all-orders certificate.')


def structural_counts(program):
    operations=[o for i in program.ir[:program.factory_stop] if i['kind']=='native'
                for o in i['operations']]
    sites={q for o in operations for q in o['qubits']}
    depth={q:0 for q in sites}
    for o in operations:
        qs=o['qubits']
        if o['kind']=='Barrier':
            value=max(depth[q] for q in qs)
            depth.update({q:value for q in qs})
        elif o['kind']=='ZZPhase':
            value=1+max(depth[q] for q in qs)
            depth.update({q:value for q in qs})
    return dict(factory_qubits=getattr(program,'factory_qubits',56),
                entanglers=sum(o['kind']=='ZZPhase' for o in operations),
                physical_1q=sum(o['kind']=='PhasedX' for o in operations),
                helper_measurements=sum(o['kind']=='Measure' for o in operations),
                two_qubit_dependency_depth=max(depth.values()),
                depth_scope='Native two-qubit dependency depth, including authored fences; not H2 wall time or pulse schedule')
