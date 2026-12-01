"""Shorter Tesseract graph verification with schedule-aware shared flags.

This is a new experiment version. The compact v1 module and its hosted
analysis contracts remain frozen. Recovery depends only on helper records;
the terminal diagnostic is never a decoder input.
"""

from collections import defaultdict
from functools import lru_cache
from types import SimpleNamespace

from pytket import Circuit, OpType
from pytket.passes import RemoveRedundancies, SquashRzPhasedX

from algorithms.h2.compact_graph_factory import (
    CompactGraphProgram, compile_instrument, css_checks, record_key, recipes,
)
from algorithms.h2.precision_faults import catalog
from algorithms.h2.tesseract_graph_factory import lc_operations
from src.graph_factory.core import lower, op


def squash_native(operations):
    """Merge redundant physical rotations without changing entangling gates.

    Only unitary preparation/extraction stages enter this pass. Reset, readout
    and controller fences stay explicit. Decoder training audits the resulting
    native fault locations, rather than the unsquashed circuit.
    """
    c=Circuit(56)
    for o in operations:
        if o['kind'] in ('Reset','Measure','Barrier'):
            raise ValueError('Only a unitary stage can be squashed')
        c.add_gate(getattr(OpType,o['kind']),o['params'],o['qubits'])
    SquashRzPhasedX().apply(c)
    RemoveRedundancies().apply(c)
    return lower(c,'yield_native_squashed')


def flag_layout(indices, strategy):
    """Map each check to a distinct, axis-shared, or absent flag helper."""
    if strategy not in ('individual', 'axis', 'last_axis', 'none'):
        raise ValueError('Unknown flag strategy')
    axes=[css_checks()[j][0] for j in indices]
    if strategy=='individual':
        return tuple(range(len(indices)))
    if strategy=='axis':
        groups={axis:i for i,axis in enumerate(axis for axis in ('Z','X') if axis in axes)}
        return tuple(groups[axis] for axis in axes)
    if strategy=='last_axis':
        last='X' if 'X' in axes else 'Z'
        return tuple(0 if axis==last else None for axis in axes)
    return (None,)*len(indices)


def extraction(indices, layout, contact_order='interleave'):
    """One axis at a time; contacts on disjoint helpers commute exactly.

    Shared flags never cross an axis boundary. For Z rectangles, interleave
    rows so the weight-two helper hook intersects two later X-row checks.
    All layouts are audited instead of assuming this geometry is sufficient.
    """
    if contact_order not in ('original','interleave','reverse'):
        raise ValueError('Unknown contact order')
    n=len(indices)
    c=Circuit(56)
    for axis in ('Z','X'):
        group=[]
        for j,index in enumerate(indices):
            label,sites=css_checks()[index]
            if label!=axis:
                continue
            sites=list(sites)
            if axis=='Z' and contact_order=='interleave':
                sites=[sites[i] for i in (0,2,1,3)]
            elif contact_order=='reverse':
                sites=sites[::-1]
            group.append((j,sites))
        for j,_ in group:
            c.H(16+j)
            if layout[j] is not None:
                c.CX(16+j,16+n+layout[j])
        for step in range(4):
            for j,sites in group:
                (c.CX if axis=='X' else c.CZ)(16+j,sites[step])
        for j,_ in group:
            if layout[j] is not None:
                c.CX(16+j,16+n+layout[j])
            c.H(16+j)
    return lower(c,'yield_css_extraction')


class YieldGraphProgram(CompactGraphProgram):
    def __init__(self,indices=None,*,strategy='axis',contact_order='interleave',
                 table=None,tables=None,which=0,mode='resource_dfe',source_fault=None,
                 name='yield_graph'):
        indices=tuple(indices if indices is not None else recipes()['rows8'])
        layout=flag_layout(indices,strategy)
        count=max((i for i in layout if i is not None),default=-1)+1
        # Use the established controller, assay, consumption and export code.
        # Replace its verification instrument before any execution or export.
        super().__init__(indices,flagged=count>0,table=table,tables=tables,which=which,
                         mode=mode,source_fault=source_fault,name=name)
        n=len(indices)
        self.layout=layout
        self.factory_qubits=16+n+count
        self.config.update(flag_strategy=strategy,flag_layout=list(layout),
                           contact_order=contact_order,experiment_version='yield-v1',
                           graph_lc_before_helper_readout=True)
        for i in self.ir:
            if i['kind']!='native':
                continue
            if i['name']=='compact_helper_init':
                i['operations']=[op('Reset',(q,)) for q in range(16,self.factory_qubits)]
            elif i['name']=='compact_extraction':
                # These data-only Cliffords commute with helper readout and
                # herald computation. Applying them unconditionally permits
                # cancellation against the last native extraction rotations.
                # Rejected attempts still pay all these executed operations.
                i['operations']=extraction(indices,layout,contact_order)+lc_operations()
            elif i['name']=='compact_graph_LC':
                i['operations']=[]
            elif i['name']=='compact_flags':
                i['operations']=[op('Measure',(16+n+j,),bit=j) for j in range(count)]
            elif i['name'] in ('compact_helper_fence','compact_readout_fence',
                               'compact_flags_first_fence','compact_ready_fence'):
                i['operations']=[op('Barrier',range(self.factory_qubits))]
            if i['name']=='compact_tesseract_source':
                resets=[o for o in i['operations'] if o['kind']=='Reset']
                gates=[o for o in i['operations'] if o['kind']!='Reset']
                i['operations']=resets+squash_native(gates)
            elif i['name'] in ('compact_extraction','compact_graph_LC'):
                i['operations']=squash_native(i['operations'])
        self.config['native_single_qubit_squash']=True


@lru_cache(None)
def train_recovery(indices,strategy='axis',contact_order='interleave'):
    """Accept nonzero signatures only when every supported single fault agrees.

    Includes arbitrary incoming single-qubit Paulis and idle-Z support, not
    just events favored by the native gate probabilities. No held-out emulator
    terminal data or fitted fidelity threshold enters this table.
    """
    p=YieldGraphProgram(indices,strategy=strategy,contact_order=contact_order)
    c,records,start=compile_instrument(p,idle_z=1e-12,incoming_support=True)
    data=catalog(SimpleNamespace(config={'readin':'zero'},circuit=c,
                                 diagnostic_start=start,stages=[],detector_masks=[]))
    classes=defaultdict(set)
    for e in data['events']:
        classes[record_key(e['response'],records,len(indices))].add(e['response']>>start)
    table={0:0}
    table.update({key:next(iter(frames)) for key,frames in classes.items()
                  if key and len(frames)==1})
    return table


def program(strategy='axis',recipe='rows8',contact_order='interleave',**kwargs):
    indices=recipes()[recipe]
    return YieldGraphProgram(indices,strategy=strategy,contact_order=contact_order,
                             table=train_recovery(indices,strategy,contact_order),**kwargs)
