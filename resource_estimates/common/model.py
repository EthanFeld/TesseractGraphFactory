"""Finite cold-start modular-ion schedules, including stochastic source work.

Optical links create entanglement between ions, not computational photons.
No device/emulator submissions are made. Times below are explicit scenarios.
"""

import heapq
import math
import random
from collections import Counter, deque
from dataclasses import asdict, dataclass
from functools import cache


@dataclass(frozen=True)
class IonProfile:
    attempt_ns: int = 1168
    burst_ns: int = 200_000
    cool_ns: int = 2_254_000
    success_probability: float = 0.000141
    transfer_acceptance: float = 1.0
    reset_ns: int = 450_000
    cnot_ns: int = 315_000
    zz_ns: int = 300_000
    one_ns: int = 5_000
    readout_ns: int = 500_000
    feedback_ns: int = 5_000
    move_cool_ns: int = 1_000_000
    ttl_ns: int = 1_000_000_000
    dd_ns: int = 7_400_000
    modules: int = 3

    def __post_init__(self):
        if not 0 < self.success_probability <= 1:
            raise ValueError("Invalid optical herald probability")
        if not 0 < self.transfer_acceptance <= 1:
            raise ValueError("Invalid separate storage-transfer acceptance")
        if self.modules < 2 or self.burst_ns < self.attempt_ns:
            raise ValueError("At least two modules and one attempt per burst required")
        if min(self.ttl_ns, self.dd_ns, self.attempt_ns) <= 0:
            raise ValueError("Positive timing clocks required")

    @property
    def per_burst(self):
        return self.burst_ns // self.attempt_ns

    @property
    def transfer_ns(self):
        # Two CXs at each endpoint, endpoints parallel, then Sr readout.
        return (
            2 * self.cnot_ns + self.readout_ns + self.feedback_ns + self.move_cool_ns + self.one_ns
        )

    def herald_ns(self, attempts):
        bursts, tail = divmod(attempts - 1, self.per_burst)
        return bursts * (self.burst_ns + self.cool_ns) + (tail + 1) * self.attempt_ns

    def attempts_by(self, elapsed):
        if elapsed <= 0:
            return 0
        bursts, tail = divmod(elapsed, self.burst_ns + self.cool_ns)
        return bursts * self.per_burst + min(self.per_burst, tail // self.attempt_ns)

    def cooling_by(self, elapsed):
        bursts, tail = divmod(max(0, elapsed), self.burst_ns + self.cool_ns)
        return bursts * self.cool_ns + max(0, tail - self.burst_ns)


@dataclass(frozen=True)
class Rotation:
    word: str
    controlled: bool = False

    @cache
    def support(self):
        return tuple(i for i, letter in enumerate(self.word) if letter != "I")

    @cache
    def edges(self, modules):
        width = len(self.word)
        if width % modules:
            raise ValueError("Use a declared equal-size orbital partition")
        used = {i // (width // modules) for i in self.support()}
        if not self.controlled and len(used) <= 1:
            return ()
        # Star root/control in module zero. It need not contain a data factor.
        return tuple(sorted(module - 1 for module in used if module))


class Schedule:
    """Work-conserving independent finite Bell buffers and one serial client.

    A graph assembler consumes the required star links only. Unneeded links
    can remain in inventory. A source may have one in-flight transfer; its
    reserved memory slot is included in capacity. Expiration is deterministic.
    """

    def __init__(self, profile, capacity, seed, *, buffered):
        if capacity < 1:
            raise ValueError("Positive per-link memory capacity required")
        self.p, self.capacity = profile, capacity
        self.source_rng = [
            random.Random(seed + 104729 * (edge + 1)) for edge in range(profile.modules - 1)
        ]
        self.branch_rng = random.Random(seed + 15485863)
        self.buffered = buffered
        self.queues = [deque() for _ in range(profile.modules - 1)]
        self.leased = [0] * (profile.modules - 1)
        self.tasks = [None] * (profile.modules - 1)
        self.events = []
        self.time = 0
        self.work = Counter()
        self.requests = self.remote = self.wait_ns = 0
        self.local_ns = 0
        self.gate_branch_true = 0
        self.peak_stored_pairs = 0
        self.enabled = set(range(profile.modules - 1)) if buffered else set()
        self._start_sources(0)

    def _start_sources(self, time):
        p = self.p
        for edge in sorted(self.enabled):
            if (
                self.tasks[edge] is not None
                or len(self.queues[edge]) + self.leased[edge] >= self.capacity
            ):
                continue
            u = self.source_rng[edge].random()
            attempts = (
                1
                if p.success_probability == 1
                else 1 + int(math.log1p(-u) / math.log1p(-p.success_probability))
            )
            raw = p.herald_ns(attempts)
            finish = time + p.reset_ns + raw + p.transfer_ns
            task = (time, finish, attempts, raw)
            self.tasks[edge] = task
            heapq.heappush(self.events, (finish, 1, edge))

    def _protect(self, ready, end, *, restore=True):
        self.work["resource_DD_pi_pulses"] += 2 * ((end - ready) // self.p.dd_ns)
        # A known parity of ideal DD pi pulses is corrected before fusion.
        if restore and ((end - ready) // self.p.dd_ns) % 2:
            self.work["resource_DD_frame_compensations"] += 2
            return True
        return False

    def _task_work(self, task, end):
        start, finish, attempts, raw = task
        p = self.p
        if end <= start:
            return
        self.work["Ca_memory_resets"] += 2
        elapsed_raw = max(0, min(raw, end - start - p.reset_ns))
        count = min(attempts, p.attempts_by(elapsed_raw))
        self.work["optical_attempts"] += count
        self.work["Sr_network_initializations"] += 2 * count
        self.work["source_recooling_ns"] += p.cooling_by(elapsed_raw)
        if elapsed_raw == raw:
            self.work["raw_heralds"] += 1
        transfer = end - start - p.reset_ns - raw
        if transfer > 0:
            self.work["storage_CX"] += 2
        if transfer > p.cnot_ns:
            self.work["storage_CX"] += 2
        if transfer > 2 * p.cnot_ns:
            self.work["storage_measurements"] += 2
        if end >= finish:
            self.work["storage_known_Bell_corrections"] += 1

    def advance(self, until):
        if until < self.time:
            raise ValueError("Time must advance")
        while self.events and self.events[0][0] <= until:
            time, kind, edge = heapq.heappop(self.events)
            if kind == 0:
                queue = self.queues[edge]
                if queue and queue[0] + self.p.ttl_ns == time:
                    ready = queue.popleft()
                    self._protect(ready, time, restore=False)
                    self.work["expired_Bell_pairs"] += 1
            else:
                task = self.tasks[edge]
                assert task is not None and task[1] == time
                self._task_work(task, time)
                self.tasks[edge] = None
                if (
                    self.p.transfer_acceptance == 1
                    or self.source_rng[edge].random() < self.p.transfer_acceptance
                ):
                    self.work["accepted_Bell_pairs"] += 1
                    self.queues[edge].append(time)
                    heapq.heappush(self.events, (time + self.p.ttl_ns, 0, edge))
                    self.peak_stored_pairs = max(self.peak_stored_pairs, sum(map(len, self.queues)))
                else:
                    self.work["rejected_storage_transfers"] += 1
            self._start_sources(time)
        self.time = until

    def idle(self, duration):
        self.local_ns += duration
        self.advance(self.time + duration)

    def consume(self, rotation):
        p = self.p
        edges = rotation.edges(p.modules)
        self.requests += 1
        w = len(rotation.support())
        if w == 0:
            # A Hamiltonian identity term is a phase on the QPE control.
            # It is retained; it does not require a cat or an entangling gate.
            self.work["Hamiltonian_identity_control_phases"] += int(rotation.controlled)
            self.idle(p.one_ns if rotation.controlled else 0)
            return
        if not edges:
            # Optimized native collective MS, including local basis work.
            entanglers = 0 if w == 1 else (1 if w == 2 and not rotation.controlled else 2)
            duration = entanglers * p.zz_ns + (4 if rotation.controlled else 3) * p.one_ns
            if rotation.controlled:
                duration += p.zz_ns
            self.work["local_native_entanglers"] += entanglers + int(rotation.controlled)
            self.idle(duration)
            return
        self.remote += 1
        requested = self.time
        if not self.buffered:
            self.enabled = set(edges)
            self._start_sources(self.time)
        while not all(self.queues[edge] for edge in edges):
            if not self.events:
                raise RuntimeError("No source can satisfy the request")
            self.advance(self.events[0][0])
        waited = self.time - requested
        self.wait_ns += waited
        self.work["live_data_wait_DD_pi_pulses"] += len(rotation.word) * (waited // p.dd_ns)
        data_compensation = (waited // p.dd_ns) % 2
        if data_compensation:
            self.work["live_data_DD_compensations"] += len(rotation.word)
        resource_compensation = False
        for edge in edges:
            ready = self.queues[edge].popleft()
            # Bell-memory ions remain occupied by the graph until every
            # surviving half is transferred out for readout. No source reset
            # may overwrite those ions while the consumer still owns them.
            self.leased[edge] += 1
            resource_compensation |= self._protect(ready, self.time)
            self.work["consumed_Bell_pairs"] += 1
        if not self.buffered:
            self.enabled = set()
        self._start_sources(self.time)
        if data_compensation or resource_compensation:
            self.idle(p.one_ns)
        # Star fusion then local cat expansion: no additional optical edges.
        # Resource size w+1, independent of theta and Pauli axes. All source
        # correction bits are unbiased; only executed X corrections are counted.
        fusion_cx = max(0, len(edges) - 1) + max(0, w + 1 - (len(edges) + 1))
        source_bits = [self.branch_rng.randrange(2) for _ in range(max(0, len(edges) - 1))]
        root_m = self.branch_rng.randrange(2)
        self.gate_branch_true += root_m
        self.work["graph_fusion_expansion_CX"] += fusion_cx
        self.work["graph_fusion_measurements"] += max(0, len(edges) - 1)
        self.work["fusion_readout_transfer_CX"] += 2 * max(0, len(edges) - 1)
        self.work["dedicated_Sr_readout_resets"] += max(0, len(edges) - 1) + w + 1
        self.work["source_conditional_X"] += sum(source_bits)
        self.work["online_leaf_controlled_P_contacts"] += w
        self.work["online_cat_measurements"] += w + 1
        self.work["online_Rx"] += 1
        self.work["online_native_controlled_Rx_entanglers"] += int(rotation.controlled)
        self.work["online_executed_data_P_corrections"] += root_m * w
        # Conservative sequential local expansion; native MS can improve both
        # routes. Two Ca->Sr readout-transfer stages and cooling are charged.
        fusion_time = fusion_cx * p.cnot_ns
        if len(edges) > 1:
            fusion_time += (
                2 * p.cnot_ns + p.readout_ns + p.move_cool_ns + p.feedback_ns + p.reset_ns
            )
        fusion_time += int(any(source_bits)) * p.one_ns
        consumer_time = 2 * (2 * p.cnot_ns + p.readout_ns + p.move_cool_ns + p.feedback_ns)
        consumer_time += p.zz_ns + (6 + root_m) * p.one_ns
        consumer_time += int(rotation.controlled) * (p.zz_ns + 3 * p.one_ns)
        self.work["online_readout_transfer_CX"] += 2 * (w + 1)
        # The fixed resource and local consumer also provide a deliberately
        # strong direct adaptive parity control. A unitary ladder is worse.
        self.idle(fusion_time + consumer_time + p.reset_ns)
        for edge in edges:
            self.leased[edge] -= 1
        self._start_sources(self.time)

    def finish(self, width, *, phase_ions=0, allocated_capacity=None):
        # Truncate in-flight jobs at actual algorithm completion. Never count
        # their future attempts or transfers as executed work.
        for task in self.tasks:
            if task is not None:
                self._task_work(task, self.time)
        for queue in self.queues:
            for ready in queue:
                self._protect(ready, self.time, restore=False)
                self.work["unused_accepted_Bell_pairs"] += 1
        p = self.p
        allocation = self.capacity if allocated_capacity is None else allocated_capacity
        if allocation < self.capacity:
            raise ValueError("Allocated space cannot be smaller than used space")
        source_memory = 2 * allocation * (p.modules - 1)
        network = 2 * (p.modules - 1)
        cat_workspace = width + 1
        # Dedicated Sr readout ports allow all cat leaves to be measured in
        # parallel without using an occupied optical link or illuminating Ca.
        readout_ports = width + 1
        resident = width + phase_ions + source_memory + network + cat_workspace + readout_ports
        return {
            "seconds": self.time / 1e9,
            "live_data_source_wait_seconds": self.wait_ns / 1e9,
            "local_and_assembly_seconds": self.local_ns / 1e9,
            "rotations": self.requests,
            "remote_rotations": self.remote,
            "resident_physical_interface_ions": resident,
            "resident_ion_seconds": resident * self.time / 1e9,
            "memory_capacity_pairs_per_link": self.capacity,
            "allocated_memory_capacity_pairs_per_link": allocation,
            "space_ledger": {
                "data": width,
                "phase_control": phase_ions,
                "source_Ca_memory": source_memory,
                "optical_Sr_network": network,
                "cat_Ca_workspace": cat_workspace,
                "dedicated_Sr_readout_ports": readout_ports,
            },
            "peak_stored_pairs": self.peak_stored_pairs,
            "executed_root_correction_branches": self.gate_branch_true,
            "executed_work_all_attempts": dict(sorted(self.work.items())),
            "completed_algorithm_runs": 1,
            "resource_purity": None,
            "arbitrary_input_gate_error": None,
            "consumed_CCZ_logical_error": None,
            "measured_algorithm_error": None,
            "qualification": "Physical-ion interface timing scenario; not qualified Tesseract logical rates or a quantum execution. No output is accepted/rejected by its measured value.",
            "profile": asdict(p),
        }
