from dataclasses import replace

import pytest

from .model import IonProfile, Rotation, Schedule


def test_burst_clock_and_dead_window():
    p = IonProfile()
    assert p.per_burst == 171
    for attempt in [1, 171, 172, 999, 10001]:
        t = p.herald_ns(attempt)
        assert p.attempts_by(t) == attempt
        assert p.attempts_by(t - 1) == attempt - 1
    assert p.attempts_by(210_000) == 171
    assert p.cooling_by(210_000) == 10_000


def test_module_edges_use_actual_rotation_control():
    assert Rotation("IIIIXXIIIIII").edges(3) == ()
    assert Rotation("IIIIXXIIIIII", True).edges(3) == (0,)
    assert Rotation("XIIIIIIIIIIZ").edges(3) == (1,)
    assert Rotation("IIIIXIIIIIIZ").edges(3) == (0, 1)


def test_fresh_cold_single_operation_cannot_invent_preload():
    p = IonProfile(success_probability=1)
    a = Schedule(p, 1, 1, buffered=False)
    b = Schedule(p, 1, 1, buffered=True)
    op = Rotation("XIIIXIIIXIII")
    a.consume(op)
    b.consume(op)
    assert a.time == b.time
    assert a.wait_ns == b.wait_ns


def test_all_rejected_transfers_and_reset_time_are_charged():
    p = IonProfile(success_probability=1, transfer_acceptance=0.5)
    s = Schedule(p, 1, 8, buffered=False)
    s.consume(Rotation("XIIIXIIIIIII"))
    r = s.finish(12)
    w = r["executed_work_all_attempts"]
    assert w["rejected_storage_transfers"] > 0
    assert w["Ca_memory_resets"] == 2 * w["raw_heralds"]
    assert w["storage_CX"] == 4 * w["raw_heralds"]
    expected = w["raw_heralds"] * (p.reset_ns + p.attempt_ns + p.transfer_ns)
    assert s.wait_ns == expected


def test_expired_and_unused_stock_is_counted():
    p = replace(IonProfile(), success_probability=1, ttl_ns=5_000_000)
    s = Schedule(p, 2, 0, buffered=True)
    s.idle(40_000_000)
    r = s.finish(12)
    w = r["executed_work_all_attempts"]
    assert w["expired_Bell_pairs"] > 0
    assert w["accepted_Bell_pairs"] == w["expired_Bell_pairs"] + w.get(
        "unused_accepted_Bell_pairs", 0
    )
    assert r["remote_rotations"] == 0


def test_finish_truncates_unexecuted_optical_attempts():
    p = IonProfile(success_probability=1e-9)
    s = Schedule(p, 1, 0, buffered=True)
    s.idle(p.reset_ns + 20 * p.attempt_ns)
    r = s.finish(12)
    w = r["executed_work_all_attempts"]
    assert w["optical_attempts"] == 20 * (p.modules - 1)
    assert w.get("storage_CX", 0) == 0
    assert w.get("raw_heralds", 0) == 0


def test_physical_branch_counts_are_not_forced_on():
    p = IonProfile(success_probability=1)
    s = Schedule(p, 2, 34, buffered=True)
    for _ in range(100):
        s.consume(Rotation("XIIIXIIIIIII"))
    r = s.finish(12)
    assert 25 < r["executed_root_correction_branches"] < 75
    assert (
        r["executed_work_all_attempts"]["online_executed_data_P_corrections"]
        == 2 * r["executed_root_correction_branches"]
    )


def test_equal_allocated_ions_and_volume():
    a = Schedule(IonProfile(), 1, 1, buffered=False)
    b = Schedule(IonProfile(), 4, 1, buffered=True)
    for s in (a, b):
        s.consume(Rotation("XIIIXIIIXIII"))
    ra, rb = a.finish(12, allocated_capacity=4), b.finish(12)
    assert ra["resident_physical_interface_ions"] == rb["resident_physical_interface_ions"]
    assert ra["resident_ion_seconds"] == pytest.approx(
        ra["seconds"] * ra["resident_physical_interface_ions"]
    )


def test_source_does_not_reset_leased_graph_memory():
    p = IonProfile(success_probability=1)
    s = Schedule(p, 1, 0, buffered=True)
    s.consume(Rotation("XIIIXIIIXIII"))
    # The next jobs start only after the complete graph was consumed.
    assert all(task[0] == s.time for task in s.tasks)
    assert s.leased == [0, 0]
    assert s.work["raw_heralds"] == 2
    assert s.work["Ca_memory_resets"] == 4


def test_single_ion_rotation_needs_no_native_entangler():
    s = Schedule(IonProfile(), 1, 0, buffered=False)
    s.consume(Rotation("ZIIIIIIIIIII"))
    assert s.work["local_native_entanglers"] == 0
    s.consume(Rotation("ZIIIIIIIIIII", True))
    assert s.work["local_native_entanglers"] == 1


def test_bell_inventory_conservation_including_discarded_resources():
    s = Schedule(IonProfile(), 4, 45, buffered=True)
    for op in [Rotation("XIIIXIIIXIII"), Rotation("XIIIIIIIIIIY")] * 100:
        s.consume(op)
    r = s.finish(12)
    w = r["executed_work_all_attempts"]
    assert w["accepted_Bell_pairs"] == w["consumed_Bell_pairs"] + w.get(
        "expired_Bell_pairs", 0
    ) + w.get("unused_accepted_Bell_pairs", 0)
