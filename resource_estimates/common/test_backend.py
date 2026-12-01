from dataclasses import replace

import pytest

from .backend import layout, run_attempt, run_workload
from .circuit import Circuit
from .model import IonProfile


def distributed_circuit():
    c = Circuit(8)
    for q in range(8):
        c.h(q)
    for _ in range(20):
        c.pauli("ZIIIZIII", 0.3)
        c.pauli("IIZIIIIZ", -0.4)
    return c


def test_only_used_links_are_initialized_and_inventory_is_conserved():
    c = distributed_circuit()
    p = replace(IonProfile(), modules=4)
    result = run_attempt(c, p, 13, factory=True)
    assert result["layout"]["used_edges"] == [0]
    assert result["space_ledger"]["optical_Sr_network"] == 2
    work = result["executed_work_all_attempts"]
    assert work["accepted_Bell_pairs"] == work["consumed_Bell_pairs"] + work.get(
        "expired_Bell_pairs", 0
    ) + work.get("unused_accepted_Bell_pairs", 0)
    assert result["seconds"] == pytest.approx(
        result["live_data_source_wait_seconds"] + result["local_and_assembly_seconds"]
    )
    assert work["helper_initial_reset_channels"] == 2 * result["space_ledger"]["cat_Ca_workspace"]
    assert work["live_data_wait_DD_pi_pulses"] % 8 == 0


def test_all_failed_algorithm_attempts_remain_in_cost_per_accepted_result():
    c = distributed_circuit()
    cases = []
    for probability in [1, 0.25]:
        cases.append(
            {"batches": [{"circuit": c, "repeats": 3, "success_probability": probability}]}
        )
    full, rejected = [run_workload(case, seed=21) for case in cases]
    for name in ["on_demand", "graph_factory"]:
        assert rejected[name]["seconds"] == pytest.approx(4 * full[name]["seconds"])
        assert rejected[name]["batches"][0]["expected_complete_attempts_including_rejects"] == 12
        assert rejected[name]["batches"][0]["seconds_per_accepted_result"] == pytest.approx(
            4 * rejected[name]["batches"][0]["attempt"]["seconds"]
        )
        for key, count in full[name]["mean_executed_work_including_all_rejects"].items():
            assert rejected[name]["mean_executed_work_including_all_rejects"][key] == 4 * count


def test_register_aware_placement_and_native_one_ion_gates():
    c = Circuit(6)
    for q in range(6):
        c.rx(q, 0.3)
    c.pauli("ZIIIIZ", 0.2)
    plan = layout(c, groups=[[3, 4, 5], [0, 1, 2]])
    assert plan["modes_per_module"] == 3
    assert plan["used_edges"] == [0]
    local = run_attempt(Circuit(1).rz(0, 0.1), replace(IonProfile(), modules=4), 0, factory=True)
    assert local["seconds"] == pytest.approx((450000 + 5000 + 500000) / 1e9)
    assert local["nonidentity_rotation_gates"] == 1


def test_implicit_input_preparation_and_invalid_profile_are_rejected():
    case = {"batches": [{"circuit": Circuit(2).h(0), "initial_basis": 1}]}
    with pytest.raises(ValueError):
        run_workload(case)
    with pytest.raises(ValueError):
        run_attempt(Circuit(2).h(0), IonProfile(modules=3), 0, factory=False)


def test_declared_terminal_basis_work_is_charged_on_both_routes():
    c = distributed_circuit()
    case = {"batches": [{"circuit": c}], "common_readout_basis_operations": {"H": 10, "Sdag": 4}}
    with_basis = run_workload(case, seed=2)
    no_basis = run_workload({"batches": [{"circuit": c}]}, seed=2)
    for route in ["on_demand", "graph_factory"]:
        assert with_basis[route]["seconds"] - no_basis[route]["seconds"] == pytest.approx(14 * 5e-6)
        assert (
            with_basis[route]["mean_executed_work_including_all_rejects"][
                "terminal_readout_basis_H"
            ]
            == 10
        )
