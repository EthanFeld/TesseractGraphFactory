"""The reported online ledger must retain work from rejected algorithm runs."""

from dataclasses import replace

import pytest

from resource_estimates.common.backend import run_workload
from resource_estimates.common.circuit import Circuit
from resource_estimates.common.model import IonProfile
from resource_estimates.run import estimate, online_work


def test_online_and_total_ledgers_include_rejects_and_shared_terminal_basis():
    case = {
        "batches": [
            {
                "circuit": Circuit(8).pauli("ZIIIZIII", 0.3),
                "repeats": 3,
                "success_probability": 0.25,
            }
        ],
        "module_groups": [[0], [4]],
        "common_readout_basis_operations": {"H": 11},
    }
    profile = replace(IonProfile(), modules=4, success_probability=1)
    trials = [run_workload(case, seed=seed, profile=profile) for seed in (13, 29)]
    summary = estimate(trials)
    for route in ("on_demand", "graph_factory"):
        for trial in trials:
            row = trial[route]
            batch = row["batches"][0]
            assert batch["expected_complete_attempts_including_rejects"] == 12
            work = online_work(row)
            assert (
                work["online_leaf_controlled_P_contacts"]
                == 12
                * batch["attempt"]["online_data_and_consumer_work"][
                    "online_leaf_controlled_P_contacts"
                ]
            )
            assert work["terminal_readout_basis_H"] == 11
            assert "optical_attempts" not in work
        total = summary[route]["mean_total_executed_work"]
        online = summary[route]["mean_online_data_and_consumer_work"]
        source = summary[route]["mean_source_and_resource_work"]
        assert source["optical_attempts"] > 0
        for key, count in total.items():
            assert count == pytest.approx(online.get(key, 0) + source.get(key, 0))
