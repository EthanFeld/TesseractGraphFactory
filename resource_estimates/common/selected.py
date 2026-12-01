"""Five selected graph-factory workloads with self-contained circuit builders.

Reference inputs live in data/. Every coherent oracle, controlled phase,
preparation and inverse is represented by explicit Pauli rotations. The two
QAOA applications are fixed eight-layer sampling circuits; they do not claim
an optimizer or a valid-solution probability at the larger size.
"""

import hashlib
import itertools
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

from .circuit import Circuit

HERE = Path(__file__).resolve().parent
INPUT = HERE / "data"


def _read(name):
    path = INPUT / Path(name).name
    return json.loads(path.read_text()), hashlib.sha256(path.read_bytes()).hexdigest()


def _width(active):
    return 4 * math.ceil(active / 4)


def _add(polynomial, variables, value):
    variables = tuple(sorted(set(variables)))
    polynomial[variables] += Fraction(value)


def _one_hot(polynomial, variables, penalty):
    _add(polynomial, (), penalty)
    for variable in variables:
        _add(polynomial, (variable,), -penalty)
    for pair in itertools.combinations(variables, 2):
        _add(polynomial, pair, 2 * penalty)


def tsp_qubo(distances=None, penalty=50):
    if distances is None:
        distances = [[0, 2, 9, 10], [2, 0, 6, 4], [9, 6, 0, 3], [10, 4, 3, 0]]
    count = len(distances)
    if count < 3 or any(len(row) != count for row in distances):
        raise ValueError("A square distance matrix for at least three cities is required")
    if any(v < 0 for row in distances for v in row):
        raise ValueError("Distances must be nonnegative")
    polynomial = defaultdict(Fraction)

    def index(city, position):
        return (city - 1) * (count - 1) + position - 1

    for city in range(1, count):
        _one_hot(polynomial, [index(city, position) for position in range(1, count)], penalty)
    for position in range(1, count):
        _one_hot(polynomial, [index(city, position) for city in range(1, count)], penalty)
    for city in range(1, count):
        _add(polynomial, (index(city, 1),), distances[0][city])
        _add(polynomial, (index(city, count - 1),), distances[city][0])
        for other in range(1, count):
            if city != other:
                for position in range(1, count - 1):
                    _add(
                        polynomial,
                        (index(city, position), index(other, position + 1)),
                        distances[city][other],
                    )
    return dict(polynomial), distances


def tsp_objective(basis, distances, penalty=50):
    """Independent route/constraint expression, without reading the QUBO."""
    count = len(distances)
    assignment = np.array(
        [
            [
                (basis >> ((city - 1) * (count - 1) + position - 1)) & 1
                for position in range(1, count)
            ]
            for city in range(1, count)
        ]
    )
    violation = int(sum((assignment.sum(axis=0) - 1) ** 2) + sum((assignment.sum(axis=1) - 1) ** 2))
    cost = sum(
        distances[0][city] * assignment[city - 1, 0] + distances[city][0] * assignment[city - 1, -1]
        for city in range(1, count)
    )
    for position in range(count - 2):
        cost += sum(
            distances[city][other]
            * assignment[city - 1, position]
            * assignment[other - 1, position + 1]
            for city in range(1, count)
            for other in range(1, count)
            if city != other
        )
    return float(cost + penalty * violation), violation == 0


def unit_commitment_qubo(generators=2, periods=2, penalty=4):
    if generators < 2 or periods < 2:
        raise ValueError("Use at least two generators and two periods")
    costs = [Fraction(5 + 2 * g, 5) for g in range(generators)]
    startup = [Fraction(2, 5) if g == 0 else Fraction(1, 5) for g in range(generators)]
    demand = [1 + (t % generators) for t in range(periods)]
    polynomial = defaultdict(Fraction)
    for time, required in enumerate(demand):
        _add(polynomial, (), penalty * required**2)
        variables = [g * periods + time for g in range(generators)]
        for g, variable in enumerate(variables):
            _add(polynomial, (variable,), costs[g] + penalty * (1 - 2 * required) + startup[g])
            if time:
                _add(polynomial, (variable, variable - 1), -startup[g])
        for pair in itertools.combinations(variables, 2):
            _add(polynomial, pair, 2 * penalty)
    return dict(polynomial), {
        "generators": generators,
        "periods": periods,
        "running_costs": [str(v) for v in costs],
        "startup_costs": [str(v) for v in startup],
        "demand_units": demand,
        "penalty": penalty,
    }


def unit_commitment_objective(basis, problem):
    generators, periods = problem["generators"], problem["periods"]
    on = [
        [(basis >> (g * periods + time)) & 1 for time in range(periods)] for g in range(generators)
    ]
    violation = sum(
        (sum(on[g][time] for g in range(generators)) - problem["demand_units"][time]) ** 2
        for time in range(periods)
    )
    cost = sum(
        float(Fraction(problem["running_costs"][g])) * on[g][time]
        + float(Fraction(problem["startup_costs"][g]))
        * on[g][time]
        * (1 if time == 0 else 1 - on[g][time - 1])
        for g in range(generators)
        for time in range(periods)
    )
    return cost + problem["penalty"] * violation, violation == 0


def qubo_ising(polynomial):
    terms = defaultdict(Fraction)
    for variables, value in polynomial.items():
        for length in range(len(variables) + 1):
            for subset in itertools.combinations(variables, length):
                terms[subset] += value * (-1) ** length / 2 ** len(variables)
    return {key: value for key, value in terms.items() if value != 0}


def qubo_values(polynomial, active):
    return np.array(
        [
            sum(
                float(value) * math.prod((basis >> variable) & 1 for variable in variables)
                for variables, value in polynomial.items()
            )
            for basis in range(2**active)
        ]
    )


def qaoa_circuit(polynomial, active, gammas, betas):
    if len(gammas) != len(betas):
        raise ValueError("One mixer angle is needed for every cost angle")
    width = _width(active)
    circuit = Circuit(width)
    for qubit in range(active):
        circuit.h(qubit)
    for gamma, beta in zip(gammas, betas):
        for support, coefficient in sorted(qubo_ising(polynomial).items()):
            word = "".join("Z" if q in support else "I" for q in range(width))
            circuit.pauli(word, 2 * gamma * float(coefficient), "cost")
        for qubit in range(active):
            circuit.rx(qubit, 2 * beta)
    return circuit


def qaoa_reference(energies, gamma, beta):
    """Independent diagonal-cost and tensor-X mixer evolution."""
    active = int(math.log2(len(energies)))
    state = np.exp(-1j * gamma * energies) / math.sqrt(len(energies))
    indices = np.arange(len(energies))
    for qubit in range(active):
        state = math.cos(beta) * state - 1j * math.sin(beta) * state[indices ^ (1 << qubit)]
    return state


def shared_truncation(hamiltonian, cutoff=Fraction(1, 10**12)):
    kept, discarded = [], []
    for term in hamiltonian["terms"]:
        if abs(Fraction(term["exact_dyadic_coefficient"])) >= cutoff or (
            term["x_mask"],
            term["z_mask"],
        ) == (0, 0):
            kept.append(term)
        else:
            discarded.append(term)
    bound = sum((abs(Fraction(t["exact_dyadic_coefficient"])) for t in discarded), Fraction())
    return {**hamiltonian, "terms": kept}, {
        "coefficient_cutoff_Ha": str(cutoff),
        "retained_terms": len(kept),
        "discarded_terms": len(discarded),
        "exact_discarded_coefficient_l1_bound_Ha": str(bound),
        "discarded_l1_bound_Ha": float(bound),
        "norm_argument": "Each Pauli has operator norm one; triangle inequality bounds the Hamiltonian perturbation by this exact coefficient L1 sum. Both implementations use precisely this common truncated Hamiltonian.",
    }


def groups(hamiltonian):
    result = defaultdict(list)
    for term in hamiltonian["terms"]:
        result[term["x_mask"]].append(term)
    return [result[x] for x in sorted(result)]


def strang_terms(hamiltonian):
    blocks = groups(hamiltonian)
    if len(blocks) == 1:
        return [(term, 1.0) for term in blocks[0]]
    return (
        [(term, 0.5) for block in blocks[:-1] for term in block]
        + [(term, 1.0) for term in blocks[-1]]
        + [(term, 0.5) for block in reversed(blocks[:-1]) for term in block]
    )


def _swap(circuit, first, second):
    circuit.cx(first, second)
    circuit.cx(second, first)
    circuit.cx(first, second)


def _iqft(width, bits):
    """Little-endian inverse Fourier circuit, with explicit bit reversal."""
    circuit = Circuit(width)
    for j in range(len(bits) // 2):
        _swap(circuit, bits[j], bits[-j - 1])
    for j, target in enumerate(bits):
        for k in range(j):
            circuit.cp(target, bits[k], -math.pi / 2 ** (j - k))
        circuit.h(target)
    return circuit


def build_adapt():
    trace, trace_hash = _read("lih-adapt-trace-v1.json")
    plan, plan_hash = _read("lih-measurement-plan-v1.json")
    module_groups = [list(range(i, i + 4)) for i in (0, 4, 8)]
    module_by_wire = {wire: module for module, group in enumerate(module_groups) for wire in group}
    batches = []
    for key, preparations in sorted(
        plan["state_preparations_by_ansatz_size"].items(), key=lambda pair: int(pair[0])
    ):
        size = int(key)
        c = Circuit(12)
        for q in range(4):
            c.x(q)
        for index, angle in zip(
            trace["final_selected_indices"][:size], trace["final_angles"][:size]
        ):
            for term in trace["pool"][index]["pauli_components"]:
                theta = -2 * angle * float(Fraction(term["generator_imaginary_coefficient"]))
                c.pauli(term["pauli_q0_first"], theta, "ADAPT excitation")
        batches.append(
            {
                "circuit": c,
                "repeats": preparations,
                "label": f"Recorded ADAPT trace: selected prefix {size}",
            }
        )
    finite_plan_totals = dict(plan["totals"])
    finite_plan_totals["cross_module_coherent_pauli_rotations"] = sum(
        batch["repeats"]
        * sum(
            len({module_by_wire[q] for q in rotation.support}) > 1
            for rotation in batch["circuit"].rotations
        )
        for batch in batches
    )
    # Independent final wavefunction check against the frozen sector state.
    state = batches[-1]["circuit"].state()
    data = np.load(INPUT / "lih-hamiltonian.npz")
    expected = np.zeros(4096, complex)
    expected[data["sector_basis"]] = data["final_adapt_state"]
    error = float(np.linalg.norm(state - expected))
    assert error < 1e-10
    history = trace["history"][-1]
    return {
        "key": "chemistry_adapt",
        "industry": "Chemistry and pharmaceutical research",
        "algorithm": "Fermionic ADAPT-VQE with complete recorded measurement/optimization trace",
        "width": 12,
        "batches": batches,
        "module_groups": module_groups,
        "common_readout_basis_operations": plan["measurement_overhead"][
            "executed_basis_single_qubit_gates"
        ],
        "result_contract": "One complete recorded ADAPT trace at its declared finite measurement budget; conditional on the saved ideal trajectory, not a sampled optimizer convergence certificate.",
        "validation": {
            "trace_sha256": trace_hash,
            "measurement_plan_sha256": plan_hash,
            "selected_excitations": len(trace["final_selected_indices"]),
            "statevector_difference_norm": error,
            "energy_error_Ha": history["energy_error_Ha"],
            "stopping_criterion_satisfied": trace["stopping"]["criterion_satisfied"],
            "finite_plan_totals": finite_plan_totals,
            "source_measurement_plan": {
                "module_partition": plan["module_partition"],
                "cross_module_coherent_pauli_rotations": plan["totals"][
                    "cross_module_coherent_pauli_rotations"
                ],
            },
            "angle_scope": "Prefix timing representatives use the saved final angles. Every timed prefix has the exact operator sequence of its recorded effective-prefix bucket; rotation service cost is angle independent. The saved plan counts all screening, parameter-shift and rejected optimizer evaluations.",
            "readout_scope": "All declared local H/Sdag basis gates are separately charged. No distributed coherent parity measurement is substituted for destructive Pauli readout.",
        },
        "scaling": {
            "industrial_target": "Active-space catalyst, drug-metabolism and molecular-energy calculations",
            "standard_large_targets": [
                "P450 active-site energy",
                "Ru CO2-to-methanol reaction energies",
            ],
            "limits": "LiH is a small correctness control. Larger active spaces need their own selected-operator trace, optimized pool, measurement grouping and convergence/accuracy budget; no universal percentage is extrapolated.",
        },
        "sources": [
            "https://arxiv.org/abs/1812.11173v2",
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC9499570/",
        ],
    }


def _controlled_evolution(data_width, phase_bits, terms, subdivisions, initial_occupation):
    width = data_width + phase_bits
    c = Circuit(width)
    for q in initial_occupation:
        c.x(q)
    phase = list(range(data_width, width))
    for q in phase:
        c.h(q)
    base = Circuit(width)
    for word, theta in terms:
        base.pauli(word + "I" * phase_bits, theta, "Hamiltonian Strang subdivision")
    for bit, control in enumerate(phase):
        controlled = base.controlled((control,))
        for _ in range(subdivisions * 2**bit):
            c.extend(controlled)
    c.extend(_iqft(width, phase))
    return c


def build_chemistry_qpe(phase_bits=5, repetitions=1):
    full, source_hash = _read("lih-pauli-hamiltonian.json")
    h, truncation = shared_truncation(full)
    tau, subdivisions = 0.25, 4
    terms = [
        (term["pauli_q0_first"], 2 * tau * factor * term["coefficient_Ha"] / subdivisions)
        for term, factor in strang_terms(h)
    ]
    c = _controlled_evolution(12, phase_bits, terms, subdivisions, range(4))
    numerical, numerical_hash = _read("lih-qpe-program-v1.json")
    return {
        "key": "chemistry_qpe",
        "industry": "Chemistry and pharmaceutical research",
        "algorithm": "Coherent phase estimation of the shared LiH Hamiltonian product formula",
        "width": c.width,
        "batches": [
            {
                "circuit": c,
                "repeats": repetitions,
                "label": "Complete chemistry spectral-sampling QPE",
            }
        ],
        "validation": {
            "source_hamiltonian_sha256": source_hash,
            "shared_truncation": truncation,
            "independent_unitary_reference_sha256": numerical_hash,
            "independent_unitary_residual": numerical["unitary_residual_norm"],
            "product_formula_operator_error_norm": numerical["product_formula_operator_error_norm"],
            "maximum_sorted_energy_error_Ha": numerical["maximum_sorted_eigenenergy_difference_Ha"],
            "HF_ground_overlap_squared": numerical[
                "HF_overlap_with_product_formula_ground_state_squared"
            ],
            "phase_bits": phase_bits,
            "controlled_U_calls": 2**phase_bits - 1,
            "phase_grid_Ha": 2 * math.pi / (tau * 2**phase_bits),
            "scope": "Exact same binary-controlled Strang unitary as the pinned independent 225-dimensional reference, with all controlled identity phases retained. This timing instance changes phase precision explicitly; no chemical-accuracy or deterministic ground-state claim.",
        },
        "scaling": {
            "controlled_U_calls_for_m_phase_bits": "2^m-1",
            "explicit_rotations_per_U_before_QPE_control_expansion": subdivisions * len(terms),
            "coherent_control_expansion": "Two commuting Pauli rotations per controlled rotation, including relative identity phases",
            "chemical_grid_precision_example": {
                "phase_bits": 15,
                "grid_Ha": 2 * math.pi / (tau * 2**15),
                "controlled_U_calls": 2**15 - 1,
            },
            "published_large_controls": "Modern Ru/P450 factorized QPE requires its own compiler. No discount is applied to every Toffoli of a different algorithm.",
        },
        "sources": [
            "https://arxiv.org/abs/2502.15882v1",
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC9499570/",
        ],
    }


def build_materials(phase_bits=5, repetitions=1):
    program, program_hash = _read("materials/hubbard-4x4-doped-program-v2.json")
    terms = [
        (term["pauli_q0_first"], float(Fraction(term["RP_theta_exact"])))
        for term in program["literal_strang_subdivision"]
    ]
    c = _controlled_evolution(32, phase_bits, terms, 4, program["initialization"]["occupied_modes"])
    larger, large_hash = _read("materials/hubbard-8x8-doped-program-v2.json")
    return {
        "key": "materials_hubbard_qpe",
        "industry": "Materials and semiconductor research",
        "algorithm": "Doped 4x4 Hubbard Hamiltonian simulation and coherent phase estimation",
        "width": c.width,
        "batches": [
            {
                "circuit": c,
                "repeats": repetitions,
                "label": "Complete doped Hubbard spectral-sampling QPE",
            }
        ],
        "validation": {
            "source_program_sha256": program_hash,
            "data_modes": 32,
            "electrons": 14,
            "hole_doping": "1/8",
            "Hamiltonian_Paulis": 145,
            "phase_bits": phase_bits,
            "controlled_U_calls": 2**phase_bits - 1,
            "phase_grid_in_t_units": 2
            * math.pi
            / (float(Fraction(program["tau_exact_inverse_t"])) * 2**phase_bits),
            "source_correctness": "Pinned exact rational Hubbard-to-Jordan-Wigner construction, independently tested against all 256 Fock inputs of a 2x2 lattice. Controlled Clifford/rotation compilation uses the separately tested common IR.",
            "scope": "Complete finite spectral-sampling circuit from the declared doped product state. No all-lattice Hamiltonian Lean proof, useful phase-grid resolution, ground overlap or material-specific prediction is claimed.",
        },
        "scaling": {
            "explicit_128_mode_plan_sha256": large_hash,
            "data_modes": 128,
            "electrons": 56,
            "Hamiltonian_Paulis": 641,
            "rotations_per_Strang_subdivision_before_QPE_controls": larger[
                "rotations_per_strang_subdivision"
            ],
            "controlled_U_calls_for_m_phase_bits": "2^m-1",
            "accuracy_requirements": "A useful phase precision, product-formula bound, input overlap and qualified logical gate/source service must be supplied independently of the factory schedule.",
        },
        "sources": ["https://arxiv.org/abs/2411.02160v2", "https://arxiv.org/abs/2012.09238v4"],
    }


def _fixed_qaoa_case(key, industry, circuit, parameters, scope, module_groups):
    return {
        "key": key,
        "industry": industry,
        "algorithm": "QAOA: eight explicit cost/mixer layers",
        "width": circuit.width,
        "batches": [{"circuit": circuit, "repeats": 1, "label": scope}],
        "validation": {
            "parameters": parameters,
            "scope": scope,
            "validation_method": "Same parameterized construction as independently checked small objective/circuit instances; no dense 64-qubit state-vector execution.",
        },
        "scaling": {},
        "sources": ["https://arxiv.org/abs/1411.4028v1"],
        "result_contract": scope,
        "larger_circuit_example": True,
        "module_groups": module_groups,
    }


def build_energy():
    polynomial, problem = unit_commitment_qubo(generators=16, periods=4)
    gammas = np.linspace(0.005, 0.03, 8).tolist()
    betas = np.linspace(0.4, 0.08, 8).tolist()
    circuit = qaoa_circuit(polynomial, 64, gammas, betas)
    return _fixed_qaoa_case(
        "energy_QAOA_16_generators_4_periods_8_layers",
        "Energy systems",
        circuit,
        {**problem, "gammas": gammas, "betas": betas},
        "One fixed-parameter QAOA sampling circuit on 64 commitment variables; full dispatch, ramping, minimum-up/down and optimizer budgets remain separate.",
        [[g * 4 + t for g in range(16)] for t in range(4)],
    )


def build_routing():
    coordinates = [(i % 3, i // 3) for i in range(9)]
    distances = [[abs(a[0] - b[0]) + abs(a[1] - b[1]) for b in coordinates] for a in coordinates]
    polynomial, _ = tsp_qubo(distances)
    gammas = np.linspace(0.005, 0.03, 8).tolist()
    betas = np.linspace(0.4, 0.08, 8).tolist()
    circuit = qaoa_circuit(polynomial, 64, gammas, betas)
    return _fixed_qaoa_case(
        "logistics_QAOA_9_cities_8_layers",
        "Logistics and supply chains",
        circuit,
        {"cities": 9, "distances": distances, "penalty": 50, "gammas": gammas, "betas": betas},
        "One fixed-parameter QAOA sampling circuit on 64 route variables; the larger optimizer and solution accuracy are not supplied or discounted.",
        [
            [city * 8 + position for city in range(8) for position in range(2 * m, 2 * m + 2)]
            for m in range(4)
        ],
    )


def build_all():
    """The five selected application implementations, with declared placement."""
    qpe = build_chemistry_qpe()
    qpe["module_groups"] = [list(range(12, qpe["width"]))] + [
        list(range(i, i + 4)) for i in (0, 4, 8)
    ]
    adapt = build_adapt()
    adapt["required_bits"] = list(range(12))
    material = build_materials()
    material["module_groups"] = [list(range(32, material["width"])) + list(range(8))] + [
        list(range(i, i + 8)) for i in (8, 16, 24)
    ]
    return [build_energy(), build_routing(), qpe, adapt, material]
