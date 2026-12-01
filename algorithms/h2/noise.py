"""Independent native Pauli-noise profiles and vectorized local error frames."""

import numpy as np

from src.graph_factory.core import tableau

PROFILES = {
    "H2-1": dict(p_1q=1.89e-5, p_2q=0.00105, p_meas=0.000995, p_init=4e-5),
    "H2-2": dict(p_1q=7.3e-5, p_2q=0.00129, p_meas=0.00135, p_init=4e-5),
}


def gate_probability(o, noise):
    if o["kind"] == "Rz":
        return 0.0
    if o["kind"] == "ZZPhase":
        angle = abs((float(o["params"][0]) + 1) % 2 - 1)
        return noise["p_2q"] * (1.518 * angle + 0.241)
    return noise["p_1q"]


class LocalFrame:
    def __init__(self, shots, rng, *, ideal=False, profile="H2-1"):
        self.x = np.zeros((shots, 39), bool)
        self.z = np.zeros_like(self.x)
        self.rng, self.ideal = rng, ideal
        self.profile, self.noise = profile, PROFILES[profile]

    def event(self, probability):
        if self.ideal or not probability:
            return np.empty(0, int)
        # Binomial number + uniformly chosen subset = exact independent Bernoulli faults.
        count = self.rng.binomial(len(self.x), probability)
        return self.rng.choice(len(self.x), count, replace=False)

    def pauli(self, indices, x, z):
        for q in x:
            self.x[indices, q] ^= True
        for q in z:
            self.z[indices, q] ^= True

    def fault(self, qs, probability):
        indices = self.event(probability)
        codes = self.rng.integers(1, 4 ** len(qs), len(indices))
        for j, q in enumerate(qs):
            value = (codes >> (2 * j)) & 3
            self.x[indices[(value == 1) | (value == 2)], q] ^= True
            self.z[indices[(value == 2) | (value == 3)], q] ^= True

    def clifford(self, o):
        qs, kind = o["qubits"], o["kind"]
        if kind == "Reset":
            self.x[:, qs], self.z[:, qs] = False, False
            self.x[self.event(self.noise["p_init"]), qs[0]] = True
            return None
        if kind == "Measure":
            value = self.x[:, qs[0]].copy()
            value[self.event(self.noise["p_meas"])] ^= True
            return value
        self.fault(qs, gate_probability(o, self.noise))
        t = tableau(kind, tuple(o["params"]))
        old = np.column_stack([self.x[:, qs], self.z[:, qs]])
        self.x[:, qs], self.z[:, qs] = False, False
        for j in range(2 * len(qs)):
            image = t.x_output(j) if j < len(qs) else t.z_output(j - len(qs))
            for k, q in enumerate(qs):
                if image[k] in (1, 2):
                    self.x[:, q] ^= old[:, j]
                if image[k] in (2, 3):
                    self.z[:, q] ^= old[:, j]
        return None
