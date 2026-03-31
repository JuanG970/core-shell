"""Tests for core_shell_sim.probabilities — carrier localisation integrals."""

import numpy as np
import pytest

from core_shell_sim.hamiltonian import build_hamiltonian
from core_shell_sim.solver import solve_states
from core_shell_sim.probabilities import calculate_probabilities
from core_shell_sim.materials import build_material_profile
from core_shell_sim.parameters import M_E, nm_to_m


def _make_core_shell_system(R_core_nm=5.0, t_shell_nm=3.0, N=500,
                            num_states=3):
    """Build and solve a realistic core/shell system."""
    R_core = nm_to_m(R_core_nm)
    t_shell = nm_to_m(t_shell_nm)
    R_total = R_core + t_shell
    r_grid = np.linspace(1e-12, R_total, N)

    m_e, _, E_C, _ = build_material_profile(r_grid, R_core, t_shell)
    H = build_hamiltonian(r_grid, m_e, E_C)
    energies, wfs = solve_states(H, r_grid, num_states)

    return r_grid, wfs, R_core, t_shell


class TestTotalProbability:
    """Total probability should sum to approximately 1."""

    def test_total_probability_unity(self):
        """P_core + P_shell + P_exterior ≈ 1 for each state."""
        r_grid, wfs, R_core, t_shell = _make_core_shell_system()
        probs = calculate_probabilities(r_grid, wfs, R_core, t_shell)

        for i in range(wfs.shape[1]):
            total = probs["core"][i] + probs["shell"][i] + probs["exterior"][i]
            assert total == pytest.approx(1.0, abs=0.05), (
                f"State {i}: total probability = {total}"
            )


class TestProbabilityValues:
    """Probability values must be physically sensible."""

    def test_probabilities_nonnegative(self):
        """All probabilities must be ≥ 0."""
        r_grid, wfs, R_core, t_shell = _make_core_shell_system()
        probs = calculate_probabilities(r_grid, wfs, R_core, t_shell)

        for region in ("core", "shell", "exterior"):
            for p in probs[region]:
                assert p >= -1e-10, (
                    f"Negative probability in {region}: {p}"
                )

    def test_probabilities_at_most_one(self):
        """No single region probability should exceed 1."""
        r_grid, wfs, R_core, t_shell = _make_core_shell_system()
        probs = calculate_probabilities(r_grid, wfs, R_core, t_shell)

        for region in ("core", "shell", "exterior"):
            for p in probs[region]:
                assert p <= 1.0 + 1e-10, (
                    f"Probability > 1 in {region}: {p}"
                )
