"""Tests for core_shell_sim.solver — eigenstate solver and normalisation."""

import numpy as np
import pytest

from core_shell_sim.hamiltonian import build_hamiltonian
from core_shell_sim.solver import solve_states
from core_shell_sim.parameters import M_E, nm_to_m


def _solve_test_system(N=500, R_nm=10.0, m_star=0.5, num_states=5):
    """Build and solve a simple constant-mass, zero-potential system."""
    R = nm_to_m(R_nm)
    r_grid = np.linspace(1e-12, R, N)
    m_eff = np.full(N, m_star * M_E)
    V = np.zeros(N)
    H = build_hamiltonian(r_grid, m_eff, V)
    energies, wfs = solve_states(H, r_grid, num_states)
    return energies, wfs, r_grid


class TestSolverResults:
    """Basic solver correctness."""

    def test_num_eigenvalues(self):
        """Returns the requested number of eigenvalues."""
        energies, wfs, _ = _solve_test_system(num_states=5)
        assert len(energies) == 5
        assert wfs.shape[1] == 5

    def test_eigenvalues_ordered(self):
        """Eigenvalues must be in ascending order."""
        energies, _, _ = _solve_test_system(num_states=5)
        for i in range(len(energies) - 1):
            assert energies[i] <= energies[i + 1]

    def test_eigenvalues_positive(self):
        """For V=0, all eigenvalues should be non-negative."""
        energies, _, _ = _solve_test_system(num_states=3)
        for e in energies:
            assert e > -1e-30  # allow tiny numerical noise


class TestNormalisation:
    """Wavefunction normalisation checks."""

    def test_wavefunctions_normalised(self):
        """∫|ψ|² dr ≈ 1 for each eigenstate."""
        energies, wfs, r_grid = _solve_test_system(num_states=5)
        dr = r_grid[1] - r_grid[0]
        for i in range(wfs.shape[1]):
            norm = np.trapz(wfs[:, i] ** 2, dx=dr)
            assert norm == pytest.approx(1.0, abs=1e-3)


class TestOrthogonality:
    """Wavefunction orthogonality checks."""

    def test_wavefunctions_orthogonal(self):
        """∫ψ_i ψ_j dr ≈ 0 for i ≠ j."""
        _, wfs, r_grid = _solve_test_system(num_states=4)
        dr = r_grid[1] - r_grid[0]
        n = wfs.shape[1]
        for i in range(n):
            for j in range(i + 1, n):
                overlap = np.trapz(wfs[:, i] * wfs[:, j], dx=dr)
                assert abs(overlap) < 0.05, (
                    f"States {i} and {j} not orthogonal: overlap = {overlap}"
                )
