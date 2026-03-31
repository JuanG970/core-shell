"""Tests for core_shell_sim.hamiltonian — sparse Hamiltonian construction."""

import numpy as np
import pytest
from scipy import sparse

from core_shell_sim.hamiltonian import build_hamiltonian
from core_shell_sim.parameters import HBAR, M_E, nm_to_m, ev_to_j


def _make_free_particle_hamiltonian(N=200, R_nm=10.0, m_star=1.0):
    """Build a Hamiltonian for a free particle in a box (constant mass, V=0)."""
    R = nm_to_m(R_nm)
    r_grid = np.linspace(1e-12, R, N)
    m_eff = np.full(N, m_star * M_E)
    V = np.zeros(N)
    H = build_hamiltonian(r_grid, m_eff, V)
    return H, r_grid, m_eff


class TestHamiltonianProperties:
    """Structural properties of the Hamiltonian matrix."""

    def test_is_sparse(self):
        """Output must be a scipy sparse matrix."""
        H, _, _ = _make_free_particle_hamiltonian()
        assert sparse.issparse(H)

    def test_is_hermitian(self):
        """H should be real-symmetric (Hermitian)."""
        H, _, _ = _make_free_particle_hamiltonian()
        diff = H - H.T
        assert diff.nnz == 0 or np.max(np.abs(diff.toarray())) < 1e-20

    def test_shape(self):
        """Matrix dimensions must match the grid size."""
        N = 150
        H, _, _ = _make_free_particle_hamiltonian(N=N)
        assert H.shape == (N, N)

    def test_tridiagonal(self):
        """Hamiltonian should be tridiagonal (3 bands)."""
        H, _, _ = _make_free_particle_hamiltonian(N=100)
        dense = H.toarray()
        # Everything more than 1 off-diagonal should be zero
        for i in range(len(dense)):
            for j in range(len(dense)):
                if abs(i - j) > 1:
                    assert dense[i, j] == 0.0


class TestFreeParticleLimit:
    """Verify eigenvalues against analytical particle-in-a-box solutions."""

    def test_eigenvalues_approximate_analytical(self):
        """
        For constant mass and V=0, eigenvalues should approach:
            E_n = n² π² ħ² / (2 m L²)
        """
        N = 500
        R_nm = 10.0
        m_star = 1.0
        H, r_grid, _ = _make_free_particle_hamiltonian(N=N, R_nm=R_nm,
                                                        m_star=m_star)
        from scipy.sparse.linalg import eigsh
        energies, _ = eigsh(H, k=3, which="SM")
        energies = np.sort(energies)

        L = nm_to_m(R_nm)
        m = m_star * M_E
        analytical = [(n ** 2 * np.pi ** 2 * HBAR ** 2) / (2 * m * L ** 2)
                       for n in range(1, 4)]

        # Allow ~5% tolerance due to finite-difference discretisation
        for num, ana in zip(energies, analytical):
            assert num == pytest.approx(ana, rel=0.05)
