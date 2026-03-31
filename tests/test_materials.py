"""Tests for core_shell_sim.materials — bandgap model and material profiles."""

import numpy as np
import pytest

from core_shell_sim.materials import Eg_PbS, build_material_profile
from core_shell_sim.parameters import (
    EG_PBS_BULK, M_E, NM, EV,
    M_E_CORE, M_H_CORE, M_E_SHELL, M_H_SHELL, M_E_EXT, M_H_EXT,
    V_BARRIER, nm_to_m, ev_to_j,
)


class TestEgPbS:
    """Tests for the thickness-dependent PbS bandgap model."""

    def test_bulk_limit(self):
        """Eg_PbS(t) → Eg_bulk as t → ∞."""
        eg = Eg_PbS(1e6)  # very thick shell
        assert eg == pytest.approx(EG_PBS_BULK, abs=1e-6)

    def test_increases_with_confinement(self):
        """Bandgap increases as shell gets thinner (quantum confinement)."""
        eg_thin = Eg_PbS(1.0)
        eg_thick = Eg_PbS(5.0)
        assert eg_thin > eg_thick

    def test_positive(self):
        """Bandgap is always positive for any positive thickness."""
        for t in [0.5, 1.0, 2.0, 5.0, 10.0]:
            assert Eg_PbS(t) > 0


class TestBuildMaterialProfile:
    """Tests for build_material_profile()."""

    @pytest.fixture
    def profile(self):
        """Build a standard profile for testing."""
        R_core = nm_to_m(5.0)
        t_shell = nm_to_m(3.0)
        R_total = R_core + t_shell
        r_grid = np.linspace(1e-12, R_total, 500)
        m_e, m_h, E_C, E_V = build_material_profile(r_grid, R_core, t_shell)
        return r_grid, R_core, t_shell, m_e, m_h, E_C, E_V

    def test_correct_mass_in_core(self, profile):
        """Effective masses in core match CsPbBr3 parameters."""
        r_grid, R_core, _, m_e, m_h, _, _ = profile
        core = r_grid < R_core
        np.testing.assert_allclose(m_e[core], M_E_CORE * M_E)
        np.testing.assert_allclose(m_h[core], M_H_CORE * M_E)

    def test_correct_mass_in_shell(self, profile):
        """Effective masses in shell match PbS parameters."""
        r_grid, R_core, t_shell, m_e, m_h, _, _ = profile
        R_total = R_core + t_shell
        shell = (r_grid >= R_core) & (r_grid < R_total)
        if np.any(shell):
            np.testing.assert_allclose(m_e[shell], M_E_SHELL * M_E)
            np.testing.assert_allclose(m_h[shell], M_H_SHELL * M_E)

    def test_correct_mass_in_exterior(self, profile):
        """Effective masses in exterior match vacuum parameters."""
        r_grid, R_core, t_shell, m_e, m_h, _, _ = profile
        R_total = R_core + t_shell
        ext = r_grid >= R_total
        if np.any(ext):
            np.testing.assert_allclose(m_e[ext], M_E_EXT * M_E)

    def test_exterior_barrier_is_high(self, profile):
        """Exterior conduction band is much higher than interior."""
        r_grid, R_core, t_shell, _, _, E_C, _ = profile
        R_total = R_core + t_shell
        core = r_grid < R_core
        ext = r_grid >= R_total
        if np.any(ext):
            assert np.min(E_C[ext]) > np.max(E_C[core])

    def test_arrays_correct_length(self, profile):
        """All returned arrays have the same length as r_grid."""
        r_grid, _, _, m_e, m_h, E_C, E_V = profile
        N = len(r_grid)
        assert len(m_e) == N
        assert len(m_h) == N
        assert len(E_C) == N
        assert len(E_V) == N
