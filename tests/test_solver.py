"""Solver against exact results. Energies are in eV; tolerances are explicit,
because pytest.approx has a default absolute tolerance of 1e-12."""

from dataclasses import replace

import numpy as np
import pytest
from scipy import constants, sparse
from scipy.optimize import brentq

from core_shell_sim.hamiltonian import build_hamiltonian
from core_shell_sim.materials import EXTERIOR, build_mesh, carrier_profile
from core_shell_sim.parameters import HB2_2M0, Model
from core_shell_sim.probabilities import region_probabilities
from core_shell_sim.solver import solve_carrier, solve_states

CONSTANT = Model(two_band=False)


def test_unit_constant():
    expected = constants.hbar**2 / (2 * constants.m_e) / constants.e * 1e18
    assert HB2_2M0 == pytest.approx(expected, rel=1e-8, abs=0)


@pytest.mark.parametrize("l, zeros", [(0, (np.pi, 2 * np.pi, 3 * np.pi)),
                                      (1, (4.493409458,)), (2, (5.763459197,))])
def test_infinite_sphere(l, zeros):
    for n, zero in enumerate(zeros):
        state = solve_carrier(CONSTANT, 0.0, "e", h=0.01, state=n, l=l)
        kinetic = state.energy - CONSTANT.core_cb
        exact = HB2_2M0 * (zero / CONSTANT.r_core) ** 2 / CONSTANT.core_me
        assert kinetic == pytest.approx(exact, rel=2e-4, abs=0)


def test_finite_well_with_mass_step():
    """Spherical well: (ka cot ka - 1) / m_in = -(kappa a + 1) / m_out."""
    model = replace(CONSTANT, barrier=3.0, barrier_width=4.0)
    a, m_in, m_out = model.r_core, model.core_me, model.barrier_mass
    depth = model.shell_cb + model.barrier - model.core_cb

    def mismatch(e):
        k = np.sqrt(m_in * e / HB2_2M0)
        kappa = np.sqrt(m_out * (depth - e) / HB2_2M0)
        return (k * a / np.tan(k * a) - 1) / m_in + (kappa * a + 1) / m_out

    top = HB2_2M0 * (np.pi / a) ** 2 / m_in          # the hard-wall energy bounds it
    exact = brentq(mismatch, 1e-6, top * 0.999999)
    state = solve_carrier(model, 0.0, "e", h=0.01)
    assert state.energy - model.core_cb == pytest.approx(exact, abs=1e-5)


def test_identical_materials_are_one_sphere():
    same = replace(CONSTANT, shell_vb=CONSTANT.core_vb, shell_eg=CONSTANT.core_eg,
                   shell_me=CONSTANT.core_me, shell_mh=CONSTANT.core_mh)
    split = solve_carrier(same, 2.0, "e", h=0.01)
    whole = solve_carrier(replace(same, r_core=same.r_core + 2.0), 0.0, "e", h=0.01)
    assert split.energy == pytest.approx(whole.energy, abs=1e-5)


def test_high_barrier_tends_to_hard_wall():
    """Bare core. The leak past the wall scales with barrier_mass / mass."""
    hard = solve_carrier(CONSTANT, 0.0, "e", h=0.005).energy
    high = solve_carrier(replace(CONSTANT, barrier=1000.0), 0.0, "e", h=0.005).energy
    assert high == pytest.approx(hard, abs=1e-3)
    assert high < hard


def test_matches_dense_diagonalisation():
    model = replace(CONSTANT, r_core=2.0)
    faces, region = build_mesh(model, 1.0, h=0.05)
    potential, mass, _ = carrier_profile(model, region, "h")
    H, _ = build_hamiltonian(faces, mass, potential)
    dense = np.linalg.eigvalsh(H.toarray())[:3]
    values, _ = solve_states(H, potential.min(), 3)
    assert values == pytest.approx(dense, abs=1e-9)


def test_lowest_not_smallest_in_magnitude():
    H = sparse.diags([-5.0, -0.1, 1.0, 2.0, 3.0]).tocsc()
    values, _ = solve_states(H, -5.0, 1)
    assert values[0] == pytest.approx(-5.0, abs=1e-9)


def test_hamiltonian_is_symmetric():
    faces, region = build_mesh(Model(), 1.0)
    potential, mass, _ = carrier_profile(Model(), region, "e")
    H, _ = build_hamiltonian(faces, mass, potential)
    assert abs(H - H.T).max() == 0


def test_norm_residual_and_orthogonality():
    states = [solve_carrier(CONSTANT, 1.5, "e", state=n) for n in range(3)]
    weight = (states[0].faces[1:] ** 3 - states[0].faces[:-1] ** 3) / 3
    for i, a in enumerate(states):
        assert a.residual < 1e-8
        for j, b in enumerate(states):
            product = 4 * np.pi * np.sum(a.radial * b.radial * weight)
            assert product == pytest.approx(float(i == j), abs=1e-6)


def test_flux_is_continuous_at_the_interface():
    model, t = CONSTANT, 1.5
    state = solve_carrier(model, t, "e", h=0.005)
    centres = (state.faces[:-1] + state.faces[1:]) / 2
    face = int(np.argmin(abs(state.faces - model.r_core)))
    inside = np.polyfit(centres[face - 4:face], state.radial[face - 4:face], 2)
    outside = np.polyfit(centres[face:face + 4], state.radial[face:face + 4], 2)
    left = np.polyval(np.polyder(inside), model.r_core) / model.core_me
    right = np.polyval(np.polyder(outside), model.r_core) / model.shell_me
    assert left == pytest.approx(right, rel=5e-3, abs=0)


def test_two_band_energy_is_self_consistent():
    model, t = Model(), 1.0
    state = solve_carrier(model, t, "e")
    potential, mass, gap = carrier_profile(model, state.region, "e")
    scaled = mass * (1 + (state.energy - potential) / gap)
    H, _ = build_hamiltonian(state.faces, scaled, potential)
    values, _ = solve_states(H, potential.min(), 1)
    assert values[0] == pytest.approx(state.energy, abs=1e-6)


@pytest.mark.parametrize("t", [0.0, 0.297, 6.0])
@pytest.mark.parametrize("carrier", ["e", "h"])
def test_probabilities_are_sane(t, carrier):
    state = solve_carrier(Model(), t, carrier)
    parts = region_probabilities(state)
    assert np.isfinite(state.energy) and np.all(np.isfinite(state.radial))
    assert sum(parts.values()) == pytest.approx(1.0, abs=1e-9)
    assert all(-1e-12 <= p <= 1 + 1e-12 for p in parts.values())


def test_finite_barrier_leaks_outside():
    state = solve_carrier(Model(barrier=3.0), 1.0, "e")
    outside = state.probability[state.region == EXTERIOR].sum()
    assert 0 < outside < 0.1
