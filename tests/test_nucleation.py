"""Classical nucleation theory and epitaxy checks."""

import numpy as np
import pytest

from core_shell_sim import epitaxy
from core_shell_sim import nucleation as cnt

V = (0.594e-9) ** 3 / 4     # m^3 per PbS unit
GAMMA = 0.15
T = 393.15
C_EQ = 6e18
D = 8e-10
R = 6.2e-9


def test_barrier_is_the_maximum_of_the_free_energy():
    dmu = cnt.KB * T * 4
    r = np.linspace(1e-11, 3e-9, 200_000)
    g = cnt.free_energy(r, GAMMA, V, dmu)
    assert g.max() == pytest.approx(cnt.barrier(GAMMA, V, dmu), rel=1e-6, abs=0)
    assert r[g.argmax()] == pytest.approx(cnt.critical_radius(GAMMA, V, dmu), rel=1e-4, abs=0)


@pytest.mark.parametrize("ratio", [0.0, 0.5, 1.0])
def test_nothing_nucleates_without_supersaturation(ratio):
    assert cnt.homogeneous(ratio * C_EQ, C_EQ, GAMMA, V, D, T).rate == 0
    assert cnt.on_core(ratio * C_EQ, C_EQ, GAMMA, V, D, T, 1.0, R).rate == 0


def test_flat_factor_limits():
    assert cnt.flat_factor(0.0) == pytest.approx(0.0, abs=1e-15)
    assert cnt.flat_factor(np.pi / 2) == pytest.approx(0.5, abs=1e-12)
    assert cnt.flat_factor(np.pi) == pytest.approx(1.0, abs=1e-12)


@pytest.mark.parametrize("degrees", [30, 60, 90, 150])
def test_curved_factor_limits(degrees):
    theta = np.radians(degrees)
    assert cnt.curved_factor(theta, 1e4) == pytest.approx(cnt.flat_factor(theta), rel=1e-3, abs=0)
    assert cnt.curved_factor(theta, 1e-4) == pytest.approx(1.0, abs=1e-6)
    assert cnt.flat_factor(theta) <= cnt.curved_factor(theta, 3.0) <= 1


def test_curved_factor_reference_values():
    assert cnt.curved_factor(np.radians(60), 9.0) == pytest.approx(0.1817, abs=1e-4)
    assert cnt.curved_factor(np.pi, 5.0) == pytest.approx(1.0, abs=1e-12)


@pytest.mark.parametrize("x", [0.2, 0.5, 0.9])
def test_wetting_factor_is_the_uniform_shell_barrier(x):
    """theta = 0: the cap factor must equal the barrier of a whole shell."""
    dmu = cnt.KB * T * 1.5
    r_star = cnt.critical_radius(GAMMA, V, dmu)
    core = x * r_star
    outer = np.linspace(core, 3 * r_star, 200_000)
    shell = (4 * np.pi * GAMMA * (outer**2 - core**2)
             - 4 * np.pi * dmu / (3 * V) * (outer**3 - core**3))
    factor = shell.max() / cnt.barrier(GAMMA, V, dmu)
    assert factor == pytest.approx(1 - 3 * x**2 + 2 * x**3, rel=1e-6, abs=0)
    assert cnt.curved_factor(0.0, x) == pytest.approx(factor, rel=1e-6, abs=0)


def test_wetting_core_larger_than_critical_has_no_barrier():
    assert cnt.curved_factor(0.0, 1.5) == pytest.approx(0.0, abs=1e-12)


def test_wetting_film_deposits_as_fast_as_diffusion_allows():
    c = 100 * C_EQ
    film = C_EQ * np.exp(2 * GAMMA * V / (R * cnt.KB * T))
    rate = cnt.on_core(c, C_EQ, GAMMA, V, D, T, 0.0, R).rate
    assert rate == pytest.approx(4 * np.pi * D * R * (c - film), rel=1e-9, abs=0)


def test_wetting_helps_and_strain_hurts():
    c = 200 * C_EQ
    rates = [cnt.on_core(c, C_EQ, GAMMA, V, D, T, np.radians(a), R).rate for a in (30, 90, 150)]
    assert rates[0] > rates[1] > rates[2]
    strained = cnt.on_core(c, C_EQ, GAMMA, V, D, T, np.radians(90), R, strain_energy=2e-21).rate
    assert 0 < strained < rates[1]


def test_full_coating_thickness():
    units = 4 * np.pi * ((R + 1e-9) ** 3 - R**3) / (3 * V)
    assert cnt.thickness_if_all_coats(units, R, V) == pytest.approx(1e-9, rel=1e-9, abs=0)


# --- epitaxy ----------------------------------------------------------------

C11, C12, C44 = 127.0, 29.8, 24.8


def test_mismatch_and_spacing():
    assert epitaxy.mismatch(0.594, 0.587) == pytest.approx(0.011925, abs=1e-6)
    assert epitaxy.d_spacing(0.594, (2, 0, 0)) == pytest.approx(0.297, abs=1e-12)


def test_biaxial_modulus_against_closed_forms():
    m100 = C11 + C12 - 2 * C12**2 / C11
    m111 = 6 * C44 * (C11 + 2 * C12) / (C11 + 2 * C12 + 4 * C44)
    assert epitaxy.biaxial_modulus(C11, C12, C44, (1, 0, 0)) == pytest.approx(m100, abs=1e-9)
    assert epitaxy.biaxial_modulus(C11, C12, C44, (1, 1, 1)) == pytest.approx(m111, abs=1e-9)


def test_isotropic_crystal_has_one_modulus():
    c44 = (C11 - C12) / 2
    values = [epitaxy.biaxial_modulus(C11, C12, c44, n) for n in ((1, 0, 0), (1, 1, 0), (1, 1, 1))]
    assert values == pytest.approx([values[0]] * 3, abs=1e-9)
