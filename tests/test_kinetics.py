"""Mass balance, limits and the growth law."""

from pathlib import Path

import numpy as np
import pytest

from core_shell_sim import cli, kinetics
from core_shell_sim.parameters import load_config

CONFIG = load_config(Path(__file__).parents[1] / "configs" / "kinetics.toml")
BASE = cli.synthesis_from(CONFIG)


def run(angle, rate, temperature=120, **extra):
    return cli.one_case(BASE, CONFIG["physics"], temperature, angle, rate, **extra)


@pytest.mark.parametrize("angle, rate", [(0, 0.01), (45, 1e-3), (90, 100.0), (150, 0.1)])
def test_sulfur_is_conserved_and_never_negative(angle, rate):
    _, result = run(angle, rate)
    y = result["solution"].y
    total = y[0] + y[1] + y[2] + y[4]
    assert np.abs(total - 1).max() < 1e-6
    assert y.min() > -1e-8


def test_nothing_forms_below_the_solubility():
    _, result = run(0, 0.01, sulfur=0.5 * BASE["c_eq"])
    assert result["outcome"] == "no solid"
    assert result["on_cores"] == 0 and result["free_fraction"] == 0


def test_wetting_gives_the_shell_the_sulfur_allows():
    synthesis, result = run(0, 0.01)
    units = synthesis.sulfur / synthesis.cores
    expected = 1e9 * (
        (synthesis.core_radius**3 + 3 * synthesis.v * units / (4 * np.pi)) ** (1 / 3)
        - synthesis.core_radius)
    assert result["outcome"] == "shell"
    assert result["thickness_nm"] == pytest.approx(expected, rel=1e-3, abs=0)
    assert expected == pytest.approx(0.877, abs=0.002)


def test_non_wetting_gives_separate_particles():
    assert run(180, 0.01)[1]["outcome"] == "separate particles"


def test_growth_is_diffusion_limited():
    """With a film on every core the uptake is 4 pi R^2 times v D (c - c_R) / R."""
    synthesis, _ = run(0, 0.01)
    deposit, monomer = 0.3, 1e-4
    state = [0.0, monomer, 0.0, 0.0, deposit, 1.0, 1.0]
    uptake = kinetics.rates(0.0, state, synthesis)[4] * synthesis.sulfur / synthesis.cores
    outer, _, curvature = kinetics.deposit_shape(synthesis, deposit, 1.0, 1.0)
    solubility = synthesis.c_eq * np.exp(
        (2 * synthesis.gamma * synthesis.v / curvature + synthesis.strain_energy)
        / (1.380649e-23 * synthesis.temperature))
    growth = synthesis.v * synthesis.diffusivity * (monomer * synthesis.sulfur - solubility) / outer
    assert uptake * synthesis.v == pytest.approx(4 * np.pi * outer**2 * growth, rel=1e-9, abs=0)


@pytest.mark.parametrize("values, expected", [
    ((0.0, 0.0, 0.0, 0.0), "no solid"),
    ((1.0, 0.9, 1.0, 1.0), "separate particles"),
    ((1.0, 0.3, 1.0, 1.0), "mixed"),
    ((1.0, 0.0, 0.2, 1.0), "few cores"),
    ((1.0, 0.0, 1.0, 0.4), "islands"),
    ((1.0, 0.0, 1.0, 1.0), "shell"),
])
def test_outcome_names(values, expected):
    assert kinetics.classify(*values) == expected
