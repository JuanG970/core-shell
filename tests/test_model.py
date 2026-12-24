"""Materials, mesh and alignment labels."""

from dataclasses import replace

import numpy as np
import pytest

from core_shell_sim.alignment import local_alignment, state_label
from core_shell_sim.materials import CORE, SHELL, build_mesh, carrier_profile
from core_shell_sim.parameters import MONOLAYER, R_CORE, Model
from core_shell_sim.sweep import solve_thickness, thickness_series


def test_cube_maps_to_equal_volume_sphere():
    assert 4 * np.pi * R_CORE**3 / 3 == pytest.approx(1000.0, rel=1e-12, abs=0)


def test_offsets_are_consistent_with_the_gaps():
    model = Model()
    assert model.delta_ec - model.delta_ev == pytest.approx(
        model.shell_eg - model.core_eg, abs=1e-12)


def test_mesh_has_a_face_on_the_interface():
    model = Model()
    faces, region = build_mesh(model, 2 * MONOLAYER)
    interface = np.flatnonzero(np.diff(region))[0] + 1
    assert faces[interface] == pytest.approx(model.r_core, abs=1e-12)
    assert faces[-1] == pytest.approx(model.r_core + 2 * MONOLAYER, abs=1e-12)


def test_bare_core_has_no_shell():
    _, region = build_mesh(Model(), 0.0)
    assert set(region) == {CORE}


def test_holes_see_minus_the_valence_band():
    model = Model()
    _, region = build_mesh(model, 1.0)
    potential, mass, _ = carrier_profile(model, region, "h")
    assert potential[region == SHELL][0] == pytest.approx(-model.shell_vb, abs=1e-12)
    assert np.all(mass > 0)


@pytest.mark.parametrize("changes, expected", [
    ({}, "I (PbS holds both)"),
    ({"core_vb": -4.9}, "II"),
    ({"core_vb": -4.9, "core_eg": 0.3, "shell_vb": -5.6, "shell_eg": 1.5},
     "I (CsPbBr3 holds both)"),
    ({"core_vb": -8.0, "core_eg": 1.0}, "III"),
])
def test_local_alignment(changes, expected):
    assert local_alignment(replace(Model(), **changes)) == expected


def test_state_labels():
    core = {"core": 0.9, "shell": 0.1, "exterior": 0.0}
    shell = {"core": 0.1, "shell": 0.9, "exterior": 0.0}
    half = {"core": 0.5, "shell": 0.5, "exterior": 0.0}
    assert state_label(0, core, core) == "bare core"
    assert state_label(1, core, core) == "I-core"
    assert state_label(1, shell, shell) == "I-shell"
    assert state_label(1, shell, core) == "II (e shell / h core)"
    assert state_label(1, half, core) == "spread"


def test_thickness_series():
    series = thickness_series()
    assert series[0] == 0 and series[-1] == 6.0 and len(series) == 22
    assert series[20] == pytest.approx(5.94, abs=1e-9)


def test_row_at_zero_thickness():
    row = solve_thickness(Model(), 0.0)[0]
    assert row["P_e_shell"] == 0 and row["overlap"] == pytest.approx(1.0, abs=1e-6)
    assert row["gap_eV"] == pytest.approx(row["E_e_eV"] - row["E_v_eff_eV"], abs=1e-12)
