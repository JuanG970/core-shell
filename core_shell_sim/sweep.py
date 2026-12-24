"""Solve the particle for a series of shell thicknesses."""

from .alignment import state_label
from .parameters import MONOLAYER
from .probabilities import overlap, region_probabilities
from .solver import solve_carrier


def thickness_series(layers=20, extra=(6.0,)):
    """Bare core, then whole PbS layers, then any extra thickness [nm]."""
    return [0.0] + [round(n * MONOLAYER, 6) for n in range(1, layers + 1)] + list(extra)


def solve_thickness(model, t, h=0.02, thresholds=(0.5, 0.6, 0.7)):
    """One table row plus the two carrier states for a shell of thickness ``t``."""
    electron = solve_carrier(model, t, "e", h)
    hole = solve_carrier(model, t, "h", h)
    pe = region_probabilities(electron)
    ph = region_probabilities(hole)
    row = {
        "t_nm": t,
        "layers": t / MONOLAYER,
        "outer_radius_nm": model.r_core + t,
        "E_e_eV": electron.energy,
        "E_v_eff_eV": -hole.energy,
        "gap_eV": electron.energy + hole.energy,
        "P_e_core": pe["core"],
        "P_e_shell": pe["shell"],
        "P_e_ext": pe["exterior"],
        "P_h_core": ph["core"],
        "P_h_shell": ph["shell"],
        "P_h_ext": ph["exterior"],
        "overlap": overlap(electron, hole),
        "residual_e": electron.residual,
        "residual_h": hole.residual,
    }
    for threshold in thresholds:
        row[f"state_{int(round(threshold * 100))}"] = state_label(t, pe, ph, threshold)
    return row, electron, hole


def sweep(model, thicknesses, h=0.02):
    return [solve_thickness(model, t, h)[0] for t in thicknesses]
