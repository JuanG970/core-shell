"""Radial mesh and per-cell material properties."""

import numpy as np

CORE, SHELL, EXTERIOR = 0, 1, 2


def build_mesh(model, t, h=0.02):
    """Cell faces, with one face exactly on every interface, and the region of each cell."""
    parts = [(model.r_core, CORE)] if model.r_core > 0 else []
    if t > 0:
        parts.append((t, SHELL))
    if model.barrier is not None:
        parts.append((model.barrier_width, EXTERIOR))
    faces, region = [0.0], []
    for length, name in parts:
        cells = max(int(np.ceil(length / h)), 6)
        start = faces[-1]
        faces.extend(start + length * np.arange(1, cells + 1) / cells)
        region += [name] * cells
    return np.array(faces), np.array(region)


def carrier_profile(model, region, carrier):
    """Potential, band-edge mass and gap of every cell for carrier 'e' or 'h'.

    Holes are particles in -Ev, so both carriers look for their lowest energy.
    The gap sets the two-band mass; it is infinite where the mass is constant.
    """
    if carrier not in ("e", "h"):
        raise ValueError("carrier must be 'e' or 'h'")
    electron = carrier == "e"
    potential = np.empty(region.size)
    mass = np.empty(region.size)
    gap = np.full(region.size, np.inf)
    materials = (
        (CORE, model.core_cb, model.core_vb, model.core_me, model.core_mh, model.core_eg),
        (SHELL, model.shell_cb, model.shell_vb, model.shell_me, model.shell_mh, model.shell_eg),
    )
    for name, cb, vb, me, mh, eg in materials:
        cells = region == name
        potential[cells] = cb if electron else -vb
        mass[cells] = me if electron else mh
        if model.two_band:
            gap[cells] = eg
    outside = region == EXTERIOR
    if outside.any():
        edge = model.shell_cb if electron else -model.shell_vb
        potential[outside] = edge + model.barrier
        mass[outside] = model.barrier_mass
    return potential, mass, gap
