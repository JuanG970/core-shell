"""Lowest eigenstates of one carrier."""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq
from scipy.sparse.linalg import eigsh

from .hamiltonian import build_hamiltonian
from .materials import build_mesh, carrier_profile


def solve_states(H, floor, num_states=1):
    """The ``num_states`` lowest eigenpairs of a symmetric sparse matrix.

    Shift-invert about a point below the whole spectrum (``floor`` is any value
    not above the lowest potential), so "nearest to the shift" means "lowest".
    """
    start = np.ones(H.shape[0])     # fixed start vector: repeatable results
    values, vectors = eigsh(H, k=num_states, sigma=floor - 1.0, which="LM", v0=start)
    order = np.argsort(values)
    return values[order], vectors[:, order]


@dataclass(frozen=True)
class CarrierState:
    energy: float             # on the carrier's own scale (holes: -Ev)
    faces: np.ndarray
    region: np.ndarray
    probability: np.ndarray   # per cell, sums to 1
    radial: np.ndarray        # psi(r) at cell centres, 4 pi int psi^2 r^2 dr = 1
    residual: float           # |H y - E y|


def solve_carrier(model, t, carrier, h=0.02, state=0, l=0):
    """State number ``state`` (angular momentum ``l``) of carrier 'e' or 'h' for a
    shell of thickness ``t``."""
    faces, region = build_mesh(model, t, h)
    potential, mass, gap = carrier_profile(model, region, carrier)

    def solve_at(energy):
        # Two-band mass m(E) = m (1 + (E - U) / Eg); equals m when Eg is infinite.
        scaled = mass * np.clip(1 + (energy - potential) / gap, 0.05, None)
        H, weight = build_hamiltonian(faces, scaled, potential, l)
        values, vectors = solve_states(H, potential.min(), state + 1)
        return values[state], vectors[:, state], H, weight

    energy = float(potential.min())
    if model.two_band:
        upper = energy + 1.0
        while solve_at(upper)[0] > upper:
            upper += 1.0
        # The eigenvalue falls as the trial energy rises, so the root is unique.
        energy = brentq(lambda e: solve_at(e)[0] - e, energy, upper, xtol=1e-8)
    value, y, H, weight = solve_at(energy)
    y = y * np.sign(y[np.argmax(np.abs(y))])
    return CarrierState(
        energy=float(value),
        faces=faces,
        region=region,
        probability=y**2,
        radial=y / np.sqrt(4 * np.pi * weight),
        residual=float(np.linalg.norm(H @ y - value * y)),
    )
