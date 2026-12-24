"""Finite-volume radial Hamiltonian with a position-dependent mass."""

import numpy as np
from scipy import sparse

from .parameters import HB2_2M0


def build_hamiltonian(faces, mass, potential, l=0):
    """Sparse symmetric form of -(hbar^2/2) r^-2 d/dr (r^2/m d/dr) + U
    plus the centrifugal term hbar^2 l (l + 1) / (2 m r^2).

    Interfaces obey BenDaniel-Duke matching (psi and psi'/m continuous), psi is
    regular at r = 0 and vanishes at the outer face. The matrix acts on
    y = sqrt(weight) * psi, where weight = (r_out^3 - r_in^3) / 3 is the cell
    volume divided by 4 pi.

    Returns ``(H, weight)``.
    """
    width = np.diff(faces)
    weight = (faces[1:] ** 3 - faces[:-1] ** 3) / 3
    conductance = np.zeros(faces.size)
    conductance[1:-1] = faces[1:-1] ** 2 / (
        mass[:-1] * width[:-1] / 2 + mass[1:] * width[1:] / 2
    )
    conductance[-1] = faces[-1] ** 2 / (mass[-1] * width[-1] / 2)
    diagonal = HB2_2M0 * (conductance[:-1] + conductance[1:]) / weight + potential
    diagonal += HB2_2M0 * l * (l + 1) * width / (mass * weight)
    coupling = -HB2_2M0 * conductance[1:-1] / np.sqrt(weight[:-1] * weight[1:])
    H = sparse.diags([coupling, diagonal, coupling], offsets=[-1, 0, 1], format="csc")
    return H, weight
