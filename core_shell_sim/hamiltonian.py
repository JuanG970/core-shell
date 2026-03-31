"""
Sparse Hamiltonian construction for the radial Schrödinger equation.

The kinetic-energy operator with position-dependent effective mass is
discretised on a uniform radial grid using second-order finite differences:

    H = -(ħ²/2) d/dr [1/m*(r) d/dr]  +  V(r)

Boundary conditions: ψ(0) = ψ(R_max) = 0  (hard-wall).
"""

import numpy as np
from scipy import sparse

from .parameters import HBAR


def build_hamiltonian(r_grid, m_eff, V):
    """
    Construct the sparse Hamiltonian matrix.

    Uses the symmetric discretisation of the variable-mass kinetic operator:

        T_{i} ≈ -(ħ²/2) [  α_{i+½} (ψ_{i+1} - ψ_i)
                          - α_{i-½} (ψ_i - ψ_{i-1}) ] / dr²

    where α_{i+½} = 1/m*(r_{i+½}) evaluated at the midpoint.

    Parameters
    ----------
    r_grid : ndarray, shape (N,)
        Uniform radial mesh in metres.
    m_eff : ndarray, shape (N,)
        Position-dependent effective mass in kg.
    V : ndarray, shape (N,)
        Potential energy profile in joules.

    Returns
    -------
    H : scipy.sparse.csc_matrix, shape (N, N)
        Hamiltonian in sparse format, ready for eigsh.
    """
    N = len(r_grid)
    dr = r_grid[1] - r_grid[0]

    # Inverse mass at midpoints: α_{i+½} = 1 / m*(r_{i+½})
    # Approximate m*(r_{i+½}) ≈ (m*_i + m*_{i+1}) / 2
    alpha = 2.0 / (m_eff[:-1] + m_eff[1:])  # length N-1

    prefactor = HBAR ** 2 / (2.0 * dr ** 2)

    # Diagonal: T_{ii} = prefactor * (α_{i-½} + α_{i+½})  +  V_i
    diag = np.zeros(N)
    diag[1:-1] = prefactor * (alpha[:-1] + alpha[1:]) + V[1:-1]
    # Boundaries (first and last grid points)
    diag[0] = prefactor * alpha[0] + V[0]
    diag[-1] = prefactor * alpha[-1] + V[-1]

    # Off-diagonals: T_{i,i±1} = -prefactor * α_{i±½}
    off_diag = -prefactor * alpha  # length N-1

    H = sparse.diags(
        [off_diag, diag, off_diag],
        offsets=[-1, 0, 1],
        shape=(N, N),
        format="csc",
    )

    return H
