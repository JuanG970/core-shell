"""
Eigenstate solver for the radial Schrödinger equation.

Wraps scipy.sparse.linalg.eigsh to find the lowest-energy bound states
and normalises the resulting radial wavefunctions.
"""

import numpy as np
from scipy.sparse.linalg import eigsh


def solve_states(H, r_grid, num_states=5):
    """
    Find the lowest-energy eigenstates of a sparse Hamiltonian.

    Uses shift-invert mode (sigma=0) for robust convergence to the
    smallest eigenvalues.

    Parameters
    ----------
    H : scipy.sparse matrix, shape (N, N)
        Hamiltonian (Hermitian, real-symmetric).
    r_grid : ndarray, shape (N,)
        Radial grid in metres (needed for normalisation).
    num_states : int
        Number of lowest eigenstates to compute.

    Returns
    -------
    energies : ndarray, shape (num_states,)
        Eigenvalues (energy levels) in joules, sorted ascending.
    wavefunctions : ndarray, shape (N, num_states)
        Corresponding normalised eigenvectors (columns).
    """
    energies, wavefunctions = eigsh(H, k=num_states, which="SM")

    # Sort by ascending energy
    idx = np.argsort(energies)
    energies = energies[idx]
    wavefunctions = wavefunctions[:, idx]

    # Normalise each wavefunction: ∫|ψ(r)|² dr = 1
    dr = r_grid[1] - r_grid[0]
    for i in range(num_states):
        psi = wavefunctions[:, i]
        norm = np.sqrt(np.trapz(psi ** 2, dx=dr))
        if norm > 0:
            wavefunctions[:, i] = psi / norm

    return energies, wavefunctions
