"""
Carrier localisation probabilities for core/shell nanoparticles.

Computes the integrated probability of finding the electron (or hole)
in the core, shell, and exterior regions by numerical integration of
the radial probability density |ψ(r)|².
"""

import numpy as np


def calculate_probabilities(r_grid, wavefunctions, R_core, t_shell):
    """
    Calculate the probability of finding each carrier state in each region.

    Parameters
    ----------
    r_grid : ndarray, shape (N,)
        Radial positions in metres.
    wavefunctions : ndarray, shape (N, num_states)
        Normalised eigenvectors (columns).
    R_core : float
        Core radius in metres.
    t_shell : float
        Shell thickness in metres.

    Returns
    -------
    probs : dict
        Keys: 'core', 'shell', 'exterior'.
        Values: ndarray of shape (num_states,) with integrated probability
        for each eigenstate.
    """
    R_total = R_core + t_shell
    dr = r_grid[1] - r_grid[0]
    num_states = wavefunctions.shape[1]

    core_mask = r_grid < R_core
    shell_mask = (r_grid >= R_core) & (r_grid < R_total)
    ext_mask = r_grid >= R_total

    P_core = np.zeros(num_states)
    P_shell = np.zeros(num_states)
    P_ext = np.zeros(num_states)

    for i in range(num_states):
        psi2 = wavefunctions[:, i] ** 2
        P_core[i] = np.trapz(psi2[core_mask], dx=dr)
        P_shell[i] = np.trapz(psi2[shell_mask], dx=dr)
        P_ext[i] = np.trapz(psi2[ext_mask], dx=dr)

    return {"core": P_core, "shell": P_shell, "exterior": P_ext}
