"""
Material profile construction for the CsPbBr3/PbS core/shell nanoparticle.

Provides:
- Eg_PbS(t):  thickness-dependent PbS bandgap (quantum-confinement model).
- build_material_profile(): returns position-dependent effective masses and
  band-edge potentials on a radial grid.
"""

import numpy as np

from .parameters import (
    HBAR, M_E, EV, NM,
    M_E_CORE, M_H_CORE, M_E_SHELL, M_H_SHELL, M_E_EXT, M_H_EXT,
    EG_CSPBBR3, EG_PBS_BULK, EC_CSPBBR3,
    DELTA_EC, DELTA_EV, V_BARRIER,
    EG_PBS_CONFINEMENT_A, F_CB, F_VB,
    nm_to_m, ev_to_j,
)


def Eg_PbS(t_nm):
    """
    Empirical thickness-dependent bandgap of PbS.

    Eg(t) = Eg_bulk + A / t²

    Parameters
    ----------
    t_nm : float
        Shell thickness in nanometres.

    Returns
    -------
    float
        PbS bandgap in eV.
    """
    return EG_PBS_BULK + EG_PBS_CONFINEMENT_A / (t_nm ** 2)


def build_material_profile(r_grid, R_core, t_shell):
    """
    Build position-dependent effective-mass and band-edge arrays.

    Three regions are defined:
        1. Core  (CsPbBr3):  0  ≤ r < R_core
        2. Shell (PbS):      R_core ≤ r < R_core + t_shell
        3. Exterior:         r ≥ R_core + t_shell

    The PbS bandgap is updated according to `Eg_PbS(t_shell)` and the change
    relative to the bulk value is partitioned between CB and VB using F_CB /
    F_VB.

    Parameters
    ----------
    r_grid : ndarray
        Radial positions in **metres**.
    R_core : float
        Core radius in **metres**.
    t_shell : float
        Shell thickness in **metres**.

    Returns
    -------
    m_e : ndarray  — electron effective mass at each grid point [kg]
    m_h : ndarray  — hole effective mass at each grid point [kg]
    E_C : ndarray  — conduction band profile [J]
    E_V : ndarray  — valence band profile [J]
    """
    N = len(r_grid)
    R_total = R_core + t_shell

    # --- Thickness-dependent PbS bandgap ---
    t_shell_nm = t_shell / NM
    Eg_shell = Eg_PbS(t_shell_nm)  # eV
    delta_Eg = Eg_shell - EG_PBS_BULK
    # Shift PbS CB up and VB down relative to bulk offsets
    EC_shell = EC_CSPBBR3 + DELTA_EC + F_CB * delta_Eg   # eV
    EV_core = EC_CSPBBR3 - EG_CSPBBR3                     # eV
    EV_shell = EC_CSPBBR3 + DELTA_EC - Eg_shell + F_CB * delta_Eg  # eV
    # Equivalently: EV_shell = EC_shell - Eg_shell

    # Exterior barriers
    EC_ext = max(EC_CSPBBR3, EC_shell) + V_BARRIER  # eV
    EV_ext = min(EV_core, EV_shell) - V_BARRIER      # eV

    # --- Region masks ---
    core_mask = r_grid < R_core
    shell_mask = (r_grid >= R_core) & (r_grid < R_total)
    ext_mask = r_grid >= R_total

    # --- Effective masses (SI) ---
    m_e = np.empty(N)
    m_e[core_mask] = M_E_CORE * M_E
    m_e[shell_mask] = M_E_SHELL * M_E
    m_e[ext_mask] = M_E_EXT * M_E

    m_h = np.empty(N)
    m_h[core_mask] = M_H_CORE * M_E
    m_h[shell_mask] = M_H_SHELL * M_E
    m_h[ext_mask] = M_H_EXT * M_E

    # --- Band edges (SI, joules) ---
    E_C = np.empty(N)
    E_C[core_mask] = ev_to_j(EC_CSPBBR3)
    E_C[shell_mask] = ev_to_j(EC_shell)
    E_C[ext_mask] = ev_to_j(EC_ext)

    E_V = np.empty(N)
    E_V[core_mask] = ev_to_j(EV_core)
    E_V[shell_mask] = ev_to_j(EV_shell)
    E_V[ext_mask] = ev_to_j(EV_ext)

    return m_e, m_h, E_C, E_V
