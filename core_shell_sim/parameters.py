"""
Physical and numerical parameters for the CsPbBr3/PbS core/shell simulation.

All user-configurable parameters are defined here as module-level constants.
Internal computations use SI units; user-facing values are in nm and eV.
"""

import numpy as np

# ---------------------------------------------------------------------------
# Physical constants (SI)
# ---------------------------------------------------------------------------
HBAR = 1.054571817e-34   # Reduced Planck constant [J·s]
M_E = 9.1093837015e-31   # Free electron mass [kg]
EV = 1.602176634e-19     # Electron-volt [J]
NM = 1e-9                # Nanometre [m]

# ---------------------------------------------------------------------------
# Nanoparticle geometry
# ---------------------------------------------------------------------------
R_CORE_NM = 2.3                                      # CsPbBr3 core radius [nm]
SHELL_THICKNESSES_NM = np.linspace(0, 1, 2, 3) # PbS shell thicknesses [nm]

# ---------------------------------------------------------------------------
# Radial mesh
# ---------------------------------------------------------------------------
N_POINTS = 1500  # Number of discretisation points on the radial grid

# ---------------------------------------------------------------------------
# Effective masses (in units of free-electron mass m₀)
# ---------------------------------------------------------------------------
M_E_CORE = 0.12   # Electron effective mass in CsPbBr3
M_H_CORE = 0.18   # Hole effective mass in CsPbBr3
M_E_SHELL = 0.09  # Electron effective mass in PbS
M_H_SHELL = 0.08  # Hole effective mass in PbS
M_E_EXT = 1.0     # Electron effective mass in exterior (vacuum)
M_H_EXT = 1.0     # Hole effective mass in exterior (vacuum)

# ---------------------------------------------------------------------------
# Band structure (eV)
# ---------------------------------------------------------------------------
EG_CSPBBR3 = 2.36       # CsPbBr3 bulk bandgap [eV]
EG_PBS_BULK = 0.41       # PbS bulk bandgap [eV]
EC_CSPBBR3 = 0.0         # CsPbBr3 conduction band edge (reference) [eV]

# Band offsets — define PbS CB/VB relative to CsPbBr3
# Positive offset means PbS CB is higher than CsPbBr3 CB
DELTA_EC = 0.5            # Conduction band offset CsPbBr3 → PbS [eV]
DELTA_EV = 0.3            # Valence band offset CsPbBr3 → PbS [eV]

# Exterior potential barrier height above band edges
V_BARRIER = 10.0          # [eV]

# ---------------------------------------------------------------------------
# Thickness-dependent PbS bandgap model: Eg(t) = Eg_bulk + A / t²
# ---------------------------------------------------------------------------
EG_PBS_CONFINEMENT_A = 2.0  # Confinement parameter A [eV·nm²]

# Partition of bandgap change between CB and VB (must sum to 1.0)
# f_CB: fraction allocated to conduction band shift
# f_VB: fraction allocated to valence band shift
F_CB = 0.6
F_VB = 0.4

# ---------------------------------------------------------------------------
# Solver settings
# ---------------------------------------------------------------------------
NUM_STATES = 5  # Number of lowest eigenstates to compute (electron and hole)


# ---------------------------------------------------------------------------
# Convenience helpers
# ---------------------------------------------------------------------------

def nm_to_m(x_nm):
    """Convert nanometres to metres."""
    return x_nm * NM


def ev_to_j(x_ev):
    """Convert electron-volts to joules."""
    return x_ev * EV


def j_to_ev(x_j):
    """Convert joules to electron-volts."""
    return x_j / EV
