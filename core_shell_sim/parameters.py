"""Physical constants, geometry and model parameters.

Units everywhere: lengths in nm, energies in eV with the vacuum level at 0,
masses in units of the free-electron mass. Sources are in data/parameters.csv.
"""

from __future__ import annotations

import tomllib
from dataclasses import dataclass

import numpy as np

HB2_2M0 = 0.0380998212          # hbar^2 / (2 m0)    [eV nm^2]
KB_EV = 8.617333262e-5          # Boltzmann constant [eV/K]

CUBE_EDGE = 10.0                # edge of the CsPbBr3 nanocrystal [nm]
R_CORE = float((3 * CUBE_EDGE**3 / (4 * np.pi)) ** (1 / 3))  # equal-volume sphere

A_PBS = 0.594                   # PbS rock-salt lattice constant [nm]
A_CSPBBR3 = 0.587               # pseudo-cubic CsPbBr3 lattice constant [nm]
MONOLAYER = A_PBS / 2           # one (100) layer of PbS [nm]


@dataclass(frozen=True)
class Model:
    """Smallest model that still matches measured PbS dots.

    Two materials with fixed band edges, a hard wall at the outer surface and a
    two-band mass. ``two_band=False`` gives constant masses (used to check the
    solver against exact results); ``barrier`` replaces the hard wall with a
    finite one (sensitivity only).
    """

    r_core: float = R_CORE
    core_vb: float = -5.60
    core_eg: float = 2.36
    core_me: float = 0.252
    core_mh: float = 0.252
    shell_vb: float = -5.01
    shell_eg: float = 0.41
    shell_me: float = 0.12
    shell_mh: float = 0.11
    two_band: bool = True
    barrier: float | None = None    # height above the PbS edges [eV]; None = hard wall
    barrier_width: float = 1.8      # length of OA / OAm [nm]
    barrier_mass: float = 1.0

    @property
    def core_cb(self) -> float:
        return self.core_vb + self.core_eg

    @property
    def shell_cb(self) -> float:
        return self.shell_vb + self.shell_eg

    @property
    def delta_ec(self) -> float:
        """Conduction-band offset, PbS minus CsPbBr3."""
        return self.shell_cb - self.core_cb

    @property
    def delta_ev(self) -> float:
        """Valence-band offset, PbS minus CsPbBr3."""
        return self.shell_vb - self.core_vb


def load_config(path) -> dict:
    with open(path, "rb") as handle:
        return tomllib.load(handle)
