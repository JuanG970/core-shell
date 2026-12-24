"""Where the sulfur goes: shell, islands on the cores, or separate PbS particles.

Mass balance per volume of solution, in PbS units:

    precursor --release--> dissolved monomer --> deposit on CsPbBr3 cores
                                             --> free PbS particles

Nucleation follows nucleation.py, growth is limited by diffusion
(dR/dt = v D (c - c_R) / R with the Gibbs-Thomson solubility c_R), and each
population is described by its mean size. A core gets its first nucleus at the
rate J (dp/dt = J (1 - p)); further nuclei form only on surface still bare.
"""

from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp

from . import nucleation as cnt

OUTCOMES = ("no solid", "shell", "islands", "few cores", "mixed", "separate particles")


@dataclass(frozen=True)
class Synthesis:
    temperature: float          # K
    supply_rate: float          # first-order precursor release [1/s]
    contact_angle: float        # PbS on CsPbBr3 [rad]
    sulfur: float               # total PbS units per m^3
    cores: float                # cores per m^3
    core_radius: float          # m
    v: float                    # m^3 per PbS unit
    gamma: float                # PbS / solution surface energy [J/m^2]
    c_eq: float                 # monomer solubility over flat PbS [1/m^3]
    diffusivity: float          # monomer [m^2/s]
    strain_energy: float = 0.0  # per unit of coherent deposit [J]
    open_fraction: float = 1.0  # surface sites not blocked by ligands
    ripening: bool = False      # may free particles redissolve?
    sites: str = "adsorbed"     # nucleation-site prefactor, see nucleation.on_core
    duration: float | None = None


def deposit_shape(s, deposit, covered, nuclei):
    """Shape of the PbS on the cores.

    ``deposit`` is the fraction of all sulfur on the cores, ``covered`` the
    fraction of cores with a nucleus and ``nuclei`` the mean number of nuclei per
    core. Returns (outer radius, fraction of a covered core's surface that is
    hidden, radius of curvature).
    """
    if deposit <= 0 or covered <= 0:
        return s.core_radius, 0.0, s.core_radius
    volume = deposit * s.sulfur * s.v / (s.cores * covered)     # per covered core
    outer = (s.core_radius**3 + 3 * volume / (4 * np.pi)) ** (1 / 3)
    f = cnt.flat_factor(s.contact_angle)
    if f < 1e-9:                                                # wetting: a film
        return outer, 1.0, outer
    islands = max(nuclei / covered, 1.0)
    cap = (3 * volume / (islands * 4 * np.pi * f)) ** (1 / 3)
    foot = cap * (np.sin(s.contact_angle) if s.contact_angle < np.pi / 2 else 1.0)
    coverage = min(1.0, islands * foot**2 / (4 * s.core_radius**2))
    curvature = min(cap, outer) * (1 - coverage) + outer * coverage
    return outer, coverage, curvature


def _solubility(s, radius, strain=0.0):
    radius = max(radius, cnt.monomer_radius(s.v))
    kt = cnt.KB * s.temperature
    return s.c_eq * np.exp((2 * s.gamma * s.v / radius + strain) / kt)


def rates(time, y, s):
    precursor, monomer, free, particles, deposit, covered, nuclei = y
    free, particles, deposit, nuclei = (max(x, 0.0) for x in (free, particles, deposit, nuclei))
    covered = min(max(covered, 0.0), 1.0)
    c = max(monomer, 0.0) * s.sulfur
    hom = cnt.homogeneous(c, s.c_eq, s.gamma, s.v, s.diffusivity, s.temperature)
    het = cnt.on_core(c, s.c_eq, s.gamma, s.v, s.diffusivity, s.temperature,
                      s.contact_angle, s.core_radius, s.strain_energy, s.open_fraction, s.sites)
    outer, coverage, curvature = deposit_shape(s, deposit, covered, nuclei)
    new_nuclei = het.rate * (1 - covered * coverage)     # only bare surface nucleates
    born_free = hom.rate * hom.size
    born_core = s.cores * new_nuclei * het.size

    grow_core = (s.cores * covered * 4 * np.pi * s.diffusivity * outer
                 * (c - _solubility(s, curvature, s.strain_energy)))
    if grow_core < 0:
        grow_core *= deposit / (deposit + 1e-9)

    grow_free = 0.0
    number = particles * s.cores
    if number > 0 and free > 0:
        radius = (3 * free * s.sulfur * s.v / (4 * np.pi * number)) ** (1 / 3)
        grow_free = 4 * np.pi * s.diffusivity * radius * number * (c - _solubility(s, radius))
        if grow_free < 0:
            grow_free = grow_free * free / (free + 1e-9) if s.ripening else 0.0

    release = s.supply_rate * max(precursor, 0.0)
    return [
        -release,
        release - (born_free + born_core + grow_core + grow_free) / s.sulfur,
        (born_free + grow_free) / s.sulfur,
        hom.rate / s.cores,
        (born_core + grow_core) / s.sulfur,
        het.rate * (1 - covered),
        new_nuclei,
    ]


def classify(solid, free_fraction, covered, coverage):
    if solid < 0.01:
        return "no solid"
    if free_fraction > 0.5:
        return "separate particles"
    if free_fraction > 0.1:
        return "mixed"
    if covered < 0.9:           # most or many cores stay bare
        return "few cores"
    return "shell" if coverage >= 0.9 else "islands"


def simulate(s):
    """Integrate until the precursor is spent and summarise the outcome."""
    end = s.duration or max(20 / s.supply_rate, 10.0)
    for method in ("LSODA", "Radau"):          # Radau if LSODA gives up
        solution = solve_ivp(
            rates, (0.0, end), [1.0] + [0.0] * 6, args=(s,), method=method,
            rtol=1e-6, atol=[1e-10, 1e-13, 1e-10, 1e-10, 1e-10, 1e-9, 1e-9],
            dense_output=True,
        )
        if solution.success:
            break
    if not solution.success:
        raise RuntimeError(f"integration failed: {solution.message}")
    precursor, monomer, free, particles, deposit, covered, nuclei = solution.y[:, -1]
    free, deposit = max(free, 0.0), max(deposit, 0.0)
    covered = float(min(max(covered, 0.0), 1.0))
    solid = free + deposit
    free_fraction = free / solid if solid > 0 else 0.0
    outer, coverage, _ = deposit_shape(s, deposit, covered, max(nuclei, 0.0))
    per_core = deposit * s.sulfur / s.cores
    peak = max(solution.y[1].max() * s.sulfur, s.c_eq)
    number = max(particles, 0.0) * s.cores
    return {
        "outcome": classify(solid, free_fraction, covered, coverage),
        "free_fraction": float(free_fraction),
        "on_cores": float(deposit),
        # deposit spread evenly over all cores, and as it sits on the nucleated ones
        "thickness_nm": float(1e9 * cnt.thickness_if_all_coats(per_core, s.core_radius, s.v)),
        "local_thickness_nm": float(1e9 * (outer - s.core_radius)),
        "cores_nucleated": float(covered),
        "coverage": float(coverage),
        "nuclei_per_core": float(max(nuclei, 0.0)),
        "free_radius_nm": float(
            1e9 * (3 * free * s.sulfur * s.v / (4 * np.pi * number)) ** (1 / 3)
        ) if number > 0 else 0.0,
        "peak_ln_S": float(np.log(peak / s.c_eq)),
        "balance": float(sum(solution.y[[0, 1, 2, 4], -1])),
        "solution": solution,
    }
