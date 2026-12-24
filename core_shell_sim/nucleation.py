"""Classical nucleation theory for PbS in solution and on a spherical CsPbBr3 core.

SI units. ``v`` is the volume of one PbS formula unit (the growth unit), ``c``
a number concentration of those units and ``dmu = kB T ln(c / c_eq)`` the
driving force per unit. Diffusion through the solution limits attachment.
"""

from dataclasses import dataclass

import numpy as np

KB = 1.380649e-23       # J/K


def monomer_radius(v):
    return (3 * v / (4 * np.pi)) ** (1 / 3)


def critical_radius(gamma, v, dmu):
    return 2 * gamma * v / dmu if dmu > 0 else np.inf


def barrier(gamma, v, dmu):
    """Homogeneous barrier 16 pi gamma^3 v^2 / (3 dmu^2) [J]."""
    return 16 * np.pi * gamma**3 * v**2 / (3 * dmu**2) if dmu > 0 else np.inf


def free_energy(r, gamma, v, dmu):
    """Free energy of a spherical nucleus of radius r."""
    return 4 * np.pi * r**2 * gamma - 4 * np.pi * r**3 * dmu / (3 * v)


def flat_factor(theta):
    """Barrier factor of a cap with contact angle theta [rad] on a flat surface."""
    m = np.cos(theta)
    return float((2 + m) * (1 - m) ** 2 / 4)


def curved_factor(theta, x):
    """Fletcher's barrier factor for a cap on a sphere, x = core radius / r*.

    Tends to flat_factor(theta) for a large core and to 1 for a vanishing one.
    For theta = 0 and x < 1 it equals the barrier of a uniform shell,
    1 - 3 x^2 + 2 x^3; for x >= 1 a wetting shell has no barrier.
    """
    if x <= 0:
        return 1.0
    m = np.cos(theta)
    g = np.sqrt(max(1 + x * x - 2 * m * x, 0.0))
    if g < 1e-12:
        return 0.0
    a = (1 - m * x) / g
    h = (x - m) / g
    f = 0.5 * (1 + a**3 + x**3 * (1 - h) ** 2 * (2 + h) + 3 * m * x * x * (h - 1))
    return float(min(max(f, 0.0), 1.0))


@dataclass(frozen=True)
class Nucleation:
    rate: float     # homogeneous: m^-3 s^-1; on a core: s^-1 per core
    size: float     # PbS units in the critical nucleus (at least 1)


NONE = Nucleation(0.0, 1.0)


def _zeldovich(barrier_kt, size):
    return np.sqrt(barrier_kt / (3 * np.pi)) / size


def homogeneous(c, c_eq, gamma, v, diffusivity, temperature):
    """Nucleation of free PbS particles: J = Z (4 pi r* D c) c exp(-dG*/kT)."""
    if c <= c_eq:
        return NONE
    kt = KB * temperature
    dmu = kt * np.log(c / c_eq)
    w = barrier(gamma, v, dmu) / kt
    if w > 500:
        return NONE
    r = critical_radius(gamma, v, dmu)
    size = max(4 * np.pi * r**3 / (3 * v), 1.0)
    z = min(1.0, _zeldovich(w, size))
    attach = 4 * np.pi * max(r, monomer_radius(v)) * diffusivity * c
    return Nucleation(float(z * attach * c * np.exp(-w)), float(size))


def surface_monomers(c, v, gamma, theta, core_radius, temperature, open_fraction=1.0):
    """Monomers adsorbed on one core: the candidate nucleation sites.

    A layer one monomer thick at the solution concentration, enriched by the
    adhesion energy gamma (1 + cos theta) per monomer area (Young-Dupre), and
    never more than the number of surface sites.
    """
    area = 4 * np.pi * core_radius**2
    patch = v ** (2 / 3)
    enrichment = np.exp(gamma * patch * (1 + np.cos(theta)) / (KB * temperature))
    return open_fraction * min(area / patch, area * v ** (1 / 3) * c * enrichment)


def on_core(c, c_eq, gamma, v, diffusivity, temperature, theta, core_radius,
            strain_energy=0.0, open_fraction=1.0, sites="adsorbed"):
    """Nucleation of coherent PbS on one core.

    The driving force is reduced by the elastic energy of the strained deposit
    and the barrier by Fletcher's curved-surface factor. ``sites`` picks the
    prefactor, which classical theory leaves open: "adsorbed" counts the
    monomers held on the surface, "surface" every open surface site.

    A critical cluster below one monomer (wetting surface) means there is
    nothing to nucleate: monomers in excess of the film's own solubility then
    deposit as fast as diffusion brings them.
    """
    if c <= c_eq:
        return NONE
    kt = KB * temperature
    dmu = kt * np.log(c / c_eq) - strain_energy
    if dmu <= 0:
        return NONE
    w_hom = barrier(gamma, v, dmu) / kt
    r = critical_radius(gamma, v, dmu)
    f = curved_factor(theta, core_radius / r)
    if f * w_hom > 500:
        return NONE
    size_hom = max(4 * np.pi * r**3 / (3 * v), 1.0)
    size = max(f * size_hom, 1.0)    # volume factor taken equal to f
    z = min(1.0, _zeldovich(w_hom, size_hom) / np.sqrt(max(f, 1e-6)))
    attach = 4 * np.pi * max(r, monomer_radius(v)) * diffusivity * c
    if sites == "surface":
        centres = open_fraction * 4 * np.pi * core_radius**2 / v ** (2 / 3)
    else:
        centres = surface_monomers(c, v, gamma, theta, core_radius, temperature, open_fraction)
    arrival = 4 * np.pi * diffusivity * core_radius * c
    rate = min(z * attach * centres * np.exp(-f * w_hom), arrival / size)  # supply limit
    barrierless = max(0.0, 1.0 - flat_factor(theta) * size_hom)    # 1 for full wetting
    if barrierless > 0:
        film = c_eq * np.exp((strain_energy + 2 * gamma * v / core_radius) / kt)
        deposit = open_fraction * 4 * np.pi * diffusivity * core_radius * max(c - film, 0.0)
        rate += (deposit - rate) * barrierless
    return Nucleation(float(rate), float(size))


def thickness_if_all_coats(units_per_core, core_radius, v):
    """Uniform shell thickness if every PbS unit ends up spread over every core."""
    return (core_radius**3 + 3 * v * units_per_core / (4 * np.pi)) ** (1 / 3) - core_radius
