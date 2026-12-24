"""Cube-on-cube epitaxy of PbS on CsPbBr3: lattice mismatch and coherent strain."""

import numpy as np


def mismatch(a_film, a_substrate):
    """(a_film - a_substrate) / a_substrate."""
    return (a_film - a_substrate) / a_substrate


def coherent_strain(a_film, a_substrate):
    """In-plane strain of a film forced to the substrate spacing."""
    return (a_substrate - a_film) / a_film


def d_spacing(a, hkl):
    return a / np.sqrt(sum(i * i for i in hkl))


def _stiffness(c11, c12, c44):
    """Full 3x3x3x3 stiffness tensor of a cubic crystal."""
    delta = np.eye(3)
    tensor = (c12 * np.einsum("ij,kl->ijkl", delta, delta)
              + c44 * (np.einsum("ik,jl->ijkl", delta, delta)
                       + np.einsum("il,jk->ijkl", delta, delta)))
    for i in range(3):
        tensor[i, i, i, i] += c11 - c12 - 2 * c44
    return tensor


def biaxial_modulus(c11, c12, c44, normal):
    """M such that a film with face ``normal`` stores M * strain^2 per volume.

    Equal in-plane strain in both directions; the film is free to relax along
    the normal. Units follow the elastic constants.
    """
    n = np.asarray(normal, dtype=float)
    n /= np.linalg.norm(n)
    helper = np.array([1.0, 0, 0]) if abs(n[0]) < 0.9 else np.array([0, 1.0, 0])
    e1 = np.cross(n, helper)
    e1 /= np.linalg.norm(e1)
    rotation = np.array([e1, np.cross(n, e1), n])
    c = np.einsum("ai,bj,ck,dl,ijkl->abcd", rotation, rotation, rotation, rotation,
                  _stiffness(c11, c12, c44), optimize=True)
    in_plane = np.diag([1.0, 1.0, 0.0])
    # Unknown strains e13, e23, e33 chosen so that s13 = s23 = s33 = 0.
    modes = []
    for i in (0, 1, 2):
        mode = np.zeros((3, 3))
        mode[i, 2] = mode[2, i] = 1.0
        modes.append(mode)
    stress = lambda strain: np.einsum("abcd,cd->ab", c, strain)
    system = np.array([[stress(mode)[i, 2] for mode in modes] for i in range(3)])
    free = np.linalg.solve(system, -stress(in_plane)[:, 2])
    strain = in_plane + sum(x * mode for x, mode in zip(free, modes))
    return float(0.5 * np.sum(stress(strain) * strain))
