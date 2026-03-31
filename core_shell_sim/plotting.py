"""
Plotting routines for the CsPbBr3/PbS core/shell simulation.

Generates all required figures:
1. Ground-state electron energy vs shell thickness
2. Ground-state hole energy vs shell thickness
3. Effective bandgap vs shell thickness
4. Electron probability in the shell vs shell thickness
5. Electron probability in the core vs shell thickness
6. Radial probability density |ψ(r)|² for representative thicknesses
7. Radial band profile with energy levels
"""

import numpy as np
import matplotlib.pyplot as plt

from .parameters import j_to_ev, NM


def plot_energy_vs_thickness(thicknesses_nm, electron_energies_ev,
                             hole_energies_ev):
    """Plots 1 & 2: ground-state electron and hole energy vs shell thickness."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    axes[0].plot(thicknesses_nm, electron_energies_ev, "o-", color="tab:blue")
    axes[0].set_xlabel("PbS shell thickness (nm)")
    axes[0].set_ylabel("Ground-state electron energy (eV)")
    axes[0].set_title("Electron ground-state energy vs shell thickness")
    axes[0].grid(True, alpha=0.3)

    axes[1].plot(thicknesses_nm, hole_energies_ev, "s-", color="tab:red")
    axes[1].set_xlabel("PbS shell thickness (nm)")
    axes[1].set_ylabel("Ground-state hole energy (eV)")
    axes[1].set_title("Hole ground-state energy vs shell thickness")
    axes[1].grid(True, alpha=0.3)

    fig.tight_layout()
    return fig


def plot_bandgap_vs_thickness(thicknesses_nm, bandgaps_ev):
    """Plot 3: effective bandgap vs shell thickness."""
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.plot(thicknesses_nm, bandgaps_ev, "D-", color="tab:green")
    ax.set_xlabel("PbS shell thickness (nm)")
    ax.set_ylabel("Effective bandgap (eV)")
    ax.set_title("Effective bandgap vs shell thickness")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    return fig


def plot_probability_vs_thickness(thicknesses_nm, P_core, P_shell):
    """Plots 4 & 5: electron probability in core and shell vs thickness."""
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.plot(thicknesses_nm, P_shell, "o-", label="P(shell)", color="tab:orange")
    ax.plot(thicknesses_nm, P_core, "s-", label="P(core)", color="tab:blue")
    ax.set_xlabel("PbS shell thickness (nm)")
    ax.set_ylabel("Electron ground-state probability")
    ax.set_title("Carrier localisation vs shell thickness")
    ax.legend()
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    return fig


def plot_radial_density(r_grids_nm, wavefunctions_list, thicknesses_nm,
                        R_core_nm, carrier_label="electron"):
    """
    Plot 6: radial probability density |ψ(r)|² for representative thicknesses.

    Parameters
    ----------
    r_grids_nm : list of ndarray
        Radial grids in nm (one per thickness).
    wavefunctions_list : list of ndarray
        Ground-state wavefunctions (one per thickness).
    thicknesses_nm : list/array of float
        Shell thicknesses (nm) corresponding to each entry.
    R_core_nm : float
        Core radius in nm (for vertical line annotation).
    carrier_label : str
        'electron' or 'hole' — used in title.
    """
    fig, ax = plt.subplots(figsize=(7, 5))
    for r_nm, psi, t in zip(r_grids_nm, wavefunctions_list, thicknesses_nm):
        psi2 = psi ** 2
        ax.plot(r_nm, psi2, label=f"t = {t:.1f} nm")

    ax.axvline(R_core_nm, color="gray", linestyle="--", alpha=0.7,
               label="Core boundary")
    ax.set_xlabel("r (nm)")
    ax.set_ylabel("|ψ(r)|²")
    ax.set_title(f"Radial probability density — {carrier_label}")
    ax.legend()
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    return fig


def plot_band_profile(r_nm, E_C_ev, E_V_ev, e_levels_ev, h_levels_ev,
                      R_core_nm, t_shell_nm):
    """
    Plot 7: radial band profile E_C(r), E_V(r) with energy levels.

    Parameters
    ----------
    r_nm : ndarray
        Radial grid in nm.
    E_C_ev, E_V_ev : ndarray
        Conduction / valence band profiles in eV.
    e_levels_ev, h_levels_ev : ndarray
        Electron / hole energy levels in eV.
    R_core_nm : float
        Core radius in nm.
    t_shell_nm : float
        Shell thickness in nm.
    """
    R_total_nm = R_core_nm + t_shell_nm
    fig, ax = plt.subplots(figsize=(8, 5))

    ax.plot(r_nm, E_C_ev, "b-", linewidth=2, label="E_C(r)")
    ax.plot(r_nm, E_V_ev, "r-", linewidth=2, label="E_V(r)")

    for i, e in enumerate(e_levels_ev):
        ax.axhline(e, color="blue", linestyle="--", alpha=0.5,
                   label=f"e{i}" if i < 3 else None)
    for i, h in enumerate(h_levels_ev):
        ax.axhline(h, color="red", linestyle="--", alpha=0.5,
                   label=f"h{i}" if i < 3 else None)

    ax.axvline(R_core_nm, color="gray", linestyle=":", alpha=0.6)
    ax.axvline(R_total_nm, color="gray", linestyle=":", alpha=0.6)

    ax.set_xlim(0, R_total_nm * 1.3)
    ax.set_xlabel("r (nm)")
    ax.set_ylabel("Energy (eV)")
    ax.set_title(f"Band profile — t_shell = {t_shell_nm:.1f} nm")
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    return fig


def plot_results(results):
    """
    Generate all required plots from accumulated simulation results.

    Parameters
    ----------
    results : dict with keys:
        'thicknesses_nm'    : array of shell thicknesses
        'e_ground_ev'       : ground-state electron energy per thickness (eV)
        'h_ground_ev'       : ground-state hole energy per thickness (eV)
        'bandgaps_ev'       : effective bandgap per thickness (eV)
        'P_e_core'          : electron ground-state P(core) per thickness
        'P_e_shell'         : electron ground-state P(shell) per thickness
        'representative'    : list of dicts for representative thicknesses,
                              each with 'r_nm', 'psi_e', 'psi_h',
                              't_nm', 'E_C_ev', 'E_V_ev',
                              'e_levels_ev', 'h_levels_ev'
        'R_core_nm'         : core radius in nm

    Returns
    -------
    figs : list of matplotlib.figure.Figure
    """
    figs = []

    # Plots 1 & 2
    figs.append(plot_energy_vs_thickness(
        results["thicknesses_nm"],
        results["e_ground_ev"],
        results["h_ground_ev"],
    ))

    # Plot 3
    figs.append(plot_bandgap_vs_thickness(
        results["thicknesses_nm"],
        results["bandgaps_ev"],
    ))

    # Plots 4 & 5
    figs.append(plot_probability_vs_thickness(
        results["thicknesses_nm"],
        results["P_e_core"],
        results["P_e_shell"],
    ))

    # Plot 6 — radial density for representative thicknesses
    rep = results["representative"]
    figs.append(plot_radial_density(
        [r["r_nm"] for r in rep],
        [r["psi_e"] for r in rep],
        [r["t_nm"] for r in rep],
        results["R_core_nm"],
        carrier_label="electron",
    ))
    figs.append(plot_radial_density(
        [r["r_nm"] for r in rep],
        [r["psi_h"] for r in rep],
        [r["t_nm"] for r in rep],
        results["R_core_nm"],
        carrier_label="hole",
    ))

    # Plot 7 — band profile for the intermediate representative thickness
    mid = rep[len(rep) // 2]
    figs.append(plot_band_profile(
        mid["r_nm"], mid["E_C_ev"], mid["E_V_ev"],
        mid["e_levels_ev"], mid["h_levels_ev"],
        results["R_core_nm"], mid["t_nm"],
    ))

    plt.show()
    return figs
