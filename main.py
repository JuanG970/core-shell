#!/usr/bin/env python
"""
CsPbBr3/PbS Core/Shell Nanoparticle Simulation
===============================================

Solves the radial Schrödinger equation in the effective-mass approximation
for a spherically symmetric CsPbBr3 (core) / PbS (shell) heterostructure.
The PbS shell thickness is varied and the following properties are computed:

  - Electron and hole energy levels
  - Effective bandgap
  - Radial wavefunctions and probability densities
  - Carrier localisation probabilities (core vs shell)

All plots required by the specification are generated automatically.

Usage:
    uv run python main.py
"""

import numpy as np

from core_shell_sim.parameters import (
    R_CORE_NM, SHELL_THICKNESSES_NM, N_POINTS, NUM_STATES,
    nm_to_m, j_to_ev, NM,
)
from core_shell_sim.materials import build_material_profile
from core_shell_sim.hamiltonian import build_hamiltonian
from core_shell_sim.solver import solve_states
from core_shell_sim.probabilities import calculate_probabilities
from core_shell_sim.plotting import plot_results


def main():
    """Run the full simulation over all shell thicknesses."""

    R_core = nm_to_m(R_CORE_NM)

    # Storage for thickness-sweep results
    e_ground_ev = []
    h_ground_ev = []
    bandgaps_ev = []
    P_e_core_all = []
    P_e_shell_all = []

    # Pick three representative indices: thin, mid, thick
    n_thick = len(SHELL_THICKNESSES_NM)
    rep_indices = [0, n_thick // 2, n_thick - 1]
    representative = []

    print(f"Core radius: {R_CORE_NM:.1f} nm")
    print(f"Shell thicknesses: {SHELL_THICKNESSES_NM[0]:.2f} – "
          f"{SHELL_THICKNESSES_NM[-1]:.2f} nm  ({n_thick} points)")
    print(f"Radial grid points: {N_POINTS}")
    print(f"Eigenstates per carrier: {NUM_STATES}")
    print("-" * 60)

    for idx, t_nm in enumerate(SHELL_THICKNESSES_NM):
        t_shell = nm_to_m(t_nm)
        R_total = R_core + t_shell

        # Radial grid — exclude r=0 to avoid singularities
        r_grid = np.linspace(1e-12, R_total, N_POINTS)

        # Build material profiles
        m_e, m_h, E_C, E_V = build_material_profile(r_grid, R_core, t_shell)

        # Construct Hamiltonians
        H_e = build_hamiltonian(r_grid, m_e, E_C)
        H_h = build_hamiltonian(r_grid, m_h, E_V)

        # Solve for eigenstates
        e_energies, e_wfs = solve_states(H_e, r_grid, NUM_STATES)
        h_energies, h_wfs = solve_states(H_h, r_grid, NUM_STATES)

        # Convert to eV
        e_ev = j_to_ev(e_energies)
        h_ev = j_to_ev(h_energies)

        # Effective bandgap: E_e(ground) - E_h(ground)
        gap = e_ev[0] - h_ev[0]

        # Carrier localisation (electron ground state)
        probs_e = calculate_probabilities(r_grid, e_wfs, R_core, t_shell)

        # Store sweep data
        e_ground_ev.append(e_ev[0])
        h_ground_ev.append(h_ev[0])
        bandgaps_ev.append(gap)
        P_e_core_all.append(probs_e["core"][0])
        P_e_shell_all.append(probs_e["shell"][0])

        # Print progress
        print(f"  t = {t_nm:5.2f} nm  |  E_e0 = {e_ev[0]:8.4f} eV  "
              f"|  E_h0 = {h_ev[0]:8.4f} eV  |  gap = {gap:6.4f} eV  "
              f"|  P_core = {probs_e['core'][0]:.3f}  "
              f"|  P_shell = {probs_e['shell'][0]:.3f}")

        # Save representative data for detailed plots
        if idx in rep_indices:
            representative.append({
                "r_nm": r_grid / NM,
                "psi_e": e_wfs[:, 0],
                "psi_h": h_wfs[:, 0],
                "t_nm": t_nm,
                "E_C_ev": j_to_ev(E_C),
                "E_V_ev": j_to_ev(E_V),
                "e_levels_ev": e_ev,
                "h_levels_ev": h_ev,
            })

    print("-" * 60)
    print("Simulation complete. Generating plots...")

    # Assemble results dict
    results = {
        "thicknesses_nm": np.array(SHELL_THICKNESSES_NM),
        "e_ground_ev": np.array(e_ground_ev),
        "h_ground_ev": np.array(h_ground_ev),
        "bandgaps_ev": np.array(bandgaps_ev),
        "P_e_core": np.array(P_e_core_all),
        "P_e_shell": np.array(P_e_shell_all),
        "representative": representative,
        "R_core_nm": R_CORE_NM,
    }

    plot_results(results)


if __name__ == "__main__":
    main()

