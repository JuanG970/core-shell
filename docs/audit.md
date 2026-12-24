# Audit of the original code

Baseline: commit `a960c71` (branch `master`), Python 3.8.18, numpy 1.24.4, scipy 1.10.1.
The 21 original tests passed. `main.py` computed two thicknesses (0 and 1 nm) and
printed `nan` for the electron level and the gap at 0 nm.

| # | Finding | Evidence | Effect | Fix |
|---|---------|----------|--------|-----|
| 1 | Matrix end rows gave a zero-slope (Neumann) wall, not psi = 0 | sphere R = 5 nm: got 0.000, 0.125, 0.501 eV; exact 0.125, 0.501, 1.128 eV | every level wrong | finite volume with psi = 0 at the outer face |
| 2 | The 1D operator on r is not the spherical variable-mass operator | no r^2 weighting | wrong interface condition and norm | radial finite volume, BenDaniel-Duke matching |
| 3 | Holes solved as the lowest state of +E_V | code | hole in the wrong material | holes are particles in -E_V |
| 4 | `eigsh(which="SM")` returns eigenvalues nearest zero | t = 5 nm: returned -0.84 eV, lowest of the same matrix -2.34 eV | wrong state | shift-invert below the spectrum |
| 5 | `DELTA_EV` and `F_VB` unused; PbS edges both above CsPbBr3 | at 1 nm: core CB/VB 0 / -2.36 eV, shell 1.70 / -0.71 eV | offsets not those declared | vacuum-referenced edges, offsets derived from them |
| 6 | `Eg_PbS(t) = Eg_bulk + A/t^2` | 23 eV at one layer; singular at 0 | unphysical | removed: confinement comes from the equation |
| 7 | Exterior was one grid point | mesh ended at the outer radius | no barrier or leakage possible | hard wall by default; finite barrier with its own domain |
| 8 | `np.linspace(0, 1, 2, 3)` | two points | no sweep | explicit series: 0, n x 0.297 nm, 6 nm |
| 9 | Test `test_eigenvalues_approximate_analytical` could not fail | it compared joules with `pytest.approx`, whose default absolute tolerance is 1e-12 | bug 1 passed unnoticed | energies in eV, explicit tolerances |
| 10 | README, `parameters.py` and behaviour disagreed (R = 5 vs 2.3 nm) | files | reader misled | one config file, `data/parameters.csv` |
| 11 | Only electron localisation stored; `plt.show()` blocked | `main.py` | no data on disk | CSV, JSON, PNG; headless |

The old tests asserted the old behaviour (bugs 1, 5, 6), so they were replaced.
