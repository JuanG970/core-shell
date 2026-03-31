# CsPbBr3/PbS Core/Shell Nanoparticle Simulation

Simulation of a semiconductor core/shell nanoparticle composed of a **CsPbBr3 core** and a **PbS shell**. The program solves the radial Schrödinger equation in the effective-mass approximation using finite differences and sparse-matrix diagonalisation (`scipy.sparse.linalg.eigsh`).

## Features

- Thickness-dependent PbS bandgap model with quantum confinement correction
- Position-dependent effective mass Hamiltonian (3 regions: core, shell, exterior)
- Automatic sweep over user-defined shell thicknesses
- Computes electron/hole energy levels, effective bandgap, and carrier localisation
- Generates publication-quality plots

## Installation

```bash
uv sync
```

## Usage

```bash
uv run python main.py
```

All physical and numerical parameters are defined in `core_shell_sim/parameters.py` and can be easily modified.

## Running Tests

```bash
uv run pytest tests/ -v
```

## Project Structure

```
core_shell_sim/
├── parameters.py      # Editable physical/numerical constants
├── materials.py       # Material profiles and bandgap model
├── hamiltonian.py     # Sparse Hamiltonian construction
├── solver.py          # Eigenstate solver + normalisation
├── probabilities.py   # Core/shell localisation integrals
└── plotting.py        # All required plots
tests/                 # pytest test suite
main.py                # Entry point
docs/                  # Physical interpretation
```

## Parameters

Key parameters (see `core_shell_sim/parameters.py`):

| Parameter                 | Default             | Description                 |
|---------------------------|---------------------|-----------------------------|
| `R_CORE_NM`               | 5.0 nm              | CsPbBr3 core radius         |
| `SHELL_THICKNESSES_NM`    | 0.5–5.0 nm (20 pts) | PbS shell thickness range   |
| `N_POINTS`                | 1500                | Radial mesh resolution      |
| `M_E_CORE` / `M_H_CORE`   | 0.12 / 0.18 m₀      | Effective masses in CsPbBr3 |
| `M_E_SHELL` / `M_H_SHELL` | 0.09 / 0.08 m₀      | Effective masses in PbS     |
| `NUM_STATES`              | 5                   | Eigenstates per carrier     |
