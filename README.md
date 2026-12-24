# CsPbBr3/PbS core/shell simulator

A minimal model of a 10 nm CsPbBr3 nanocrystal with a growing PbS shell:

1. electron and hole states against shell thickness (effective mass, radial), and
2. where the sulfur goes (classical nucleation on a curved core, diffusion-limited
   growth): shell, islands, or separate PbS particles.

Nothing is calibrated on core/shell experiments. Read the results as scenarios.

## Run

```bash
uv sync
uv run python main.py                       # sweep + kinetics -> results/
uv run python -m core_shell_sim.cli animate --config configs/thickness_sweep.toml \
    --output results/growth_animation.mp4   # or .gif
uv run pytest
```

Needs Python 3.11 or newer; MP4 output needs ffmpeg with an H.264 encoder.

## Where things are

| path | content |
|---|---|
| `REPORT_24H.md` | findings, in Spanish |
| `STATUS.md` | what was done and what was left out |
| `docs/model.md` | equations and assumptions |
| `docs/interpretation.md` | how to read the electronic results |
| `docs/audit.md` | faults found in the first version |
| `data/parameters.csv` | every number with its source and status |
| `configs/` | inputs of each command |
| `core_shell_sim/` | the code |
| `results/` | generated tables and figures (videos are not committed) |

Units: nm, eV against vacuum, masses in m0 (electronic); SI (kinetics).
