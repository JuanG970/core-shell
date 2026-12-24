"""Static figures. All use the non-interactive Agg backend."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import BoundaryNorm, ListedColormap

from .kinetics import OUTCOMES

ELECTRON, HOLE, OVERLAP = "#0072B2", "#D55E00", "#555555"
CORE, PBS = "#F0E442", "#8C8C8C"
OUTCOME_COLOURS = ["#FFFFFF", "#009E73", "#56B4E9", "#CC79A7", "#E69F00", "#D55E00"]


def save(figure, path):
    figure.savefig(path, dpi=130, bbox_inches="tight")
    plt.close(figure)


def sweep_figure(rows, transitions, path):
    t = [r["t_nm"] for r in rows]
    figure, (left, right) = plt.subplots(1, 2, figsize=(11, 4.2))
    left.plot(t, [r["gap_eV"] for r in rows], "o-", color=OVERLAP, ms=4, lw=1)
    left.set(xlabel="PbS thickness (nm)", ylabel="E_e - E_v,eff (eV)",
             title="Single-particle gap")
    for key, colour, label in (("P_e_shell", ELECTRON, "electron in PbS"),
                               ("P_h_shell", HOLE, "hole in PbS"),
                               ("overlap", OVERLAP, "e-h overlap")):
        right.plot(t, [r[key] for r in rows], "o-", color=colour, ms=4, lw=1, label=label)
    right.axhline(0.5, color="0.7", lw=0.8, ls="--")
    for carrier, colour in (("electron", ELECTRON), ("hole", HOLE)):
        where = transitions[carrier]["0.5"]
        if where is not None:
            right.axvline(where, color=colour, lw=0.8, ls=":")
    right.set(xlabel="PbS thickness (nm)", ylabel="probability", ylim=(0, 1.02),
              title="Localisation (points are solved, lines only join them)")
    right.legend(frameon=False)
    save(figure, path)


def kinetics_map(rows, temperatures, angles, rates, path):
    figure, axes = plt.subplots(1, len(temperatures), figsize=(13, 4.6), sharey=True)
    colours = ListedColormap(OUTCOME_COLOURS)
    norm = BoundaryNorm(np.arange(-0.5, len(OUTCOMES)), colours.N)
    for axis, temperature in zip(np.atleast_1d(axes), temperatures):
        grid = np.full((len(angles), len(rates)), np.nan)
        for row in rows:
            if row["temperature_C"] == temperature:
                grid[angles.index(row["contact_angle_deg"]),
                     rates.index(row["supply_rate_per_s"])] = OUTCOMES.index(row["outcome"])
        image = axis.pcolormesh(np.log10(rates), angles, grid, cmap=colours, norm=norm,
                                shading="nearest", edgecolors="white", linewidth=0.4)
        axis.set(title=f"{temperature} °C", xlabel="log10 supply rate (1/s)")
    np.atleast_1d(axes)[0].set_ylabel("contact angle of PbS on CsPbBr3 (deg)")
    bar = figure.colorbar(image, ax=axes, ticks=range(len(OUTCOMES)), shrink=0.85)
    bar.ax.set_yticklabels(OUTCOMES)
    figure.suptitle("Where the PbS goes (model scenarios, not calibrated)", y=1.02)
    save(figure, path)


def time_course(cases, path):
    figure, axes = plt.subplots(len(cases), 2, figsize=(11, 3.2 * len(cases)), squeeze=False)
    for (label, synthesis, result), (left, right) in zip(cases, axes):
        solution = result["solution"]
        time = np.logspace(-6, np.log10(solution.t[-1]), 600)
        values = solution.sol(time)
        ln_s = np.log(np.maximum(values[1] * synthesis.sulfur, synthesis.c_eq)
                      / synthesis.c_eq)
        left.semilogx(time, ln_s, color=OVERLAP)
        left.set(xlabel="time (s)", ylabel="ln S", title=f"{label}: supersaturation")
        for index, colour, name in ((0, "#999999", "precursor left"),
                                    (4, ELECTRON, "on cores"),
                                    (2, HOLE, "free particles")):
            right.semilogx(time, values[index], color=colour, label=name)
        right.set(xlabel="time (s)", ylabel="fraction of sulfur", ylim=(-0.02, 1.02),
                  title=f"{label}: {result['outcome']}")
        right.legend(frameon=False, fontsize=8)
    figure.tight_layout()
    save(figure, path)


def supply_figure(yields, thickness, lead_limit, targets, path):
    figure, axis = plt.subplots(figsize=(6.4, 4.2))
    axis.plot(yields, thickness, color=ELECTRON, label="63 µL TMS2S, spread over every core")
    axis.plot(yields, lead_limit, color=HOLE, ls="--",
              label="ceiling: all the Pb left after the cores")
    for value, label in targets:
        axis.axhline(value, color="0.6", lw=0.8, ls="--")
        axis.text(yields[-1], value, label, ha="right", va="bottom", fontsize=8)
    axis.set(xlabel="fraction of Cs that ends up in CsPbBr3 cores",
             ylabel="shell thickness if all cores are coated (nm)", ylim=(0, 7),
             title="Sulfur and lead budget (no Pb washed out)")
    axis.legend(frameon=False, loc="upper right", bbox_to_anchor=(1, 0.8))
    save(figure, path)
