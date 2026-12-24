"""The growth video: one solved state per thickness, held for a moment each.

The variable that advances is thickness, not reaction time.
"""

import shutil
import subprocess

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FFMpegWriter, FuncAnimation, PillowWriter
from matplotlib.patches import Circle

from .alignment import local_alignment
from .plotting import CORE, ELECTRON, HOLE, OVERLAP, PBS


def h264_encoder():
    """Name of an H.264 encoder ffmpeg offers, or None."""
    if not shutil.which("ffmpeg"):
        return None
    listing = subprocess.run(["ffmpeg", "-hide_banner", "-encoders"],
                             capture_output=True, text=True, check=False).stdout
    return next((name for name in ("libx264", "libopenh264") if name in listing), None)


def _density(state):
    """Radial probability per nm at the cell centres."""
    centres = (state.faces[:-1] + state.faces[1:]) / 2
    return centres, state.probability / np.diff(state.faces)


class Frame:
    """One figure, redrawn for each solved thickness."""

    def __init__(self, model, solved):
        self.model = model
        self.solved = solved
        self.rows = [row for row, _, _ in solved]
        self.thickness = [r["t_nm"] for r in self.rows]
        self.limit = model.r_core + max(self.thickness) + 1.8
        self.peak = 1.08 * max(_density(s)[1].max() for _, e, h in solved for s in (e, h))
        self.figure = plt.figure(figsize=(12.8, 7.2), dpi=100)
        self.axes = self.figure.subplot_mosaic("ABC;DEF")
        self.figure.subplots_adjust(left=0.055, right=0.985, top=0.88, bottom=0.08,
                                    wspace=0.27, hspace=0.36)

    def draw(self, index):
        row, electron, hole = self.solved[index]
        model, t = self.model, row["t_nm"]
        outer = model.r_core + t
        axes = self.axes
        for axis in axes.values():
            axis.clear()
        title = ("Control: bare CsPbBr3, no PbS" if t == 0 else
                 f"PbS shell {t:.3f} nm  ({row['layers']:.1f} layers)")
        self.figure.suptitle(
            f"{title}   |   thickness sweep of a model, not reaction time", fontsize=14)

        a = axes["A"]
        if t > 0:
            a.add_patch(Circle((0, 0), outer, color=PBS))
        a.add_patch(Circle((0, 0), model.r_core, color=CORE))
        a.set(xlim=(-self.limit, self.limit), ylim=(-self.limit, self.limit),
              xlabel="nm", title="Cut through the particle")
        a.set_aspect("equal")
        a.text(0, 0, f"CsPbBr3\nR = {model.r_core:.2f} nm", ha="center", va="center")
        a.text(0, -self.limit + 0.6, f"outer radius {outer:.2f} nm", ha="center")
        if t > 0:
            a.text(0, self.limit - 1.4, "PbS", ha="center")

        b = axes["B"]
        b.axvspan(0, model.r_core, color=CORE, alpha=0.25, lw=0)
        if t > 0:
            b.axvspan(model.r_core, outer, color=PBS, alpha=0.3, lw=0)
        for state, colour, label in ((electron, ELECTRON, "electron"), (hole, HOLE, "hole")):
            r, density = _density(state)
            b.plot(r, density, color=colour, label=label)
        b.set(xlim=(0, self.limit), ylim=(0, self.peak), xlabel="distance from centre (nm)",
              ylabel="probability per nm", title="Where each carrier is")
        b.legend(frameon=False, loc="upper left")

        c = axes["C"]
        edges = [0, model.r_core] + ([outer] if t > 0 else [])
        cb = [model.core_cb] + ([model.shell_cb] if t > 0 else [])
        vb = [model.core_vb] + ([model.shell_vb] if t > 0 else [])
        for values in (cb, vb):
            c.stairs(values, edges, color="black", lw=1.5, baseline=None)
        c.axvline(outer, color="black", lw=2)
        for energy, colour, label in ((row["E_e_eV"], ELECTRON, "electron level"),
                                      (row["E_v_eff_eV"], HOLE, "hole level")):
            c.hlines(energy, 0, outer, color=colour, lw=2, label=f"{label} {energy:.2f} eV")
        c.set(xlim=(0, self.limit), ylim=(-6.1, -2.4), xlabel="distance from centre (nm)",
              ylabel="electron energy vs vacuum (eV)", title="Band edges (black) and levels")
        c.legend(frameon=False, loc="lower right", fontsize=8)

        for name, series, title_, ylabel in (
                ("D", (("P_e_shell", ELECTRON, "electron in PbS"),
                       ("P_h_shell", HOLE, "hole in PbS"),
                       ("overlap", OVERLAP, "e-h overlap")), "Localisation", "probability"),
                ("E", (("gap_eV", OVERLAP, "gap"),), "Single-particle gap", "eV")):
            axis = axes[name]
            for key, colour, label in series:
                values = [r[key] for r in self.rows]
                axis.plot(self.thickness, values, "o", color=colour, ms=3.5, label=label)
                axis.plot(t, row[key], "o", color=colour, ms=9, mfc="none")
            axis.axvline(t, color="0.5", lw=1)
            axis.set(xlabel="PbS thickness (nm)", ylabel=ylabel, title=title_)
        axes["D"].set_ylim(-0.02, 1.02)
        axes["D"].axhline(0.5, color="0.8", lw=0.8, ls="--")
        axes["D"].legend(frameon=False, loc="center right", fontsize=8)
        axes["E"].set_ylim(0, 2.6)

        f = axes["F"]
        f.axis("off")
        lines = [
            "Material band offsets:",
            f"  type {local_alignment(model)}",
            f"  dEc {model.delta_ec:+.2f} eV  dEv {model.delta_ev:+.2f} eV",
            "",
            "Where the states sit (> 50 %):",
            f"  {row['state_50']}",
            f"  electron  core {row['P_e_core']:.2f}  PbS {row['P_e_shell']:.2f}",
            f"  hole      core {row['P_h_core']:.2f}  PbS {row['P_h_shell']:.2f}",
            f"  gap {row['gap_eV']:.3f} eV  overlap {row['overlap']:.2f}",
            "",
            "Effective mass, hard outer wall,",
            "no exciton. Not calibrated on",
            "core/shell measurements.",
        ]
        if 0 < t < 0.9:
            lines += ["", "1-3 layers: outside the domain of",
                      "a continuum model. A trend only."]
        f.text(0, 1, "\n".join(lines), va="top", family="monospace", fontsize=10)


def animate(model, solved, output, seconds_per_state=1.4, fps=10):
    """Write an MP4 (H.264) or GIF, chosen by the file extension."""
    frame = Frame(model, solved)
    hold = max(1, round(seconds_per_state * fps))
    if str(output).endswith(".gif"):
        order, writer = range(len(solved)), PillowWriter(fps=fps / hold)
    else:
        encoder = h264_encoder()
        if encoder is None:
            raise RuntimeError("no H.264 encoder in ffmpeg; write a .gif instead")
        order = [i for i in range(len(solved)) for _ in range(hold)]
        writer = FFMpegWriter(fps=fps, codec=encoder, bitrate=2500,
                              extra_args=["-pix_fmt", "yuv420p"])
    FuncAnimation(frame.figure, frame.draw, frames=list(order), repeat=False).save(
        output, writer=writer, dpi=100)
    plt.close(frame.figure)


def key_frames(model, solved, indices, folder):
    """Save the chosen states as PNG and return the paths."""
    frame = Frame(model, solved)
    paths = []
    for index in indices:
        frame.draw(index)
        path = folder / f"frame_t{frame.thickness[index]:.3f}nm.png"
        frame.figure.savefig(path, dpi=100)
        paths.append(path)
    plt.close(frame.figure)
    return paths
