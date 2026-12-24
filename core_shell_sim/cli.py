"""Command line: sweep, animate, kinetics.

    uv run python -m core_shell_sim.cli sweep    --config configs/thickness_sweep.toml
    uv run python -m core_shell_sim.cli animate  --config configs/thickness_sweep.toml \
        --output results/growth_animation.mp4
    uv run python -m core_shell_sim.cli kinetics --config configs/kinetics.toml
"""

import argparse
import csv
import json
import platform
import subprocess
import time
from dataclasses import replace
from pathlib import Path

import matplotlib
import numpy as np
import scipy
from scipy.optimize import brentq

from . import animation, epitaxy, kinetics, nucleation, plotting
from .parameters import A_CSPBBR3, A_PBS, KB_EV, MONOLAYER, Model, load_config
from .sweep import solve_thickness, thickness_series

AVOGADRO = 6.02214076e23
JOULE_PER_EV = 1.602176634e-19


def write_csv(path, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2) + "\n")


def record_run(outdir, command, config, outputs, seconds):
    """Add this command to results/run_manifest.json."""
    git = lambda *a: subprocess.run(["git", *a], capture_output=True, text=True,
                                    check=False).stdout.strip()
    path = outdir / "run_manifest.json"
    manifest = json.loads(path.read_text()) if path.exists() else {}
    manifest[command] = {
        "date": time.strftime("%Y-%m-%d %H:%M:%S"),
        "commit": git("rev-parse", "HEAD"),
        "uncommitted_code_changes": bool(git("status", "--porcelain", "--untracked-files=no",
                                             "--", ".", ":(exclude)results")),
        "versions": {"python": platform.python_version(), "numpy": np.__version__,
                     "scipy": scipy.__version__, "matplotlib": matplotlib.__version__},
        "seconds": round(seconds, 1),
        "config": config,
        "outputs": sorted(str(p) for p in outputs),
    }
    write_json(path, manifest)


# --------------------------------------------------------------------- electronic

def model_from(config):
    values = dict(config["model"])
    edge = values.pop("cube_edge_nm")
    return Model(r_core=float((3 * edge**3 / (4 * np.pi)) ** (1 / 3)), **values)


def thicknesses_from(config):
    return thickness_series(config["sweep"]["layers"], config["sweep"]["extra_nm"])


def solve_series(model, config):
    sweep = config["sweep"]
    return [solve_thickness(model, t, sweep["mesh_nm"], sweep["thresholds"])
            for t in thicknesses_from(config)]


def crossing(model, key, threshold, thickest=6.0, h=0.02):
    """Thickness at which ``key`` rises through ``threshold``, or None."""
    excess = lambda t: solve_thickness(model, t, h)[0][key] - threshold
    if excess(thickest) < 0:
        return None
    if excess(1e-3) > 0:
        return 0.0
    return float(brentq(excess, 1e-3, thickest, xtol=1e-4))


def convergence_table(model, thresholds_at=(0.0, MONOLAYER, 3 * MONOLAYER, 10 * MONOLAYER, 6.0)):
    """Change of the results when the mesh is refined, and with a longer outer domain."""
    keys = ("E_e_eV", "E_v_eff_eV", "P_e_shell", "P_h_shell")
    rows = []
    for t in thresholds_at:
        runs = {h: solve_thickness(model, t, h)[0] for h in (0.04, 0.02, 0.01)}
        for coarse, fine in ((0.04, 0.02), (0.02, 0.01)):
            change = {k: abs(runs[coarse][k] - runs[fine][k]) for k in keys}
            rows.append({"check": f"mesh {coarse} -> {fine} nm", "t_nm": t,
                         "max_dE_meV": 1000 * max(change["E_e_eV"], change["E_v_eff_eV"]),
                         "max_dP": max(change["P_e_shell"], change["P_h_shell"])})
        walled = replace(model, barrier=3.0)
        runs = {h: solve_thickness(walled, t, h)[0] for h in (0.02, 0.01)}
        change = {k: abs(runs[0.02][k] - runs[0.01][k]) for k in keys}
        rows.append({"check": "mesh 0.02 -> 0.01 nm (3 eV wall)", "t_nm": t,
                     "max_dE_meV": 1000 * max(change["E_e_eV"], change["E_v_eff_eV"]),
                     "max_dP": max(change["P_e_shell"], change["P_h_shell"])})
        short = solve_thickness(walled, t)[0]
        long = solve_thickness(replace(walled, barrier_width=3.6), t)[0]
        change = {k: abs(short[k] - long[k]) for k in keys}
        rows.append({"check": "outer domain 1.8 -> 3.6 nm (3 eV wall)", "t_nm": t,
                     "max_dE_meV": 1000 * max(change["E_e_eV"], change["E_v_eff_eV"]),
                     "max_dP": max(change["P_e_shell"], change["P_h_shell"])})
    return rows


def electronic_variants(model):
    """The base model and the choices its results depend on."""
    return [
        ("base", model),
        ("constant masses", replace(model, two_band=False)),
        ("3 eV ligand wall instead of hard wall", replace(model, barrier=3.0)),
        ("core valence band -5.4 eV", replace(model, core_vb=-5.4)),
        ("core valence band -5.8 eV", replace(model, core_vb=-5.8)),
        ("core valence band -6.0 eV", replace(model, core_vb=-6.0)),
        ("core radius 5 nm (10 nm sphere)", replace(model, r_core=5.0)),
    ]


def electronic_sensitivity(model):
    rows = []
    for name, variant in electronic_variants(model):
        bare = solve_thickness(variant, 0.0)[0]
        thick = solve_thickness(variant, 6.0)[0]
        rows.append({
            "variant": name,
            "electron_in_shell_from_nm": crossing(variant, "P_e_shell", 0.5),
            "hole_in_shell_from_nm": crossing(variant, "P_h_shell", 0.5),
            "gap_bare_eV": bare["gap_eV"],
            "gap_6nm_eV": thick["gap_eV"],
        })
    return rows


def run_sweep(config, outdir):
    model = model_from(config)
    solved = solve_series(model, config)
    rows = [row for row, _, _ in solved]
    thresholds = config["sweep"]["thresholds"]
    transitions = {
        carrier: {str(x): crossing(model, key, x) for x in thresholds}
        for carrier, key in (("electron", "P_e_shell"), ("hole", "P_h_shell"))
    }
    write_csv(outdir / "sweep.csv", rows)
    write_json(outdir / "transitions.json", transitions)
    write_csv(outdir / "convergence.csv", convergence_table(model))
    write_csv(outdir / "sensitivity_electronic.csv", electronic_sensitivity(model))
    plotting.sweep_figure(rows, transitions, outdir / "sweep.png")
    return [outdir / name for name in ("sweep.csv", "transitions.json", "convergence.csv",
                                       "sensitivity_electronic.csv", "sweep.png")]


# --------------------------------------------------------------------- video

def probe_video(path):
    """What ffprobe reports about a video, to prove it opens."""
    result = subprocess.run(
        ["ffprobe", "-v", "error", "-count_frames", "-select_streams", "v:0",
         "-show_entries", "stream=codec_name,width,height,nb_read_frames:format=duration",
         "-of", "json", str(path)], capture_output=True, text=True, check=True)
    data = json.loads(result.stdout)
    stream = data["streams"][0]
    return {"file": path.name, "codec": stream["codec_name"], "width": stream["width"],
            "height": stream["height"], "frames": int(stream["nb_read_frames"]),
            "seconds": float(data["format"]["duration"]),
            "bytes": path.stat().st_size}


def run_animate(config, output):
    model = model_from(config)
    solved = solve_series(model, config)
    rows = [row for row, _, _ in solved]
    output.parent.mkdir(parents=True, exist_ok=True)
    settings = config["animation"]
    animation.animate(model, solved, output, settings["seconds_per_state"], settings["fps"])
    write_csv(output.parent / "frames.csv", rows)
    write_json(output.parent / "frames.json", rows)
    folder = output.parent / "frames"
    folder.mkdir(exist_ok=True)
    wanted = [0, 1, 2, 3, 4, len(solved) - 1]
    paths = animation.key_frames(model, solved, wanted, folder)
    check = output.parent / f"video_check_{output.suffix[1:]}.json"
    write_json(check, probe_video(output))
    return [output, check, output.parent / "frames.csv", output.parent / "frames.json", *paths]


# --------------------------------------------------------------------- kinetics

def synthesis_from(config):
    """Everything about a synthesis that does not change across the maps (SI)."""
    recipe, physics = config["synthesis"], config["physics"]
    v = (A_PBS * 1e-9) ** 3 / 4
    volume = recipe["final_volume_mL"] * 1e-6
    sulfur_mol = recipe["tms2s_uL"] * 1e-3 * 0.846 / 178.44       # density, molar mass
    cs_mol = 2 * recipe["cs2co3_g"] / 325.82 * recipe["cs_oleate_mL"] / recipe["stock_mL"]
    units_per_cube = 1000 / (A_CSPBBR3**3)                        # 10 nm cube
    cores = recipe["core_yield"] * cs_mol * AVOGADRO / units_per_cube / volume
    c11, c12, c44 = (x * 1e9 for x in physics["elastic_PbS_GPa"])
    strain = (epitaxy.biaxial_modulus(c11, c12, c44, (1, 0, 0))
              * epitaxy.coherent_strain(A_PBS, A_CSPBBR3) ** 2 * v)
    return {
        "sulfur": sulfur_mol * AVOGADRO / volume,
        "cores": cores,
        "core_radius": Model().r_core * 1e-9,
        "v": v,
        "gamma": physics["surface_energy_J_m2"],
        "c_eq": physics["solubility_mol_L"] * 1000 * AVOGADRO,
        "strain_energy": strain,
        "open_fraction": physics["open_site_fraction"],
    }


def lead_budget(recipe):
    """Moles of TMS2S sulfur, PbBr2 lead and Cs in the recipe."""
    sulfur = recipe["tms2s_uL"] * 1e-3 * 0.846 / 178.44
    lead = recipe["pbbr2_g"] / 367.01
    cs = 2 * recipe["cs2co3_g"] / 325.82 * recipe["cs_oleate_mL"] / recipe["stock_mL"]
    return sulfur, lead, cs


def diffusivity(physics, temperature):
    """Stokes-Einstein in 1-octadecene."""
    viscosity = physics["viscosity_A_mPas"] * np.exp(physics["viscosity_B_K"] / temperature) * 1e-3
    return nucleation.KB * temperature / (6 * np.pi * viscosity * physics["monomer_radius_nm"] * 1e-9)


def one_case(base, physics, temperature_c, angle, rate, **extra):
    temperature = temperature_c + 273.15
    values = dict(base, temperature=temperature, supply_rate=rate,
                  contact_angle=float(np.radians(angle)),
                  diffusivity=diffusivity(physics, temperature))
    values.update(extra)
    synthesis = kinetics.Synthesis(**values)
    return synthesis, kinetics.simulate(synthesis)


def table_row(temperature, angle, rate, result):
    keep = ("outcome", "free_fraction", "thickness_nm", "local_thickness_nm",
            "cores_nucleated", "coverage", "nuclei_per_core", "free_radius_nm",
            "peak_ln_S", "balance")
    return {"temperature_C": temperature, "contact_angle_deg": angle,
            "supply_rate_per_s": rate, **{k: result[k] for k in keep}}


def kinetic_sensitivity(config, base):
    physics, settings = config["physics"], config["sensitivity"]
    recipe = config["synthesis"]
    low_yield = synthesis_from({**config, "synthesis": {**recipe, "core_yield": 0.3}})
    temperature = settings["temperature_C"]
    d = diffusivity(physics, temperature + 273.15)
    variants = [
        ("base", {}),
        ("surface energy 0.10 J/m2", {"gamma": 0.10}),
        ("surface energy 0.25 J/m2", {"gamma": 0.25}),
        ("solubility / 100", {"c_eq": base["c_eq"] / 100}),
        ("solubility x 100", {"c_eq": base["c_eq"] * 100}),
        ("core yield 30 %", {"cores": low_yield["cores"]}),
        ("10 % of surface sites open", {"open_fraction": 0.1}),
        ("no coherent strain penalty", {"strain_energy": 0.0}),
        ("diffusivity x 10", {"diffusivity": 10 * d}),
        ("free particles may redissolve", {"ripening": True}),
        ("every surface site can host a nucleus", {"sites": "surface"}),
    ]
    rows = []
    for name, change in variants:
        for angle in settings["contact_angles_deg"]:
            row = {"variant": name, "contact_angle_deg": angle}
            for rate in settings["supply_rates_per_s"]:
                result = one_case(base, physics, temperature, angle, rate, **change)[1]
                row[f"rate {rate:g}/s"] = result["outcome"]
            rows.append(row)
    return rows


def structure_table(config):
    c11, c12, c44 = config["physics"]["elastic_PbS_GPa"]
    v = (A_PBS * 1e-9) ** 3 / 4
    strain = epitaxy.coherent_strain(A_PBS, A_CSPBBR3)
    rows = []
    for face, reflection in (((1, 0, 0), (2, 0, 0)), ((1, 1, 0), (2, 2, 0)),
                             ((1, 1, 1), (1, 1, 1))):
        modulus = epitaxy.biaxial_modulus(c11, c12, c44, face)          # GPa
        rows.append({
            "face": "(" + "".join(map(str, face)) + ")",
            "mismatch_percent": 100 * epitaxy.mismatch(A_PBS, A_CSPBBR3),
            "biaxial_modulus_GPa": modulus,
            "strain_energy_meV_per_PbS": 1000 * modulus * 1e9 * strain**2 * v / JOULE_PER_EV,
            "reflection": "".join(map(str, reflection)),
            "d_PbS_nm": epitaxy.d_spacing(A_PBS, reflection),
            "d_CsPbBr3_nm": epitaxy.d_spacing(A_CSPBBR3, reflection),
        })
    return rows


def run_kinetics(config, electronic_config, outdir):
    base = synthesis_from(config)
    physics, grid = config["physics"], config["map"]
    temperatures = grid["temperatures_C"]
    angles, rates = grid["contact_angles_deg"], grid["supply_rates_per_s"]
    rows = [table_row(T, angle, rate, one_case(base, physics, T, angle, rate)[1])
            for T in temperatures for angle in angles for rate in rates]
    write_csv(outdir / "kinetics_map.csv", rows)
    plotting.kinetics_map(rows, temperatures, angles, rates, outdir / "kinetics_map.png")
    write_csv(outdir / "kinetics_sensitivity.csv", kinetic_sensitivity(config, base))
    write_csv(outdir / "epitaxy.csv", structure_table(config))

    cases = []
    for label, angle, rate in (("wetting, 0 deg", 0, 0.01), ("45 deg, slow", 45, 0.001),
                               ("45 deg, fast", 45, 100.0), ("135 deg", 135, 0.01)):
        synthesis, result = one_case(base, physics, 120, angle, rate)
        cases.append((f"{label} ({rate:g}/s)", synthesis, result))
    plotting.time_course(cases, outdir / "kinetics_time_course.png")

    radius, v = base["core_radius"], base["v"]
    recipe = config["synthesis"]
    sulfur, lead, cs = lead_budget(recipe)
    per_core = base["sulfur"] / base["cores"] * recipe["core_yield"]   # at 100 % yield
    units_per_mol = per_core / sulfur                                  # per core, at 100 % yield
    coat = lambda mol, y: 1e9 * nucleation.thickness_if_all_coats(mol * units_per_mol / y, radius, v)
    yields = np.linspace(0.1, 1.0, 46)
    plotting.supply_figure(
        yields, [coat(sulfur, y) for y in yields], [coat(lead - cs * y, y) for y in yields],
        [(MONOLAYER, "1 layer"), (10 * MONOLAYER, "10 layers"), (6.0, "6 nm")],
        outdir / "sulfur_budget.png")

    # Sulfur needed for 6 nm, and the electronic state at the recipe's thickness.
    # Fewer cores than the upper bound means a thicker shell from the same sulfur.
    units_6nm = 4 * np.pi * ((radius + 6e-9) ** 3 - radius**3) / (3 * v)
    reachable = 1e9 * nucleation.thickness_if_all_coats(base["sulfur"] / base["cores"], radius, v)
    needed = units_6nm / (base["sulfur"] / base["cores"])
    states = []
    for name, variant in electronic_variants(model_from(electronic_config)):
        row = solve_thickness(variant, reachable)[0]
        states.append({"variant": name, **{k: row[k] for k in (
            "state_50", "P_e_shell", "P_h_shell", "gap_eV", "overlap")}})
    summary = {
        "cores_per_m3": base["cores"],
        "PbS_units_per_m3": base["sulfur"],
        "PbS_units_per_core": base["sulfur"] / base["cores"],
        "thickness_at_full_core_yield_nm": reachable,
        "layers_at_full_core_yield": reachable / MONOLAYER,
        "sulfur_factor_needed_for_6nm": needed,
        "S_mmol": 1000 * sulfur,
        "residual_Pb_mmol_after_cores": 1000 * (lead - cs * recipe["core_yield"]),
        "thickness_if_all_residual_Pb_reacts_nm": coat(lead - cs * recipe["core_yield"],
                                                       recipe["core_yield"]),
        "Pb_needed_for_6nm_over_residual": needed * sulfur / (lead - cs * recipe["core_yield"]),
        "strain_energy_meV_per_PbS": 1000 * base["strain_energy"] / JOULE_PER_EV,
        "kT_room_meV": 1000 * KB_EV * 298.15,
        "state_at_that_thickness_by_variant": states,
    }
    write_json(outdir / "kinetics_summary.json", summary)
    return [outdir / name for name in (
        "kinetics_map.csv", "kinetics_map.png", "kinetics_sensitivity.csv", "epitaxy.csv",
        "kinetics_time_course.png", "sulfur_budget.png", "kinetics_summary.json")]


def main(argv=None):
    parser = argparse.ArgumentParser(prog="core_shell_sim", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    for name, config in (("sweep", "configs/thickness_sweep.toml"),
                         ("animate", "configs/thickness_sweep.toml"),
                         ("kinetics", "configs/kinetics.toml")):
        command = commands.add_parser(name)
        command.add_argument("--config", default=config, type=Path)
        if name == "animate":
            command.add_argument("--output", default="results/growth_animation.mp4", type=Path)
        else:
            command.add_argument("--outdir", default="results", type=Path)
        if name == "kinetics":
            command.add_argument("--electronic-config", type=Path,
                                 default="configs/thickness_sweep.toml")
    args = parser.parse_args(argv)
    config = load_config(args.config)
    started = time.time()
    outdir = args.output.parent if args.command == "animate" else args.outdir
    outdir.mkdir(parents=True, exist_ok=True)
    if args.command == "sweep":
        outputs = run_sweep(config, outdir)
    elif args.command == "animate":
        outputs = run_animate(config, args.output)
    else:
        outputs = run_kinetics(config, load_config(args.electronic_config), outdir)
    key = args.command if args.command != "animate" else f"animate {args.output.suffix[1:]}"
    record_run(outdir, key, config, outputs, time.time() - started)
    for path in outputs:
        print(path)


if __name__ == "__main__":
    main()
