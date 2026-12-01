#!/usr/bin/env python3
"""Convert external VIOLA O2 archetype JSONs to standard ExoAtmoSim inputs."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import numpy as np


def prepare(source: Path) -> dict[str, str]:
    arch = json.loads(source.read_text(encoding="utf-8"))
    profile, po = arch["profile"], arch["poseidon"]
    p = np.asarray(profile["pressure_bar"], dtype=float)
    t = np.asarray(profile["temperature_K"], dtype=float)
    if (p.ndim != 1 or p.size < 2 or t.shape != p.shape
            or not np.all(np.isfinite(p)) or not np.all(np.isfinite(t))
            or np.any(p <= 0) or np.any(t <= 0)
            or not (np.all(np.diff(p) > 0) or np.all(np.diff(p) < 0))):
        raise ValueError(f"{source}: invalid pressure/temperature grid")
    order = np.argsort(p)
    p, t = p[order], t[order]
    bulk = list(po["bulk_species"])
    if not bulk or len(bulk) != len(set(bulk)):
        raise ValueError(f"{source}: expected unique bulk species")
    vmr = {}
    for name, values in profile["vmr"].items():
        a = np.asarray(values, dtype=float)
        if a.shape != p.shape or not np.all(np.isfinite(a)) or np.any(a < 0) or np.any(a > 1):
            raise ValueError(f"{source}: invalid VMR for {name}")
        vmr[name] = a[order]
    if not np.allclose(sum(vmr.values()), 1, atol=1e-8, rtol=0):
        raise ValueError(f"{source}: original VMRs do not sum to unity")
    if any(n not in vmr for n in bulk):
        raise ValueError(f"{source}: missing bulk species")
    names = list(vmr)
    x = np.array([vmr[n] for n in names])
    if not np.isclose(p[-1], po["P_surf_bar"], rtol=1e-8, atol=0):
        raise ValueError(f"{source}: pressure grid does not reach surface")
    if not np.isclose(po["P_ref_bar"], po["P_surf_bar"], rtol=1e-8, atol=0):
        raise ValueError(f"{source}: reference pressure is not surface pressure")
    model = arch["archetype"]
    if model not in tuple("ABCDEFGH"):
        raise ValueError(f"{source}: unexpected archetype {model}")
    stem = f"archetype_{model}"
    tp_name, ab_name = stem + "_tp.dat", stem + "_abundances.dat"
    provenance = f"# Source: {source.name}; original condensation-dependent profile\n"
    def rows(matrix):
        return "".join(" ".join(f"{v:.16e}" for v in row) + "\n" for row in matrix)
    star, orbit = arch["star"], arch["orbit"]
    config = {
        "chemistry": "file", "bulk_species": " ".join(bulk),
        "tp_profile": tp_name, "abundances_file": ab_name,
        "Rp": po["R_p_ref_m"] / 7.1492e7,
        "Mp": arch["planet_mass_kg"] / 1.89813e27,
        "Teq": arch["equilibrium_temperature_K"],
        "loggp": np.log10(100 * arch["surface_gravity_m_s2"]),
        "P_ref_bar": po["P_ref_bar"], "p0": po["P_ref_bar"],
        "Rs": star["radius_Rsun"], "Ms": star["mass_Msun"],
        "Teff": star["T_eff_K"], "logg": star["log_g_cgs"],
        "metallicity": star["metallicity_dex"],
        "P": orbit["orbital_period_days"], "a": orbit["semimajor_axis_AU"],
    }
    for key, value in config.items():
        if not isinstance(value, str) and not np.isfinite(value):
            raise ValueError(f"{source}: nonfinite config value {key}")
    return {
        tp_name: provenance + "# Temperature [K], pressure [bar]\n" + rows(np.column_stack((t, p))),
        ab_name: provenance + "# All original species retained without redistribution or renormalisation\n"
        + "# Linear VMR; pressure [bar]\npressure " + " ".join(names) + "\n" + rows(np.column_stack((p, x.T))),
        stem + "_config": provenance + "# Atmospheric config fragment; paths relative to this directory.\n"
        + "# Solid surface required; backend surface support not enabled by this converter.\n"
        + "# Surface pressure [bar]: " + str(po["P_surf_bar"]) + "\n"
        + "# Instrument, transit geometry, stellar rotation and magnitudes must be supplied separately.\n"
        + "".join(f"{k} {v}\n" for k, v in config.items()),
    }


def convert(input_dir: Path, output_dir: Path, *, model=None, overwrite=False):
    root = input_dir / "archetypes" if (input_dir / "archetypes").is_dir() else input_dir
    selected = model or "ABCDEFGH"
    outputs = {}
    for letter in selected:
        sources = sorted(root.glob(f"{letter}_*.json"))
        if len(sources) != 1:
            raise ValueError(f"Expected exactly one JSON for {letter} in {root}")
        files = prepare(sources[0])
        if f"archetype_{letter}_config" not in files:
            raise ValueError(f"Filename and archetype disagree: {sources[0]}")
        outputs.update({output_dir / f"archetype_{letter}" / name: content
                        for name, content in files.items()})
    if not overwrite:
        for path in outputs:
            if path.exists():
                raise FileExistsError(f"{path} exists; use --overwrite")
    for path, content in outputs.items():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content, encoding="utf-8")
    return list(outputs)


def plot_profiles(output_dir: Path, *, model=None, overwrite=False):
    """Read converted tables and plot all positive VMRs without abundance cuts."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    selected = model or "ABCDEFGH"
    profiles = {}
    paths = []
    for letter in selected:
        stem = f"archetype_{letter}"
        folder = output_dir / stem
        t, p = np.loadtxt(folder / (stem + "_tp.dat"), unpack=True)
        with (folder / (stem + "_abundances.dat")).open() as f:
            header = next(line.split() for line in f if line.strip() and not line.startswith("#"))
            data = np.loadtxt(f, ndmin=2)
        if header[0] != "pressure" or data.shape[1] != len(header):
            raise ValueError(f"{stem}: invalid abundance table")
        if not np.array_equal(p, data[:, 0]):
            raise ValueError(f"{stem}: pressure grids differ")
        profiles[letter] = (t, p, dict(zip(header[1:], data[:, 1:].T)))
        paths.append(folder / (stem + "_diagnostics.png"))
    if model is None:
        paths += [output_dir / "tp_profiles.png", output_dir / "abundance_profiles.png"]
    if not overwrite:
        for path in paths:
            if path.exists():
                raise FileExistsError(f"{path} exists; use --overwrite")

    # Fixed species ordering across the full library, even for single-model plots.
    species = set()
    for folder in sorted(output_dir.glob("archetype_?")):
        table = folder / (folder.name + "_abundances.dat")
        if table.is_file():
            with table.open() as f:
                header = next(line.split() for line in f if line.strip() and not line.startswith("#"))
            species.update(header[1:])
    colors = dict(zip(sorted(species), plt.get_cmap("tab20")(np.linspace(0, 1, max(1, len(species))))))
    pmin = min(p.min() for _, p, _ in profiles.values())
    pmax = max(p.max() for _, p, _ in profiles.values())
    positive = [v[v > 0].min() for _, _, x in profiles.values() for v in x.values() if np.any(v > 0)]
    xmin = min(positive) / 2 if positive else 1e-12

    def pressure_axis(ax):
        ax.set_yscale("log")
        ax.set_ylim(pmax, pmin)
        ax.set_ylabel("Pressure [bar]")
        ax.grid(True, which="major", alpha=.25)

    def abundances(ax, p, x):
        for name, v in x.items():
            ax.plot(np.where(v > 0, v, np.nan), p, label=name, color=colors[name])
        ax.set_xscale("log")
        ax.set_xlim(xmin, 1.05)
        ax.set_xlabel("Volume mixing ratio")
        pressure_axis(ax)

    def save(fig, path):
        try:
            fig.savefig(path, dpi=200, bbox_inches="tight")
        finally:
            plt.close(fig)

    for letter, (t, p, x) in profiles.items():
        fig, (left, right) = plt.subplots(1, 2, figsize=(10, 6), layout="constrained")
        left.plot(t, p)
        left.set_xlabel("Temperature [K]")
        pressure_axis(left)
        abundances(right, p, x)
        right.legend(fontsize=8, loc="best")
        fig.suptitle(f"Archetype {letter}")
        save(fig, output_dir / f"archetype_{letter}" / f"archetype_{letter}_diagnostics.png")

    if model is None:
        fig, ax = plt.subplots(figsize=(7, 7), layout="constrained")
        for letter, (t, p, _) in profiles.items():
            ax.plot(t, p, label=f"Archetype {letter}")
        pressure_axis(ax)
        ax.set_xlabel("Temperature [K]")
        ax.legend()
        save(fig, output_dir / "tp_profiles.png")

        fig, axes = plt.subplots(2, 4, figsize=(17, 9), layout="constrained")
        for ax, (letter, (_, p, x)) in zip(axes.flat, profiles.items()):
            abundances(ax, p, x)
            ax.set_title(f"Archetype {letter}")
        handles = [Line2D([0], [0], color=colors[s], label=s) for s in sorted(species)]
        fig.legend(handles=handles, loc="outside lower center", ncol=min(8, len(handles)))
        save(fig, output_dir / "abundance_profiles.png")
    return paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path)
    parser.add_argument("--plot", action="store_true", help="Generate profile diagnostics")
    parser.add_argument("--plot-only", action="store_true", help="Plot existing converted files without reconverting")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--model", choices=list("ABCDEFGH"))
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    if not args.plot_only:
        if args.input is None:
            parser.error("--input is required unless --plot-only is used")
        for path in convert(args.input, args.output, model=args.model, overwrite=args.overwrite):
            print(path)
    if args.plot or args.plot_only:
        for path in plot_profiles(args.output, model=args.model, overwrite=args.overwrite):
            print(path)


if __name__ == "__main__":
    main()
