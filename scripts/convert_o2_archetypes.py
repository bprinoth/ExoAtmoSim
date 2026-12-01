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
    names = bulk + list(po["param_species"])
    if len(bulk) != 1 or len(names) != len(set(names)):
        raise ValueError(f"{source}: expected one bulk species and unique species")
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
    omitted = sorted(set(vmr) - set(names))
    x = np.array([vmr.get(n, np.zeros_like(p)) for n in names])
    x[0] += 1 - x.sum(axis=0)
    if np.any(x < 0) or np.any(x > 1 + 1e-12):
        raise ValueError(f"{source}: invalid redistributed VMRs")
    x = np.minimum(x, 1)
    if not np.allclose(x.sum(axis=0), 1, atol=1e-12, rtol=0):
        raise ValueError(f"{source}: invalid redistributed normalization")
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
        ab_name: provenance + f"# Residual including {', '.join(omitted) or 'no omitted species'} assigned to {bulk[0]}\n"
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--model", choices=list("ABCDEFGH"))
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    for path in convert(args.input, args.output, model=args.model, overwrite=args.overwrite):
        print(path)


if __name__ == "__main__":
    main()
