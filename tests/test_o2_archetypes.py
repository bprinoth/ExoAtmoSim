import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from exoatmosim.atmosphere import Atmosphere
from exoatmosim.config import Config
from exoatmosim.profiles import AbundanceProfile

spec = importlib.util.spec_from_file_location(
    "converter", Path(__file__).resolve().parents[1] / "scripts/convert_o2_archetypes.py")
converter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(converter)


class ArchetypeTests(unittest.TestCase):
    def test_conversion(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for letter in "ABCDEFGH":
                bulk = "He" if letter in "FGH" else ("CO2" if letter == "B" else "O2")
                trace = "O2" if bulk != "O2" else "H2O"
                arch = {
                    "archetype": letter,
                    "profile": {"pressure_bar": [100, 1, 1e-9],
                                "temperature_K": [500, 300, 200],
                                "vmr": {bulk: [.8, .9, .95], trace: [.19, .09, .04],
                                        "S2": [.01, .01, .01]}},
                    "poseidon": {"bulk_species": [bulk], "param_species": [trace],
                                 "P_surf_bar": 100, "P_ref_bar": 100, "R_p_ref_m": 7e6},
                    "planet_mass_kg": 6e24, "equilibrium_temperature_K": 300,
                    "surface_gravity_m_s2": 8,
                    "star": {"radius_Rsun": .2, "mass_Msun": .2, "T_eff_K": 3000,
                             "log_g_cgs": 5, "metallicity_dex": 0},
                    "orbit": {"orbital_period_days": 10, "semimajor_axis_AU": .05},
                }
                (root / f"{letter}_test.json").write_text(json.dumps(arch))
            out = root / "out"
            self.assertEqual(len(converter.convert(root, out)), 24)
            for letter in "ABCDEFGH":
                stem = f"archetype_{letter}"
                folder = out / stem
                config = Config.from_file(folder / (stem + "_config"))
                atmosphere = Atmosphere.from_config(config, config_dir=folder)
                abundances = AbundanceProfile.from_file(
                    folder / config["abundances_file"], bulk_species=config["bulk_species"])
                np.testing.assert_array_equal(atmosphere.pressure_bar, [1e-9, 1, 100])
                np.testing.assert_array_equal(atmosphere.temperature_k, [200, 300, 500])
                np.testing.assert_array_equal(abundances.pressure_bar, atmosphere.pressure_bar)
                np.testing.assert_allclose(sum(abundances.mixing_ratios.values()), 1)
                np.testing.assert_allclose(abundances.mixing_ratios[config["bulk_species"]],
                                           [.95, .9, .8])
                np.testing.assert_array_equal(abundances.mixing_ratios["S2"], [.01, .01, .01])
                trace = "H2O" if config["bulk_species"] == "O2" else "O2"
                np.testing.assert_array_equal(abundances.mixing_ratios[trace], [.04, .09, .19])
                self.assertEqual(set(abundances.mixing_ratios), {config["bulk_species"], trace, "S2"})
            plots = converter.plot_profiles(out)
            self.assertEqual(len(plots), 10)
            self.assertTrue(all(p.read_bytes().startswith(b"\x89PNG\r\n\x1a\n") for p in plots))
            with self.assertRaises(FileExistsError):
                converter.plot_profiles(out)
            self.assertEqual(len(converter.plot_profiles(out, model="E", overwrite=True)), 1)
            with self.assertRaises(FileExistsError):
                converter.convert(root, out)
            self.assertEqual(len(converter.convert(root, out, model="E", overwrite=True)), 3)
            source = root / "A_test.json"
            bad = json.loads(source.read_text())
            bad["profile"]["pressure_bar"] = [100, 100, 1e-9]
            source.write_text(json.dumps(bad))
            with self.assertRaises(ValueError):
                converter.convert(root, root / "invalid", model="A")
