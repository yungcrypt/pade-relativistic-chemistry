"""Regression locks for Emptiness: Buddha's Void v6.0 empirical benchmarks."""

from __future__ import annotations

import csv
import math
import unittest
from pathlib import Path

from pade_relativistic_chem import (
    coulomb_depth,
    law4b_suppression_factor,
    load_master_parameters,
)

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]


class TestV6Benchmarks(unittest.TestCase):
    def test_master_parameters_integrity(self) -> None:
        params = load_master_parameters()
        self.assertEqual(params["manuscript_version"], "6.1")
        self.assertAlmostEqual(params["gravitational_sector"]["water_sector"]["p"], 1.80, places=2)
        self.assertAlmostEqual(params["gravitational_sector"]["water_sector"]["phi0_over_c2"], 1.99e-5, places=7)
        self.assertLessEqual(params["gravitational_sector"]["wind_sector"]["healing_length_kpc_max"], 2.0)
        self.assertAlmostEqual(params["atomic_sector"]["universal_parent_scale"]["Z1"], 189.1, places=1)

    def test_law4b_period7_predictions_locked(self) -> None:
        csv_path = WORKSPACE_ROOT / "data" / "benchmarks" / "cohesive_energy_law4b.csv"
        with csv_path.open("r", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))

        beta = 0.164
        x0 = 0.690

        def basis(row: dict) -> float:
            n = float(row["period"])
            z = float(row["Z"])
            g = int(row["group"])
            s_g = int(row["s_g"])
            x = coulomb_depth(z)
            scalar = ((n / 4.0) ** (-s_g * beta)) * ((1.0 + (x / x0) ** 2) ** (-s_g))
            return scalar * law4b_suppression_factor(z, g)

        train_by_group: dict[int, list[float]] = {}
        for row in rows:
            if row["split"] == "train":
                g = int(row["group"])
                train_by_group.setdefault(g, []).append(
                    math.log(float(row["e_coh_ev"]) / basis(row))
                )
        e0_by_group = {g: math.exp(sum(v) / len(v)) for g, v in train_by_group.items()}

        expected_p7 = {
            "Cn": 0.53,
            "Nh": 0.72,
            "Fl": 0.61,
            "Mc": 0.77,
            "Og": 0.30,
        }
        preds = {}
        for row in rows:
            if row["split"] != "train":
                preds[row["element"]] = e0_by_group[int(row["group"])] * basis(row)

        for elem, expected_ev in expected_p7.items():
            self.assertAlmostEqual(preds[elem], expected_ev, delta=0.015, msg=f"Drift in {elem}")

        # Verify Moscovium cohesive rebound above Flerovium trough
        self.assertGreater(preds["Mc"], preds["Fl"])
        self.assertGreater(preds["Nh"], preds["Fl"])

    def test_atomic_laws_1_to_3_and_sabatier_locked(self) -> None:
        import importlib.util

        script_path = WORKSPACE_ROOT / "experiments" / "05_reproduce_atomic_and_sabatier.py"
        spec = importlib.util.spec_from_file_location("repro_atomic", script_path)
        assert spec is not None and spec.loader is not None
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)

        l1 = mod.audit_law1()
        self.assertAlmostEqual(l1["running_za"]["train_rms_pct"], 1.64, delta=0.02)
        self.assertAlmostEqual(l1["running_za"]["oos_rms_pct"], 2.91, delta=0.05)
        self.assertAlmostEqual(l1["p7_predictions_angstrom"]["RgH"], 1.485, delta=0.005)
        self.assertAlmostEqual(l1["p7_predictions_angstrom"]["CnH"], 1.642, delta=0.005)

        l2 = mod.audit_law2()
        self.assertAlmostEqual(l2["Z0"], 132.0, delta=0.5)
        self.assertAlmostEqual(l2["locked_za2"]["oos_rms_pct"], 3.44, delta=0.05)
        self.assertAlmostEqual(l2["p7_predictions_ev"]["Fl"], 82.5, delta=0.2)

        l3 = mod.audit_law3()
        self.assertAlmostEqual(l3["Z0"], 103.3, delta=0.5)
        self.assertAlmostEqual(l3["signed_za2"]["oos_rms_pct"], 10.33, delta=0.05)
        self.assertAlmostEqual(l3["p7_predictions_au"]["Og"], 57.3, delta=0.2)

        sab = mod.audit_sabatier()
        self.assertAlmostEqual(sab["relativistic_za2"]["rms_ev"], 0.2045, delta=0.001)
        self.assertAlmostEqual(sab["relativistic_za2"]["delta_bic_vs_classical"], 10.33, delta=0.05)
        self.assertAlmostEqual(sab["relativistic_za2"]["au_residual_ev"], -0.039, delta=0.005)

    def test_v43_electron_affinity_boundary_locked(self) -> None:
        import importlib.util

        script_path = WORKSPACE_ROOT / "experiments" / "15_v43_ea_boundary_audit.py"
        spec = importlib.util.spec_from_file_location("repro_ea", script_path)
        assert spec is not None and spec.loader is not None
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)

        res = mod.run_audit()
        g17 = res["group17_halogens_m2_lock"]
        self.assertTrue(g17["error_halved"])
        self.assertAlmostEqual(g17["ts_locked_m2_pred_ev"], 1.892, delta=0.02)
        self.assertTrue(res["group11_coinage_boundary"]["breaks_single_channel_quadratic"])
        self.assertTrue(res["group11_coinage_boundary"]["confirms_6d5_2_7s_inversion"])
        self.assertTrue(res["group18_noble_sign_flip"]["positive_binding_confirmed"])


if __name__ == "__main__":
    unittest.main()
