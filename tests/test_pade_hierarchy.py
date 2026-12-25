"""Unit tests for the First-Principles Dirac Padé [0/2] Atomic Scaling Hierarchy,
12-Target Full-Table Superheavy Ionization, Parr-Pearson Hardness (m=1),
Catalysis LOMO/LOSO CV, and Miedema Alloy Boundary Audit.
"""

import json
import math
import unittest
from pathlib import Path

from pade_relativistic_chem.co_arising import atomic_x0_pade, co_arising_response

RESULTS_DIR = Path(__file__).resolve().parents[1] / "results"


class TestPadeAtomicHierarchy(unittest.TestCase):
    def test_pade_02_zero_param_scales(self) -> None:
        x1, z1 = atomic_x0_pade(1.0)
        x2, z2 = atomic_x0_pade(2.0)
        x35, z35 = atomic_x0_pade(3.5)
        x4, z4 = atomic_x0_pade(4.0)
        x6, z6 = atomic_x0_pade(6.0)
        self.assertAlmostEqual(x1, math.sqrt(2.0), places=6)
        self.assertAlmostEqual(z1, 193.8, delta=0.2)
        self.assertAlmostEqual(x2, 1.000, places=6)
        self.assertAlmostEqual(z2, 137.04, delta=0.1)
        self.assertAlmostEqual(z35, 103.6, delta=0.2)
        self.assertAlmostEqual(z4, 96.9, delta=0.2)
        # m = 6 closed-shell aurophilicity lands directly on Gold (Z = 79)
        self.assertAlmostEqual(z6, 79.1, delta=0.2)

    def test_canonical_quadratic_pole_bounds(self) -> None:
        self.assertAlmostEqual(co_arising_response(0.0, 10.0, 1.0, +1), 10.0, places=12)
        self.assertAlmostEqual(co_arising_response(1.0, 10.0, 1.0, +1), 20.0, places=12)
        self.assertAlmostEqual(co_arising_response(1.0, 10.0, 1.0, -1), 5.0, places=12)

    def test_12_target_full_table_ionization_and_mirror_audit(self) -> None:
        p = RESULTS_DIR / "23_zero_param_pade_and_mirror_audit.json"
        self.assertTrue(p.exists(), "Run experiments/23_zero_param_pade_and_mirror_audit.py first")
        data = json.loads(p.read_text(encoding="utf-8"))
        s2 = data["part2_12target_full_table_ionization"]["summary"]
        self.assertLess(s2["all12_signed_dirac_137_rms_pct"], 4.0)
        self.assertGreater(s2["all12_classical_rms_pct"], 14.0)
        self.assertGreater(s2["all12_unsigned_dirac_rms_pct"], 15.0)
        # Pure Dirac p=2 Law 1 beats 2.5% OOS RMS
        self.assertLess(data["part1_strict_zero_param_laws"]["law1_hydrides_m1"]["dirac_zero_param_Z193_8"]["oos_rms_pct"], 2.5)
        # Continuous Pade beats discrete Z=86.5 step by dBIC > +20
        s3 = data["part3_z86_5_mirror_vs_pade"]["joint_law3_all20_head_to_head"]
        self.assertGreater(s3["dirac_pade_zero_param_k6"]["dBIC_vs_Z86_5_step"], 20.0)

    def test_catalysis_cv_and_hardness_miedema_audits(self) -> None:
        p24 = RESULTS_DIR / "24_alloy_and_catalysis_referee_audit.json"
        p25 = RESULTS_DIR / "25_hardness_and_miedema_alloy_audit.json"
        self.assertTrue(p24.exists() and p25.exists())
        d24 = json.loads(p24.read_text(encoding="utf-8"))
        cv = d24["part1_catalysis_cv_bootstrap"]["cv_models"]
        self.assertLess(cv["M3_CN_x_hd"]["loso_cv_rms_ev"], 0.27)
        self.assertLess(cv["M3_CN_x_hd"]["lomo_cv_rms_ev"], 0.29)
        self.assertGreater(d24["part1_catalysis_cv_bootstrap"]["M3_bootstrap_2000"]["frac_B_step_negative"], 0.95)

        d25 = json.loads(p25.read_text(encoding="utf-8"))
        hr = d25["part1_parr_pearson_hardness_m1"]["hardness_3target_rms_pct"]
        self.assertLess(hr["pade_m1_zero_param"], 6.0)
        self.assertGreater(hr["classical"], 12.0)
        al = d25["part2_miedema_conjugate_alloys"]["models"]
        self.assertLess(al["A1_pauling_chi_only"]["dBIC_vs_0"], 0.0)
        self.assertGreater(al["B3_miedema_phi_nws_conjugate"]["dBIC_vs_0"], 10.0)


if __name__ == "__main__":
    unittest.main()
