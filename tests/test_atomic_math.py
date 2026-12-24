"""Unit and invariant tests for Atomic Funnel, Hierarchy, Law 4b & Closures (M-02, M-03)."""

from __future__ import annotations

import unittest

from pade_relativistic_chem.atomic import (
    coulomb_depth,
    funnel_curvature,
    funnel_depth,
    funnel_slope,
    law4b_spin_orbit_weight,
    law4b_suppression_factor,
    non_primogenic_band_collapse_check,
    universal_x0,
    universal_z0,
)


class TestAtomicMath(unittest.TestCase):
    def test_universal_hierarchy_matches_v6_table(self) -> None:
        # Section 8.6 locked parent scale Z_1 = 189.1, x_1 = 1.380
        self.assertAlmostEqual(universal_z0(1), 189.1, places=2)
        self.assertAlmostEqual(universal_z0(2), 133.71, places=2)
        self.assertAlmostEqual(universal_z0(3), 109.18, places=2)
        self.assertAlmostEqual(universal_z0(4), 94.55, places=2)
        self.assertAlmostEqual(universal_z0(6), 77.20, places=2)
        self.assertAlmostEqual(universal_x0(4), 0.690, places=3)

        with self.assertRaises(ValueError):
            universal_z0(0)

    def test_actinide_funnel_geometry_monotonic_and_pu_values(self) -> None:
        # Section 8.7: slope & curvature strictly increase across Z = 89..103
        # (falsifying pure curvature scaling for the Pu allotrope spike)
        slopes = [funnel_slope(z) for z in range(89, 104)]
        curvatures = [funnel_curvature(z) for z in range(89, 104)]
        self.assertEqual(slopes, sorted(slopes))
        self.assertEqual(curvatures, sorted(curvatures))

        # Exact Table 8.7 values at Pu (Z = 94)
        self.assertAlmostEqual(funnel_slope(94), 0.653, places=3)
        self.assertAlmostEqual(funnel_curvature(94), 1.703, places=3)
        self.assertLess(funnel_depth(94), 0.0)

        with self.assertRaises(ValueError):
            funnel_depth(172)

    def test_law4b_spin_orbit_gate_and_threshold(self) -> None:
        # Zero-parameter topological gate w_SO(k)
        self.assertEqual(law4b_spin_orbit_weight(12), 0.0)
        self.assertEqual(law4b_spin_orbit_weight(13), 0.5)
        self.assertEqual(law4b_spin_orbit_weight(14), 1.0)
        self.assertEqual(law4b_spin_orbit_weight(15), 0.5)
        self.assertEqual(law4b_spin_orbit_weight(18), 0.0)

        # Lead (Z=82, Group 14) is below x_crit=0.690 -> must have NO quartic penalty
        self.assertLess(coulomb_depth(82), 0.690)
        self.assertEqual(law4b_suppression_factor(82, group=14), 1.0)

        # Flerovium (Z=114, Group 14) is above x_crit=0.690 -> strong suppression (< 0.5)
        self.assertGreater(coulomb_depth(114), 0.690)
        self.assertLess(law4b_suppression_factor(114, group=14), 0.5)

        # Copernicium (Z=112, Group 12) has w_SO=0 -> pure scalar branch
        self.assertEqual(law4b_suppression_factor(112, group=12), 1.0)

    def test_generalized_j_minus_non_primogenic_closures(self) -> None:
        # Primogenic shells (nodes == 0) must NOT trigger metallic band collapse
        check_4f = non_primogenic_band_collapse_check(n=4, l=3, z=63)
        self.assertEqual(check_4f["radial_nodes"], 0)
        self.assertFalse(check_4f["triggers_metallic_band_collapse"])

        check_5g = non_primogenic_band_collapse_check(n=5, l=4, z=133)
        self.assertEqual(check_5g["radial_nodes"], 0)
        self.assertEqual(check_5g["lower_j_capacity"], 8)
        self.assertFalse(check_5g["triggers_metallic_band_collapse"])

        # Non-primogenic shells above Z_0(4)=94.55 MUST trigger metallic band collapse
        for n, l, z, expected_cap in ((5, 3, 95, 6), (7, 1, 114, 2), (7, 2, 160, 4)):
            res = non_primogenic_band_collapse_check(n=n, l=l, z=z)
            self.assertGreaterEqual(res["radial_nodes"], 1)
            self.assertEqual(res["lower_j_capacity"], expected_cap)
            self.assertTrue(res["triggers_metallic_band_collapse"])


if __name__ == "__main__":
    unittest.main()
