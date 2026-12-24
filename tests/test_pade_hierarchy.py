"""Unit tests for the First-Principles Dirac Padé [0/2] Atomic Scaling Hierarchy."""

import math
import unittest

from pade_relativistic_chem.co_arising import atomic_x0_pade, co_arising_response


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


if __name__ == "__main__":
    unittest.main()
