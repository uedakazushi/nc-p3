from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_six_theta import base_curve, branch_example, polarization


class SixTheta(unittest.TestCase):
    def test_example(self):
        small, large = branch_example()
        self.assertEqual((small, large), (6, 24))
        self.assertEqual((1+large//2, 1+small//2), base_curve()[:2])

    def test_dual(self):
        self.assertEqual(base_curve(), (13, 4, 6))

    def test_lattice(self):
        for g in (1, 2, 3, 4):
            self.assertEqual(polarization(g), (4, 4, 4))


if __name__ == "__main__":
    unittest.main()
