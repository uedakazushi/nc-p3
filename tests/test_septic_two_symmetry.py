from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_symmetry import center, kernel, multiply, signs


class SepticSymmetry(unittest.TestCase):
    def test_sign_lifts(self):
        for r in range(4):
            self.assertEqual(len(set(signs(r))), 2**r)
            self.assertEqual(len(kernel(r)), 2**(r+1))

    def test_associative(self):
        for x, y, z in product(kernel(3), repeat=3):
            self.assertEqual(multiply(multiply(x, y), z), multiply(x, multiply(y, z)))

    def test_center(self):
        self.assertEqual([len(center(r)) for r in range(4)], [2, 4, 2, 4])
        g = (0, (1, 1, 1))
        self.assertIn(g, center(3))
        self.assertEqual(multiply(g, g), (1, (0, 0, 0)))


if __name__ == "__main__":
    unittest.main()
