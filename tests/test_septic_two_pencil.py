from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_pencil import dual_kernel, example, pencil_indices


class TwoPencil(unittest.TestCase):
    def test_nodes(self):
        f, points = example()
        v = sp.Symbol("v")
        self.assertEqual(sp.factor(f/(v*v-1)**2-(v*v-sp.Rational(121, 144))), 0)
        x, y = points[0]
        self.assertEqual(points[1], (sp.Rational(1, x), -sp.Rational(y, x*x)))

    def test_fixed_component(self):
        self.assertEqual(pencil_indices(), [(0, 1)])

    def test_dual(self):
        kernel, image = dual_kernel()
        self.assertEqual(kernel, image)
        self.assertEqual(len(kernel), 4)


if __name__ == "__main__":
    unittest.main()
