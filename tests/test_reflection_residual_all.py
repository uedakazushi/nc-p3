import sys
from pathlib import Path
import unittest
from sympy import cancel, Poly, symbols

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_residual_all import bad, branch, cross, d, fixed_differences, predicted


class FixedDifference(unittest.TestCase):
    def test_special_points(self):
        a, b, *ramification = bad(d)
        for v, w in zip(fixed_differences(), (a, a, b, b)):
            self.assertEqual(cancel(v-w), 0)
        self.assertEqual(list(branch), ramification)

    def test_product(self):
        self.assertEqual(cancel(cross()-predicted()), 0)

    def test_reciprocal(self):
        x = symbols("x")
        f = (x-4)*(x-9)*(x*x-x+16)*(x*x+3*x+4)
        reverse = (x**6*f.subs(x, 1/x)).expand()
        self.assertEqual(Poly(f, x).gcd(Poly(reverse, x)).degree(), 0)


if __name__ == "__main__":
    unittest.main()
