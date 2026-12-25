from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_dynamics import a, b, discrepancy, fixed, multipliers, return_map, x, y


class PlaneNodeDynamics(unittest.TestCase):
    def test_symbolic_quintic(self):
        c = sp.symbols("c:6")
        q = sum(c[i]*a**i*b**(5-i) for i in range(6))
        n, d = return_map(q)
        self.assertEqual(sp.expand((a*d-b*n).subs({x: a*a, y: b*b})-q), 0)
        self.assertEqual(discrepancy(q), 0)

    def test_fixed_points(self):
        q = a*b*(a-b)*(a-2*b)*(a-4*b)
        self.assertEqual(sp.expand(fixed(q)-x*y*(x-y)*(x-4*y)*(x-16*y)), 0)
        n, d = return_map(q)
        self.assertEqual(sp.gcd(n, d), 1)

    def test_multiplier(self):
        for f, g in multipliers(range(1, 6)):
            self.assertEqual(f, g)
            self.assertNotEqual(f, 1)


if __name__ == "__main__":
    unittest.main()
