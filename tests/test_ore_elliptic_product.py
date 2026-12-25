from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from ore_elliptic_product import modular, inverse_j, triple, x, j, d, u, pair


class OreEllipticProduct(unittest.TestCase):
    def test_cusps(self):
        a, b = modular().as_numer_denom()
        self.assertEqual(sp.gcd(a, b), 1)
        self.assertEqual(sp.roots(b, x), {sp.Integer(0): 2, sp.Rational(1, 4): 1})
        self.assertEqual(sp.limit(modular(), x, sp.oo), 1728)

    def test_cubic(self):
        f = inverse_j()
        self.assertEqual(f.degree(), 3)
        self.assertEqual(set(sp.roots(f.discriminant(), j)), {0, 1728})
        self.assertEqual(triple(), 324)

    def test_independence(self):
        s = sp.Symbol("s")
        a, b = pair(3)
        g = sp.Matrix([s, s*(1+d), s*a/b])
        self.assertNotEqual(sp.factor(g.jacobian([s, d, u]).det()), 0)


if __name__ == "__main__":
    unittest.main()
