from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_involution import a, b, X, Z, W, branch, norm_test, split


class PlaneNodeInvolution(unittest.TestCase):
    def test_symbolic(self):
        c = sp.symbols("c:7")
        form = sum(c[i]*a**i*b**(6-i) for i in range(7))
        A, L, C = split(form)
        g = a*a*A+a*b*L+b*b*C
        self.assertEqual(sp.expand(g.subs({X: a*a, Z: b*b})-form), 0)
        self.assertEqual(branch(form).coeff(W, 2), 4*X*Z)
        self.assertEqual(norm_test(form), 0)

    def test_both_fixed_points(self):
        form = a*b*sp.prod(a-i*b for i in range(1, 5))
        disc = sp.discriminant(branch(form), W)/16
        expected = -X*Z*sp.prod(X-i*i*Z for i in range(1, 5))
        self.assertEqual(sp.expand(disc-expected), 0)

    def test_one_orbit_twice(self):
        form = (a*a-b*b)*sp.prod(a-i*b for i in range(2, 6))
        disc = sp.discriminant(branch(form), W)
        self.assertEqual(sp.rem(disc, (X-Z)**2, X), 0)


if __name__ == "__main__":
    unittest.main()
