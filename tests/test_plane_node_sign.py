from pathlib import Path
import sys
import unittest
from itertools import combinations
from math import prod
import sympy as sp
from flint import fq_default_ctx, fq_default_poly_ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_sign import verify, sign, exchanged


class PlaneNodeSign(unittest.TestCase):
    def test_all_signs(self):
        self.assertEqual(verify(), [(121, 12), (888, 12)])

    def test_resultant(self):
        z = sp.Symbol("z")
        a, b, c, d, e, k, x, y = sp.symbols("a b c d e k x y")
        n, m = a*z**2+b*z+c, d*z**2+e*z+k
        h = a*k-c*d
        self.assertEqual(sp.expand(sp.resultant(n, m, z)-h**2
                                   +(a*e-b*d)*(b*k-c*e)), 0)
        g = n.subs(z, x)*m.subs(z, y)-n.subs(z, y)*m.subs(z, x)
        self.assertEqual(sp.cancel(g/(x-y)-(a*e-b*d)*x*y
                                   -h*(x+y)-b*k+c*e), 0)

    def test_ramification(self):
        u = list(map(sp.Integer, range(1, 6)))
        self.assertEqual(prod(x+y for x, y in combinations(u, 2)), 38102400)
        field = fq_default_ctx(1009, 1)
        ring = fq_default_poly_ctx(field)
        for first in (0, 1):
            v = list(map(field, (first, 2, 3, 4, 5)))
            self.assertEqual(exchanged(ring, v), -sign(v))


if __name__ == "__main__":
    unittest.main()
