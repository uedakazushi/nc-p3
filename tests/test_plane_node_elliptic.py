from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_elliptic import verify


class PlaneNodeElliptic(unittest.TestCase):
    def test_legendre(self):
        l = sp.Symbol("l")
        x = (l+1)**2/(l-1)**2
        j = lambda t: 64*(t+3)**3/(t-1)**2
        self.assertEqual(sp.factor(j(x)-256*(1-l+l*l)**3/(l*l*(1-l)**2)), 0)
        self.assertEqual(sp.factor(j(x/(x-1))-64*(4*x-3)**3/(x-1)), 0)

    def test_differentials(self):
        poly, counts = verify()
        self.assertEqual(poly, [60, 354, 349, 160, 643, 390, 539,
                                868, 380, 502, 770, 778, 1])
        self.assertEqual(counts, [66]*6)

    def test_critical(self):
        a, b, c, d, e, k, w = sp.symbols("a b c d e k w")
        n, m = a*w**2+b*w+c, d*w**2+e*w+k
        numerator = (a*e-b*d)*w**2+2*(a*k-c*d)*w+b*k-c*e
        self.assertEqual(sp.expand(n.diff(w)*m-n*m.diff(w)-numerator), 0)


if __name__ == "__main__":
    unittest.main()
