from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from ore_iterates import pair, u, d, Q, verify, difference


class OreIterates(unittest.TestCase):
    def test_sums(self):
        for x, y in [(2, 3), (1, 2), (2, 2), (3, sp.Rational(1, 3))]:
            a, b = sp.Integer(x), sp.sympify(y)
            l, k = a+1/a, b+1/b
            for n in range(1, 7):
                f, g = pair(n)
                s = lambda t: sum(t**i for i in range(n))
                value = (f/g).subs({u: 1/(l+2), d: (k-2)/(l+2)})
                self.assertEqual(value, s(a*b)*s(a/b)/s(a)**2)

    def test_collision(self):
        self.assertEqual(difference(3), 0)
        self.assertEqual(difference(4), 0)
        disc, h5, h6 = verify()
        self.assertEqual(sp.cancel(disc-(d+3)**2*(2*d+5)/(d+2)**2), 0)
        self.assertEqual(sp.cancel(h5-d*(d+3)**2*Q/(2*(d+2)**2)), 0)
        self.assertEqual(sp.cancel(h6-3*d*(d+1)**2*(d+3)**4*(2*d+3)/(2*(d+2)**2)), 0)

    def test_two_roots(self):
        p, q = pair(3)
        self.assertEqual(sp.degree(p, u), 2)
        self.assertEqual(sp.degree(q, u), 2)
        self.assertNotEqual(sp.resultant(p, q, u), 0)


if __name__ == "__main__":
    unittest.main()
