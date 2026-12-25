import sys
import unittest
from pathlib import Path

from sympy import Rational, divisors, sqrt, symbols

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from harmonic_projection import profile, invariants


class Projection(unittest.TestCase):
    def test_totals(self):
        for m in range(2, 60):
            for t in range(3):
                count = sum(profile(2*d)[t][1] for d in map(int, divisors(m))
                            if d > 1 and (m//d) % 2)
                self.assertEqual(4*count, m*m-m % 2)

    def test_hurwitz(self):
        three = []
        for n in range(3, 81):
            k, deg, cusps, genus = invariants(n)
            self.assertEqual(len(profile(n)), k)
            for t, d, b, branch in profile(n):
                self.assertEqual(deg, 2*d)
                self.assertEqual(2*genus-2+2*d, 3*d-(cusps-b)+branch)
                self.assertGreaterEqual(branch, 0)
                self.assertEqual(branch % 2, 0)
                if branch == 0:
                    three.append((n, t))
        self.assertEqual(three, [(3, "-"), (4, "0"), (4, "1"), (4, "lambda"),
                                 (6, "0"), (6, "1")])

    def test_cusp(self):
        h, z = symbols("h z")
        x = h*z
        y2 = x*(x-z)*(x-1)
        x2 = (x*x-z)**2/(4*y2)
        x2 = x2.cancel()
        r = (2*h-1)/(2*sqrt(h*(1-h)))
        self.assertEqual((x2.subs(z, 0)-1-r**2).cancel(), 0)
        self.assertEqual((r.diff(h)**2 * (h*(1-h))**3).cancel(), Rational(1, 16))
        self.assertEqual(r.subs(h, Rational(1, 2)), 0)


if __name__ == "__main__":
    unittest.main()
