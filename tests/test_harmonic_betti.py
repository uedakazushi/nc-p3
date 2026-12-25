import sys
from pathlib import Path
import unittest
from sympy import I, Rational

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from harmonic_betti import (
    c, central, critical, infinity, pentagon, s, scaled_double, t, triangle, u,
)


class Betti(unittest.TestCase):
    def test_infinity(self):
        x = scaled_double()
        self.assertEqual((4*u*x+(1-u*s**2)**2).cancel(), 0)
        self.assertEqual((4*u*(infinity()-1)+(2*c-1)**2).cancel(), 0)
        self.assertEqual(infinity().subs(c, -3), -Rational(1, 48))
        self.assertEqual(infinity().subs(c, Rational(1, 2)), 1)
        z = infinity().subs(c, Rational(1, 2)+I*t)
        self.assertEqual(((1+4*t*t)*z).cancel(), 1)

    def test_critical(self):
        self.assertEqual((critical(triangle)-16*u**3).expand(), 0)
        quadratic = 135*u+64
        self.assertEqual((critical(pentagon)/(-2**44*u**40*quadratic)).cancel(), 1)
        self.assertEqual(quadratic.subs(c, t+Rational(1, 2)).expand(),
                         135*t*t+Rational(121, 4))

    def test_real_slice(self):
        for f, n in [(triangle, 2), (pentagon, 6)]:
            p = central(f)
            self.assertTrue(p.is_sqf)
            self.assertEqual(p.degree(), n)


if __name__ == "__main__":
    unittest.main()
