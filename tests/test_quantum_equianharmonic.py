import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from sympy import Poly, diff, expand, symbols
from quantum_equianharmonic import (
    cusp_curve, d, denominator, diagonal, numerator, pullbacks, reduce_d, t,
    vertical_jets, wronskian, x, y,
)


class Equianharmonic(unittest.TestCase):
    def test_pencils(self):
        a, b, c = symbols("a b c")
        self.assertEqual(wronskian(), [1, 2*c, 3*d-a, -2*b, a*d-b*c])
        for r in (d, -d):
            u, v = numerator(r), denominator(r)
            self.assertEqual(reduce_d(diff(u, t)*v-u*diff(v, t)), t**4-1)

    def test_vertical_jets(self):
        j, m = vertical_jets(), pullbacks()
        self.assertNotEqual(reduce_d(j[:, :4].det()), 0)
        self.assertEqual((j*m).applyfunc(reduce_d), j.zeros(4, 3))
        self.assertEqual(m[4:, :].det(), 1)

    def test_curve(self):
        f = cusp_curve()
        self.assertEqual(Poly(f, x, y).degree_list(), (3, 3))
        self.assertEqual(expand(f.subs(y, x)), 4*d*x**3)
        self.assertEqual(diagonal(), 4*d*t**3/(t**4-d**2))


if __name__ == "__main__":
    unittest.main()
