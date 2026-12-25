import unittest

import sympy as sp
from computations import negative_kummer_flattening as flat


class KummerFlattening(unittest.TestCase):
    def test_sign(self):
        self.assertEqual([sp.cancel(e) for e in flat.checks()], [0]*12)

    def test_branch(self):
        x = flat.x
        y, r, k = flat.transform(x, sp.Integer(-1), 2*sp.I)
        self.assertEqual(sp.cancel(y-(x-1)/(x+1)), 0)
        self.assertEqual((r, k), (-1, 2*sp.I))

    def test_ideal_square(self):
        a, b = flat.ideal_square()
        self.assertEqual(a, b)

    def test_strict_transform(self):
        self.assertEqual(flat.strict_transform(),
                         [flat.t-flat.L*flat.s, flat.s**2-flat.A])
