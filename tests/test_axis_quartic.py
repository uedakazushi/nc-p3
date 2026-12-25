"""Intersection bounds, cohomology, and transpose action of the two bundles."""

from math import comb
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from axis_quartic import dot, multiplication, residual_classes
from verify_twenty_point_companion import gram_half


class FourSections(unittest.TestCase):
    def test_chern_numbers(self):
        x, a, b = sp.symbols('x a b')
        c = sp.expand((1+4*x+a*x*x)*(1-4*x+b*x*x))
        self.assertEqual(sp.solve([c.coeff(x, i) for i in (2, 3)], (a, b)), {a: 8, b: 8})
        self.assertEqual([8*j-comb(j+3, 3) for j in (1, 2, 3)], [4, 6, 4])

    def test_length_bounds(self):
        d, s = sp.symbols('d s')
        z = 10-2*d+s
        self.assertEqual(sp.expand(18-6*d+s-z), 8-4*d)
        self.assertEqual(sp.expand(12-5*d+s-z), 2-3*d)
        for r in (0, 2):
            h = (1, 1+r//2)
            self.assertEqual(dot(h, h, r), 2)

    def test_smooth_quadric(self):
        self.assertEqual(list(residual_classes(0)), [])

    def test_cone(self):
        self.assertEqual(list(residual_classes(2)), [((2, 0), (0, 2), (0, 2))])
        self.assertEqual(dot((0, 4), (1, 0), 2), 4)
        self.assertLess(dot((-1, 4), (0, 1), 2), 0)
        with self.assertRaises(ValueError):
            list(residual_classes(1))

    def test_quadrics_from_both_edges(self):
        for sign in (1, -1):
            dims, mats = multiplication(sign)
            self.assertEqual(dims, (4, 6, 4, 0))
            self.assertEqual(sp.Matrix.vstack(*(a.reshape(1, 16) for a in mats)).rank(), 10)
            # The other edge identifies the degree two quotient up to basis.
            w = gram_half(sign).T*gram_half(-sign)
            cols = [w[4*i:4*i+4, 4*j:4*j+4].T for i in range(4) for j in range(i, 4)]
            self.assertEqual(sp.Matrix.hstack(*mats).col_join(sp.Matrix.hstack(*cols)).rank(), 4)

    def test_transpose_bound(self):
        for l, expected in [(sp.eye(4), 10), (-sp.eye(4), 6),
                            (sp.diag(1, 1, -1, -1), 4), (sp.eye(4)+sp.eye(4)[:, 0]*sp.eye(4)[1, :], 6)]:
            a = sp.Matrix(4, 4, sp.symbols('x:16'))
            self.assertEqual(16-(a.T-l*a).reshape(16, 1).jacobian(list(a)).rank(), expected)


if __name__ == '__main__':
    unittest.main()
