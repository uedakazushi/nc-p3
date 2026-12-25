"""Osculation, the two exchanged lines, and the (2,d) Hilbert series."""

import unittest

import sympy as sp

from computations.reflection_line_reduced import (a, b, cone_incidence, cusp, hilbert,
                                                   n, polynomial)


class ReducedLocus(unittest.TestCase):
    def test_degree(self):
        for d in range(6, 13):
            p = polynomial(d)
            self.assertEqual(6*p.coeff(n, 3), 2*d)
            self.assertEqual(p.subs(n, 18), hilbert(d, 18))

    def test_quadric(self):
        for d in range(6, 13):
            self.assertEqual(hilbert(d, 1), 6)
            self.assertEqual(hilbert(d, 2), 20)

    def test_adjoint(self):
        for d in range(6, 13):
            p = polynomial(d)
            self.assertEqual(sp.expand(p+p.subs(n, d-4-n)), 0)

    def test_osculating(self):
        self.assertEqual(cusp(), -4*a**3 - 27*b**2)
        self.assertEqual(sp.hessian(cusp(), (a, b)).subs({a: 0, b: 0}).rank(), 1)

    def test_conic(self):
        v, _ = cone_incidence()
        self.assertEqual(v[1]**2 - 4*v[0]*v[2], 0)
        self.assertEqual(v[3], 0)

    def test_lines(self):
        _, pair = cone_incidence()
        for line in pair:
            self.assertEqual(line.rank(), 2)
            self.assertEqual(line[3, :], sp.zeros(1, 2))
        self.assertEqual(sp.Matrix.hstack(*pair).rank(), 3)


if __name__ == '__main__':
    unittest.main()
