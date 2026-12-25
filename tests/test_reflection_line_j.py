"""Weights, orders and the orientation of the quadric of lines."""

import unittest

import sympy as sp

from computations.reflection_line_j import (contact, crossing, invariants, j_value,
                                            orders, t, tetrahedron, x, y)


class PoleTests(unittest.TestCase):
    def test_legendre(self):
        f = x*y*(x-y)*(x-t*y)
        self.assertEqual(sp.cancel(j_value(f)-256*(1-t+t*t)**3/(t*(1-t))**2), 0)

    def test_change_of_basis(self):
        f = x*(x-3*y)*(x+2*y)*(x-5*y)
        g = f.subs({x: 2*x+y, y: x-y}, simultaneous=True)
        for p, q, weight in zip(invariants(f), invariants(g), [4, 6, 12]):
            self.assertEqual((-3)**weight*p, q)

    def test_contact(self):
        self.assertEqual(orders(contact()), (1, 1))

    def test_crossing(self):
        self.assertEqual(orders(crossing()), (2, 2))

    def test_dual(self):
        f, g = tetrahedron(*sp.symbols('a b c d'))
        self.assertEqual(invariants(f), invariants(g))

    def test_six_edges(self):
        f, _ = tetrahedron(*sp.symbols('a b c d'))
        a, b, c, d = sp.symbols('a b c d')
        self.assertEqual(invariants(f)[2], sp.expand((a*b*c*d*(a*d-b*c))**2))


if __name__ == '__main__':
    unittest.main()
