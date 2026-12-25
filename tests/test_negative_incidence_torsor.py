import unittest

import sympy as sp

from computations import negative_incidence_torsor as cover


class IncidenceTorsor(unittest.TestCase):
    def test_lift(self):
        for g in cover.checks():
            self.assertIn(sp.simplify(g), [0, sp.zeros(2)])
        self.assertEqual(cover.singularities(), (4, 6))

    def test_minimal_degree(self):
        u = sp.simplify(-(sp.I-1)/(2*sp.I))
        self.assertEqual(sp.expand(u+(1+sp.I)/2), 0)
        M = cover.change()
        origin = sp.Matrix([0, 1])
        self.assertNotEqual((M*origin)[0], 0)
        self.assertEqual(sp.simplify((M**2*origin)[0]), 0)

    def test_lattice(self):
        self.assertEqual([cover.roots(n, r).det() for n, r in ((7, 2), (4, 1))], [-2, 4])
        self.assertEqual([cover.discriminant(i) for i in (1, 2)], [4, 16])

    def test_degree_two(self):
        M = sp.Matrix([[1, -1], [1, 1]])
        G = 4*sp.eye(2)
        self.assertEqual(M.T*G*M, 2*G)
