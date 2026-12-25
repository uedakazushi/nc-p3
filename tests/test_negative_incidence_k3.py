import unittest

import sympy as sp
from computations import negative_incidence_k3 as cover


class IncidenceK3(unittest.TestCase):
    def test_branch(self):
        a, b, h = cover.a, cover.b, cover.h
        f = (a*a-1)*(a*a-h*h)*(b*b-1)*(b*b-h*h)
        self.assertEqual(sp.expand(cover.branches()-f), 0)

    def test_crossings(self):
        self.assertEqual(len(set(tuple(p) for p in cover.points())), 16)
        self.assertEqual(list(cover.nodes()), [(2, 3)]*16)

    def test_polarization(self):
        # Basis from the two (2,2) parities and the trace-zero generator.
        self.assertEqual(sum((i+j) % 2 == 0 for i in range(3) for j in range(3)), 5)
        variables = (cover.X, cover.Y, cover.Z, cover.W, cover.T, cover.L)
        degrees = [sp.Poly(f, *variables).total_degree() for f in cover.equations]
        self.assertEqual(sp.prod(degrees), 8)

    def test_lattice(self):
        lattices = list(cover.lattices())
        for g, k in lattices:
            self.assertEqual(g[:k, k:], sp.zeros(k, 4-k))
        self.assertEqual(2*lattices[0][0][1:, 1:], sp.Matrix([[8, 0, 0], [0, 0, 2], [0, 2, 0]]))
        self.assertEqual(2*lattices[1][0][2:, 2:], 4*sp.eye(2))
