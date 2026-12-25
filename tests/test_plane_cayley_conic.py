import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_conic import U, P, covariant, examples, quartic, middle


class CovariantTest(unittest.TestCase):
    def test_samples(self):
        self.assertEqual(list(examples()), [(92, 91, True), (5, 31, True), (5, 55, True)])

    def test_change(self):
        g = quartic()
        a = sp.Matrix([[1, 0, 2], [2, 1, 3], [4, 3, 1]])
        b = g.subs(dict(zip(U, a*sp.Matrix(U))), simultaneous=True).expand()
        self.assertNotEqual(a.det() % P, 0)
        self.assertEqual(covariant(b)[1], (a.det()**6*a.T*covariant(g)[1]*a) % P)

    def test_rank_five(self):
        u, v, w = U
        g = sum((u+i*v+i*i*w)**4 for i in range(5))
        m = middle(g)
        self.assertTrue(m.det() % P == 0)
        h = covariant(g)[1]
        self.assertNotEqual(h.det() % P, 0)
        self.assertEqual(h, (h[1, 1]*sp.Matrix([[0, 0, -2], [0, 1, 0], [-2, 0, 0]])) % P)
