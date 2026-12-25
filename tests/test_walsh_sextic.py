"""Intersection numbers and the universal line-bundle obstruction."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from walsh_sextic import GRAM, H, C, F, A, OTHER, inner, pencils, periods, squares


class IsotropicSextics(unittest.TestCase):
    def test_eigenspace(self):
        v = A-(H+C)/2
        self.assertEqual([inner(v, z) for z in [H, C, v]], [0, 0, -1])
        self.assertEqual(GRAM.det(), 64)
        self.assertEqual(squares(), [4, 4, -4, -4, -4])
        self.assertEqual(inner(A, OTHER), 6)

    def test_matrix_resolution(self):
        m = sp.Symbol('m')
        hilbert = 2+inner(A+m*H, A+m*H)/2
        self.assertEqual((hilbert-4*sp.expand_func(sp.binomial(m+2, 2))).expand(), 0)

    def test_pencil_exchange(self):
        self.assertEqual(pencils(C), [A, OTHER])
        self.assertEqual(pencils(F), [3*H-A, 3*H-OTHER])
        for pencil in [F, C]:
            x, y = pencils(pencil)
            self.assertEqual(x+y, H+pencil)
            self.assertEqual(inner(x, y), 6)
            self.assertEqual(inner(H, x), 6)

    def test_involutions(self):
        deck = sp.Matrix.hstack(H, C, OTHER)
        dual = sp.Matrix.hstack(H, F, 3*H-A)
        for g in [deck, dual]:
            self.assertEqual(g.T*GRAM*g, GRAM)
            self.assertEqual(g*g, sp.eye(3))
        self.assertEqual(deck*dual, dual*deck)

    def test_negative_intersections(self):
        self.assertEqual([inner(A-H, C), inner(2*H-A, F)], [-4, -4])

    def test_obstruction(self):
        self.assertEqual(list(periods()), [(4, [4]), (8, [4])])
        self.assertEqual(list(periods(4))[0], (2, [2, 4]))


if __name__ == '__main__':
    unittest.main()
