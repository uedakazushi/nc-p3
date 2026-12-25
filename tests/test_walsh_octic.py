"""Checks of the two fibrations, objects, and the Koszul dual directed cuts."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from walsh_octic import (
    A, BASIS, C, E, F, G, H, O, P, Q, R, SMALL, T, U, VERTICES, X, Y,
    pair, tensor, twist,
)


class OcticVertices(unittest.TestCase):
    def test_two_pencils(self):
        self.assertEqual((pair(F, F), pair(C, C), pair(F, C)), (0, 0, 32))
        self.assertEqual((pair(F, H), pair(C, H), pair(C, R)), (8, 8, 16))
        self.assertEqual([-2-pair(j*H-C, j*H-C)//2 for j in range(1, 4)], [4, 6, 4])

    def test_isometries(self):
        for f in A, T, tensor(H), twist(O):
            self.assertEqual(f.T*G*f, G)
        self.assertEqual(T*tensor(-R), sp.eye(4))
        with self.assertRaises(ValueError):
            twist(H)
        with self.assertRaises(ValueError):
            tensor(X)

    def test_other_fiber(self):
        self.assertEqual(F-4*Y, -U)
        self.assertEqual(A.inv()*(F-4*Y), -C-12*Y)
        self.assertEqual(tensor(-R)*(C+12*Y), C-4*Y)
        self.assertEqual(A*Y, -Q+U)

    def test_vertices(self):
        table = [[1, 1, 0, 0], [3, 1, -1, 0], [5, 5, -4, -1], [7, 13, -9, -3]]
        self.assertEqual((BASIS.inv()*VERTICES).T, sp.Matrix(table))
        for i in range(4):
            self.assertEqual(VERTICES[:, i], E-i*(P+Q)+i*(i+1)//2*U)

    def test_directed_gram(self):
        def directed(v):
            g = -v.T*G*v
            return sp.Matrix(4, 4, lambda i, j: g[i, j] if i < j else int(i == j))

        d = directed(SMALL)
        self.assertEqual([d[0, j] for j in range(4)], [1, 4, 6, 4])
        signs = sp.diag(1, -1, 1, -1)
        self.assertEqual(d.inv(), signs*directed(VERTICES)*signs)
        self.assertEqual(SMALL*d.inv()*signs, VERTICES)

    def test_four_twists(self):
        a = twist(SMALL[:, 0])*twist(SMALL[:, 1])*twist(SMALL[:, 2])*twist(SMALL[:, 3])
        self.assertEqual(a, A*tensor(-C)*A.inv()*tensor(-F))
        self.assertEqual(a*U, U)


if __name__ == '__main__':
    unittest.main()
