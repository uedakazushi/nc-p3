import unittest

import sympy as sp

from computations import negative_incidence_transform as FM


class RelativeDiagonal(unittest.TestCase):
    def test_cancellation(self):
        left, right, basis = FM.cancellation()
        self.assertEqual(basis.det(), 1)
        self.assertEqual(sp.expand(basis.inv()*left), sp.Matrix([0, 0, 1]))
        self.assertEqual(sp.expand(right*basis), sp.Matrix([[0, 1, 0]]))

    def test_inverses(self):
        A, B, line = FM.actions()
        self.assertEqual(A*B, sp.eye(5))
        self.assertEqual(B*A, sp.eye(5))
        for M in (A, B, line):
            self.assertEqual(M.T*FM.form()*M, FM.form())

    def test_fibers(self):
        A, _, line = FM.actions()
        P = -A*line
        self.assertEqual(P[:2, :2], sp.Matrix([[0, 1], [-1, -1]]))
        self.assertEqual(P[:2, 2:], sp.zeros(2, 3))
        self.assertEqual(P[:, 3], sp.Matrix([0, 0, 1, -1, 0]))

    def test_cube(self):
        A, _, line = FM.actions()
        P = -A*line
        self.assertEqual(P**3, FM.twist(-6)*sp.diag(1, 1, 1, 1, -1))
        self.assertEqual(P**6, FM.twist(-12))
