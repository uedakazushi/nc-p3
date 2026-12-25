"""Check the involution and the blowup equations over Q."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_square_cubic import ADJ, H, M, X, anticanonical, hilbert, restriction


class SquareTest(unittest.TestCase):
    def test_polar(self):
        y = sp.Matrix(sp.symbols('y:3'))
        self.assertEqual(M*y, M.xreplace(dict(zip(X, y)))*sp.Matrix(X))
        self.assertEqual((M*ADJ).expand(), H*sp.eye(3))

    def test_restriction(self):
        r = restriction()
        self.assertEqual(r.rank(), 6)
        for x in X:
            self.assertTrue((r*sp.Matrix(list(M.diff(x)))).is_zero_matrix)

    def test_six(self):
        self.assertEqual([hilbert(i) for i in range(8)], [1, 3, 6, 6, 6, 6, 6, 6])

    def test_cubic(self):
        n = anticanonical()
        self.assertTrue((n*sp.Matrix(X)).expand().is_zero_matrix)
        self.assertEqual(n.det().expand(), 0)


if __name__ == '__main__':
    unittest.main()
