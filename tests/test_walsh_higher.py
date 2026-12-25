"""Kronecker loop relations and the dimension-vector test."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from walsh_higher import commutant, orbit, relations


class HigherTerms(unittest.TestCase):
    def test_scalar_relations(self):
        n = 8
        a = relations(n)
        unit = sp.eye(n).reshape(n*n, 1)
        empty = sp.zeros(n*n, 1)
        for blocks in [[unit, empty, unit, empty], [empty, unit, empty, -unit]]:
            self.assertTrue((a*sp.Matrix.vstack(*blocks)).is_zero_matrix)

    def test_eight(self):
        self.assertEqual(commutant(8), 0)

    def test_threshold(self):
        self.assertEqual((commutant(2), commutant(3), commutant(4)), (3, 0, 0))

    def test_reverse_serre(self):
        n = sp.Symbol('n')
        p = sp.Matrix([[1, 0], [n, 1]])
        i = sp.Matrix([[1, n], [0, 1]])
        for start in [(1, n), (0, 1)]:
            _, end = orbit(n, start, 1)
            self.assertEqual((p*i.inv()*sp.Matrix(start)+sp.Matrix(end)).expand(), sp.zeros(2, 1))

    def test_euler_form(self):
        n = sp.Symbol('n')
        e = sp.Matrix([[1, -n], [0, 1]])
        a = sp.Matrix([[-1, n], [-n, n**2-1]])
        self.assertEqual((a.T*e*a).expand(), e)

    def test_indecomposable_dimension_vectors(self):
        for n in (3, 4, 8):
            for start in [(1, n), (0, 1)]:
                for a, b in orbit(n, start, 8):
                    self.assertLess(a, b)
                    self.assertEqual(a*a+b*b-n*a*b, 1)


if __name__ == '__main__':
    unittest.main()
