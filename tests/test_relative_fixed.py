"""Check the local equation before and after elimination."""
from unittest import TestCase

from sympy import Matrix, cancel, eye, symbols, zeros

from computations.relative_fixed import T, SKEW, block, obstruction, schur


class RankTwoLifting(TestCase):
    def test_identity(self):
        b = Matrix(2, 2, symbols("a:4"))
        s = schur(block(T, b))
        self.assertEqual((s+T**3*b.det()*SKEW/(1+T**2)).applyfunc(cancel), zeros(2))
        self.assertEqual(block(-T, b), block(T, b).T)

    def test_first_failure(self):
        m = block(T, eye(2))
        self.assertEqual(obstruction(eye(2)).series(T, 0, 5).removeO(), -T**3)
        minor = m.extract([0, 1, 2], [0, 1, 3]).det()
        self.assertEqual(cancel(minor), -T**3)

    def test_extending_case(self):
        m = block(T, Matrix([[1, 2], [2, 4]]))
        self.assertEqual(schur(m), zeros(2))
        self.assertEqual(m.rank(), 2)
