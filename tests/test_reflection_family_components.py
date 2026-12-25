"""The two conics also cover the doubled plane case."""

import unittest

import sympy as sp

from computations.reflection_family_components import q, quadratic_cover, residual, x, y


class ConicFamilies(unittest.TestCase):
    def test_dimension(self):
        self.assertEqual([residual(i)[0] for i in range(5)], [1, 3, 5, 7, 9])

    def test_transverse(self):
        for i in range(5):
            source, rank, whole = residual(i)
            self.assertEqual(rank, source)
            self.assertEqual(whole-rank, 2*(i+1)+1)

    def test_double(self):
        for i in range(5):
            self.assertEqual(residual(i, True), (2*i+1, 2*i+1, 4*(i+1)))

    def test_choice_of_pencil(self):
        for b in (x, y):
            self.assertEqual((3*q + 5*x*b).subs(x, 0), 3*q.subs(x, 0))

    def test_rank_two(self):
        self.assertEqual(sp.hessian(x*y, (x, y)).rank(), 2)
        self.assertEqual(sp.hessian(x*x, (x, y)).rank(), 1)

    def test_determinant(self):
        self.assertEqual(quadratic_cover(), 0)


if __name__ == '__main__':
    unittest.main()
