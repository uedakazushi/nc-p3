"""Gram patterns and the optimal period with four classes."""
import unittest

from sympy import expand, eye, Matrix, symbols

from computations.verify_septic_bound import configurations, determinant, matrix, period


class TestFourMarks(unittest.TestCase):
    def test_formula(self):
        t = symbols('a:6')
        self.assertEqual(expand(matrix(t).det()-determinant(*t)), 0)

    def test_gram_patterns(self):
        self.assertEqual(configurations(), {
            (2, 1, 1, -1, -1, -2): 1, (2, 2, 0, -2, 0, 0): 5,
            (2, 2, 0, 0, 2, 2): 2, (2, 2, 1, -2, 1, 0): 6,
            (2, 2, 2, 1, 1, -2): 6, (2, 2, 2, 2, 0, -2): 10,
        })

    def test_principal_form(self):
        U, V, W, E, C = period()
        self.assertEqual(E.T, -E)
        self.assertEqual(E.det(), 1)
        self.assertEqual(C*C, -22*eye(4))
        self.assertEqual(E*C, (E*C).T)
        self.assertEqual([(E*C)[:i, :i].det() for i in range(1, 5)], [4, 31, 88, 484])
        self.assertEqual(C, Matrix([[-4, 6, 8, -16], [3, -4, -8, 8],
                                    [1, 8, 4, -6], [4, 1, -3, 4]]))

    def test_integral_roots(self):
        U, V, W, E, C = period()
        self.assertEqual(W, Matrix([[-2, -1, 1, 0], [1, 2, 0, -1],
                                    [-1, 0, 2, -1], [0, 1, 1, -2]]))
        roots = (U, V, W)
        gram = Matrix([[4, 2, 1], [2, 4, 1], [1, 1, 4]])
        self.assertEqual(gram.det(), 44)
        for i, x in enumerate(roots):
            self.assertEqual(x*C, C*x)
            self.assertEqual(x.T*E, E*x)
            for j, y in enumerate(roots):
                self.assertEqual(x*y+y*x, gram[i, j]*eye(4))
        self.assertEqual(-2*(U*V-eye(4))*W+U-V, C)
