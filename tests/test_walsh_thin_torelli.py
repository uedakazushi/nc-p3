"""Local checks for the quadric certificate without recomputing the AS chart."""
import unittest

from sympy import Matrix

from computations.walsh_thin_torelli import hessian, kernel_residue, quadrics


class TestThinQuadric(unittest.TestCase):
    def test_value_and_hessian(self):
        x = [3, 1, -1, 2, 4]
        a = list(range(15))
        y = Matrix(x)
        value = sum(c*z for c, z in zip(a, quadrics([x], 101)[0]))
        self.assertEqual((2*value - (y.T*hessian(a)*y)[0]) % 101, 0)

    def test_pivot_and_precision(self):
        a = [[25, 5, 0], [0, 0, 3], [50, 10, 3]]
        orders, line = kernel_residue(a, 5, 3)
        self.assertEqual(orders, [0, 1])
        self.assertEqual(line, [1, 0, 0])
        with self.assertRaises(ValueError):
            kernel_residue(a, 5, 1)

    def test_nonunit_lift(self):
        orders, line = kernel_residue([[5, 10, 15], [1, 3, 9]], 5, 3)
        self.assertEqual(orders, [0, 1])
        self.assertEqual(line, [4, 4, 1])

    def test_inconsistent_kernel(self):
        with self.assertRaises(ValueError):
            kernel_residue([[1, 0], [0, 25]], 5, 3)
