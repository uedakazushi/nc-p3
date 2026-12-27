"""The two equations, absence of extra lines and recovery of the parameter."""
import unittest

from sympy import expand
from computations.verify_igusa_k3_pencil import (
    A, directions, infinity, power_sums, residual_lines, substitution,
)


class IgusaK3PencilTest(unittest.TestCase):
    def test_hadamard(self):
        self.assertEqual(substitution(), 0)

    def test_boundary(self):
        self.assertEqual(infinity(), (0, 16*A**2 - 1))

    def test_lines(self):
        det, elim = residual_lines()
        self.assertEqual(expand(det + 2*(4*A*A-1)**2*(16*A*A-1)**2), 0)
        self.assertEqual(expand(elim - (16*A*A-1)**4*(16*A*A-5)**4), 0)

    def test_directions(self):
        self.assertEqual(directions(), {(0, 4): 3, (0, 1): 9, (1, 1): 45})

    def test_homotheties(self):
        u, v, w = power_sums()
        b = A*A
        self.assertEqual(expand(8*u), 32*b+7)
        self.assertEqual(expand(128*v), 512*b**2+736*b+9)
        self.assertEqual(expand(2048*w), 8192*b**3+29952*b**2+5808*b-101)


if __name__ == "__main__":
    unittest.main()
