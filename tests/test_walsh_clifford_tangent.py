"""Tests for the Jacobian-ring recovery of the quadric."""

import unittest

from computations.walsh_clifford_tangent import (
    determinant,
    example,
    monomials,
    recovery,
)


class TestRecovery(unittest.TestCase):
    def test_basis(self):
        self.assertEqual(len(set(monomials(2))), 10)
        self.assertEqual(len(set(monomials(4))), 35)
        self.assertTrue(all(sum(v) == 4 for v in monomials(4)))

    def test_sign(self):
        self.assertEqual(determinant([
            [0, 0, 0, 1], [2, 0, 0, 0], [0, 3, 0, 0], [0, 0, 4, 0]
        ]), -24)

    def test_euler(self):
        x, quartic, _ = example(101)
        self.assertEqual(sum(v*quartic.derivative(i) for i, v in enumerate(x)),
                         4*quartic)

    def test_ranks(self):
        self.assertEqual(recovery(), (16, 26, 9))


if __name__ == "__main__":
    unittest.main()
