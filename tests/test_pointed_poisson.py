"""Poisson tensors on the configuration quotient, including both boundaries."""

from math import comb
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from pointed_poisson import (alternating, boundary, jacobi_rank, normalize,
                             pair_squares, recover, smooth, symbolic_check)


class PointedPoissonTests(unittest.TestCase):
    def test_polynomial_identities(self):
        symbolic_check()

    def test_alternating_differences(self):
        for n in (7, 8, 9):
            self.assertEqual(jacobi_rank(n), (15*comb(n, 6), comb(n, 2)))

    def test_smooth_cubic(self):
        for n in (7, 8, 12):
            c, p = smooth(n)
            self.assertEqual(recover(c), ((-25, 0), p))
            shift = alternating(n, lambda i, j: i*i-j*j)
            self.assertEqual(recover(c+shift), recover(c))
            self.assertEqual(recover(2*c)[0], (-400, 0))

    def test_independent_of_first_mark(self):
        for c in (smooth(8)[0], boundary((1, 3, 4), 3), boundary((1, 7), 0)):
            ab = recover(c)[0]
            for i in range(8):
                seq = [(i+j) % 8 for j in range(8)]
                self.assertEqual(recover(c.extract(seq, seq))[0], ab)

    def test_wraparound(self):
        c = boundary((3, 2, 3), 3)
        seq = [3, 4, 5, 6, 7, 0, 1, 2]
        self.assertEqual(normalize(c.extract(seq, seq)), normalize(boundary((2, 3, 3), 3)))

    def test_boundaries(self):
        for groups in ((8,), (3, 2, 3), (1,)*8):
            self.assertEqual(recover(boundary(groups, 3))[0], (-27, 54))
            self.assertEqual(recover(boundary(groups, 0))[0], (0, 0))
        self.assertEqual(boundary((1,)*8, 0), sp.zeros(8))

    def test_violation(self):
        c, _ = smooth(7)
        c[1, 3] += 1
        c[3, 1] -= 1
        with self.assertRaisesRegex(ValueError, 'Jacobi'):
            pair_squares(c)


if __name__ == '__main__':
    unittest.main()
