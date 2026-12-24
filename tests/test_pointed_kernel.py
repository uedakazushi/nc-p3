"""The zeros, rank, differential normalization and Casimir of the Poisson family."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from pointed_kernel import (casimir, coefficients, differential, marks, rank,
                            rank_table, rigidity)


class KernelTests(unittest.TestCase):
    def test_ranks(self):
        self.assertEqual(rank_table(7), (0, 2, 4))
        self.assertEqual(rank_table(8), (0, 2, 4))
        self.assertEqual(rank_table(12), (0, 2, 4, 6, 8))

    def test_outliers(self):
        y = [x for x, _ in marks(6)]
        for i in range(4):
            self.assertEqual(rank(coefficients(6), y), 2*i)
            y[2*i] += 1

    def test_first_jet(self):
        self.assertEqual([differential(n) for n in (7, 8, 12)], [42, 80, 432])

    def test_rigidity(self):
        self.assertEqual([rigidity(n) for n in (7, 8, 12)],
                         [(15, 14), (21, 20), (55, 54)])

    def test_casimir(self):
        self.assertEqual([casimir(d) for d in (4, 6)], [4, 8])


if __name__ == '__main__':
    unittest.main()
