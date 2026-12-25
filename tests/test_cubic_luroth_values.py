from math import comb
from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import cubic_luroth_values as v
from cubic_luroth_k3 import nodes


class CriticalPartition(unittest.TestCase):
    def test_double(self):
        f = v.DOUBLE
        self.assertEqual(f[2:5], (0, 0, 0))
        self.assertEqual(sp.Matrix(5, 5, lambda i, j: f[i+j]).det(), 3)
        self.assertTrue(v.smooth(v.determinant(f), v.Q))

    def test_frobenius(self):
        self.assertEqual([v.cycles(p) for p in v.PRIMES],
                         [[24], [3, 7, 14], [1, 2, 21], [6, 9, 9]])
        self.assertEqual([int(a) for a in v.reduction(101)], [int(a) % 101 for a in reversed(nodes().all_coeffs())])

    def test_orbit_sizes(self):
        a = list(v.patterns())
        self.assertEqual(len(a), 78)
        self.assertEqual(sum(v.orbit(t) for t in a), comb(24, 3)*comb(21, 3)*comb(18, 3)//6)
        self.assertEqual(v.orbit(v.GENUINE), comb(8, 3))

    def test_pivots_and_true_kernel(self):
        q, roots = v.roots()
        self.assertEqual(v.rank([[q(0)]*9 for i in range(9)]), 0)
        self.assertTrue(all(not (x-y).is_zero() for i, x in enumerate(roots) for y in roots[:i]))
        for row in v.matrix(v.parts(v.GENUINE)):
            self.assertTrue(sum(x*y for x, y in zip(row, v.F)).is_zero())
        ranks = v.results()
        self.assertEqual([t for t in ranks if ranks[t] != 9], [v.GENUINE])
        self.assertEqual(ranks[v.GENUINE], 8)


if __name__ == '__main__':
    unittest.main()
