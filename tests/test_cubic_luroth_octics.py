from pathlib import Path
import sys
import unittest
from math import factorial
from itertools import combinations
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import cubic_luroth_octics as o


class Octics(unittest.TestCase):
    def test_hurwitz(self):
        for d in range(2, 6):
            self.assertEqual(d**3*o.connected(d, 2*d-2), factorial(2*d-2)*d**d)

    def test_collisions(self):
        self.assertEqual([o.degrees(f) for f in (o.I, o.II, o.III, o.INTERNAL)],
                         [(1, 0, 0), (0, 1, 1), (0, 0, 1), (0, 0, 0)])
        for f, a in [(o.II, (1, 2, 3, 0, 0, 0)), (o.III, (1, 0, -3, 2, 0, 0))]:
            self.assertEqual(sp.Matrix(4, 6, lambda i, j: f[i+j])*sp.Matrix(a), sp.zeros(4, 1))

    def test_mod_two(self):
        self.assertEqual(len(set(tuple(o.pair_vector(i, j)) for i, j in combinations(range(8), 2))), 28)
        self.assertEqual([o.difference_rank(n) for n in range(1, 5)], [1, 2, 3, 2])
        self.assertEqual(o.lie_rank(), 21)


if __name__ == '__main__':
    unittest.main()
