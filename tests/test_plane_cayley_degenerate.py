"""Koszul character and an exact mixed fibre of the quadratic map."""

from pathlib import Path
import sys
import unittest
from sympy import Matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_degenerate import G, U, X, fibre, leading, ranks, symmetric_section


class DegenerateTest(unittest.TestCase):
    def test_complete_intersection(self):
        self.assertCountEqual(leading(), [(2, 0, 0), (0, 2, 0), (0, 0, 2)])
        for p in fibre():
            self.assertEqual(G.subs(dict(zip(X, p))), U)
        self.assertEqual(ranks(), [2, 2, 3, 3, 3, 3])

    def test_local_lengths(self):
        for p in fibre():
            a, b, c = p
            self.assertEqual(G.subs({X[0]: a, X[1]: b})-U,
                             Matrix([0, 0, X[2]**2-c*c]))
        self.assertEqual(sum(2 if c == 0 else 1 for a, b, c in fibre()), 8)

    def test_quotient_degree(self):
        self.assertEqual((symmetric_section(1), symmetric_section(1, False)), (7, 6))
        for sign in (True, False):
            values = [symmetric_section(i, sign) for i in range(10)]
            for _ in range(3):
                values = [b-a for a, b in zip(values, values[1:])]
            self.assertEqual(set(values), {10})


if __name__ == '__main__':
    unittest.main()
