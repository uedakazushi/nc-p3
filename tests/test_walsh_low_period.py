import sys
import unittest
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from walsh_low_period import example, factors, one_node_obstruction, smaller_roots


class WalshLowPeriodTests(unittest.TestCase):
    def test_roots(self):
        rows = list(smaller_roots())
        self.assertEqual([sum(t == r for t, _, _ in rows) for r in (1, 2, 3)], [4, 2, 2])
        self.assertTrue(all(0 < width < 2 for _, _, width in rows))

    def test_obstruction(self):
        first, other = one_node_obstruction()
        self.assertEqual(first[0], -2)
        self.assertEqual(other[0], 2)
        self.assertEqual(first[1], tuple(-x for x in other[1]))

    def test_cut_lattices(self):
        for e in range(2):
            for k in range(3):
                n = 5 + 4*k
                self.assertEqual(example(2, e, n)[1:], (2, Fraction(n, 2)))
                m = 17 + 3*e + 4*k
                self.assertEqual(example(1, e, m)[1:], (1, Fraction(2*m+1+2*e, 16)))

    def test_evaluation(self):
        self.assertEqual([row[-1] for row in factors()], [Fraction(2, 3), Fraction(8, 9)])
