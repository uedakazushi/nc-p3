"""Four paired endpoints, collisions, and transverse directions of the isolated curve."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from arm_curves import invariant, kernel, partitions, isolated_rows
from split_inverse import recover, key


class ArmTests(unittest.TestCase):
    inf, zero, one = (0, 1), (1, 0), (1, 1)

    def test_cross_ratios(self):
        p = [self.inf, self.zero, self.one, (2, 3)]
        q = [self.inf, self.zero, self.one, (2, 1)]
        d = sp.Rational(1, 4)
        self.assertEqual(partitions(p, q), {(0, 1): -d, (0, 3): -4})
        m = [(a+b, 2*a-b) for a, b in p]
        n = [(a-3*b, b) for a, b in q]
        self.assertEqual(invariant(n, m), (-4-d, 0))
        self.assertEqual(recover(kernel(n, m)), key('extra', -d))
        with self.assertRaises(ValueError):
            kernel(p, q, (0, 2))

    def test_boundary(self):
        p = [self.inf, self.zero, self.one, (1, 2)]
        q = [self.inf, self.zero, self.one, self.zero]
        self.assertEqual(invariant(p, q), (-2, 1))
        q[2] = self.inf
        self.assertEqual(invariant(p, q), (-2, 2))
        self.assertEqual(recover(kernel(p, q)), key('mixed', 2))

    def test_no_admissible_labelling(self):
        p = [self.inf, self.zero, self.one, (1, 3)]
        with self.assertRaisesRegex(ValueError, 'labelling'):
            invariant(p, p)
        with self.assertRaises(ValueError):
            invariant(p, [self.inf]*3+[self.one])

    def test_invalid(self):
        p = [self.inf, self.zero, self.one, (1, 3)]
        for q in (p[:3], p[:3]+[(0, 0)], p[:3]+[(1.5, 2)], p[:3]+[(1, 2, 3)]):
            with self.assertRaises(ValueError):
                partitions(p, q)

    def test_both_jets(self):
        h = (-1+sp.sqrt(-3))/2
        rows, a, b = isolated_rows(h)
        self.assertEqual([r.rank() for r in (rows, rows.col_join(a), rows.col_join(b),
                                             rows.col_join(a).col_join(b))], [9, 10, 10, 10])
        with self.assertRaises(ValueError):
            isolated_rows(1)


if __name__ == '__main__':
    unittest.main()
