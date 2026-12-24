"""Tests for the two line bundles and six-line graph, over exact numbers."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from mixed_category import category, kernel


class MixedCategoryTests(unittest.TestCase):
    def test_jumps(self):
        self.assertEqual(category((1, 1, -1, sp.I, -sp.I)), (-2, 'C4', True))
        self.assertEqual(category((1, -1, 1, 1, -1)), (2, 'V4', False))

    def test_frame_changes_and_all_reorderings(self):
        d, c, e = 1+sp.I, 2, 3-sp.I
        value = category([d, c, -c, e, -e])
        self.assertEqual(value[1:], ('C2', False))
        for t, k, h in [(d, c, e), (1/d, e, c), (5*d/3, 7*sp.Rational(c, 3), 7*e/5)]:
            for a in (k, -k):
                for b in (h, -h):
                    self.assertEqual(category((t, a, -a, b, -b)), value)

    def test_multiplication_kernel(self):
        r = kernel((3, 2, -2, 7, -7))
        self.assertEqual(r.shape, (16, 6))
        self.assertEqual(r.rank(), 6)
        self.assertEqual(sp.Matrix.hstack(r, kernel((3, 2, -2, 7, -7))).rank(), 6)
        self.assertGreater(sp.Matrix.hstack(r, kernel((5, 2, -2, 7, -7))).rank(), 6)

    @unittest.skipUnless(find_spec('flint'), 'requires python-flint')
    def test_inverse_in_rational_frames(self):
        from split_inverse import key, recover
        for a in (sp.S.One, sp.Rational(5, 2), sp.Rational(-3, 7)):
            r = kernel((a, -1, 1, -sp.I, sp.I))
            change = sp.kronecker_product(sp.eye(4)+sp.ones(4), sp.eye(4)[::-1, :])
            self.assertEqual(recover(change*r), key('mixed', -a**2-a**-2))

    def test_excluded(self):
        for data in [(1, 1, -1, 1), (0, 1, -1, 1, -1), (2, 3, 2, 1, -1),
                     (1, 1, -1, 1, 1), (0.3, 1, -1, 1, -1), (sp.sqrt(2), 1, -1, 1, -1)]:
            for f in (category, kernel):
                with self.assertRaises(ValueError):
                    f(data)


if __name__ == '__main__':
    unittest.main()
