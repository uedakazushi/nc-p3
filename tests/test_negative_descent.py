"""The exchange chart of Q_{4,2} and descent to rational first edges and top lines."""
from importlib.util import find_spec
from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
HAS_FLINT = find_spec('flint') is not None
if HAS_FLINT:
    import sympy as sp
    from finite_rank_recognition import recognize
    from negative_descent import (coordinates, describe, norm_family, norm_representative,
                                  quartic_coordinates, quartic_representative,
                                  transpose_representative, verify)
    from verify_negative_index import verify as verify_index


def eight_lines(a, b, c, d, z):
    """The lines are written on the positive chart before its sign change."""
    b, c = -b, -c
    return (a == b == c or (a == z*b and c == z*z*b) or c == b == d
            or (d == z*b and c == z*z*b) or (a == b and d == z*b)
            or (a == z*b and d == b) or c == z*a == d or a == z*d == c)


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class NegativeDescentTests(unittest.TestCase):
    def test_symbolic_and_differential(self):
        verify()

    def test_chart_including_end_value(self):
        for values in product(range(-2, 3), range(-2, 3), range(-2, 3), range(-2, 3),
                              (-1, 2, -2, 3)):
            a, b, c, d, z = values
            if a*d == b*c:
                continue
            out = describe(values)
            self.assertNotEqual(out['regular'], eight_lines(*values))
            if out['regular']:
                p, r = a+d, z*b+c
                self.assertEqual(out['geometric_period'], 1 if (r+p)*(r+z*p) == 0 else 2)
                self.assertEqual(out['walsh'], z*p*r+(z+1)*z*(a*d+b*c) == 0)

    def test_four_examples(self):
        for zz, xy, period, det in [(-2, (2, 1, 1, 1), 1, 9), (-2, (1, 1, 2, 1), 2, 12),
                                     (3, (1, 1, 2, 1), 2, -13), (2, (1, 1, 2, 1), 2, -8)]:
            values = norm_family(-1, zz, xy)
            a, b, c, d, z = values
            self.assertEqual(sp.expand(a*d-b*c), det)
            self.assertFalse(eight_lines(*values))
            self.assertEqual(describe(values)['geometric_period'], period)
            key = coordinates(values)
            self.assertTrue(all(x.is_Rational for x in key))
            self.assertEqual(key, coordinates((a, c, b, d, 1/z)))
            self.assertEqual(key, coordinates((d, c/z, z*b, a, z)))

    def check_representative(self, method, args):
        edge = method(*args)
        top = method(*args, window=True)
        self.assertTrue(all(x.is_Rational for x in edge))
        self.assertTrue(all(x.is_Integer for x in top))
        self.assertEqual(top.rank(), 6)
        self.assertEqual(top.row_join(edge).rank(), 6)
        self.assertIs(recognize(top, as_only=True), True)

    def test_norm_representatives(self):
        for args in [(-1, 2, (1, 1, 2, 1), (1, 1)), (2, -2, (1, 2, 2, 1), (0, 1))]:
            self.check_representative(norm_representative, args)

    def test_transpose_representatives(self):
        for args in [(3, 2, 3, 4), (5, 2, 3, 4), ('10/3', 1, '-3/40', '7/5')]:
            self.check_representative(transpose_representative, args)

    def test_index_tables(self):
        verify_index()

    def test_quartic_representatives(self):
        for args in [(3, 4, 2, 3), (1, 4, 2, -1), ('5/2', 3, 4, 1)]:
            key = quartic_coordinates(*args)
            self.assertTrue(all(x.is_Rational for x in key))
            self.check_representative(quartic_representative, args)
        self.assertEqual(quartic_coordinates('5/2', 3, 4, 1),
                         coordinates(('3/2', '-1/15', '16/15', '-1/2', 4)))
        with self.assertRaisesRegex(ValueError, 'quartic chart'):
            quartic_representative(2, 1, 3, 1)
        with self.assertRaisesRegex(ValueError, 'det'):
            quartic_representative(3, 2, 2, 5)

    def test_invalid_parameters(self):
        with self.assertRaisesRegex(ValueError, 'norm z'):
            norm_representative(-1, 3, (1, 1, 2, 1), (1, 1))
        with self.assertRaisesRegex(ValueError, 'nonsquare'):
            norm_family(4, 2, (1, 1, 2, 1))
        with self.assertRaisesRegex(ValueError, 'stabilizer'):
            norm_family(-1, 2, (1, 0, 2, 1))
        with self.assertRaisesRegex(ValueError, 'Outside'):
            coordinates((1, 2, 3, 6, 2))
        with self.assertRaisesRegex(ValueError, 'transpose slice'):
            transpose_representative(-2, 1, 1, 2)


if __name__ == '__main__':
    unittest.main()
