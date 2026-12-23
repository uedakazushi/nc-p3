"""An arbitrary rational first edge may have split, nonsplit, or no axes."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
HAS_FLINT = find_spec('flint') is not None
if HAS_FLINT:
    import sympy as sp
    from component_charts import bracket
    from septic_inverse import ordered_edge as septic_edge
    from split_inverse import Outside, _lie, analyze, compare, recover, summary
    from finite_rank_recognition import recognize
    from split_representatives import (boundary_blocks, key, mixed_blocks, representative,
                                       split_edge)


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class SplitInverseTests(unittest.TestCase):
    def test_all_types(self):
        for name, v in [('mixed', '-7/4'), ('mixed', 2), ('mixed', -2), ('extra', -1),
                        ('extra', 1), ('extra', '2/3'), ('isolated', None), ('jordan', None)]:
            e = representative(name, v)
            self.assertEqual(recover(e), key(name, v))

    def test_intersections(self):
        for val, components in [(2, ['mixed', 'extra']), (-2, ['mixed', 'septic']), (3, ['mixed'])]:
            self.assertEqual(summary(key('mixed', val))['components'], components)
        self.assertEqual(recover(septic_edge([0, 0, 0, 0, 0, 0, 1, 0])), key('mixed', -2))
        with self.assertRaises(Outside):
            recover(septic_edge([0, 0, 1, 0, 0, 0, 1, 0]))

    def test_shift_and_period(self):
        source, target = key('extra', '2/3'), key('extra', '3/2')
        result = compare(source, target)
        self.assertFalse(result['geometric_isomorphism'])
        self.assertTrue(result['one_shift_isomorphism'])
        self.assertFalse(result['specializes_to'])
        self.assertEqual(summary(source)['geometric_period'], 2)
        self.assertEqual(summary(source)['one_shift'], ['extra', '3/2'])
        self.assertEqual(summary(key('extra', 1))['geometric_period'], 1)

    def test_jordan_direction(self):
        j, closed = key('jordan'), key('mixed', 2)
        self.assertTrue(compare(j, closed)['specializes_to'])
        self.assertFalse(compare(closed, j)['specializes_to'])
        self.assertFalse(compare(j, closed)['geometric_isomorphism'])
        self.assertEqual(summary(j)['proper_limits'], [['mixed', '2']])
        self.assertEqual(summary(j)['components'], ['extra'])
        for a, b in [(sp.Integer(3), sp.S.Zero), (sp.S.Zero, sp.Integer(-7))]:
            self.assertEqual(recover(split_edge(boundary_blocks(a, b)[0])), j)

    def test_singleton_ordering(self):
        for m in (2, -2):
            for d in (-1, 2, 4):
                edge = representative('mixed', m, order_square=d)
                w = representative('mixed', m, order_square=d, window=True)
                self.assertEqual(w.row_join(edge).rank(), 6)
                self.assertIs(recognize(w, as_only=True), True)
                k, square = analyze(edge)
                self.assertEqual(k, key('mixed', m))
                self.assertTrue(sp.sqrt(square/d).is_Rational)
        with self.assertRaises(ValueError):
            representative('mixed', 2, order_square=0)
        with self.assertRaises(ValueError):
            representative('mixed', 3, order_square=2)

    def test_ordering_of_two_planes(self):
        for name, v, d in [('extra', 2, -2), ('extra', -4, 1), ('jordan', None, 1),
                           ('isolated', None, -3)]:
            k, square = analyze(representative(name, v))
            self.assertEqual(k, key(name, v))
            self.assertTrue(sp.sqrt(square/d).is_Rational)

    def test_reject_after_lie_test(self):
        for dimension, f in [(2, mixed_blocks(sp.Integer(7), 1, sp.S.One)[0]),
                             (1, boundary_blocks(sp.Integer(2), sp.Integer(-2))[0])]:
            e = sp.Matrix(f)
            e[2] += 1
            bad = split_edge(e)
            self.assertEqual(len(_lie(bad)), dimension)
            with self.assertRaises(Outside):
                recover(bad)

    def test_reject_malformed_and_other_components(self):
        with self.assertRaises(ValueError):
            recover(sp.zeros(16, 6))
        e = sp.Matrix.hstack(*(bracket(i, j) for i in range(4) for j in range(i+1, 4)))
        with self.assertRaises(Outside):
            recover(e)
        with self.assertRaisesRegex(ValueError, 'rational'):
            recover(sp.sqrt(2)*e)


if __name__ == '__main__':
    unittest.main()
