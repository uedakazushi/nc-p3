"""H_6, X_6 and Eq_5 over the parameter field, including the shared fibre."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
HAS_FLINT = find_spec('flint') is not None
if HAS_FLINT:
    import sympy as sp
    from finite_rank_recognition import recognize
    from indexed_comparison import orbit_dimension, primitive
    from split_representatives import (S, boundary_blocks, describe, edge_chart, key,
                                       ordered_edge, representative, split_window)


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class SplitRepresentativeTests(unittest.TestCase):
    def check(self, name, value, orbit):
        w = representative(name, value, window=True)
        e = representative(name, value)
        self.assertEqual(e.shape, (16, 6))
        self.assertTrue(all(x.is_Integer for x in w))
        self.assertTrue(all(x.is_Rational for x in e))
        self.assertEqual(w.row_join(e).rank(), 6)
        self.assertEqual(orbit_dimension(tuple(map(int, w))), orbit)
        self.assertIs(recognize(w, as_only=True), True)
        return e

    def test_closed_class_and_two_charts(self):
        self.assertEqual(key('extra', -1), key('mixed', 2))
        for full in [False, True]:
            self.assertEqual(representative('extra', -1, window=full),
                             representative('mixed', 2, window=full))
        self.check('mixed', 2, 58)
        self.check('mixed', -2, 58)
        self.assertEqual(describe('mixed', 2)['also']['parameter'], '-1')

    def test_jordan_has_the_same_closed_limit(self):
        self.assertNotEqual(key('jordan'), key('mixed', 2))
        self.check('jordan', None, 59)
        self.assertEqual(describe('jordan')['closed_limit']['parameter'], '2')
        w = split_window(*boundary_blocks(S, sp.S.Zero))
        v = sp.Matrix(16, 16, primitive(w.subs(S, 0)))
        self.assertIs(recognize(v, as_only=True), True)
        self.assertEqual(orbit_dimension(tuple(map(int, v))), 58)
        self.assertEqual(primitive(w.subs(S, 1)), tuple(representative('jordan', window=True)))

    def test_quadratic_and_split_parameters(self):
        for s in map(sp.Rational, (2, '4/9', -1)):
            a = 2*(s+1)/(s-1)
            self.assertEqual(self.check('mixed', a, 58), ordered_edge('mixed', s))
            self.assertEqual(self.check('extra', -s, 59), ordered_edge('extra', s))
            self.assertEqual(describe('extra', -s)['geometric_period'], 1 if s == -1 else 2)

    def test_isolated(self):
        e = self.check('isolated', None, 59)
        self.assertEqual(e, ordered_edge('isolated'))
        self.assertEqual(describe('isolated')['geometric_period'], 1)

    def test_normalized_frames(self):
        for name, n, bound in [('mixed', 29, 16), ('extra', 30, 19), ('isolated', 29, 12)]:
            variables, m, degree = edge_chart(name)
            self.assertEqual((len(variables), degree), (n, bound))
            self.assertEqual(set(variables), m.free_symbols)
            p = m.xreplace({x: 2 if x == S else 0 for x in variables})
            self.assertEqual(p.rank(), 6)
            self.assertTrue(all(x.is_Integer for x in p))

    def test_missing_and_invalid(self):
        for name, value in [('extra', '0'), ('extra', None), ('mixed', None),
                            ('isolated', 1), ('jordan', -1), ('other', 1)]:
            with self.assertRaises(ValueError):
                representative(name, value)


if __name__ == '__main__':
    unittest.main()
