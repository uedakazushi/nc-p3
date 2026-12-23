"""Graded fibres of the fixed exceptional split representatives."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
HAS_FLINT = find_spec('flint') is not None
if HAS_FLINT:
    import sympy as sp
    from component_charts import row_rank
    from indexed_comparison import rotate
    from split_graded import (I4, N, compare, datum, describe, linear_order, nakayama,
                              relations, top_line, torus, window)
    from verify_split_graded import verify_shifts, verify_stabilizers


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class SplitGradedTests(unittest.TestCase):
    def test_five_shifts(self):
        verify_shifts()
        verify_stabilizers()

    def test_jordan_sign_and_twists(self):
        p = datum('jordan', 1, 2)
        for q in [datum('jordan', -1, 2), datum('jordan', 1, -2)]:
            self.assertFalse(compare(p, q)['geometric_graded_isomorphism'])
            self.assertTrue(compare(p, q)['rational_right_twist'])
            self.assertEqual(nakayama(p), nakayama(q))
        self.assertEqual(linear_order(p), 'infinite')
        self.assertEqual(linear_order(datum('jordan', -1, -1)), 4)

    def test_isolated_cyclic(self):
        p, q = datum('isolated', 1, 0), datum('isolated', 0, 1)
        self.assertEqual(nakayama(p), I4)
        self.assertEqual(nakayama(q), I4)
        self.assertEqual(window(p), tuple(-x for x in rotate(window(p), 3)))
        self.assertFalse(compare(p, q)['rational_graded_isomorphism'])
        self.assertTrue(compare(p, q)['rational_right_twist'])

    def test_isolated_parameters(self):
        for a in (1, -1, 3, -3):
            p = datum('isolated', a, 1)
            self.assertEqual(p, datum('isolated', 2*a, 2))
            self.assertEqual(linear_order(p), 3)
            self.assertEqual(nakayama(p)**3, I4)
            self.assertNotEqual(nakayama(p), I4)
        self.assertEqual(linear_order(datum('isolated', 1, '-2/5')), 'infinite')

    def test_two_eighth_classes(self):
        p, q = [datum('eighth', j, 2, 1) for j in (0, 2)]
        self.assertEqual(nakayama(p), nakayama(q))
        self.assertEqual(nakayama(p)**4, -I4)
        self.assertEqual(linear_order(q), 8)
        self.assertTrue(compare(p, q)['indexed_isomorphism'])
        self.assertFalse(compare(p, q)['geometric_graded_isomorphism'])
        self.assertFalse(compare(p, q)['rational_right_twist'])
        for a in (p, q):
            k = sp.kronecker_product(N, N)-sp.eye(16)
            self.assertEqual(6-row_rank((k*relations(a)).tolist()), a[1])

    def test_square_classes(self):
        p = datum('eighth', 2, 1, 0)
        q = datum('eighth', 2, 1, 1)
        r = datum('eighth', 2, 3, 4)
        self.assertEqual(describe(q)['norm_square_class'], '2')
        self.assertTrue(compare(p, r)['rational_graded_isomorphism'])
        self.assertFalse(compare(p, q)['rational_graded_isomorphism'])
        self.assertTrue(compare(p, q)['geometric_graded_isomorphism'])
        g = torus(-1, 2, -1)
        both = relations(r).row_join(sp.kronecker_product(g, g)*relations(p))
        self.assertEqual(row_rank(both.tolist()), 6)

    def test_twisted_last_edge(self):
        p = datum('jordan', -1, '-5/3')
        r = relations(p)
        v = window(p)
        w = sp.Matrix(16, 16, rotate(v, 3))
        self.assertNotEqual(row_rank(w.row_join(r).tolist()), 6)
        seam = sp.kronecker_product(I4, nakayama(p))*r
        self.assertEqual(row_rank(w.row_join(seam).tolist()), 6)

    def test_parameters_rejected(self):
        for args in [('jordan', 0, 1), ('jordan', -1, 0), ('isolated', 0, 0),
                     ('eighth', 1, 1, 0), ('eighth', 0, 0, 0), ('extra', 1, 0),
                     ('isolated', 'x', 1), ('jordan', 1, '1/0'), ('isolated', 1)]:
            with self.assertRaises((ValueError, TypeError, ZeroDivisionError)):
                datum(*args)
        for r in [sp.zeros(16, 6), sp.eye(16)[:, :6]]:
            with self.assertRaises(ValueError):
                top_line(r)
