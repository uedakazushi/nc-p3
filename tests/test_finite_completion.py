"""Finite unmarked edges, exact quotient arithmetic and both signs at a place."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
HAS_FLINT = find_spec('flint') is not None
HAS_NUMPY = find_spec('numpy') is not None
if HAS_FLINT:
    from flint import fmpq, fmpq_poly
    from edge_field import Linear, ONE, ZERO, edges_of, pointed, top_tests
    from edge_sites import pair, section, support
    from finite_completion import check_edge, complete, places, rank_rejection, residue_value
    from verify_finite_completion import (columns, compare_outer, examples, pure_rows,
                                           rational_top, relations, unpack, walsh_sample)


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class FiniteCompletionTests(unittest.TestCase):
    def test_nonfinite(self):
        r = list(examples())[-1][1]
        self.assertEqual(complete(r), dict(finite=False, geometric_as=None))

    def test_rational_completion_at_conjugate_double_points(self):
        r = relations(-4)
        self.assertEqual([(q.degree(), n) for q, n in support(section(r)).factors()], [(10, 2)])
        result = complete(r, window=True)
        field, top = unpack(result)
        self.assertEqual(result['memberships'], ['B'])
        self.assertEqual(field.degree, 1)
        self.assertTrue(check_edge(field, edges_of(top, field), r))

    def test_singular_line_is_not_a_reflection(self):
        r = pure_rows(1)
        result = complete(r)
        self.assertEqual(result['alternation_rank'], 20)
        self.assertEqual(result['test'], 'singular-gram-kernel')
        self.assertFalse(result['geometric_as'])

    def test_rank_certificate_and_exact_rejection(self):
        r = columns(walsh_sample().columnspace()).T
        r[0, 1] += 1
        if HAS_NUMPY:
            result = complete(r)
            self.assertEqual(result['test'], 'rank-48')
            self.assertFalse(result['geometric_as'])
        with patch('finite_completion.np', None):
            result = complete(r)
        self.assertEqual(result['test'], 'fixed-mark')
        self.assertFalse(result['geometric_as'])

    def test_bad_primes(self):
        q = fmpq_poly([-65521, 0, 1])
        self.assertEqual(list(places(q, 1)), [])
        with self.assertRaises(ZeroDivisionError):
            residue_value(fmpq_poly([fmpq(1, 65521)]), 65521, 0)

    def test_scalar_restriction_and_sparse_quotients(self):
        z = fmpq_poly([0, 1])
        for q in [z, z**2-2, z**3-3]:
            field = Linear(q)
            a = z % q
            rows = [{1: ONE, 3: a+1, 5: a*a % q+1},
                    {1: a+2, 4: ONE, 7: a-2}, {3: a+4, 5: ONE}]
            small = field.quotient(rows, 9)
            self.assertEqual(small, field._blocks(rows, 9))
            for row in rows:
                r = {}
                for k, x in row.items():
                    field.add(r, small[1][k], x)
                self.assertFalse(r)

    def test_two_distinct_fields(self):
        w = walsh_sample()
        r = columns(w.columnspace()).T
        d = support(section(r))
        for q, e in d.factors()[:2]:
            self.assertEqual((q.degree(), e), (2, 1))
            field = Linear(q)
            a, b = pair(r, d, q)
            top = pointed(r, a, b, field)
            self.assertIsNone(rank_rejection(r, a, b, q))
            self.assertTrue(top_tests(top, field))
            self.assertTrue(check_edge(field, edges_of(top, field), r))
            compare_outer(field, rational_top(w), top)
            self.assertIsNone(edges_of([ZERO]*256, field))

    @unittest.skipUnless(HAS_NUMPY, 'residue certificate requires numpy')
    def test_algebraic_output(self):
        w = walsh_sample()
        r = columns(w.columnspace()).T
        outcome = complete(r, window=True)
        self.assertEqual(outcome['memberships'], ['W'])
        self.assertEqual(outcome['test'], 'residue-center')
        field, top = unpack(outcome)
        self.assertEqual(residue_value(field.q, outcome['prime'], outcome['root']), 0)
        compare_outer(field, rational_top(w), top)
