"""Comparison from unmarked edges and the one-sided adjoint test."""
from importlib.util import find_spec
from pathlib import Path
from shutil import which
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
HAS_FLINT = find_spec('flint') is not None
HAS_SINGULAR = which('Singular') is not None
if HAS_FLINT:
    from flint import fmpq_poly
    from sympy import Rational, kronecker_product
    from edge_comparison import Edge, RATIONAL, _inner, _rational
    from edge_corner import (ID, PAIRS, _binary_equations, _eliminate, constraints,
                             nonsingular, partner, reverse)
    from edge_field import I, ONE, ZERO, Linear
    from verify_edge_comparison import check_adjoint, two_fields, walsh_maps
    from verify_edge_completion import anisotropic, cyclic, examples, eye
    from verify_finite_completion import columns
    from verify_positive_rank_recognition import skew


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class EdgeComparisonTests(unittest.TestCase):
    def test_corner_ranks(self):
        check_adjoint()

    def test_partner_and_reversal(self):
        r = _inner(list(examples())[-1][1])
        for edge in (r, reverse(r)):
            maps = constraints(edge, edge, RATIONAL)
            self.assertEqual(partner(ID, maps, RATIONAL), ID)
            self.assertIsNone(partner([ZERO]*16, maps, RATIONAL))
            self.assertTrue(nonsingular(ID, RATIONAL))

    def test_unequal_point_fields(self):
        a = Edge(anisotropic())
        b = Edge(cyclic())
        self.assertNotEqual(a.field.q, b.field.q)
        self.assertFalse(a.isomorphic(b))
        self.assertEqual((a.dimension, b.dimension), (28, 27))
        self.assertEqual((a.minimum_period(), b.minimum_period()), (1, 1))
        with self.assertRaises(ArithmeticError):
            _rational(fmpq_poly([0, 1]))

    def test_invalid_edge(self):
        with self.assertRaisesRegex(ValueError, 'AS completion'):
            Edge(eye(16)[:6, :])

    def test_zero_quartic(self):
        q = [[1]*4 for _ in I]
        q[1][2], q[1][3], q[2][3] = 2, Rational(-7, 2), Rational(3, 16)
        # This chart selects a fixed mark, so the quartic test is independent of Singular.
        a = eye(4)
        a[1, 0] = 1
        x = Edge(columns(skew(q).columnspace()).T*kronecker_product(a, eye(4)).T)
        self.assertFalse(x.quartic)
        self.assertEqual(x.signature(1), ())
        self.assertEqual(x.minimum_period(), 1)

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_split_and_nonsplit_elimination(self):
        z = fmpq_poly([0, 1])
        v = [[ONE if i == j and (i//2) == q else ZERO for i, j in PAIRS] for q in (0, 1)]
        for f, c in ((RATIONAL, '2'), (Linear(z*z-2), 'b')):
            eqs = ['x(1)*y(2)-x(2)*y(1)', f'x(1)*y(1)-{c}*x(2)*y(2)']
            self.assertTrue(_eliminate(f, eqs, v, v))
            self.assertFalse(_eliminate(f, eqs+['x(1)*y(2)'], v, v))

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_bilinear_matrix_conventions(self):
        r = _inner(list(examples())[-2][1])
        forms = constraints(r, r, RATIONAL)
        v = [[ONE if i == j and (i//2) == q else ZERO for i, j in PAIRS] for q in (0, 1)]
        w = [[x*(-1)**(k//4) for k, x in enumerate(row)] for row in v]
        self.assertTrue(_eliminate(RATIONAL, _binary_equations(RATIONAL, forms, v, v), v, v))
        self.assertFalse(_eliminate(RATIONAL, _binary_equations(RATIONAL, forms, v, w), v, w))

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_two_distinct_quadratic_fields(self):
        if find_spec('numpy') is None:
            self.skipTest('numpy needed for fast AS recognition of this example')
        r, s, a, b = two_fields()
        p, q = Edge(r), Edge(s)
        self.assertEqual(p.minimum_period(), 4)
        self.assertNotEqual(p.field.q, q.field.q)
        with patch('edge_comparison.complete', side_effect=AssertionError):
            self.assertTrue(p.isomorphic(q))
        self.assertIn((a, b), walsh_maps(p, q))
