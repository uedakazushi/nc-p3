"""Geometric target offsets and the split nodal chart over QQ."""
from importlib.util import find_spec
from pathlib import Path
from shutil import which
import sys
import unittest
from unittest.mock import patch

from sympy import Rational, kronecker_product

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
from nodal_shifts import Z, compare, equation, matrices, parameters, rotated
from verify_nodal_quartic_orbits import frame
HAS_FLINT = find_spec('flint') is not None
HAS_SINGULAR = which('Singular') is not None
if HAS_FLINT:
    from edge_comparison import Edge
    from verify_edge_shifts import changed, nodal_edges, walsh_edges


class NodalShiftTests(unittest.TestCase):
    def test_domains(self):
        for values in [(0, 2, 3), (1, 0, 0), (4, 8, 2), (2, 1)]:
            with self.assertRaises(ValueError):
                compare(values)
        with self.assertRaises(ValueError):
            rotated((2, 0, 0), 4)

    def test_distinct_periods(self):
        for d, expected in [(2, 4), (4, 2), (16, 1), (-1, 2)]:
            out = compare((d, 0, 0))
            self.assertEqual(out['minimum_period'], 1)
            self.assertEqual(out['rational_period'], expected)
        self.assertEqual(compare((-1, 2, 2))['rational_period'], 4)
        self.assertEqual(compare((-1, 2, -2))['rational_period'], 2)

    def test_oriented_quadratics(self):
        a = (4, 1, 3)
        b = (4, 6, Rational(1, 2))
        self.assertEqual(equation(a, b, 1, False).as_expr(), Z**2-2)
        self.assertEqual(equation(a, b, 3, False).as_expr(), Z**2-8)
        self.assertEqual(compare(a, b)['rational_shifts'], [])
        self.assertEqual(compare(a, (4, 2, 3))['matching_shifts'], [])

    def test_inversion(self):
        a = parameters((4, 1, 3))
        b = parameters(('1/4', '3/16', '1/16'))
        self.assertEqual(equation(a, b, 0, True).as_expr(), Z**2-1)
        self.assertEqual(equation(a, b, 0, False).degree(), 0)
        g, h = matrices(a[0], b[0], 0, True, 1)
        self.assertEqual((frame(*a)*kronecker_product(g, h).T).col_join(frame(*b)).rank(), 6)


@unittest.skipUnless(HAS_FLINT and HAS_SINGULAR, 'requires python-flint and Singular')
class EdgeShiftTests(unittest.TestCase):
    def test_nodal_comparison(self):
        a, b, _, _, c = nodal_edges()
        x, y, z = map(Edge, [a, changed(b), c])
        with patch('edge_comparison.complete', side_effect=AssertionError):
            self.assertFalse(x.isomorphic(y))
            self.assertEqual(x.matching_shifts(y), [1, 3])
            self.assertEqual(y.matching_shifts(x), [1, 3])
            self.assertEqual(x.matching_shifts(x), [0, 2])
            self.assertEqual(x.matching_shifts(z), [])

    def test_unrestricted_diagonal(self):
        x = Edge(frame(*parameters((4, 0, 0))))
        self.assertFalse(x._fixed_frame(1))
        self.assertEqual(list(map(len, x._spaces(x))), [16, 16])
        self.assertEqual(x.minimum_period(), 1)

    @unittest.skipUnless(find_spec('numpy'), 'uses residue certificate')
    def test_walsh_orientation(self):
        cuts = walsh_edges()
        x, y = Edge(next(cuts)), Edge(next(cuts))
        self.assertEqual(x.matching_shifts(y), [3])
        self.assertEqual(y.matching_shifts(x), [1])
        self.assertEqual(x.matching_shifts(x), [0])
