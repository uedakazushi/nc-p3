"""Descent to one shared position and ordinary lifts from a single edge."""
from importlib.util import find_spec
from pathlib import Path
from shutil import which
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
HAS_FLINT = find_spec('flint') is not None
HAS_SINGULAR = which('Singular') is not None
if HAS_FLINT:
    from flint import fmpq_mat, fmpq_poly
    from edge_comparison import Edge
    from edge_field import ONE, ZERO
    from edge_odd import OddMaps, _project, graded_relations, inverse
    from verify_edge_completion import anisotropic
    from verify_edge_odd import verify_lifts, verify_nodal, verify_symmetric
    from verify_edge_shifts import nodal_edges


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class OddMapTests(unittest.TestCase):
    def test_repeated_projections(self):
        # Two copies of each point of a separable quadratic algebra.
        a = fmpq_mat([[int(i == j) for i in range(4)] for j in range(4)])
        b = fmpq_mat([[0, 2, 0, 0], [1, 0, 0, 0], [0, 0, 0, 2], [0, 0, 1, 0]])
        f, co = _project(0, [a, b], 2)
        self.assertEqual(f.degree(), 2)
        self.assertEqual(len(f.factor()[1]), 1)
        u, v = [fmpq_poly(row) for row in co.tolist()]
        self.assertFalse((v*v-2*u*u) % f)
        self.assertEqual(f.gcd(u), ONE)
        with self.assertRaises(ArithmeticError):
            _project(0, [a, b], 3)

    def test_nonconstant_inverse(self):
        z = fmpq_poly([0, 1])
        f = z**3-1
        g = [z if i == j else ONE if j == i+1 else ZERO for i in range(4) for j in range(4)]
        h = inverse(g, f)
        for i in range(4):
            for j in range(4):
                v = sum((g[4*i+k]*h[4*k+j] for k in range(4)), ZERO)
                self.assertEqual(v % f, int(i == j))
        with self.assertRaises(ArithmeticError):
            inverse(g, z)

    def test_empty_and_infinite(self):
        x = Edge(anisotropic())
        self.assertIsNone(x.neighbor_maps(x, 3))
        self.assertIsNone(graded_relations(x.inner, None))
        self.assertEqual(graded_relations(x.inner, OddMaps.empty(1)), [])
        self.assertNotIn('matrix', OddMaps.empty(3).record())
        with self.assertRaises(ValueError):
            x.neighbor_maps(x, 2)

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_opposite_branches(self):
        verify_nodal()

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_symmetric_shift(self):
        verify_symmetric()

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular')
    def test_marked_presentations(self):
        verify_lifts()
        x = Edge(next(nodal_edges()))
        self.assertEqual(x.neighbor_maps(x).count, 0)
