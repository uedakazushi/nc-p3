"""Trace-adjoint conjugation and filtering by the original edge."""
from importlib.util import find_spec
from pathlib import Path
import shutil
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
HAS_FLINT = find_spec('flint') is not None
HAS_SINGULAR = shutil.which('Singular') is not None
if HAS_FLINT:
    from flint import fmpq, fmpq_mat, fmpq_poly
    from sympy import eye
    from edge_adjoint import _join, _root, _shuffle
    from edge_comparison import Edge, RATIONAL
    from edge_corner import ID, PAIRS
    from edge_field import ONE, ZERO, Linear
    from edge_spectrum import Z
    from verify_edge_adjoint import polygon


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class AdjointTests(unittest.TestCase):
    def test_root(self):
        t = fmpq_poly([0, 1])
        q = Linear(fmpq_poly([fmpq(5, 2), -3, 1]))
        for y in (ZERO, ONE, t, 2*t-3, t+9, t/2-1):
            x = q.times(y, y)
            self.assertIn(_root(x, q), [y, -y])
        self.assertIsNone(_root(2*ONE, q))
        self.assertIsNone(_root(t, q))
        self.assertIsNone(_root(-ONE, RATIONAL))
        self.assertEqual(_root(ONE/9, RATIONAL), ONE/3)
        self.assertIsNone(_root(ONE, Linear(t**3-2)))

    def test_trace_dual_bases(self):
        t = fmpq_mat(16, 16, [fmpq((i*i+3*i-2) % 47, 31) for i in range(256)])
        x = fmpq_mat(4, 4, [fmpq((k*k+1) % 23, 7) for k in range(16)])
        v = fmpq_mat(4, 4)
        for k, (i, j) in enumerate(PAIRS):
            r = fmpq_mat(4, 4)
            r[j, i] = 1
            v += fmpq_mat(4, 4, [t[u, k] for u in range(16)])*x*r
        self.assertEqual((_shuffle(t)*fmpq_mat(16, 1, x.entries())).entries(), v.entries())

    def test_disjoint_factors(self):
        t = fmpq_poly([0, 1])
        self.assertEqual(_join([]).count, 0)
        h = list(ID)
        h[1] = t
        a = _join([(t-1, ID, ID), (t*t+1, h, ID)])
        self.assertEqual(a.count, 3)
        self.assertEqual(a.left.subs(Z, 1), eye(4))
        self.assertEqual(a.right, eye(4))
        self.assertEqual(a.left[0, 1], Z-(Z**2+1)/2)

    @unittest.skipUnless(HAS_SINGULAR, 'requires Singular for AS recognition')
    def test_polygons(self):
        for d, rational in [(-4, 8), (4, 4)]:
            e = Edge(polygon(d, None, 8))
            with patch('edge_etale._solve', side_effect=AssertionError), \
                    patch('edge_corner._eliminate', side_effect=AssertionError):
                self.assertEqual(e.projective_maps(e).count, 8)
                shift = e.neighbor_maps(e)
                self.assertEqual(shift.count, 8)
                self.assertEqual(len(shift.polynomial.roots()), rational)
                data = e._classes(shift)
                fields = sorted((f['degree'], f['minimum_lift_degree'], f['orbit_size'])
                                for f in data['families'])
                self.assertEqual(fields, [(1, 1, 1)]*8 if d < 0 else
                                 [(1, 1, 2)]*2+[(1, 2, 2)]*2)


if __name__ == '__main__':
    unittest.main()
