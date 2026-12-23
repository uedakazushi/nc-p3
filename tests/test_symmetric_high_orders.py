"""Finite symmetries in the commutative quadratic CI chart."""
from importlib.util import find_spec
from pathlib import Path
from shutil import which
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
from verify_symmetric_high_orders import (MIXED, W, X, Y, Z, eight, element_orders, five,
                                          lattice, relations, seven, socle, tangent)
HAS_FLINT = find_spec('flint') is not None
HAS_SINGULAR = which('Singular') is not None
if HAS_FLINT:
    from edge_comparison import Edge


class SymmetricHighOrderTests(unittest.TestCase):
    def test_weights(self):
        self.assertEqual(lattice(6), [(0, 1, 2, 3), (0, 1, 2, 4)])
        for n in [7, 8]:
            self.assertEqual(lattice(n), [(0, 1, 2, 4)])

    def test_finest_partition(self):
        for m in MIXED:
            self.assertEqual(tangent(eight(m)), (15, 2 if m == Z*W else 1))
        self.assertEqual(tangent(seven()), (15, 1))

    def test_trace(self):
        for forms in [seven(), *(eight(m) for m in MIXED), five(16)]:
            t, values = socle(forms)
            self.assertEqual(values[t], 1)
            self.assertEqual(relations(forms).rank(), 6)

    @unittest.skipUnless(HAS_FLINT and HAS_SINGULAR, 'requires python-flint and Singular')
    def test_twists(self):
        for m, expected in [(X*Y, {2: 8}), (Z*W, {1: 1, 2: 1, 4: 2, 8: 4})]:
            forms = eight(m)
            edge = Edge(relations(forms))
            maps = edge.projective_maps(edge)
            self.assertEqual(maps.count, 8)
            counts = element_orders(forms, maps.record())
            actual = {}
            for (d, order), size in counts.items():
                self.assertIn(d, (1, 2, 4, 8))
                actual[order] = actual.get(order, 0)+size
            self.assertEqual(actual, expected)
