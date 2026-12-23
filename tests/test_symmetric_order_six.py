"""Order-six symmetries of commutative quadratic complete intersections."""
from importlib.util import find_spec
from pathlib import Path
from shutil import which
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
from verify_symmetric_order_six import VARS, counts, element_orders, forms, relations, tangent
HAS_FLINT = find_spec('flint') is not None
HAS_SINGULAR = which('Singular') is not None
if HAS_FLINT:
    from verify_edge_etale import check_pair, direct


class SymmetricOrderSixTests(unittest.TestCase):
    def test_base_points(self):
        for row in (1, 2, 3):
            for t in [None, 0, 1, 2]:
                self.assertEqual(sp.groebner(forms(row, t), *VARS).is_zero_dimensional, t != 1)
        with self.assertRaises(ValueError):
            forms(4, 2)

    def test_components(self):
        for row in (1, 2, 3):
            for t in [None, 0, 4, -8]:
                self.assertEqual(tangent(forms(row, t)), (15, 2 if row == 3 else 1))

    def test_table(self):
        for row in (1, 2, 3):
            self.assertEqual(sum(counts(row, None).values()), 6)
            self.assertEqual(sum(counts(row, 0).values()), 12)
        for row, t in [(1, 16), (2, sp.Rational(32, 5))]:
            values = counts(row, t)
            self.assertEqual(sum(values.values()), 120)
            self.assertEqual(values[5, 10], 24)
            self.assertEqual(values.get((2, 1), 0), 10 if row == 1 else 0)

    @unittest.skipUnless(HAS_FLINT and HAS_SINGULAR, 'requires python-flint and Singular')
    def test_exceptional_twists(self):
        f = forms(1, -2)
        edge = relations(f)
        record = direct(edge, edge).record()
        self.assertEqual(record['count'], 48)
        check_pair(edge, edge, record)
        self.assertEqual(element_orders(f, record), counts(1, -2))
