"""Rational tests for the two exchange rows of the mixed graded fiber."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
if find_spec('flint'):
    from mixed_exchange import MinusTwo, PlusTwo, compare, identify
    from mixed_forms import Diagonal, carries, identify as diagonal
    from split_inverse import Outside
    from verify_mixed_exchange import symbolic


@unittest.skipUnless(find_spec('flint'), 'requires python-flint')
class ExchangeTests(unittest.TestCase):
    def test_exact(self):
        for cls, data in [(MinusTwo, (0, 0)), (MinusTwo, (0, 1, 0)), (PlusTwo, (0,)),
                          (PlusTwo, (1, 0, 0)), (PlusTwo, (1.5,)), (MinusTwo, (1, 2.0))]:
            with self.assertRaises(ValueError):
                cls(*data)
        with self.assertRaisesRegex(ValueError, 'rank six'):
            identify(sp.zeros(16, 6))

    def test_formulas(self):
        symbolic()

    def test_square_classes(self):
        a = MinusTwo(1, 0, 3)
        b = PlusTwo(1, 1, -1)
        for x, y in [(a, b), (a, MinusTwo(1, 0, -3)), (a, MinusTwo(1, 1, 3)),
                     (b, PlusTwo(2)), (b, PlusTwo(1, 1, 0))]:
            self.assertIsNone(compare(x, y))
        for x, y in [(a, MinusTwo(-1, 0, 12)), (b, PlusTwo(1, -2, 2)),
                     (b, PlusTwo(1, 1, 1))]:
            g = compare(x, y)
            self.assertTrue(carries(x.edge(), y.edge(), g, g))

    def test_inverse(self):
        g = sp.Matrix(4, 4, lambda i, j: (i+1)**j)
        for x in (MinusTwo(0, 2, -7), PlusTwo(-1, 0, 3)):
            edge = sp.kronecker_product(g, g)*x.edge()*sp.eye(6)[:, ::-1]
            y, f = identify(edge)
            self.assertTrue(carries(y.edge(), edge, f, f))
            self.assertIsNotNone(compare(x, y))
            with self.assertRaises(Outside):
                identify(sp.kronecker_product(g, sp.eye(4))*x.edge())

    def test_different_rows(self):
        for x in (MinusTwo(1, 0), PlusTwo(1)):
            with self.assertRaises(Outside):
                diagonal(x.edge())
            with self.assertRaises(Outside):
                identify(Diagonal(-x.m//2).edge())
