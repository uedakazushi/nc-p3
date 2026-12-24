"""Mixed Bell indexed forms, rational periods and minimal one-shift fields."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
if find_spec('flint'):
    from mixed_exchange import MinusTwo, PlusTwo
    from mixed_forms import Diagonal, carries
    from mixed_indexed import (Nonsplit, compare, fields, identify, isomorphism,
                               ordinary, shifts)
    from verify_mixed_indexed import over_field, symbolic, translated


@unittest.skipUnless(find_spec('flint'), 'requires python-flint')
class IndexedTests(unittest.TestCase):
    def test_input(self):
        for args in [(-2, 0), (2, 1), (-2, 3, 1, 1), (3, -5), (3.0, 5)]:
            with self.assertRaises(ValueError):
                Nonsplit(*args)
        with self.assertRaisesRegex(ValueError, 'rank six'):
            identify(sp.zeros(16, 6))
        with self.assertRaises(TypeError):
            Nonsplit(3, 5).translate(0.5)
        self.assertEqual(Nonsplit(2, -12), Nonsplit(2, -3))
        self.assertEqual(Nonsplit(3, 20), Nonsplit(3, 5))

    def test_step(self):
        symbolic()
        translated(Nonsplit(0, -4, 2, 3))
        translated(Nonsplit(-2, -1, 2, 3))

    def test_two_minimal_fields(self):
        x = Nonsplit(-2, 2, 1, 3)
        self.assertIsNone(ordinary(x.edge()))
        self.assertEqual(fields(x), (-2, 2))
        lifts = shifts(x.edge())
        self.assertEqual(tuple(lifts), fields(x))
        for d, (y, maps) in lifts.items():
            over_field(x.edge(), y, maps, d)

    def test_forget(self):
        for x in (MinusTwo(2, 1, -3), PlusTwo(3, 1, -3), Diagonal(2, 3, 5, 1, 3)):
            y, pair = ordinary(x.edge())
            self.assertTrue(carries(y.edge(), x.edge(), *pair))
        self.assertIsNone(ordinary(Nonsplit(2, -1).edge()))

    def test_comparison(self):
        x = Nonsplit(-2, 2, 1, 3)
        for y in [Nonsplit(-2, 2, 3, 1), Nonsplit(-2, 2, 7, 9)]:
            self.assertTrue(carries(x.edge(), y.edge(), *compare(x, y)))
        for y in [Nonsplit(-2, 3, 1, 3), Nonsplit(-2, 2), Nonsplit(2, 2), Diagonal(1)]:
            self.assertIsNone(compare(x, y))
        a = sp.Matrix(4, 4, lambda i, j: (i+1)**j)
        e = sp.kronecker_product(a, a.T)*x.edge()
        self.assertTrue(carries(x.edge(), e, *isomorphism(x.edge(), e)))
        self.assertIsNone(isomorphism(e, x.translate(1).edge()))
