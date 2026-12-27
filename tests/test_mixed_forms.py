"""Rational graded and indexed comparisons on the harmonic six-line component H_6."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
if find_spec('flint'):
    from mixed_forms import Diagonal, carries, compare, identify
    from split_inverse import Outside
    from verify_mixed_forms import symbolic


@unittest.skipUnless(find_spec('flint'), 'requires python-flint')
class MixedFormsTests(unittest.TestCase):
    def test_exact(self):
        with self.assertRaisesRegex(ValueError, 'rational'):
            Diagonal(1.5)
        for values in [(0,), (1, 1, 1, 1, 1), (4, 1, 1, 1, -2)]:
            with self.assertRaisesRegex(ValueError, 'nonzero'):
                Diagonal(*values)
        with self.assertRaisesRegex(ValueError, 'rank six'):
            identify(sp.zeros(16, 6))

    def test_formulas(self):
        symbolic()

    def test_exchange(self):
        for q, same in [(1, True), (-1, True), (2, False)]:
            x, y = Diagonal(q), Diagonal(q, 1, 1, 0, 1)
            self.assertEqual(compare(x, y, indexed=True) is not None, same)
            self.assertEqual(compare(x, y) is not None, q == -1)
        x = Diagonal(2, 3, 5, 1, 3)
        y = Diagonal(sp.Rational(1, 2), -2, 7, 3, 1)
        self.assertIsNone(compare(x, y))
        self.assertTrue(carries(x.edge(), y.edge(), *compare(x, y, indexed=True)))

    def test_inverse(self):
        x = Diagonal(2, 3, 5, 1, 3)
        g = sp.Matrix(4, 4, lambda i, j: (i+1)**j)
        edge = sp.kronecker_product(g, g)*x.edge()*sp.eye(6)[:, ::-1]
        y, f = identify(edge)
        self.assertEqual(x.triple, y.triple)
        self.assertTrue(carries(y.edge(), edge, f, f))
        self.assertTrue(carries(x.edge(), y.edge(), *compare(x, y)))
        self.assertFalse(carries(edge, sp.zeros(16, 6), g, g))
        with self.assertRaises(Outside):
            identify(sp.kronecker_product(g, sp.eye(4))*x.edge())
