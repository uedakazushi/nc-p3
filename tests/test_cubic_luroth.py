from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from cubic_luroth import (F, Q, x, pencil, at, inverse, comparison,
                          trace_example, determinant, smooth)


class CubicLuroth(unittest.TestCase):
    def test_inverse(self):
        a, b = pencil(F)
        self.assertNotEqual(sp.resultant(at(a, x), at(b, x), x), 0)
        self.assertTrue(a[0] or b[0])
        # The generator of the one-dimensional kernel has no preferred sign.
        self.assertIn(inverse(a, b), (F, tuple(-x for x in F)))

    def test_trace(self):
        self.assertEqual(comparison(F), sp.Rational(1, 119))

    def test_triple(self):
        triple, _, _ = trace_example()
        d = determinant(triple)
        self.assertTrue(smooth(d, Q))
        self.assertEqual(d.subs(dict(zip(Q, (1, 0, 0)))), 0)

    def test_singular(self):
        _, a, b = trace_example()
        for f, q in ((a, (1, 0, 0)), (b, (1, -1, 0))):
            point = dict(zip(Q, q))
            self.assertTrue(all(determinant(f).diff(u).subs(point) == 0 for u in Q))
