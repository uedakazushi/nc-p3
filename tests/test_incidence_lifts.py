"""Arithmetic on the regular negative period-one planes."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

from sympy import Rational

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
if find_spec('flint'):
    from incidence_lifts import conic, lift_data, ordinary, plane, quadric
    from verify_incidence_lifts import identities


@unittest.skipUnless(find_spec('flint'), 'requires python-flint')
class IncidenceLiftTests(unittest.TestCase):
    def test_formulas(self):
        identities()

    def test_two_planes(self):
        cases = [
            (quadric(2, 6, 0, 1, Rational(1, 4)), 6, Rational(3, 8)),
            (conic(1, (1, 1), Rational(2, 3), Rational(5, 3)), 1, Rational(1, 25)),
        ]
        for (coordinates, x), eta, delta in cases:
            self.assertEqual(eta*x*x, delta)
            for second in (True, False):
                values = plane(*coordinates, second=second)
                self.assertEqual(lift_data(values)[0], delta)
                matrix = {bits: edge for bits, _, edge in ordinary(values)}
                self.assertEqual(len(matrix), 4)
                for edge in matrix.values():
                    self.assertEqual(edge.rank(), 6)
                    self.assertEqual(all(v.is_Rational for v in edge), eta == 1)

    def test_invalid(self):
        with self.assertRaisesRegex(ValueError, 'rational'):
            plane(2, 1.0, 1, 3)
        with self.assertRaisesRegex(ValueError, 'point'):
            conic(3, (1, 1), 0, 2)
        with self.assertRaisesRegex(ValueError, 'open subset'):
            lift_data(plane(2, 1, 1, 1))
        with self.assertRaisesRegex(ValueError, 'zero determinant'):
            quadric(2, 1, 1, 2, 1)
