"""Exact regression tests for the marked cubic pencil inverse (CP = R(1,3))."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from cubic_pencil_category import x, y, z, t, pencil, relations, smooth


class CubicPencilTests(unittest.TestCase):
    f = x**3+y**3+z**3

    def test_marked_class(self):
        g = self.f+t*x*y+t**2*z
        r = relations(-2*g+7*t**3, 4)
        self.assertEqual(pencil(r*(sp.eye(6)+sp.ones(6))), (g, -2))
        self.assertTrue(smooth(g))
        self.assertEqual(r.row_join(relations(g, -2)).rank(), 6)
        self.assertGreater(r.row_join(relations(g, 2)).rank(), 6)

    def test_zero_residue_exception(self):
        with self.assertRaisesRegex(ValueError, 'polar'):
            relations((x+y)**3+(x-y)**3+z**3, 0)
        self.assertEqual(relations(self.f-6*x*y*z, 0).rank(), 6)

    def test_singular_and_multiple(self):
        self.assertFalse(smooth(x*y*z))
        for a in [1, -1]:
            with self.assertRaisesRegex(ValueError, 'polar'):
                relations(6*x*y*z+t*x*y, a)
        g = x**3+t*x*z
        self.assertEqual(pencil(relations(g, 7)), (g, 7))

    def test_invalid_data(self):
        for g, a in [(x*t**2, 1), (x**3+1, 1), (self.f, 0.5), (x**3+0.5*t**3, 3),
                     (x**3+sp.sqrt(2)*z**3, 2), (1/x, 2)]:
            with self.assertRaises(ValueError):
                relations(g, a)
        with self.assertRaises(ValueError):
            pencil(sp.zeros(16, 6))

    def test_wrong_center(self):
        r = relations(self.f+t*y*z, 1)
        r[0, 0] += 1
        with self.assertRaisesRegex(ValueError, 'commutators'):
            pencil(r)
        swap = sp.eye(4)
        swap.row_swap(2, 3)
        with self.assertRaises(ValueError):
            pencil(sp.kronecker_product(swap, swap)*relations(self.f, 1))


if __name__ == '__main__':
    unittest.main()
