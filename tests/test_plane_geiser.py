"""Finite and positive-dimensional zero schemes of plane foliations."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_geiser import (x, y, z, X, u, from_seven, from_net, from_line, from_conic,
                          fixed_divisor, divergence_free, central, branch, smooth_branch)


class GeiserTests(unittest.TestCase):
    def test_radial_lift(self):
        f = sp.Matrix([y**2, z**2, x**2])
        self.assertEqual(divergence_free(f+(x+3*y)*X), f)
        self.assertEqual(branch(f), branch(f+(x+3*y)*X))
        with self.assertRaises(ValueError):
            fixed_divisor(x*X)

    def test_six_on_conic(self):
        points = [(1, t, t*t) for t in range(6)]+[(0, 1, 0)]
        with self.assertRaisesRegex(ValueError, 'conic'):
            from_seven(points)
        with self.assertRaisesRegex(ValueError, 'distinct'):
            from_seven(points[:-1]+[(2, 2, 2)])

    def test_nonreduced(self):
        f = sp.Matrix([y**2, z**2, 0])
        g = from_net(X.cross(f))
        self.assertEqual(branch(g), branch(f))
        self.assertTrue(central(g))
        self.assertFalse(smooth_branch(branch(g)))
        with self.assertRaisesRegex(ValueError, 'finite'):
            from_net([x*y**2, x*z**2, x**3])

    def test_triple_divisor(self):
        e = u**3
        for m in (1, u, u**2):
            v = from_line(e, m)
            self.assertEqual(fixed_divisor(v), {1: x, u: y, u**2: z}[m])
            self.assertEqual(central(v), m == u**2)
        for g, m in [(u**2, u), (e, 0), (e, e), (e, u+1), (e, 1.5*u)]:
            with self.assertRaises(ValueError):
                from_line(g, m)

    def test_conic_point(self):
        f = from_conic(x**2, [0, 1, 0])
        self.assertTrue(central(f))
        self.assertFalse(central(from_conic(x**2, [1, 0, 0])))
        with self.assertRaisesRegex(ValueError, 'finite'):
            branch(f)
        for g, p in [(0, (1, 2, 3)), (x**2, (0, 0, 0)), (x, (1, 2, 3)), (x*y, (1.1, 2, 3))]:
            with self.assertRaises(ValueError):
                from_conic(g, p)


if __name__ == '__main__':
    unittest.main()
