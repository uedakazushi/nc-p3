import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from coble_sections import (  # noqa: E402
    PLANE, PROJECTION, a, node_basis, p, plane_equations, sextic_map, u,
)


class TestCoble(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = plane_equations()

    def test_syzygy(self):
        conic, section, k = sextic_map()
        self.assertEqual(PROJECTION*sp.Matrix([u**i for i in range(5)]), section)
        self.assertEqual(max(sp.degree(f, u) for f in k), 6)
        self.assertEqual(k.dot(conic).expand(), 0)

    def test_ten_pairs(self):
        gb = node_basis()
        poly = sp.Poly(gb.polys[-1].as_expr(), a)
        self.assertTrue(poly.is_sqf)
        self.assertEqual(poly.degree(), 10)
        self.assertEqual(sp.gcd(poly, sp.Poly(gb.reduce(a*a-4*p)[1], a)).degree(), 0)

    def test_degree_and_position(self):
        q, branch, g, w = self.data
        self.assertEqual(len(q), 5)
        self.assertEqual([f.total_degree() for f in g], [7]*6)
        self.assertEqual(w.total_degree(), 10)
        for linear, f in zip(PLANE, g[:3]):
            self.assertEqual(f, branch*sp.Poly(linear, *PLANE))
        self.assertFalse(g[3].rem(branch).is_zero)

    def test_two_plane_systems(self):
        quartics, _, g, _ = self.data
        z = [f.as_expr() for f in quartics]
        self.assertEqual((z[0]*PLANE[0]+z[1]*PLANE[1]+z[2]*PLANE[2]).expand(), 0)
        self.assertTrue(sum(g[i]*g[i+3] for i in range(3)).is_zero)
