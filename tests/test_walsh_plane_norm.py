from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import walsh_plane_norm as N


class PlaneNorm(unittest.TestCase):
    def test_smooth(self):
        for f in (N.F, N.G):
            self.assertEqual(N.unit_charts(f), (True,)*3)

    def test_contact(self):
        self.assertEqual(N.F.subs(N.z, 0), N.m**2)
        self.assertEqual(sp.expand(2*(N.m-N.Q.subs(N.z, 0))-N.linear**2), 0)
        self.assertEqual(N.exchanged(), (0, 0))

    def test_pair(self):
        for sign in [-1, 1]:
            w = N.w
            u = sign*N.linear-w
            c = w**2-sign*N.linear*w+N.m
            self.assertEqual(sp.expand(w*u-N.m+c), 0)
            self.assertEqual(sp.expand(w**2+u**2+2*N.Q.subs(N.z, 0)-2*c), 0)
            self.assertNotEqual(sp.hessian(c, (N.x, N.y, N.w)).det(), 0)

    def test_saturation(self):
        elementary, norm = N.norm_lattice()
        self.assertEqual(elementary, [2]*8 + [4]*6)
        self.assertEqual(norm, 2*sp.eye(14))
