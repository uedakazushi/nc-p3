import unittest

import sympy as sp

from computations import walsh_plane_duality as D


class PlaneDuality(unittest.TestCase):
    def test_equations(self):
        self.assertEqual(D.switch(), [0]*5)

    def test_group(self):
        r, s, t = D.group()
        self.assertEqual(r*s, -sp.eye(2))
        self.assertEqual(t*s*t, r)
        self.assertEqual(s*t*s, -t)
        self.assertEqual(len({tuple(s**i*r**j*t**k)
                              for i in range(2) for j in range(2) for k in range(2)}), 8)
        self.assertEqual((sp.eye(2)+s)*(sp.eye(2)+t)*(sp.eye(2)+s), 2*(sp.eye(2)+s))

    def test_cyclic(self):
        G, J = D.model()
        self.assertEqual(J**2, -sp.eye(14))
        self.assertEqual(J.T*G*J, G)
        self.assertEqual(D.factors(G), [2]*8)
        self.assertEqual(D.factors(sp.eye(14)+J), [2]*7)

    def test_index(self):
        self.assertEqual(D.verify(), (256, 128, sp.Rational(1, 2)))
