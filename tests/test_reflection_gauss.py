"""Checks on kernel lines, the Gauss map and a bad tangent net."""

import unittest

import sympy as sp

from computations.reflection_gauss import (S, X, Y, Z, polar_check, tangent_net,
                                           tangent_values)


class GaussData(unittest.TestCase):
    def test_gradient(self):
        gradients = [polar_check(i)[0] for i in (0, 1, -6)]
        self.assertEqual(len(set(gradients)), 1)

    def test_three_lines(self):
        vectors = [polar_check(i)[1] for i in (0, 1, -6)]
        self.assertEqual(len(set(vectors)), 3)

    def test_initial(self):
        m, n = tangent_net()
        self.assertEqual(sp.expand(m.det() - S*n.det() + Z**3*(Z+X)), 0)

    def test_node(self):
        _, n = tangent_net()
        for v in (X, Y, Z):
            self.assertEqual(n.det().diff(v).subs({X: 0, Y: 0, Z: 1}), 0)

    def test_bad_tangent(self):
        self.assertEqual(tangent_values(), (3, 1, 2))

    def test_base_point(self):
        m, _ = tangent_net()
        x = sp.eye(4)[:, 1]
        for v in (S, X, Y, Z):
            self.assertEqual((x.T*m.diff(v)*x)[0], 0)


if __name__ == '__main__':
    unittest.main()
