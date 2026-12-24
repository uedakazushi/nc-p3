"""The two-node divisor and monodromy pencil."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from septic_branches import V, critical, d, e, elliptic, fixed, g, k, sextic, special, t


class SepticBranchTests(unittest.TestCase):
    def test_pencil_on_elliptic_curve(self):
        self.assertEqual([elliptic().subs(k, j) for j in (1, 2, 3)], [16, 73, 208])

    def test_order_of_contact(self):
        self.assertEqual(fixed(), [(1, -1, -1, 3), (1, 1, 1, sp.Rational(1, 2))])
        for *_, a in fixed():
            self.assertEqual(sp.discriminant(V*(d+a*V), V), d**2)

    def test_two_node_limit(self):
        self.assertEqual(special(), 208*t**8-640*t**6+740*t**4-380*t**2+73)

    def test_six_moving_points(self):
        self.assertEqual(sp.expand(sp.resultant(e, g+d*V, V)-sextic()), 0)
        self.assertEqual(sp.expand(sp.discriminant(sextic(), d)-4*k*k*g**2*elliptic()), 0)

    def test_critical_values(self):
        h, h11 = critical()
        self.assertEqual(h11.all_coeffs(), [1, -5, -4, 3, -4, 4, -5, 2, 2, 1, 4, 2, 5])
        self.assertEqual(h.gcd(h.diff()).degree(), 0)
        self.assertEqual(h.eval(0), 8745984)


if __name__ == '__main__':
    unittest.main()
