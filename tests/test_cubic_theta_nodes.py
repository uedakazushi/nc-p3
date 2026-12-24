"""Determinants, node counts and form stabilizers on the theta base."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

import cubic_theta_nodes as theta


class ThetaNodeTests(unittest.TestCase):
    def test_double_cusp(self):
        self.assertEqual(theta.two_cusps(), 9)

    def test_suspension(self):
        self.assertEqual(theta.triple_point(), 16)

    def test_form_orbit(self):
        orders = theta.parabolic_orders()
        self.assertEqual(orders, (1920, 240, 72, 240, 1920, 720))
        self.assertEqual(51840//max(orders), 27)

    def test_enumeration(self):
        usual, special = theta.node_counts()
        self.assertEqual(usual, 9*720)
        self.assertEqual(special-usual, 3*270)

    def test_adjunction(self):
        self.assertEqual(theta.polar_numbers(), (58320, -1620, 1630))


if __name__ == "__main__":
    unittest.main()
