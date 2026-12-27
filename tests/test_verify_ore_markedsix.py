"""Six labelled points, cone multipliers and theta pairs."""
import unittest

from computations.verify_ore_markedsix import cross_ratios, factors, theta_group


class MarkedSix(unittest.TestCase):
    def test_inverse_and_generators(self):
        self.assertEqual(cross_ratios(), (0,)*9)

    def test_multipliers(self):
        self.assertEqual(factors(), (0,)*3)

    def test_theta_pairs(self):
        self.assertEqual(theta_group(), (10, 90, 8, 1))
