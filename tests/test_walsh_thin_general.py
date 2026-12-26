"""Euler data for the fifteen-dimensional family."""
import unittest

from computations.walsh_thin_general import complete_intersection_euler, curve_euler, jumps


class TestEuler(unittest.TestCase):
    def test_quadric_and_k3(self):
        self.assertEqual(complete_intersection_euler(4, (2,)), 4)
        self.assertEqual(complete_intersection_euler(3, (4,)), 24)

    def test_base_and_threefold(self):
        self.assertEqual(complete_intersection_euler(4, (4, 2)), 64)
        self.assertEqual(complete_intersection_euler(4, (4,)), -56)

    def test_determinantal_curve(self):
        self.assertEqual(curve_euler(), (10, -20))

    def test_jumps(self):
        self.assertEqual(jumps(), (1, 44, -36, -6, 41))
