"""Exact checks for the canonical equations of the secant surface."""
import unittest

from computations.verify_septic_secant import euler, pushforward, terms


class TestSecantSurface(unittest.TestCase):
    def test_pushforward(self):
        self.assertEqual(pushforward(), {
            (0, 0, 0, 0): 1,
            (2, 1, 2, -1): 3,
            (3, 1, 4, -1): 1,
            (3, 1, 2, -2): 1,
            (3, 1, 0, -3): 8,
            (4, 1, 2, -3): 3,
            (6, 2, 0, -6): 1,
        })

    def test_canonical_twists(self):
        self.assertEqual(terms(1), {(0, 0, 0): 10, (3, 1, 3): 5, (6, 2, 6): 1})
        self.assertEqual(terms(2), {(0, 0, 0): 50})

    def test_euler_and_duality(self):
        for t in range(-3, 5):
            self.assertEqual(euler(t), 6 + 22 * t * (t - 1))
            self.assertEqual(euler(t), euler(1 - t))
