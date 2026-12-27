"""Checks for the pentad action on the fifteen specified simple objects."""
from collections import Counter
from itertools import product
import unittest

from computations.verify_igusa_unordered import (
    MATCH, PERMS, counts, exponent, fixed, mul, odd, orbits, shear, trace,
)


class IgusaForgettingTest(unittest.TestCase):
    def test_phases(self):
        for a, x, y in product(range(4), repeat=3):
            self.assertEqual((exponent(a, x ^ y) - exponent(a, x) - exponent(a, y)) % 4,
                             2 * trace(mul(a, mul(x, y))))

    def test_octahedral_origin(self):
        self.assertEqual(shear(), [(0, 0, 0), (0, 0, 1), (0, 1, 3), (0, 1, 2)])
        for a, (x, moving, invariant) in enumerate(shear()):
            self.assertEqual((x, moving ^ invariant), (0, a))

    def test_frobenius(self):
        self.assertEqual(odd(), ([0, 0, 1], 0, 1))

    def test_component_action(self):
        self.assertEqual(len(MATCH), 15)
        self.assertEqual(orbits(), [2, 2, 30, 30])
        self.assertEqual(Counter(map(fixed, PERMS)),
                         {(0, 0): 60, (2, 0): 24, (8, 0): 20, (8, 24): 15, (32, 480): 1})

    def test_geometric_points(self):
        self.assertEqual(counts(), [(32, 480), (16, 240), (10, 126), (8, 80),
                                    (6, 46), (5, 23), (8, 96)])


if __name__ == "__main__":
    unittest.main()
