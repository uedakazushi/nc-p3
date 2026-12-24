"""Pentads, discriminant five and two possible types of pairs."""

from fractions import Fraction
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_pentads import glue, lines, odd_classes, pentads, splits, wall_data


class PentadTests(unittest.TestCase):
    def test_gluing(self):
        self.assertEqual(glue(), (64, 4, 3, Fraction(3, 4)))

    def test_walls(self):
        self.assertEqual(wall_data(), (-10, -2, [(-3, -2, -8), (6, -4, -4)]))

    def test_field_lines(self):
        self.assertEqual(len(odd_classes()), 6)
        for w in odd_classes():
            planes = lines(w)
            self.assertEqual(len(set.union(*planes.values())), 15)
            for plane in planes.values():
                a, b, c = plane
                self.assertEqual(tuple(x ^ y for x, y in zip(a, b)), c)

    def test_incidence(self):
        blocks = pentads()
        points = set.union(*blocks)
        self.assertEqual(len(points), 15)
        self.assertTrue(all(sum(x in b for b in blocks) == 2 for x in points))

    def test_quaternions(self):
        self.assertEqual(splits(), [(6, 1, 4), (2, 2, 3)])


if __name__ == '__main__':
    unittest.main()
