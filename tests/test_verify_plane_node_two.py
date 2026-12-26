import unittest
from computations.verify_plane_node_two import (
    A, B, adjacent, check, four_keys, opposite, orbit,
)


class PlaneNodeTwo(unittest.TestCase):
    def test_counts(self):
        self.assertEqual(check(), (144, 288, 432))

    def test_symmetries_preserve_four_extensions(self):
        for method in (opposite, adjacent):
            point = next(method(A, B))
            variants = orbit(point)
            for variant in variants:
                self.assertEqual(orbit(variant), variants)
                self.assertCountEqual(four_keys(point), four_keys(variant))
