"""Check all 576 choices of normalization and the rank-three local model."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_bundle import K, chi_negative, cone, edges, inner, minimal, plane_groups, sub
from walsh_plane_bitangents import exceptional


class BundleTest(unittest.TestCase):
    def test_cone(self):
        self.assertEqual(cone(), (0, 0, 0))

    def test_chern(self):
        all_d = {d for g in plane_groups().values() for d in g}
        self.assertEqual(len(all_d), 576)
        for d in all_d:
            self.assertEqual((inner(d, K), inner(d, d), chi_negative(d)), (1, -3, -1))

    def test_twists(self):
        for g in plane_groups().values():
            for i in range(8):
                d, lines, _ = minimal(g, i)
                for j, m in enumerate(lines):
                    self.assertEqual(sub(sub(d, m), m), g[j])
                    self.assertEqual(inner(m, sub(d, m)), 0)
                    self.assertEqual(inner(m, m), 0 if i == j else -2)
                    self.assertEqual(inner(K, m), 0)

    def test_determinants(self):
        curves = set(exceptional())
        for g in plane_groups().values():
            expected = edges(g)
            self.assertLess(set(expected.values()), curves)
            for i in range(8):
                self.assertEqual(minimal(g, i)[2], expected)


if __name__ == '__main__':
    unittest.main()
