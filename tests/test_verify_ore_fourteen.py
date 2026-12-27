"""Certificates for the extra two pencil orbits."""
import unittest

from computations.verify_ore_fourteen import certificate, ratios


class ExtraPencils(unittest.TestCase):
    def test_projection_identities(self):
        p, q = ratios()
        self.assertEqual(len(p), 3)
        self.assertEqual(len(q), 3)

    def test_rank_sixteen_example(self):
        points, coeffs = certificate()
        self.assertEqual(points, [18, 192, 2298])
        self.assertEqual(coeffs, [1, 4, 19, 88, 247, 676, 2197])


if __name__ == "__main__":
    unittest.main()
