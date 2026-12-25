from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_degree import harmonic, harmonic_sets, orbits


class SepticDegree(unittest.TestCase):
    def test_harmonic(self):
        p, q = (0, 1), (1, 0)
        self.assertTrue(harmonic(p, q, (1, 2), (-3, 6)))
        self.assertFalse(harmonic(p, q, (1, 2), (-1, 3)))
        with self.assertRaises(ValueError):
            harmonic(p, q, (0, 2), (-1, 3))

    def test_six_points(self):
        points = [(i, 1) for i in (0, 1, 3, 8, 19)] + [(1, 0)]
        self.assertFalse(harmonic_sets(points))
        points[2] = (-1, 1)
        self.assertTrue(harmonic_sets(points))

    def test_three_blocks(self):
        self.assertEqual(orbits(), {1: 3, 2: 3, 3: 3})


if __name__ == "__main__":
    unittest.main()
