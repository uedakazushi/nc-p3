from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_prym import conic_tests, distinct, double, line, profile, tangent


class PlaneNodePrym(unittest.TestCase):
    def test_distinct(self):
        self.assertTrue(all(conic_tests(distinct)))
        self.assertEqual(profile(distinct), [[1]*6]*4+[[1]*4+[2]]*3)

    def test_double(self):
        self.assertTrue(all(conic_tests(double, tangent)))
        self.assertEqual(profile(double, tangent), [[1]*4+[2]]*5+[[1]*6]*2)
        center = double[-1]
        self.assertNotIn(line(center, tangent), {line(center, a) for a in double[:5]})

    def test_tangent_collision(self):
        direction = (1, 2, 0)
        self.assertEqual(profile(double, direction)[-1], [1, 1, 1, 1, 2])


if __name__ == "__main__":
    unittest.main()
