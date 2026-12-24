from pathlib import Path
import sys
import unittest

from sympy import Matrix, symbols

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_limits import (  # noqa: E402
    boundary_maps, cubic, fourth_order, gluing, monodromy,
)


class TestReflectionLimits(unittest.TestCase):
    def test_gluings(self):
        self.assertEqual(gluing((9, 1), 1), ((4, 2, 10), 36, 4, 4, 2, 1))
        self.assertEqual(gluing((9, 1), 3), ((2, 0, 2), 4, 4, 2, 4, 4))
        self.assertEqual(gluing((5, 5), 1), ((10, 0, 10), 100, 16, 16, 4, 2))
        self.assertEqual(gluing((5, 5), 5), ((2, 0, 2), 4, 8, 2, 4, 8))
        with self.assertRaises(ValueError):
            gluing((9, 1), 5)

    def test_pair(self):
        x, z = symbols("X Z")
        self.assertEqual(cubic(3), 8*x**9*z)
        self.assertEqual(cubic(-1), -8*x**5*z**5)
        for b in [3, -1]:
            self.assertEqual(fourth_order(b), (0, 0))

    def test_stable_maps(self):
        z, w = symbols("z w")
        self.assertEqual(boundary_maps(), (z**3, w))
        self.assertEqual(monodromy(), Matrix([[0, 0, 64], [0, 0, 0], [0, 0, 0]]))


if __name__ == "__main__":
    unittest.main()
