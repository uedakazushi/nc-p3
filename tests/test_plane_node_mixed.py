from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_mixed import (verify, INFTY, image, interpolate, conjugate,
                              j4, solutions)


class PlaneNodeMixed(unittest.TestCase):
    def test_interpolation(self):
        x = [(i, 1) for i in range(4)]+[INFTY]
        y = [(i*i, 1) for i in range(4)]+[INFTY]
        pi = interpolate(x, y)
        self.assertEqual(pi, (1, 0, 0, 0, 0, 1))
        self.assertEqual(conjugate(pi, INFTY), INFTY)
        self.assertIsNone(interpolate(x, x))
        self.assertIsNone(interpolate(x, x[:4]+[(9, 1)]))

    def test_matches(self):
        self.assertEqual(verify(), (720, 2880, 2880))

    def test_involution(self):
        _, (pi, u, r) = next(solutions())
        for x in u:
            y = conjugate(pi, x)
            self.assertEqual(image(pi, x), image(pi, y))
            self.assertEqual(conjugate(pi, y), x)
            self.assertEqual(image(r, image(pi, x)), x)
        self.assertEqual(j4(u[:4]), j4(u[1:4]+u[:1]))


if __name__ == "__main__":
    unittest.main()
