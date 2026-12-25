import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from log_flop import (
    Matrix, a, b, cancel, conifold, h, invariant, limits, m, n, s, splitting,
    t, uvw, v, z,
)


class TwoPairs(unittest.TestCase):
    def test_determinant(self):
        self.assertEqual(uvw(splitting()), (h*a, s*b, h*s*v))
        self.assertEqual(invariant(splitting()), v/(a*b))

    def test_signed_action(self):
        x, y, g, k = splitting()
        self.assertEqual(invariant((-y, -x, -g, -k)), v/(a*b))
        self.assertEqual(invariant((g, k, x, y)), -v/(a*b))

    def test_nonseparated(self):
        self.assertEqual(limits(), (m, n))
        self.assertEqual(limits(0, 0), (0, 0))

    def test_flop(self):
        c = conifold()
        self.assertEqual(c.det(), 0)
        self.assertEqual(c, Matrix([[1/s], [1]])*Matrix([[s*t, s*z]]))
        u, v1, w = c[0, 0], c[1, 0], c[0, 0]*c[1, 1]
        self.assertEqual(cancel(w/(u*v1)), z/t)


if __name__ == "__main__":
    unittest.main()
