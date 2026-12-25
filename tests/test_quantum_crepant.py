import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from quantum_crepant import (
    EXPONENTS, Matrix, a, action, blowup, cancel, diag, h, m, orientations,
)


class Crepant(unittest.TestCase):
    def test_symmetries(self):
        self.assertEqual(orientations(), {1})
        self.assertEqual(action((1, 0, 2, 3)), diag(1, -1, -1))
        self.assertEqual(action((0, 1, 3, 2)), diag(-1, -1, 1))

    def test_chart(self):
        self.assertEqual(Matrix([[1]*4])*EXPONENTS, Matrix.zeros(1, 3))
        self.assertEqual(abs(EXPONENTS[[0, 2, 3], :].det()), 16)
        _, (first, second, third) = blowup()
        self.assertEqual((first, second), (h, a*m))
        self.assertEqual(cancel(third+(m+2*h)/a), 0)

    def test_directions(self):
        (r, s), _ = blowup()
        k = m+h
        d1, d2 = (k-2*h).expand(), (-k-2*h).expand()
        self.assertEqual((r, s), (-d2, d1))
        self.assertEqual((r-s).expand(), 4*h)
        self.assertEqual((r+s).expand(), 2*k)


if __name__ == "__main__":
    unittest.main()
