import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from log_double import (
    Matrix, X, d, directions, fixed, forms, m, n, plane, s, scheme, specialization,
)


class DoublePlane(unittest.TestCase):
    def test_direction(self):
        self.assertEqual(forms().jacobian(X).det().expand(), -2*s*d)
        self.assertEqual(directions(), (2*d, s*m, s*n))

    def test_seven(self):
        self.assertTrue((specialization()-Matrix([*plane(), 0])).expand().is_zero_matrix)
        self.assertTrue(all(g.is_zero_matrix for g in scheme()))

    def test_fixed(self):
        self.assertTrue(fixed().is_zero_matrix)


if __name__ == "__main__":
    unittest.main()
