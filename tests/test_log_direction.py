import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from log_direction import (
    Matrix, expand, faces, flow, forms, log_matrix, positions, residual, x, y, z,
)


class LogDirection(unittest.TestCase):
    def test_inverse(self):
        p = log_matrix(positions)
        self.assertEqual(p+p.T, Matrix.zeros(4))
        self.assertTrue((p*Matrix.ones(4, 1)).expand().is_zero_matrix)
        self.assertEqual(faces(p), positions)

    def test_special_fiber(self):
        self.assertEqual(expand(flow(positions).jacobian([x, y, z]).trace()), 0)
        self.assertTrue(residual(positions).is_zero_matrix)

    def test_seventh_point(self):
        delta = flow(positions)
        at = delta.subs(dict(zip(forms[:3], positions[:3])))
        self.assertTrue(Matrix(positions[:3]).cross(at).expand().is_zero_matrix)


if __name__ == "__main__":
    unittest.main()
