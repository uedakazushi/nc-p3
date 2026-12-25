import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from log_cayley import (
    Matrix, expand, frames, pair_sums, pencil_discriminant, prod,
    recover, residual, values,
)


class CayleyPencil(unittest.TestCase):
    def test_projection(self):
        self.assertEqual(residual(), 0)
        self.assertEqual(pencil_discriminant(values), expand(16*prod(values)))

    def test_frames(self):
        self.assertEqual(list(frames()), [0]*24)
        self.assertEqual(recover(*pair_sums(values)), Matrix(values))

    def test_reducible_members(self):
        for k, seq in enumerate([(1, 2, 3, -6), (1, -1, 2, -2), (1, 1, -1, -1)]):
            self.assertEqual(pair_sums(seq).count(0), k)
            self.assertNotEqual(pencil_discriminant(seq), 0)
            self.assertEqual(recover(*pair_sums(seq)), Matrix(seq))


if __name__ == "__main__":
    unittest.main()
