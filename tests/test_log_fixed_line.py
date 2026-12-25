import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from log_fixed_line import (
    arithmetic, contraction, differences, discriminant, multiplicities, permutations,
)


class ZeroResidue(unittest.TestCase):
    def test_fixed_line(self):
        self.assertTrue(contraction().is_zero_matrix)
        self.assertEqual(discriminant(), 0)

    def test_multiplicities(self):
        self.assertEqual(set(multiplicities()), set(permutations((3, 0, 0))))

    def test_triple_intersection(self):
        for pts in [(0, 1, 2), (1, 4, 7), (-1, 2, 6), (0, 3, 8)]:
            for s in permutations(pts):
                self.assertEqual(len(set(differences(s))) == 2, arithmetic(s))


if __name__ == "__main__":
    unittest.main()
