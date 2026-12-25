import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from log_quotient import (
    X, Y, a, b, c, difference, equivariant, expand, frame_action,
    permutations, quad, ratio,
)


class ResidueQuotient(unittest.TestCase):
    def test_all_actions(self):
        perms = list(permutations(range(4)))
        self.assertTrue(all(map(equivariant, perms)))
        self.assertEqual(len(set(map(frame_action, perms))), 6)

    def test_wall(self):
        self.assertEqual(abs(ratio()), 1)
        self.assertEqual(difference(a, b, c), expand((a-b)*(Y**2-X**2)))
        self.assertEqual(difference(a, a, c), 0)

    def test_fixed_roots(self):
        self.assertEqual(expand(quad(1, -1, 0)), Y**2-X**2)
        self.assertNotEqual(difference(1, -1, 0), 0)
        self.assertEqual(quad(0, 0, 1), X*Y)


if __name__ == "__main__":
    unittest.main()
