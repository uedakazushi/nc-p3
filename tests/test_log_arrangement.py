import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from log_arrangement import combinations, lines, logarithm, minor, pairs, ranks


class Arrangement(unittest.TestCase):
    def test_presentations(self):
        f, g, h = [logarithm(lines(a, b), (1, 1, -1, -1))
                   for a, b in combinations(pairs, 2)]
        self.assertFalse(f.is_zero_matrix)
        self.assertEqual(f, g)
        self.assertEqual(f, h)

    def test_dimensions(self):
        self.assertEqual(ranks(3), [11, 13, 15])
        self.assertEqual(ranks(), [15, 18, 21])

    def test_certificate(self):
        rows, cols, value = minor()
        self.assertEqual(rows, [1,2,3,4,5,6,7,8,10,11,12,13,16,22,25,27,31,32,33,34,36])
        self.assertEqual(cols, [0,1,2,3,4,6,7,8,9,11,12,13,15,16,17,22,35,36,41,54,55])
        self.assertEqual(value, -2**21)


if __name__ == "__main__":
    unittest.main()
