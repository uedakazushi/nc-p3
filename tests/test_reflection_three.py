import sys
import unittest
from pathlib import Path

from sympy import Matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_three import angles, parts, product, roots


class RankThree(unittest.TestCase):
    def test_roots(self):
        vectors = set(roots())
        self.assertEqual(len(vectors), 126)
        self.assertEqual({sum(v) for v in vectors}, {0})
        self.assertEqual({product(v, v) for v in vectors}, {8})

    def test_two_kinds(self):
        for sign in (1, -1):
            constant, moving = parts(sign)
            self.assertEqual(Matrix(constant).rank(), 4)
            self.assertEqual(Matrix(moving).rank(), 3)
            self.assertEqual(angles(moving), {8: 6, -8: 6, 0: 24})
            self.assertFalse(set(constant).intersection(moving))
        self.assertEqual(angles(parts(1)[0]),
                         {8: 24, -8: 24, 4: 192, -4: 192, 0: 144})
        self.assertEqual(angles(parts(-1)[0]), {8: 8, -8: 8, 0: 48})

    def test_coordinate_fibers(self):
        for sign, count in [(1, 4), (-1, 8)]:
            _, moving = parts(sign)
            axes = [v for v in moving if v[0] > 0]
            self.assertEqual(len(axes), 3)
            self.assertEqual(len(set(zip(*axes))), count)


if __name__ == "__main__":
    unittest.main()
