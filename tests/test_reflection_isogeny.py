import sys
from pathlib import Path
from itertools import permutations
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_isogeny import axes, kernel, labels


class PointwiseKernel(unittest.TestCase):
    def test_kernel(self):
        self.assertEqual(kernel(1), 192)
        self.assertEqual(kernel(-1), 16)

    def test_moving(self):
        for sign in (1, -1):
            _, moving = axes(sign)
            images = set()
            for g in permutations(range(4)):
                for s in (-1, 1):
                    image = tuple(tuple(s*v[2*i+d] for i in g for d in range(2))
                                  for v in moving)
                    images.add(image)
            self.assertEqual(len(images), 48)

    def test_labels(self):
        pairs = labels()
        self.assertTrue(all(len(v) == 1 for v in pairs.values()))
        code = {tuple(i in pair[0] for pair in pairs.values()) for i in range(4)}
        self.assertEqual(len(code), 4)


if __name__ == "__main__":
    unittest.main()
