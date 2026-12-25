from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_residual_wall import bounds, compare, reflections


class Wall(unittest.TestCase):
    def test_all_periods(self):
        for pair in product(range(4), repeat=2):
            data = list(compare(pair))
            self.assertEqual(len(data), 126)
            self.assertTrue(all(a for a, _ in data))
            self.assertFalse(all(b for _, b in data))

    def test_lifts(self):
        for a, b in reflections():
            self.assertEqual(sum(a), 4*b)
            z = [2*x-b for x in a]
            self.assertEqual(sum(x*x for x in z), 8)

    def test_bound(self):
        self.assertEqual(bounds(None), (1, 1))
        self.assertEqual(bounds(2), (1, 2))
        for m in range(3, 65):
            h = len({frozenset((j, (1+j) % m)) for j in range(m)
                     if (2*j) % m == 0})
            self.assertEqual(bounds(m), (h, 2*h))


if __name__ == "__main__":
    unittest.main()
